"""
massResVsMass.py -- relative mass resolution versus invariant mass.

Plots the per-event relative mass error, sigma_m/m, against the mass, for
one or more signal samples and both mass definitions in the snapshots:

    preFSR   HiggsCandMass      / HiggsCandMassErr
    postFSR  HiggsCandCorrMass  / HiggsCandCorrMassErr

(a variant is always a mass with its own error branch).

    sigma_m / m = 0.5 * sqrt((sigma_1/pT1)^2 + (sigma_2/pT2)^2)

--absolute plots m * sigma_m/m in GeV instead, comparable with a fitted
cb_sigma.

What it draws
-------------
  <tag>_2d        2D map of sigma_m/m versus m per sample, with the median
                  and the 16-84% band over it.

  profile         median sigma_m/m versus m, one curve per sample; only with
                  more than one sample (or --force-profile), since the 2D
                  map already shows it.

  <tag>_1d        sigma_m/m over the window, one curve per sample, with the
                  median marked.

  fsr_compare     pre- (dashed) versus post-FSR (solid) median per sample,
                  with --variant both; FSR recovery should put the solid
                  curve below the dashed one. The console prints the change
                  in the integrated median.

A signal shape fitted over 110-150 GeV assumes a constant resolution; if
sigma_m/m slopes in m, part of the single-DSCB pull oscillation may be this.

Usage
-----
    python -m studies.massResVsMass 2024                      # both variants
    python -m studies.massResVsMass 2024 --sig ggH qqH VH ttH
    python -m studies.massResVsMass 2024 --variant postFSR
    python -m studies.massResVsMass Run3 --sig ggH --category VBFcat
    python -m studies.massResVsMass 2024 --absolute
    python -m studies.massResVsMass 2024 --file <snapshot> [<snapshot> ...]
"""

import argparse
from array import array
import os
from datetime import datetime, timezone

import ROOT

from fitlib import config, style
from fitlib.config import git_commit, XLOW, XHIGH
from fitlib.prepareFits import (ROOTFILES_DIR, SELMVA, SIGNAL_TAGS,
                         SIGNAL_YEAR_GROUPS, expand_year, get_signal_files,
                         normalize_year)
# BB/BE/EE exactly as in fitEtaBins
from studies.fitEtaBins import ETA_EDGES, eta_bins

TREE = "events"

# variant -> (mass, its relative-error branch, description)
VARIANTS = {
    "preFSR":  ("HiggsCandMass", "HiggsCandMassErr",
                "pre FSR corr."),
    "postFSR": ("HiggsCandCorrMass", "HiggsCandCorrMassErr",
                "post FSR corr."),
}
VARIANT_ORDER = ["preFSR", "postFSR"]

# binning of the 2D map
MASS_NBINS = 80                      # 0.5 GeV over 110-150
REL_NBINS = 100
REL_MAX = 0.05                       # sigma_m/m; ~0.012 is typical
ABS_MAX = 6.0                        # GeV, when --absolute

# quantiles drawn as the band, and the one drawn as the central curve
Q_LO, Q_MID, Q_HI = 0.16, 0.50, 0.84

# Square canvases make the cms_label header larger than on the 600x420 fit
# pads: shrink it on the 1D plots.
CMS_SCALE = 0.72

# Mass slices for the sigma_m/m distributions, 5 GeV across the peak. They
# need not partition the window (gaps and overlaps are reported, not
# fixed): 110-115 and 135-150 hold almost no signal, so that note is
# expected.
MASS_SLICES = [(115.0, 120.0), (120.0, 125.0),
               (125.0, 130.0), (130.0, 135.0)]

ETA_DERIVED = {
    "absEta1": "(float)std::abs(Muon1_eta)",
    "absEta2": "(float)std::abs(Muon2_eta)",
}

# Mass range drawn on the 2D map; the histograms (quantiles, profiles,
# JSON) still cover the full window.
MAP_MASS_RANGE = (115.0, 135.0)

# Log z on the 2D map, to see the tail occupancy rather than only the core.
MAP_LOGZ = False

# The 2D map's header: two lines above the frame (taller top margin), so
# nothing sits on the colour map.
HDR_TOP_MARGIN = 0.135
HDR_CMS_SIZE = 0.046
HDR_SUB_SIZE = 0.032

# z-axis palette for the 2D map. Any ROOT EColorPalette: kLightTemperature,
# kBird, kViridis, kCividis, ...
MAP_PALETTE = ROOT.kLightTemperature


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("year",
                   help="era (12022, 22022, 12023, 22023, 2024) or group "
                        "(2022, 2023, Run3)")
    p.add_argument("--sig", nargs="+", default=["ggH"],
                   choices=sorted(SIGNAL_TAGS),
                   help="one or more production modes; several are overlaid "
                        "(default: %(default)s)")
    p.add_argument("--category", default="ggHcat", choices=sorted(SELMVA),
                   help="snapshot category directory (default: %(default)s)")
    p.add_argument("--rootfiles-dir", default=ROOTFILES_DIR)
    p.add_argument("--file", nargs="+", default=None,
                   help="use these files instead of the lookup; only valid "
                        "with a single --sig, since the files cannot be "
                        "attributed to a mode")
    p.add_argument("--variant", default="both",
                   choices=VARIANT_ORDER + ["both"],
                   help="which mass definition: preFSR "
                        "(HiggsCandMass / HiggsCandMassErr), postFSR "
                        "(HiggsCandCorrMass / HiggsCandCorrMassErr), or "
                        "both plus the comparison (default: %(default)s)")
    p.add_argument("--mass", default=None,
                   help="override the mass branch; requires --relerr too, "
                        "and replaces --variant with a single custom one")
    p.add_argument("--relerr", default=None,
                   help="override the relative-error branch")
    p.add_argument("--absolute", action="store_true",
                   help="plot m * sigma_m/m in GeV instead of the ratio")
    p.add_argument("--weight", default="w_allSF",
                   help="weight column, or 'none'")
    p.add_argument("--cut", default=None,
                   help="extra selection, e.g. 'discrMVA>0.8'")
    p.add_argument("-o", "--plotdir",
                   default=os.path.expanduser(
                       "~/public_html/HmumuFits/massResVsMass"))
    p.add_argument("--logz", action="store_true",
                   help="log z axis on the 2D map, to see the tail "
                        "occupancy rather than only the core")
    p.add_argument("--map-mass-range", nargs=2, type=float, default=None,
                   metavar=("LO", "HI"),
                   help=f"mass range drawn on the 2D map (default "
                        f"{MAP_MASS_RANGE[0]:g} {MAP_MASS_RANGE[1]:g}); the "
                        f"histograms are still filled over the full window, "
                        f"so only the view changes. Pass 0 0 for no zoom.")
    p.add_argument("--mass-slices", nargs="+", type=float, default=None,
                   metavar="EDGE",
                   help="mass slice EDGES for the sigma_m/m distributions, "
                        "e.g. 110 120 125 130 150. Default is "
                        + " ".join(f"{a:g}-{b:g}" for a, b in MASS_SLICES)
                        + "; any gap or overlap is reported, not fixed.")
    p.add_argument("--no-slices", action="store_true",
                   help="skip the mass-slice distributions")
    p.add_argument("--eta-norm", action="store_true",
                   help="area-normalise the BB/BE/EE sigma_m/m overlay. "
                        "Off by default: the categories partition the "
                        "sample, so raw counts show the shape difference "
                        "AND the relative populations at once. Normalise "
                        "when the shapes are what matter and BB's "
                        "dominance is getting in the way.")
    p.add_argument("--no-eta", action="store_true",
                   help="skip the |eta| topology split (BB/BE/EE)")
    p.add_argument("--force-profile", action="store_true",
                   help="write the standalone median-vs-mass plot even for a "
                        "single sample, where it duplicates the curves "
                        "already drawn on the 2D map")
    p.add_argument("--palette", default=None,
                   help="ROOT palette for the 2D map, e.g. kLightTemperature, "
                        "kBird, kViridis (default: MAP_PALETTE)")
    p.add_argument("--pdf", action="store_true", help="also write .pdf")
    return p.parse_args()


# ---------------------------------------------------------------------------
# style
# ---------------------------------------------------------------------------

def header_2d(pad, year, left2="", right2=""):
    """Two header lines ABOVE the frame.

        CMS Internal                        <lumi> (13.6 TeV)
        <left2>                                        <right2>

    Returns the TLatex so the caller keeps it alive.
    """
    pad.cd()
    t, l, r = pad.GetTopMargin(), pad.GetLeftMargin(), pad.GetRightMargin()
    top = 1.0 - t                       # NDC y of the frame's top edge
    # baselines (align 11): the gap must exceed HDR_CMS_SIZE
    y1 = top + 0.42 * t
    y2 = top + 0.10 * t

    scl = style._short_side(pad)
    scl = 1.0 if scl is None else scl

    tex = ROOT.TLatex()
    tex.SetNDC()
    tex.SetTextColor(ROOT.kBlack)

    tex.SetTextFont(61)
    tex.SetTextAlign(11)
    tex.SetTextSize(HDR_CMS_SIZE)
    tex.DrawLatex(l, y1, style.CMS_TEXT)
    if style.CMS_EXTRA_TEXT:
        tex.SetTextFont(52)
        tex.SetTextSize(style.EXTRA_OVER_CMS_TEXT_SIZE * HDR_CMS_SIZE)
        tex.DrawLatex(l + style.CMS_EXTRA_OFFSET * HDR_CMS_SIZE * scl, y1,
                      style.CMS_EXTRA_TEXT)

    txt = style.lumi_text(year, warn=False)
    tex.SetTextFont(42)
    tex.SetTextAlign(31)
    tex.SetTextSize(HDR_SUB_SIZE)
    tex.DrawLatex(1 - r, y1, txt)

    if left2:
        tex.SetTextAlign(11)
        tex.DrawLatex(l, y2, left2)
    if right2:
        tex.SetTextAlign(31)
        tex.DrawLatex(1 - r, y2, right2)
    return tex


def style_axes(obj):
    style.style_axes(obj, 1.15, 1.55)


def cms_label(pad, year):
    """The 1D plots' header, scaled down by CMS_SCALE."""
    return style.cms_label(pad, year, scaled=True, scale=CMS_SCALE,
                           warn=False)


# ---------------------------------------------------------------------------
# quantile profile
# ---------------------------------------------------------------------------

def quantile_profile(h2):
    """Per-mass-column quantiles of the y distribution, (centres, lo, mid,
    hi, n) for the x bins with entries. Quantiles, not a TProfile mean: the
    long high tail pulls the mean above the bulk."""
    xs, los, mids, his, ns = [], [], [], [], []
    probs = array("d", [Q_LO, Q_MID, Q_HI])
    qs = array("d", [0.0, 0.0, 0.0])
    for ix in range(1, h2.GetNbinsX() + 1):
        proj = h2.ProjectionY(f"_py{ix}", ix, ix)
        n = proj.GetEntries()
        if n < 20 or proj.Integral() <= 0:
            proj.Delete()
            continue
        proj.GetQuantiles(3, qs, probs)
        xs.append(h2.GetXaxis().GetBinCenter(ix))
        los.append(qs[0])
        mids.append(qs[1])
        his.append(qs[2])
        ns.append(n)
        proj.Delete()
    return xs, los, mids, his, ns


def band_graph(xs, los, his, col):
    """Shaded 16-84% band as a closed polygon."""
    n = len(xs)
    g = ROOT.TGraph(2 * n + 1)
    for i in range(n):
        g.SetPoint(i, xs[i], his[i])
    for i in range(n):
        g.SetPoint(n + i, xs[n - 1 - i], los[n - 1 - i])
    g.SetPoint(2 * n, xs[0], his[0])
    g.SetFillColorAlpha(col, 0.25)
    g.SetLineWidth(0)
    return g


def median_graph(xs, mids, col, marker=None):
    """Median curve; the marker style defaults to the data style."""
    marker = style.DATA_MARKER_STYLE if marker is None else marker
    g = ROOT.TGraph(len(xs))
    for i, (xx, mm) in enumerate(zip(xs, mids)):
        g.SetPoint(i, xx, mm)
    g.SetLineColor(col)
    g.SetLineWidth(3)
    g.SetMarkerColor(col)
    g.SetMarkerStyle(marker)
    g.SetMarkerSize(style.DATA_MARKER_SIZE)
    return g


# ---------------------------------------------------------------------------
# plots
# ---------------------------------------------------------------------------

def plot_2d(entry, plotdir, year, ytit, save_pdf):
    """The 2D map for one sample, with its median and band drawn over."""
    h2 = entry["h2"]
    h2.SetStats(0)
    h2.SetTitle(f";m_{{#mu#mu}} (GeV);{ytit};events")
    style_axes(h2)
    h2.GetZaxis().SetLabelFont(43)
    h2.GetZaxis().SetLabelSize(18)

    if MAP_MASS_RANGE:
        h2.GetXaxis().SetRangeUser(*MAP_MASS_RANGE)

    esfx = f"_{entry['eta']}" if entry.get("eta") else ""
    c = style.canvas(f"c2d_{entry['sig']}_{entry['variant']}{esfx}",
                     right=0.16, ticks=True)
    c.SetTopMargin(HDR_TOP_MARGIN)
    if MAP_LOGZ:
        # floor just below 1: empty bins stay blank, one event gets the
        # lowest colour
        c.SetLogz()
        h2.SetMinimum(0.5)
    ROOT.gStyle.SetPalette(MAP_PALETTE)
    h2.Draw("COLZ")

    keep = []
    xs, los, mids, his, _ = entry["prof"]
    if xs:
        med = median_graph(xs, mids, ROOT.kBlack)
        med.SetLineStyle(ROOT.kSolid)
        med.Draw("L SAME")
        for vals, sty in ((los, ROOT.kDashed), (his, ROOT.kDashed)):
            g = median_graph(xs, vals, ROOT.kBlack)
            g.SetLineStyle(sty)
            g.SetLineWidth(2)
            g.SetMarkerSize(0)
            g.Draw("L SAME")
            keep.append(g)
        keep.append(med)

    keep.append(header_2d(
        c, year,
        left2=(f"{entry['sig']}, {entry['desc']}"
               + (f", {entry['eta']}" if entry.get("eta") else "")),
        # "+/-1 sigma": the 16-84% range (asymmetric here)
        right2="solid: median,  dashed: #pm1#sigma"))

    sfx = "_logz" if MAP_LOGZ else ""
    style.save(c, f"{plotdir}/{entry['sig']}_2d_{entry['variant']}"
            f"{esfx}{sfx}_{year}", save_pdf)


def plot_profile(entries, plotdir, year, label, ytit, save_pdf,
                 suffix=""):
    """Median versus mass, all samples on one set of axes."""
    live = [e for e in entries if e["prof"][0]]
    if not live:
        return

    allv = [v for e in live for v in e["prof"][1] + e["prof"][3]]
    lo, hi = min(allv), max(allv)
    span = (hi - lo) or 0.1 * abs(hi) or 1.0

    frame = ROOT.TH1F(f"prof_frame{suffix}", f";m_{{#mu#mu}} (GeV);{ytit}",
                      1, XLOW, XHIGH)
    frame.SetDirectory(0)
    frame.SetStats(0)
    frame.SetMinimum(lo - 0.15 * span)
    frame.SetMaximum(hi + 0.35 * span)
    style_axes(frame)

    c = style.canvas(f"cprof{suffix}", ticks=True)
    frame.Draw()

    keep = [frame]
    leg = style.legend(style.PAD_LEFT_MARGIN + 0.04,
                       1 - style.PAD_TOP_MARGIN - 0.04 - 0.05 * len(live),
                       style.PAD_LEFT_MARGIN + 0.40,
                       1 - style.PAD_TOP_MARGIN - 0.04, 0.028)

    for i, e in enumerate(live):
        xs, los, mids, his, _ = e["prof"]
        col = style.color(i)
        band = band_graph(xs, los, his, col)
        band.Draw("F SAME")
        med = median_graph(xs, mids, col)
        med.Draw("L SAME")
        keep += [band, med]
        leg.AddEntry(med, f"{e['sig']}  (median "
                          f"{mids[len(mids) // 2]:.4g})", "l")

    leg.Draw()
    keep.append(leg)

    tex = style.latex(0.026)
    tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.40,
                  style.PAD_BOTTOM_MARGIN + 0.05,
                  "line: median   band: 16-84%")
    tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.40,
                  style.PAD_BOTTOM_MARGIN + 0.02, label)
    keep.append(tex)

    keep.append(cms_label(c, year))
    style.save(c, f"{plotdir}/profile{suffix}_{year}", save_pdf)


def plot_1d(entries, plotdir, year, label, xtit, save_pdf,
            suffix=""):
    """Distribution integrated over the mass window, all samples overlaid."""
    live = [e for e in entries if e["h1"].Integral() > 0]
    if not live:
        return

    c = style.canvas(f"c1d{suffix}", ticks=True)
    keep = []
    leg = style.legend(1 - style.PAD_RIGHT_MARGIN - 0.40,
                       1 - style.PAD_TOP_MARGIN - 0.06 - 0.05 * len(live),
                       1 - style.PAD_RIGHT_MARGIN - 0.02,
                       1 - style.PAD_TOP_MARGIN - 0.06, 0.028)

    # clone before scaling: plot_eta_dist reads the raw yields
    ymax = 0.0
    shown = []
    for e in live:
        h = e["h1"].Clone(f"dist_{e['sig']}_{e['variant']}")
        h.SetDirectory(0)
        if h.Integral() > 0:
            h.Scale(1.0 / h.Integral())
        ymax = max(ymax, h.GetMaximum())
        shown.append((e, h))

    for i, (e, h) in enumerate(shown):
        h.SetStats(0)
        h.SetLineColor(style.color(i))
        h.SetLineWidth(3)
        h.SetTitle(f";{xtit};fraction of events")
        style_axes(h)
        h.SetMaximum(1.35 * ymax)
        h.Draw("HIST" if i == 0 else "HIST SAME")
        leg.AddEntry(h, f"{e['sig']}  (median {e['median']:.4g})", "l")
        keep.append(h)

        ln = ROOT.TLine(e["median"], 0.0, e["median"], 1.05 * ymax)
        ln.SetLineColor(style.color(i))
        ln.SetLineStyle(ROOT.kDashed)
        ln.SetLineWidth(2)
        ln.Draw("SAME")
        keep.append(ln)

    leg.Draw()
    keep.append(leg)

    tex = style.latex(0.028)
    tex.DrawLatex(style.PAD_LEFT_MARGIN + 0.04, 0.86, label)
    tex.SetTextSize(0.024)
    tex.DrawLatex(style.PAD_LEFT_MARGIN + 0.04, 0.82,
                  "dashed: median")
    keep.append(tex)

    keep.append(cms_label(c, year))
    style.save(c, f"{plotdir}/dist{suffix}_{year}", save_pdf)


def check_slices(slices, lo=None, hi=None):
    """Report gaps and overlaps in the mass slices."""
    lo = XLOW if lo is None else lo
    hi = XHIGH if hi is None else hi
    ss = sorted(slices)
    msgs = []
    if ss[0][0] > lo:
        msgs.append(f"{lo:g}-{ss[0][0]:g} not covered")
    for (_, b1), (a2, _) in zip(ss, ss[1:]):
        if a2 > b1:
            msgs.append(f"{b1:g}-{a2:g} not covered")
        elif a2 < b1:
            msgs.append(f"{a2:g}-{b1:g} counted twice")
    if ss[-1][1] < hi:
        msgs.append(f"{ss[-1][1]:g}-{hi:g} not covered")
    return msgs


def slice_distributions(entry, slices=None):
    """sigma_m/m distribution in each mass slice: y-projections of the 2D
    histogram, raw yields (plot_mass_slices normalises copies)."""
    slices = MASS_SLICES if slices is None else slices
    h2 = entry["h2"]
    xax = h2.GetXaxis()
    probs = array("d", [Q_LO, Q_MID, Q_HI])

    out = []
    for lo, hi in slices:
        b1 = xax.FindBin(lo + 1e-6)
        b2 = xax.FindBin(hi - 1e-6)
        name = (f"slice_{entry['sig']}_{entry['variant']}"
                f"{entry.get('eta') or 'incl'}_{lo:g}_{hi:g}")
        h = h2.ProjectionY(name.replace(".", "p"), b1, b2)
        h.SetDirectory(0)
        n = h.Integral()
        if n <= 0:
            continue
        qs = array("d", [0.0, 0.0, 0.0])
        h.GetQuantiles(3, qs, probs)
        out.append({"lo": lo, "hi": hi, "h": h, "n": n,
                    "q16": qs[0], "median": qs[1], "q84": qs[2]})
    return out


def plot_mass_slices(entry, plotdir, year, label, xtit, save_pdf,
                     slices=None):
    """The slice distributions overlaid, with their medians marked."""
    sl = entry.get("slices") or slice_distributions(entry, slices)
    if len(sl) < 2:
        return

    # clone before scaling: the table and JSON report raw yields
    drawn = []
    for sd in sl:
        h = sd["h"].Clone(f"{sd['h'].GetName()}_norm")
        h.SetDirectory(0)
        n = h.Integral()
        if n > 0:
            h.Scale(1.0 / n)
        drawn.append((sd, h, n))

    esfx = f"_{entry['eta']}" if entry.get("eta") else ""
    c = style.canvas(f"cslice_{entry['sig']}_{entry['variant']}{esfx}",
                     ticks=True)
    keep = []

    ymax = max(h.GetMaximum() for _, h, _ in drawn)
    leg = style.legend(1 - style.PAD_RIGHT_MARGIN - 0.46,
                       1 - style.PAD_TOP_MARGIN - 0.06 - 0.05 * len(sl),
                       1 - style.PAD_RIGHT_MARGIN - 0.02,
                       1 - style.PAD_TOP_MARGIN - 0.06, 0.027)

    for i, (sd, h, n_sd) in enumerate(drawn):
        h.SetStats(0)
        h.SetLineColor(style.color(i))
        h.SetLineWidth(3)
        h.SetTitle(f";{xtit};fraction of events")
        style_axes(h)
        h.SetMaximum(1.40 * ymax)
        h.Draw("HIST" if i == 0 else "HIST SAME")
        keep.append(h)

        ln = ROOT.TLine(sd["median"], 0.0, sd["median"], 1.05 * ymax)
        ln.SetLineColor(style.color(i))
        ln.SetLineStyle(ROOT.kDashed)
        ln.SetLineWidth(2)
        ln.Draw("SAME")
        keep.append(ln)

        leg.AddEntry(h, f"{sd['lo']:g}-{sd['hi']:g} GeV  "
                        f"(med {sd['median']:.4g}, {n_sd:.0f} ev)", "l")

    leg.Draw()
    keep.append(leg)

    tex = style.latex(0.028)
    dy = 0.042
    lines = [f"{entry['sig']}, {label.split(',')[0].strip()}",
             entry["desc"]]
    if entry.get("eta"):
        lines.append(f"|#eta| topology: {entry['eta']}")
    lines.append("dashed: median")
    for i, ln_ in enumerate(lines):
        tex.DrawLatex(style.PAD_LEFT_MARGIN + 0.04, 0.86 - i * dy, ln_)
    keep.append(tex)

    keep.append(cms_label(c, year))
    style.save(c, f"{plotdir}/{entry['sig']}_slices_{entry['variant']}"
                  f"{esfx}_{year}", save_pdf)


def plot_eta_dist(entries, plotdir, year, label, xtit, save_pdf,
                  normalise=False):
    """sigma_m/m for BB, BE and EE overlaid, over the mass window.

    Unlike a mass split, the eta topology is not correlated with the
    resolution through the reconstruction, so a difference here is the
    detector's. Raw weighted counts (the categories partition the sample),
    or unit area with normalise (--eta-norm).
    """
    shorts = [b["short"] for b in eta_bins()]
    for vkey in sorted({e["variant"] for e in entries}):
        for sig in sorted({e["sig"] for e in entries}):
            rows = [(sh, next((e for e in entries
                               if e["variant"] == vkey and e["sig"] == sig
                               and e.get("eta") == sh), None))
                    for sh in shorts]
            rows = [(sh, e) for sh, e in rows if e and e["h1"].Integral() > 0]
            if len(rows) < 2:
                continue
            incl = next((e for e in entries
                         if e["variant"] == vkey and e["sig"] == sig
                         and not e.get("eta")
                         and e["h1"].Integral() > 0), None)

            # clone before scaling
            curves = []
            for i, (sh, e) in enumerate(rows):
                h = e["h1"].Clone(f"etad_{sig}_{vkey}_{sh}")
                h.SetDirectory(0)
                yield_ = h.Integral()
                if normalise and yield_ > 0:
                    h.Scale(1.0 / yield_)
                curves.append((sh, h, yield_, e["median"], style.color(i)))
            if incl is not None:
                h = incl["h1"].Clone(f"etad_{sig}_{vkey}_incl")
                h.SetDirectory(0)
                yi = h.Integral()
                if normalise and yi > 0:
                    h.Scale(1.0 / yi)
                curves.append(("inclusive", h, yi, incl["median"],
                               ROOT.kBlack))

            ymax = max(h.GetMaximum() for _, h, _, _, _ in curves)
            c = style.canvas(f"cetad_{sig}_{vkey}", ticks=True)
            keep = []
            leg = style.legend(1 - style.PAD_RIGHT_MARGIN - 0.44,
                               1 - style.PAD_TOP_MARGIN - 0.06
                               - 0.048 * len(curves),
                               1 - style.PAD_RIGHT_MARGIN - 0.02,
                               1 - style.PAD_TOP_MARGIN - 0.06, 0.026)

            for j, (sh, h, yield_, med, col) in enumerate(curves):
                h.SetStats(0)
                h.SetLineColor(col)
                h.SetLineWidth(3)
                if sh == "inclusive":
                    h.SetLineStyle(ROOT.kDashed)
                h.SetTitle(f";{xtit};"
                           + ("fraction of events" if normalise else "Events"))
                style_axes(h)
                h.SetMaximum(1.45 * ymax)
                h.Draw("HIST" if j == 0 else "HIST SAME")
                keep.append(h)

                leg.AddEntry(h, f"{sh}  (med {med:.4g}, {yield_:.0f} ev)",
                             "l")
            leg.Draw()
            keep.append(leg)

            tex = style.latex(0.028)
            lines = [f"{sig}, {label.split(',')[0].strip()}",
                     rows[0][1]["desc"]]
            for k, ln_ in enumerate(lines):
                tex.DrawLatex(style.PAD_LEFT_MARGIN + 0.04,
                              0.86 - k * 0.042, ln_)
            keep.append(tex)

            keep.append(cms_label(c, year))
            style.save(c, f"{plotdir}/{sig}_etadist_{vkey}_{year}", save_pdf)


def plot_eta_compare(entries, plotdir, year, label, ytit, save_pdf):
    """Median resolution versus mass, one curve per |eta| topology (the
    per-event error behind fitEtaBins' sigmas), one canvas per variant."""
    shorts = [b["short"] for b in eta_bins()]
    for vkey in sorted({e["variant"] for e in entries}):
        rows = [(sh, next((e for e in entries
                           if e["variant"] == vkey and e.get("eta") == sh
                           and e["prof"][0]), None)) for sh in shorts]
        rows = [(sh, e) for sh, e in rows if e]
        if len(rows) < 2:
            continue
        incl = next((e for e in entries if e["variant"] == vkey
                     and not e.get("eta") and e["prof"][0]), None)

        allv = [v for _, e in rows for v in e["prof"][2]]
        lo, hi = min(allv), max(allv)
        span = (hi - lo) or 0.1 * abs(hi) or 1.0

        frame = ROOT.TH1F(f"etaf_{vkey}", f";m_{{#mu#mu}} (GeV);{ytit}",
                          1, XLOW, XHIGH)
        frame.SetDirectory(0)
        frame.SetStats(0)
        frame.SetMinimum(lo - 0.15 * span)
        frame.SetMaximum(hi + 0.40 * span)
        style_axes(frame)

        c = style.canvas(f"c_eta_{vkey}", ticks=True)
        frame.Draw()
        keep = [frame]

        leg = style.legend(style.PAD_LEFT_MARGIN + 0.04,
                           1 - style.PAD_TOP_MARGIN - 0.04
                           - 0.048 * (len(rows) + (1 if incl else 0)),
                           style.PAD_LEFT_MARGIN + 0.44,
                           1 - style.PAD_TOP_MARGIN - 0.04, 0.027)

        if incl:
            xs, _, mids, _, _ = incl["prof"]
            g = median_graph(xs, mids, ROOT.kBlack, 24)
            g.SetLineStyle(ROOT.kDashed)
            g.SetMarkerSize(0)
            g.Draw("L SAME")
            leg.AddEntry(g, f"inclusive  ({incl['median']:.4g})", "l")
            keep.append(g)

        for i, (sh, e) in enumerate(rows):
            xs, los, mids, his, _ = e["prof"]
            col = style.color(i)
            band = band_graph(xs, los, his, col)
            band.Draw("F SAME")
            g = median_graph(xs, mids, col)
            g.SetMarkerSize(0)
            g.Draw("L SAME")
            keep += [band, g]
            leg.AddEntry(g, f"{sh}  ({e['median']:.4g})", "l")

        leg.Draw()
        keep.append(leg)

        tex = style.latex(0.026)
        tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.42,
                      style.PAD_BOTTOM_MARGIN + 0.05,
                      "line: median   band: 16-84%")
        tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.42,
                      style.PAD_BOTTOM_MARGIN + 0.02, f"{label}, {vkey}")
        keep.append(tex)

        keep.append(cms_label(c, year))
        style.save(c, f"{plotdir}/eta_compare_{vkey}_{year}", save_pdf)


def plot_fsr_compare(entries, plotdir, year, label, ytit, save_pdf):
    """Pre- (dashed) versus post-FSR (solid) median resolution, one colour
    per sample, medians only. FSR recovery should put solid below dashed."""
    samples = []
    for e in entries:
        if e["sig"] not in samples:
            samples.append(e["sig"])
    pairs = []
    for sig in samples:
        pre = next((e for e in entries
                    if e["sig"] == sig and e["variant"] == "preFSR"
                    and e["prof"][0]), None)
        post = next((e for e in entries
                     if e["sig"] == sig and e["variant"] == "postFSR"
                     and e["prof"][0]), None)
        if pre and post:
            pairs.append((sig, pre, post))
    if not pairs:
        return

    allv = [v for _, a, b in pairs for e in (a, b) for v in e["prof"][2]]
    lo, hi = min(allv), max(allv)
    span = (hi - lo) or 0.1 * abs(hi) or 1.0

    frame = ROOT.TH1F("fsr_frame", f";m_{{#mu#mu}} (GeV);{ytit}",
                      1, XLOW, XHIGH)
    frame.SetDirectory(0)
    frame.SetStats(0)
    frame.SetMinimum(lo - 0.15 * span)
    frame.SetMaximum(hi + 0.40 * span)
    style_axes(frame)

    c = style.canvas("cfsr", ticks=True)
    frame.Draw()
    keep = [frame]

    leg = style.legend(style.PAD_LEFT_MARGIN + 0.04,
                       1 - style.PAD_TOP_MARGIN - 0.04 - 0.048 * (2 * len(pairs)),
                       style.PAD_LEFT_MARGIN + 0.46,
                       1 - style.PAD_TOP_MARGIN - 0.04, 0.026)

    for i, (sig, pre, post) in enumerate(pairs):
        col = style.color(i)
        for e, lstyle in ((pre, ROOT.kDashed), (post, ROOT.kSolid)):
            xs, _, mids, _, _ = e["prof"]
            g = median_graph(xs, mids, col)
            g.SetLineStyle(lstyle)
            g.SetMarkerSize(0)
            g.Draw("L SAME")
            keep.append(g)
            med = mids[len(mids) // 2]
            leg.AddEntry(g, f"{sig}, {e['variant']}  ({med:.4g})", "l")

    leg.Draw()
    keep.append(leg)

    tex = style.latex(0.026)
    tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.44,
                  style.PAD_BOTTOM_MARGIN + 0.05,
                  "dashed: before FSR   solid: after FSR")
    tex.DrawLatex(1 - style.PAD_RIGHT_MARGIN - 0.44,
                  style.PAD_BOTTOM_MARGIN + 0.02, label)
    keep.append(tex)

    keep.append(cms_label(c, year))
    style.save(c, f"{plotdir}/fsr_compare_{year}", save_pdf)


# ---------------------------------------------------------------------------

def main():
    global MAP_PALETTE, MAP_MASS_RANGE, MAP_LOGZ
    args = parse_args()
    MAP_LOGZ = args.logz or MAP_LOGZ
    if args.map_mass_range:
        lo, hi = args.map_mass_range
        MAP_MASS_RANGE = None if hi <= lo else (lo, hi)
    if args.palette:
        if not hasattr(ROOT, args.palette):
            raise SystemExit(f"ROOT has no palette named {args.palette}")
        MAP_PALETTE = getattr(ROOT, args.palette)
    style.setup_style()
    year = normalize_year(args.year)

    if args.file and len(args.sig) > 1:
        raise SystemExit("--file cannot be combined with several --sig: the "
                         "files cannot be attributed to a production mode")

    # which (mass, relerr) pairs to run
    if args.mass or args.relerr:
        if not (args.mass and args.relerr):
            raise SystemExit("--mass and --relerr must be given together: a "
                             "mass definition and its own error branch")
        variants = [("custom", args.mass, args.relerr, "custom")]
    elif args.variant == "both":
        variants = [(k, *VARIANTS[k]) for k in VARIANT_ORDER]
    else:
        variants = [(args.variant, *VARIANTS[args.variant])]

    absolute = args.absolute
    ytit = "#sigma_{m} (GeV)" if absolute else "#sigma_{m} / m"
    ymax = ABS_MAX if absolute else REL_MAX

    if args.mass_slices:
        e = args.mass_slices
        if len(e) < 2:
            raise SystemExit("--mass-slices needs at least two edges")
        slices = list(zip(e, e[1:]))
    else:
        slices = MASS_SLICES

    outdir = os.path.join(args.plotdir, args.category, year)
    os.makedirs(outdir, exist_ok=True)
    label = f"{args.category}, {year}"

    print(f"category : {args.category}"
          f"\nyear     : {year}"
          f"\nsamples  : {', '.join(args.sig)}"
          f"\nvariants : "
          + "; ".join(f"{k} ({m} / {e})" for k, m, e, _ in variants)
          + ("\neta      : " + ", ".join(b["short"] for b in eta_bins())
             + f"  from {ETA_EDGES}" if not args.no_eta else "")
          + ("\nslices   : "
             + ", ".join(f"{a:g}-{b:g}" for a, b in slices)
             if not args.no_slices else "")
          + f"\ny axis   : {'absolute (GeV)' if absolute else 'relative'}"
            f"\ncut      : {args.cut or 'none'}"
            f"\nplots    : {outdir}")

    # ---- book every (sample, variant) before triggering any loop -------
    if not args.no_slices:
        for msg in check_slices(slices):
            print(f"note: mass slices -- {msg}")

    entries = []
    for sig in args.sig:
        files = (list(args.file) if args.file else
                 get_signal_files(sig, args.category, year,
                                  args.rootfiles_dir))
        if not files:
            print(f"  !! no files for {sig}, skipping")
            continue
        print(f"\n--- {sig}: {len(files)} file(s) ---")
        for f in files:
            print(f"      {f}")

        df0 = ROOT.RDataFrame(TREE, files)
        cols = set(str(c) for c in df0.GetColumnNames())
        weight = None if args.weight == "none" else args.weight
        if weight and weight not in cols:
            raise SystemExit(f"{sig}: input has no weight column {weight}")

        # |eta| topology needs the per-muon eta; define the helpers once
        eta_ok = all(c in cols for c in ("Muon1_eta", "Muon2_eta"))
        if not args.no_eta and not eta_ok:
            print(f"  !! {sig}: no Muon1_eta/Muon2_eta, skipping the eta "
                  f"split")
        if not args.no_eta and eta_ok:
            for nm, expr in ETA_DERIVED.items():
                if nm not in cols:
                    df0 = df0.Define(nm, expr)

        # "" is the inclusive category; the rest are BB, BE, EE
        etas = [("", None)]
        if not args.no_eta and eta_ok:
            etas += [(b["short"], b["filt"]) for b in eta_bins()]

        for vkey, mcol, ecol, vdesc in variants:
            missing = [c for c in (mcol, ecol) if c not in cols]
            if missing:
                print(f"  !! {sig}: no {', '.join(missing)}, "
                      f"skipping variant {vkey}")
                continue

            base = (df0
                    .Filter(f"!std::isnan({mcol})", "valid mass")
                    .Filter(f"{ecol} > 0", "valid resolution")
                    .Filter(f"{mcol} >= {XLOW} && {mcol} < {XHIGH}",
                            "fit window"))
            if args.cut:
                base = base.Filter(args.cut, "user cut")

            yexpr = (f"(float)({mcol} * {ecol})" if absolute
                     else f"(float){ecol}")
            base = base.Define("_yval", yexpr)

            for eta_short, eta_filt in etas:
                df = base.Filter(eta_filt, "eta") if eta_filt else base
                sfx = f"_{eta_short}" if eta_short else ""
                sp2 = (f"h2_{sig}_{vkey}{sfx}", "",
                       MASS_NBINS, XLOW, XHIGH, REL_NBINS, 0.0, ymax)
                sp1 = (f"h1_{sig}_{vkey}{sfx}", "", REL_NBINS, 0.0, ymax)
                h2 = (df.Histo2D(sp2, mcol, "_yval", weight) if weight
                      else df.Histo2D(sp2, mcol, "_yval"))
                h1 = (df.Histo1D(sp1, "_yval", weight) if weight
                      else df.Histo1D(sp1, "_yval"))
                entries.append({"sig": sig, "variant": vkey, "desc": vdesc,
                                "eta": eta_short,
                                "mass_col": mcol, "relerr_col": ecol,
                                "_h2": h2, "_h1": h1,
                                "_n": df.Count()})

    if not entries:
        raise SystemExit("nothing to plot")

    # ---- trigger, then profile ----------------------------------------
    probs = array("d", [Q_LO, Q_MID, Q_HI])
    for e in entries:
        e["h2"] = e.pop("_h2").GetValue()
        e["h2"].SetDirectory(0)
        e["h1"] = e.pop("_h1").GetValue()
        e["h1"].SetDirectory(0)
        e["n"] = e.pop("_n").GetValue()
        e["prof"] = quantile_profile(e["h2"])
        qs = array("d", [0.0, 0.0, 0.0])
        e["h1"].GetQuantiles(3, qs, probs)
        e["q16"], e["median"], e["q84"] = qs[0], qs[1], qs[2]
        xs, _, mids, _, _ = e["prof"]
        e["slope_per_gev"] = ((mids[-1] - mids[0]) / (xs[-1] - xs[0])
                              if len(xs) > 1 else float("nan"))
        e["slices"] = ([] if args.no_slices
                       else slice_distributions(e, slices))

    # ---- report --------------------------------------------------------
    print(f"\n{'sample':<7}{'variant':<10}{'eta':<6}{'events':>11}"
          f"{'q16':>11}{'median':>11}{'q84':>11}{'slope/GeV':>12}")
    for e in entries:
        print(f"{e['sig']:<7}{e['variant']:<10}"
              f"{e.get('eta') or 'incl':<6}{e['n']:>11d}"
              f"{e['q16']:>11.5g}{e['median']:>11.5g}{e['q84']:>11.5g}"
              f"{e['slope_per_gev']:>12.3g}")

    if any(e.get("slices") for e in entries):
        print(f"\nsigma_m/m by mass slice"
              f"\n{'sample':<7}{'variant':<10}{'eta':<6}{'slice':<14}"
              f"{'events':>11}{'median':>11}")
        for e in entries:
            for sd in e.get("slices", []):
                rng = f"{sd['lo']:g}-{sd['hi']:g}"
                print(f"{e['sig']:<7}{e['variant']:<10}"
                      f"{e.get('eta') or 'incl':<6}"
                      f"{rng:<14}{sd['n']:>11.1f}"
                      f"{sd['median']:>11.5g}")

    # how much worse is the endcap than the barrel?
    for vkey in sorted({e["variant"] for e in entries}):
        byeta = {e.get("eta"): e for e in entries if e["variant"] == vkey}
        if "BB" in byeta and "EE" in byeta and byeta["BB"]["median"]:
            ratio = byeta["EE"]["median"] / byeta["BB"]["median"]
            print(f"  {vkey}: EE/BB median resolution = {ratio:.3f}")

    # FSR gain per sample, from the integrated medians
    if len(variants) > 1:
        print(f"\n{'sample':<7}{'pre':>11}{'post':>11}{'change':>10}")
        for sig in args.sig:
            pre = next((e for e in entries if e["sig"] == sig
                        and e["variant"] == "preFSR"
                        and not e.get("eta")), None)
            post = next((e for e in entries if e["sig"] == sig
                         and e["variant"] == "postFSR"
                         and not e.get("eta")), None)
            if not (pre and post and pre["median"]):
                continue
            rel = (post["median"] - pre["median"]) / pre["median"]
            print(f"{sig:<7}{pre['median']:>11.5g}{post['median']:>11.5g}"
                  f"{rel:>+9.1%}")
        print("a NEGATIVE change means FSR recovery improved the resolution")

    # ---- plots ---------------------------------------------------------
    for e in entries:
        plot_2d(e, outdir, year, ytit, args.pdf)
        if e.get("slices"):
            plot_mass_slices(e, outdir, year, label, ytit, args.pdf,
                             slices)
    # the sample overlays use the inclusive category only
    incl_entries = [e for e in entries if not e.get("eta")]
    n_samples = len({e["sig"] for e in incl_entries})
    for vkey, _, _, _ in variants:
        sub = [e for e in incl_entries if e["variant"] == vkey]
        sfx = f"_{vkey}" if len(variants) > 1 else ""
        # with one sample the 2D map already shows the profile
        if n_samples > 1 or args.force_profile:
            plot_profile(sub, outdir, year, f"{label}, {vkey}", ytit,
                         args.pdf, sfx)
        plot_1d(sub, outdir, year, f"{label}, {vkey}", ytit, args.pdf, sfx)
    if len(variants) > 1:
        plot_fsr_compare(incl_entries, outdir, year, label, ytit, args.pdf)
    if any(e.get("eta") for e in entries):
        plot_eta_compare(entries, outdir, year, label, ytit, args.pdf)
        plot_eta_dist(entries, outdir, year, label, ytit, args.pdf,
                      normalise=args.eta_norm)

    # ---- json ----------------------------------------------------------
    dump = {}
    for e in entries:
        xs, los, mids, his, ns = e["prof"]
        key = e["variant"] + (f"_{e['eta']}" if e.get("eta") else "")
        dump.setdefault(e["sig"], {})[key] = {
            "eta": e.get("eta") or "inclusive",
            "mass_column": e["mass_col"], "relerr_column": e["relerr_col"],
            "n_events": e["n"], "q16": e["q16"], "median": e["median"],
            "q84": e["q84"], "slope_per_gev": e["slope_per_gev"],
            "profile": {"mass": xs, "q16": los, "median": mids,
                        "q84": his, "n": ns},
            "mass_slices": [{"lo": sd["lo"], "hi": sd["hi"],
                             "n": sd["n"], "q16": sd["q16"],
                             "median": sd["median"], "q84": sd["q84"]}
                            for sd in e.get("slices", [])]}

    out = {"provenance": {
        "written_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_commit": git_commit(), "year": year,
        "eras": None if args.file else expand_year(year, SIGNAL_YEAR_GROUPS),
        "category": args.category, "samples": args.sig,
        "variants": {k: {"mass": m, "relerr": er} for k, m, er, _ in variants},
        "eta_edges": ETA_EDGES,
        "mass_slices": [list(sl) for sl in slices],
        "eta_categories": ([b["short"] for b in eta_bins()]
                           if not args.no_eta else []),
        "absolute": absolute, "cut": args.cut, "weight": args.weight,
        "map_mass_range": MAP_MASS_RANGE, "map_logz": MAP_LOGZ,
        "mass_window": [XLOW, XHIGH],
        "quantiles": [Q_LO, Q_MID, Q_HI]}, "samples": dump}
    jf = os.path.join(outdir, f"massResVsMass_{year}.json")
    config.write_json(jf, out)
    print(f"\nwrote {jf}")
    print(f"plots {outdir}")


if __name__ == "__main__":
    main()
