"""
fitEtaBins.py -- double-sided Crystal Ball fits of HiggsCandCorrMass split by
dimuon |eta| topology and by muon pT, for one signal production mode.

The shape, fit range, binning and two-pass fit are fitlib.signal's (mu and
sigma compare directly with the signal workspaces); the file lookup and
years are prepareFits'. The year is an era (12022, 22022, 12023, 22023,
2024) or a group (2022, 2023, Run3), fitted as one combined sample; every
snapshot must exist.

What it fits
------------
  inclusive   one reference fit over the whole sample

  eta         dimuon |eta| topology BB, BE, EE from ETA_EDGES = [0, 1.4,
              2.4]: each unordered pair of regions is one exclusive
              category, so the three partition the sample.

  mu2d_BB     in each eta topology, a map of the fitted sigma (and mu,
  mu2d_BE     N_eff) over leading vs subleading muon pT: MU2D_WIDTH = 20 GeV
  mu2d_EE     cells from MU2D_MIN = 20 to MU2D_MAX = 120 GeV plus an open
              cell above, on z scales shared across the topologies. Only
              the lower triangle (subleading <= leading) is fitted.

Map cells get no ratio/pull canvases unless --cell-plots. Cells below
--min-entries are left blank. The binning is set by the ETA_EDGES and MU2D_*
constants, not by options.

Usage
-----
    python -m studies.fitEtaBins 2024
    python -m studies.fitEtaBins 2024 --cell-plots
    python -m studies.fitEtaBins Run3 --sig VH --category VHcat
    python -m studies.fitEtaBins 22022 --file <snapshot> [<snapshot> ...]
"""

import argparse
from array import array
import getpass
import os
from datetime import datetime, timezone

import ROOT

from fitlib import config, signal, style
from fitlib.signal import fit_one
from fitlib.config import git_commit, XLOW, XHIGH, BINS_PER_GEV
from fitlib.prepareFits import (ROOTFILES_DIR, SELMVA, SIGNAL_TAGS,
                         SIGNAL_YEAR_GROUPS, expand_year, get_signal_files,
                         normalize_year)

TREE = "events"
MASSBINS = int(round((XHIGH - XLOW) * BINS_PER_GEV))
MASSCOL = "HiggsCandCorrMass"

# z-axis colour palette for the 2D resolution maps (any ROOT EColorPalette)
MAP_PALETTE = ROOT.kCandy

# overlay legend
OVERLAY_TEXT_SIZE = 0.026   # NDC; each entry is two lines of this
OVERLAY_GAP = 0.03          # NDC between the tallest curve and the legend

# ---------------------------------------------------------------------------
# the splits (deliberately not command-line options)
# ---------------------------------------------------------------------------
# |eta| region edges; every unordered pair of regions is one category
ETA_EDGES = [0.0, 1.4, 2.4]

# muon pT map cells: MU2D_WIDTH GeV from MU2D_MIN to MU2D_MAX, plus an open
# cell above
MU2D_MIN = 20.0
MU2D_MAX = 120.0
MU2D_WIDTH = 20.0
MU2D_LEAD = "muLeadPt"
MU2D_SUB = "muSubPt"
MU2D_LEAD_AXIS = "leading muon p_{T} (GeV)"
MU2D_SUB_AXIS = "subleading muon p_{T} (GeV)"

ETA_AXIS = "|#eta| topology"

# short region names by number of |eta| regions
REGION_NAMES = {2: ["B", "E"], 3: ["B", "O", "E"]}

# columns defined on the fly when a snapshot does not have them
DERIVED = {
    "absEta1": "(float)std::abs(Muon1_eta)",
    "absEta2": "(float)std::abs(Muon2_eta)",
    MU2D_LEAD: "(float)std::max(Muon1_pt, Muon2_pt)",
    MU2D_SUB: "(float)std::min(Muon1_pt, Muon2_pt)",
}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("year",
                   help="era (12022, 22022, 12023, 22023, 2024) or group "
                        "(2022, 2023, Run3)")
    p.add_argument("--sig", default="ggH", choices=sorted(SIGNAL_TAGS),
                   help="production mode (default: %(default)s)")
    p.add_argument("--category", default="ggHcat", choices=sorted(SELMVA),
                   help="snapshot category directory (default: %(default)s)")
    p.add_argument("--rootfiles-dir", default=ROOTFILES_DIR,
                   help="snapshot base dir (default: %(default)s)")
    p.add_argument("--file", nargs="+", default=None,
                   help="fit these snapshots instead of the looked-up ones. "
                        "The year is then only used for the label and "
                        "output names.")
    p.add_argument("--min-entries", type=int, default=500,
                   help="skip a map cell with fewer raw entries; a DCB has "
                        "six shape parameters (default: %(default)s)")
    p.add_argument("--cell-plots", action="store_true",
                   help="also write the ratio/pull canvases for every map "
                        "cell (dozens of files per topology)")
    p.add_argument("--mass", default=MASSCOL,
                   help="mass column to fit (default: %(default)s)")
    p.add_argument("--weight", default="w_allSF",
                   help="weight column, or 'none' for unweighted")
    p.add_argument("-o", "--plotdir",
                   default=f"/home/submit/{getpass.getuser()}/public_html/HmumuFits/EtaBinFits",
                   help="base output dir. Everything is written to a "
                        "<plotdir>/<category>/<year>/ subdirectory, so runs "
                        "for different years never overwrite each other.")
    p.add_argument("--no-inclusive", action="store_true",
                   help="skip the inclusive fit used as the delta reference")
    p.add_argument("--palette", default=None,
                   help="ROOT palette name for the 2D maps, e.g. kPastel, "
                        "kBird, kViridis, kCividis, kTemperatureMap "
                        "(default: whatever MAP_PALETTE is set to)")
    p.add_argument("--pdf", action="store_true", help="also write .pdf")
    return p.parse_args()


# ---------------------------------------------------------------------------
# bins
# ---------------------------------------------------------------------------

def _region_range(lo, hi):
    return f"|#eta| < {hi:g}" if lo == 0 else f"{lo:g} #leq |#eta| < {hi:g}"


def _inside(col, edges, i):
    return f"{col} >= {edges[i]} && {col} < {edges[i + 1]}"


def eta_bins(edges=None):
    """Exclusive dimuon |eta| categories: BB, BE, EE.

    Region i is edges[i] <= |eta| < edges[i+1]; each unordered pair (i, j)
    is one category, a mixed pair in either muon order, so the categories
    partition the sample.
    """
    edges = list(ETA_EDGES if edges is None else edges)
    n = len(edges) - 1
    names = REGION_NAMES.get(n, [f"R{i}" for i in range(n)])

    bins = []
    for i in range(n):
        for j in range(i, n):
            short = names[i] + names[j]
            if i == j:
                filt = (f"({_inside('absEta1', edges, i)}) && "
                        f"({_inside('absEta2', edges, i)})")
                label = f"{short}: both {_region_range(edges[i], edges[i + 1])}"
            else:
                filt = (f"(({_inside('absEta1', edges, i)}) && "
                        f"({_inside('absEta2', edges, j)})) || "
                        f"(({_inside('absEta1', edges, j)}) && "
                        f"({_inside('absEta2', edges, i)}))")
                label = f"{short}: one {names[i]}, one {names[j]}"
            bins.append({"tag": f"eta_{short}", "short": short,
                         "label": label, "filt": filt, "group": "eta"})
    return bins


def mu2d_edges():
    """Cell edges in one muon pT, plus an open bin above the last one."""
    n = int(round((MU2D_MAX - MU2D_MIN) / MU2D_WIDTH))
    return [MU2D_MIN + i * MU2D_WIDTH for i in range(n + 1)]


def _cell_range(edges, i):
    """(lo, hi, label, filter-upper) for cell i. i == len(edges)-1 is open."""
    lo = edges[i]
    if i == len(edges) - 1:
        return lo, lo + MU2D_WIDTH, f"#geq {lo:g}", None
    return lo, edges[i + 1], f"{lo:g}-{edges[i + 1]:g}", edges[i + 1]


def _cell_cut(col, edges, i):
    lo, _, _, hi = _cell_range(edges, i)
    return f"{col} >= {lo}" if hi is None else f"{col} >= {lo} && {col} < {hi}"


def mu2d_cells(eta_bin):
    """Fit cells for the (leading, subleading) pT map inside one eta bin;
    the lower triangle only, the rest being empty by construction."""
    edges = mu2d_edges()
    n = len(edges)
    out = []
    for il in range(n):                       # leading
        for isub in range(il + 1):            # subleading <= leading
            lo_l, _, lab_l, _ = _cell_range(edges, il)
            lo_s, _, lab_s, _ = _cell_range(edges, isub)
            filt = (f"({eta_bin['filt']}) && "
                    f"({_cell_cut(MU2D_LEAD, edges, il)}) && "
                    f"({_cell_cut(MU2D_SUB, edges, isub)})")
            out.append({
                "tag": (f"{eta_bin['tag']}_lead{lo_l:g}_sub{lo_s:g}"
                        .replace(".", "p")),
                "short": f"{lab_l} / {lab_s}",
                "label": (f"{eta_bin['short']}, lead {lab_l}, "
                          f"sub {lab_s} GeV"),
                "filt": filt,
                "group": f"mu2d_{eta_bin['short']}",
                "eta_short": eta_bin["short"],
                "ix": il + 1, "iy": isub + 1,   # TH2 bin indices
                "open_x": il == n - 1, "open_y": isub == n - 1,
            })
    return out


def coverage_filters():
    """Events some bin can accept, for the overflow report (a muon below
    MU2D_MIN is in no map cell)."""
    e0, e1 = ETA_EDGES[0], ETA_EDGES[-1]
    return {
        "eta": (f"absEta1 >= {e0} && absEta1 < {e1} && "
                f"absEta2 >= {e0} && absEta2 < {e1}"),
        "muon pT map": f"{MU2D_SUB} >= {MU2D_MIN}",
    }


# ---------------------------------------------------------------------------
# plotting
# ---------------------------------------------------------------------------

def save(c, out, save_pdf):
    style.save(c, out, save_pdf)
    c.Close()


def overlay_pdfs(x, fits, plotdir, year, group, save_pdf=False):
    """Every bin's fitted PDF on one frame, each normalised to unity (all on
    the same observable x). A legend band across the top, each entry the bin
    and its mu, sigma (two columns above three bins), the curves below it.
    """
    legs = [f for f in fits if f.get("group") == group]
    if len(legs) < 2:
        return
    frame = x.frame(ROOT.RooFit.Title(""))
    ymax = 0.0
    for i, f in enumerate(legs):
        f["pdf"].plotOn(frame, ROOT.RooFit.Name(f["tag"]),
                        ROOT.RooFit.LineColor(style.color(i)),
                        ROOT.RooFit.LineWidth(style.DATA_LINE_WIDTH))
        curve = frame.findObject(f["tag"])
        if curve:
            ys = curve.GetY()
            ymax = max([ymax] + [ys[k] for k in range(curve.GetN())])

    # legend band
    ncol = 1 if len(legs) <= 3 else 2
    ts = OVERLAY_TEXT_SIZE * (1.0 if ncol == 1 else 0.85)   # columns are narrow
    nrow = -(-len(legs) // ncol)
    row_h = 2 * style.LINE_SPACING * ts            # two text lines per entry
    left = style.PAD_LEFT_MARGIN + 0.02
    right = 1 - style.PAD_RIGHT_MARGIN - 0.02
    top = 1 - style.PAD_TOP_MARGIN - 0.02
    bottom = top - nrow * row_h

    leg = style.legend(left, bottom, right, top, ts)
    leg.SetNColumns(ncol)
    leg.SetMargin(0.08 * ncol)                  # line sample ~same NDC width
    for f in legs:
        curve = frame.findObject(f["tag"])
        if curve:
            leg.AddEntry(curve,
                         f"#splitline{{{f['label']}}}"
                         f"{{#mu = {f['mu']:.3f}, #sigma = {f['sigma']:.3f} GeV}}",
                         "l")

    # headroom: the tallest curve must end OVERLAY_GAP below the legend
    plot_h = 1 - style.PAD_TOP_MARGIN - style.PAD_BOTTOM_MARGIN
    usable = (bottom - OVERLAY_GAP - style.PAD_BOTTOM_MARGIN) / plot_h
    if ymax > 0:
        frame.SetMinimum(0.0)
        frame.SetMaximum(ymax / max(usable, 0.3))
    frame.GetYaxis().SetTitle("a.u.")
    frame.GetYaxis().SetTitleOffset(1.4)

    c = style.canvas(f"c_overlay_{group}")
    frame.Draw()
    leg.Draw()
    style.cms_label(c, year, scaled=True)
    save(c, f"{plotdir}/overlay_{group}_{year}", save_pdf)


def summary_graph(fits, plotdir, year, group, axis, save_pdf=False):
    """mu and sigma vs category."""
    legs = [f for f in fits if f.get("group") == group]
    if len(legs) < 2:
        return
    n = len(legs)

    for ytit, key in [("fitted #mu (GeV)", "mu"),
                      ("fitted #sigma (GeV)", "sigma")]:
        g = ROOT.TGraphErrors(n)
        for i, f in enumerate(legs):
            g.SetPoint(i, i + 0.5, f[key])
            g.SetPointError(i, 0.0, f[key + "Err"])
        style._style_lower_marker(g)

        c = style.canvas(f"c_{key}_{group}")
        # labelled frame: one bin per category
        lo_y = min(f[key] - f[key + "Err"] for f in legs)
        hi_y = max(f[key] + f[key + "Err"] for f in legs)
        pad_y = 0.15 * (hi_y - lo_y) or 0.05 * abs(hi_y) or 1.0
        frame = ROOT.TH1F(f"frame_{key}_{group}", f";{axis};{ytit}", n, 0, n)
        frame.SetDirectory(0)
        for i, f in enumerate(legs):
            frame.GetXaxis().SetBinLabel(i + 1, f["short"])
        frame.GetXaxis().SetLabelSize(0.06 if n <= 6 else 0.035)
        frame.SetMinimum(lo_y - pad_y)
        frame.SetMaximum(hi_y + pad_y)
        frame.GetYaxis().SetTitleOffset(1.5)
        frame.Draw()
        g.Draw("P SAME")
        style.cms_label(c, year, scaled=True)
        save(c, f"{plotdir}/{key}_vs_{group}_{year}", save_pdf)


# ---------------------------------------------------------------------------

def resolution_map(cells, plotdir, year, eta_short, label, key, ytit,
                   zrange, save_pdf=False, fmt="4.2f"):
    """One 2D map: leading vs subleading muon pT, z = the fitted quantity.
    Unfitted cells are drawn blank ("COLZ0"); `zrange` is shared across the
    eta regions so the maps compare."""
    edges = mu2d_edges()
    n = len(edges)
    # the open top cell is drawn one width wide; its upper edge is nominal
    axis_edges = array("d", edges + [edges[-1] + MU2D_WIDTH])

    h = ROOT.TH2D(f"map_{key}_{eta_short}_{year}", "",
                  n, axis_edges, n, axis_edges)
    h.SetDirectory(0)
    h.SetStats(0)

    filled = 0
    for c in cells:
        if c.get(key) is None:
            continue
        h.SetBinContent(c["ix"], c["iy"], c[key])
        filled += 1
    if not filled:
        return

    h.SetTitle(f";{MU2D_LEAD_AXIS};{MU2D_SUB_AXIS};{ytit}")
    style.style_axes(h, 1.15, 1.45)
    style._style_ratio_axis(h.GetZaxis(), 1.25)
    h.SetMinimum(zrange[0])
    h.SetMaximum(zrange[1])
    h.SetMarkerSize(1.3)

    c1 = style.canvas(f"c_map_{key}_{eta_short}", right=0.17)
    ROOT.gStyle.SetPalette(MAP_PALETTE)
    ROOT.gStyle.SetPaintTextFormat(fmt)
    h.Draw("COLZ0 TEXT")

    # top-left inside the frame, below the CMS header (~0.94): the map's
    # upper-left is empty by construction
    latex = style.latex(0.032)
    x0 = style.PAD_LEFT_MARGIN + 0.04
    latex.DrawLatex(x0, 0.86, f"{label}")
    latex.DrawLatex(x0, 0.81, f"|#eta| topology: {eta_short}")
    if any(c.get("open_x") or c.get("open_y") for c in cells):
        latex.SetTextSize(0.024)
        latex.DrawLatex(x0, 0.76,
                        f"overflow bin: #geq {MU2D_MAX:g} GeV")

    style.cms_label(c1, year, scaled=True)
    save(c1, f"{plotdir}/{key}_map_{eta_short}_{year}", save_pdf)


def resolution_maps(fits, plotdir, year, label, save_pdf=False):
    """The three maps (sigma, mu, N_eff) for every eta topology, on a
    common z scale per quantity."""
    shorts = [b["short"] for b in eta_bins()]
    by_eta = {sh: [f for f in fits if f.get("group") == f"mu2d_{sh}"]
              for sh in shorts}
    by_eta = {sh: v for sh, v in by_eta.items() if v}
    if not by_eta:
        return

    panels = [
        ("sigma", "fitted #sigma (GeV)", "4.2f"),
        ("mu", "fitted #mu (GeV)", "6.1f"),
        ("n_eff", "N_{eff}", "4.0f"),
    ]
    for key, ytit, fmt in panels:
        vals = [f[key] for v in by_eta.values() for f in v
                if f.get(key) is not None]
        if not vals:
            continue
        lo, hi = min(vals), max(vals)
        pad = 0.05 * (hi - lo) if hi > lo else (0.05 * abs(hi) or 1.0)
        zrange = (lo - pad, hi + pad)
        for sh, v in by_eta.items():
            resolution_map(v, plotdir, year, sh, label, key, ytit,
                           zrange, save_pdf, fmt)
        print(f"  {key} map: z range {zrange[0]:.3g} .. {zrange[1]:.3g} "
              f"(shared across {', '.join(by_eta)})")


def fit_cell(x, hist, tag, min_entries):
    """Fit one map cell as signal.fit_one does but without the canvases.
    Returns the numbers, or None below min_entries."""
    norm = signal.range_integral(hist)
    n_eff = signal.effective_entries(hist)
    if hist.GetEntries() < min_entries or norm <= 0:
        return None

    data, pdf, bundle, res = signal.fit_shape(x, hist, tag)
    nom = bundle["nom"]
    parked = [k for k, v in nom.items() if signal.near_bound(v)]
    ok = res.status() == 0 and res.covQual() == 3 and not parked
    return {"mu": nom["mu"].getVal(), "muErr": nom["mu"].getError(),
            "sigma": nom["sigma"].getVal(),
            "sigmaErr": nom["sigma"].getError(),
            "yield": norm, "n_eff": n_eff,
            "status": res.status(), "cov_qual": res.covQual(),
            "params_at_bound": parked, "ok": ok,
            "_keep": (pdf, bundle, data)}


def input_files(args, year):
    if args.file:
        missing = [f for f in args.file if not os.path.exists(f)]
        if missing:
            raise SystemExit(f"missing snapshot(s): {', '.join(missing)}")
        return list(args.file)
    try:
        return get_signal_files(args.sig, args.category, year,
                                args.rootfiles_dir)
    except (FileNotFoundError, ValueError) as e:
        raise SystemExit(str(e))


def main():
    global MAP_PALETTE
    args = parse_args()
    if args.palette:
        if not hasattr(ROOT, args.palette):
            raise SystemExit(f"ROOT has no palette named {args.palette}")
        MAP_PALETTE = getattr(ROOT, args.palette)
    style.setup_style()
    year = normalize_year(args.year)

    files = input_files(args, year)
    eras = expand_year(year, SIGNAL_YEAR_GROUPS)

    df = ROOT.RDataFrame(TREE, files)
    cols = set(str(c) for c in df.GetColumnNames())

    need = ["Muon1_eta", "Muon2_eta", "Muon1_pt", "Muon2_pt", args.mass]
    missing = [c for c in need if c not in cols]
    if missing:
        raise SystemExit(f"input has no {', '.join(missing)}")

    for name, expr in DERIVED.items():
        if name not in cols:
            df = df.Define(name, expr)

    weight = None if args.weight == "none" else args.weight
    if weight and weight not in cols:
        raise SystemExit(f"input has no weight column {weight}")

    # same sanity cut as prepareFits.getHisto
    df = df.Filter(f"!std::isnan({args.mass})", "valid mass")

    # outputs go under <plotdir>/<category>/<year>/, and fit tags carry the
    # year, so runs for different years cannot overwrite one another
    outdir = os.path.join(args.plotdir, args.category, year)
    os.makedirs(outdir, exist_ok=True)

    # eta categories (inclusive in pT); the pT maps are fitted separately
    groups = [("eta", ETA_AXIS)]

    print(f"sample  : {args.sig} ({args.category})"
          f"\nyear    : {year}"
          + ("" if args.file else f"  (eras: {', '.join(eras)})")
          + f"\nfiles   : {len(files)}"
          + "".join(f"\n          {f}" for f in files)
          + f"\nmass    : {args.mass}"
          f"\neta     : {ETA_EDGES}  -> "
          f"{', '.join(b['short'] for b in eta_bins())}"
          f"\nmuon map: {MU2D_MIN:g}-{MU2D_MAX:g} GeV in "
          f"{MU2D_WIDTH:g} GeV cells + open, lead vs sub "
          f"({len(mu2d_cells(eta_bins()[0]))} cells per topology)"
          + f"\ngroups  : {', '.join(g for g, _ in groups)}"
          f"\nweight  : {weight or 'unweighted'}"
          f"\nwindow  : {XLOW}-{XHIGH} GeV, {MASSBINS} bins"
          f"\nplots   : {outdir}")
    if args.file:
        print("note: --file given; the luminosity label is still taken "
              f"from year '{year}'")

    # --- book everything, so the files are read once ----------------------
    def histo(tag, filt):
        d = df.Filter(filt) if filt else df
        spec = (f"h_{tag}", f";m_{{#mu#mu}} (GeV);Events / "
                            f"{1. / BINS_PER_GEV:.2f} GeV",
                MASSBINS, XLOW, XHIGH)
        return d.Histo1D(spec, args.mass, weight) if weight \
            else d.Histo1D(spec, args.mass)

    booked = []
    if not args.no_inclusive:
        booked.append({"tag": f"inclusive_{year}", "short": "incl",
                       "label": "inclusive", "filt": None, "group": None,
                       "h": histo("inclusive", None)})

    all_bins = eta_bins()
    for b in all_bins:
        tag = f"{b['tag']}_{year}"
        booked.append({**b, "tag": tag, "h": histo(tag, b["filt"])})

    # report what falls outside the edges
    n_all = df.Count()
    n_in = {k: df.Filter(v).Count() for k, v in coverage_filters().items()}

    # --- fit --------------------------------------------------------------
    # one observable for every fit, so the PDFs can share the overlay frame
    x = ROOT.RooRealVar(f"mh_etapt_{year}", "m_{#mu#mu}", XLOW, XHIGH)
    x.setRange("full", XLOW, XHIGH)

    fits, dump = [], {}
    for b in booked:
        print(f"\n--- fit {b['tag']} ---")
        h = b["h"].GetValue()
        h.SetDirectory(0)
        if h.GetEntries() < 100:
            print(f"  !! only {h.GetEntries():.0f} entries, skipping "
                  "(a DCB has six shape parameters)")
            continue
        res = fit_one(x, h, b["tag"], b["label"], outdir,
                      freeze=False, year=year, save_pdf=args.pdf)
        if res is None:
            continue
        pdf, bundle, norm_var, record = res
        par = record["parameters"]
        fits.append({**b, "pdf": pdf, "bundle": bundle, "norm_var": norm_var,
                     "mu": par["mu"]["value"], "muErr": par["mu"]["error"],
                     "sigma": par["sigma"]["value"],
                     "sigmaErr": par["sigma"]["error"],
                     "chi2": record["fit_quality"]["chi2_ndf"]})
        dump[b["tag"]] = {"label": b["label"], "short": b["short"],
                          "group": b["group"], "filter": b["filt"],
                          **record}

    if not fits:
        raise SystemExit("no successful fits")

    # --- report -----------------------------------------------------------
    ref = next((f for f in fits if f["label"] == "inclusive"), fits[0])
    wlab = max([34] + [len(f["label"]) + 2 for f in fits])
    width = wlab + 70
    for group, axis in [(None, "reference")] + groups:
        rows = [f for f in fits if f.get("group") == group]
        if not rows:
            continue
        print("\n" + "=" * width)
        print(f"{args.mass} split by {group or 'nothing'}, {args.sig} {year}"
              f"   (reference: {ref['label']})")
        print("-" * width)
        print(f"{'bin':<{wlab}}{'mu [GeV]':>18}{'sigma [GeV]':>18}"
              f"{'chi2/ndf':>10}{'d(mu)/mu':>11}{'d(sig)/sig':>12}")
        for f in rows:
            dmu = 0.0 if f is ref else (f["mu"] - ref["mu"]) / ref["mu"]
            dsg = 0.0 if f is ref else (f["sigma"] - ref["sigma"]) / ref["sigma"]
            print(f"{f['label']:<{wlab}}"
                  f"{f['mu']:>10.3f} +/-{f['muErr']:<6.3f}"
                  f"{f['sigma']:>10.3f} +/-{f['sigmaErr']:<6.3f}"
                  f"{f['chi2']:>10.3f}{dmu:>+11.5f}{dsg:>+12.4f}")
        print("=" * width)

    tot = n_all.GetValue()
    for k, cnt in n_in.items():
        inb = cnt.GetValue()
        if tot > inb:
            print(f"note: {tot - inb} of {tot} events "
                  f"({100. * (tot - inb) / tot:.2f} %) fall outside the "
                  f"{k} edges and are in no {k} bin")

    for group, axis in groups:
        overlay_pdfs(x, fits, outdir, year, group, args.pdf)
        summary_graph(fits, outdir, year, group, axis, args.pdf)
    # --- the 2D resolution maps -------------------------------------
    print(f"\nfitting the leading-vs-subleading pT map "
          f"({args.min_entries}+ entries per cell)")
    map_fits, keep_cells = [], []
    for eb in eta_bins():
        cells = mu2d_cells(eb)
        booked_cells = [(c, histo(f"{c['tag']}_{year}", c["filt"]))
                        for c in cells]
        nok = 0
        for c, hh in booked_cells:
            h = hh.GetValue()
            h.SetDirectory(0)
            if h.GetEntries() < args.min_entries:
                out = None
            elif args.cell_plots:
                r = fit_one(x, h, f"{c['tag']}_{year}", c["label"], outdir,
                            freeze=False, year=year, save_pdf=args.pdf)
                if r is None:
                    continue
                _, _, _, rec = r
                out = {"mu": rec["parameters"]["mu"]["value"],
                       "muErr": rec["parameters"]["mu"]["error"],
                       "sigma": rec["parameters"]["sigma"]["value"],
                       "sigmaErr": rec["parameters"]["sigma"]["error"],
                       "yield": rec["normalization"]["integral"],
                       "n_eff": rec["normalization"]["effective_entries"],
                       "status": rec["fit_quality"]["status"],
                       "cov_qual": rec["fit_quality"]["cov_qual"],
                       "params_at_bound": rec["fit_quality"]["params_at_bound"],
                       "ok": rec["fit_quality"]["ok"]}
            else:
                out = fit_cell(x, h, f"{c['tag']}_{year}", args.min_entries)
            if out is None:
                map_fits.append({**c, "sigma": None, "mu": None,
                                 "n_eff": None, "skipped": True})
                dump[c["tag"]] = {
                    "label": c["label"], "short": c["short"],
                    "group": c["group"], "filter": c["filt"],
                    "skipped": f"fewer than {args.min_entries} entries",
                    "fit_quality": {"ok": True},   # skipped, not failed
                }
                continue
            keep_cells.append(out.pop("_keep", None))
            nok += 1
            map_fits.append({**c, **out})
            # the fit_one record schema, so the JSON is uniform
            dump[c["tag"]] = {
                "label": c["label"], "short": c["short"],
                "group": c["group"], "filter": c["filt"],
                "parameters": {
                    "mu": {"value": out["mu"], "error": out["muErr"]},
                    "sigma": {"value": out["sigma"],
                              "error": out["sigmaErr"]},
                },
                "normalization": {"integral": out["yield"],
                                  "effective_entries": out["n_eff"]},
                "fit_quality": {"status": out["status"],
                                "cov_qual": out["cov_qual"],
                                "params_at_bound": out["params_at_bound"],
                                "ok": out["ok"]},
            }
        print(f"  {eb['short']}: {nok} of {len(cells)} cells fitted")

    resolution_maps(map_fits, outdir, year,
                    f"{args.sig} {year}", args.pdf)

    out = {"provenance": {
        "written_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_commit": git_commit(), "files": files, "year": year,
        "eras": None if args.file else eras,
        "sig": args.sig, "category": args.category,
        "mass_column": args.mass,
        "eta_edges": ETA_EDGES,
        "mu2d": {"min": MU2D_MIN, "max": MU2D_MAX, "width": MU2D_WIDTH,
                 "lead": MU2D_LEAD, "sub": MU2D_SUB,
                 "min_entries": args.min_entries},
        "groups": [g for g, _ in groups], "weight": weight,
        "fit_range": [XLOW, XHIGH], "n_bins": MASSBINS}, "fits": dump}
    jf = os.path.join(outdir, f"fitEtaBins_{args.sig}_{year}.json")
    config.write_json(jf, out)
    print(f"\nwrote {jf}")

    bad = [t for t, r in dump.items() if not r["fit_quality"]["ok"]]
    if bad:
        print(f"WARNING: check these fits: {', '.join(bad)}")


if __name__ == "__main__":
    main()
