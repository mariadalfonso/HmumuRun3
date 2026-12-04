"""
fitMVABins.py -- fit the signal mass shape in bins of the MVA score.

Splits signal MC into bins of `discrMVA` (default 10 bins of width 0.1),
fits sigFit's double-sided Crystal Ball in each (same per-bin plots), and
summarises how mu, sigma, the yield and N_eff evolve with the score.

The MVA uses kinematics that correlate with the mass resolution (muon eta,
pT, FSR), so sigma is not expected to be constant across bins. The top bins
are thin: six free CB parameters need a few thousand effective entries, so
watch N_eff and the "at bound" flags, and use --fix-tails when they fail.

Usage
-----
    python -m studies.fitMVABins -c ggHcat -y 2024 -s ggH
    python -m studies.fitMVABins -c ggHcat -y 2024 -s ggH --fix-tails
    python -m studies.fitMVABins -c VBFcat -y Run3 -s qqH --edges 0 0.3 0.6 0.8 1.0
"""

import argparse
import os

import ROOT

from fitlib import config, prepareFits, signal, style

# A list label is taken as the annotation lines themselves (an MVA bin would
# not fit on one line); installed at import, before any plot_fit call.
_sf_header_lines = style.header_lines


def _header_lines(label):
    if isinstance(label, (list, tuple)):
        return ["H #rightarrow #mu#mu"] + list(label)
    return _sf_header_lines(label)


style.header_lines = _header_lines


TAIL_PARAMS = ("alphaL", "nL", "alphaR", "nR")

# Pull overlay y range and canvas: ~400 points per slice across 40 GeV get
# a wider canvas (axis text is in pixels, so nothing stretches), with the
# legend outside the frame in the right margin.
PULL_OVERLAY_MAX = 8.0
PULL_CANVAS_W = 1000
PULL_RIGHT_MARGIN = 0.16


def _keys(edges):
    """The bin keys "lo_hi" of the MVA edges."""
    return [f"{edges[i]:.2f}_{edges[i + 1]:.2f}" for i in range(len(edges) - 1)]


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------

def mva_histo(files, lo, hi, mvavar, nbins, name, last=False):
    """Weighted mass histogram for one MVA slice, [lo, hi), or [lo, hi] for
    the last bin: XGBoost's binary:logistic output can saturate to 1.0 in
    float32."""
    upper = "<=" if last else "<"
    df = ROOT.RDataFrame("events", files)
    df = (df.Filter("mc >= 10 && mc <= 15", "signal MC")
            .Filter("!isnan(HiggsCandCorrMass)", "valid mass")
            .Filter(f"{mvavar} >= {lo} && {mvavar} {upper} {hi}", "mva bin")
            .Define("weight", "w_allSF"))
    h = df.Histo1D((name, "", nbins, config.XLOW, config.XHIGH),
                   "HiggsCandCorrMass", "weight").GetValue()
    h.SetDirectory(0)
    return h


# ---------------------------------------------------------------------------
# the fit
# ---------------------------------------------------------------------------

def fit_bin(x, hist, tag, label, plotdir, year, save_pdf, fixed_tails=None):
    """Fit one MVA slice as signal.fit_one does, optionally with the tail
    parameters held at the inclusive values. Returns (record, ROOT objects),
    or (None, None) for an empty slice."""
    norm = signal.range_integral(hist)
    n_eff = signal.effective_entries(hist)
    if norm <= 0:
        print(f"  !! empty slice for {tag}, skipping")
        return None, None

    data, pdf, bundle, result = signal.fit_shape(x, hist, tag, fixed_tails)
    nom = bundle["nom"]

    n_float = sum(0 if v.isConstant() else 1 for v in nom.values())
    chi2_ndf = signal.plot_fit(x, data, pdf, nom, hist, label,
                               f"{plotdir}/signal_{tag}", n_float, norm, n_eff,
                               year=year, save_pdf=save_pdf)

    status, cov = result.status(), result.covQual()
    parked = [k for k, v in nom.items() if not v.isConstant()
              and signal.near_bound(v)]
    ok = (status == 0 and cov == 3 and not parked)

    flag = "" if ok else "   <-- CHECK"
    print(f"  mu = {nom['mu'].getVal():8.3f} +/- {nom['mu'].getError():.3f}   "
          f"sigma = {nom['sigma'].getVal():6.3f} +/- {nom['sigma'].getError():.3f}   "
          f"yield = {norm:8.2f}   N_eff = {n_eff:9.0f}   "
          f"chi2/ndf = {chi2_ndf:5.2f}{flag}")
    if parked:
        print(f"    !! at bound: {', '.join(parked)}")

    record = {
        "params": {k: {"value": v.getVal(), "error": v.getError(),
                       "fixed": v.isConstant(),
                       "at_bound": (not v.isConstant()) and signal.near_bound(v)}
                   for k, v in nom.items()},
        "yield": norm,
        "n_eff": n_eff,
        "chi2_ndf": chi2_ndf,
        "status": status,
        "cov_qual": cov,
        "n_float": n_float,
        "params_at_bound": parked,
        "ok": ok,
    }
    # ROOT objects apart from the JSON record, and kept alive
    objects = {"pdf": pdf, "bundle": bundle, "hist": hist,
               "norm": norm, "data": data, "result": result}
    return record, objects


# ---------------------------------------------------------------------------
# summary plots
# ---------------------------------------------------------------------------

def _trend_graph(centres, widths, vals, errs):
    from array import array
    n = len(centres)
    g = ROOT.TGraphErrors(n, array('d', centres), array('d', vals),
                          array('d', widths), array('d', errs))
    style._style_lower_marker(g)
    return g


def _bin_colors(n):
    """n colours along an ordered palette, so the legend reads as a
    progression in MVA score."""
    ROOT.gStyle.SetPalette(ROOT.kRainBow)
    ncol = ROOT.TColor.GetNumberOfColors()
    return [ROOT.TColor.GetColorPalette(int(i * (ncol - 1) / max(n - 1, 1)))
            for i in range(n)]


def overlay_models(x, objs, results, edges, label, outbase, year, save_pdf):
    """All fitted CB shapes on one canvas, each at unit area: the question is
    the shape, and the yields differ by orders of magnitude."""
    keys = [k for k in _keys(edges) if objs.get(k)]
    if not keys:
        print("no fits to overlay")
        return

    colors = _bin_colors(len(keys))
    keep = []

    x.setRange("zoom", 115.0, 135.0)
    frame = x.frame(ROOT.RooFit.Range("zoom"), ROOT.RooFit.Title(""))

    leg = style.legend(0.62, 0.42, 0.94, 0.86, 0.028)
    leg.SetHeader("MVA score:  #sigma [GeV]")

    for i, k in enumerate(keys):
        objs[k]["pdf"].plotOn(frame,
                              ROOT.RooFit.LineColor(colors[i]),
                              ROOT.RooFit.LineWidth(2),
                              ROOT.RooFit.Range("zoom"),
                              ROOT.RooFit.NormRange("zoom"),
                              ROOT.RooFit.Name(k))
        lo, hi = k.split("_")
        sig_v = results[k]["params"]["sigma"]["value"]
        leg.AddEntry(frame.findObject(k),
                     f"[{lo}, {hi}]:  {sig_v:.3f}", "l")

    frame.SetTitle(";m_{#mu#mu} [GeV];a.u. (unit area)")
    style.style_axes(frame)

    c = style.canvas("c_overlay_models", ticks=True)
    frame.Draw()
    leg.Draw()
    keep += [frame, leg, style.cms_label(c, year, scaled=True)]
    keep.append(style.text_lines(["H #rightarrow #mu#mu", label,
                                  "fitted models, unit area"],
                                 style.PAD_LEFT_MARGIN + 0.05, 0.86))
    c.Update()
    style.save(c, f"{outbase}_overlay_models", save_pdf)
    del c


def _native_pulls(x, objs, k):
    """(centres, pulls) at native binning. An empty bin has zero error and
    an undefined pull: skipped, as zero would read as perfect agreement."""
    hist, pdf, norm = objs[k]["hist"], objs[k]["pdf"], objs[k]["norm"]
    cs, ps = [], []
    for b, exp in signal.expected_counts(hist, pdf, x, norm):
        err = hist.GetBinError(b)
        if err <= 0 or hist.GetBinContent(b) <= 0:
            continue
        cs.append(hist.GetBinCenter(b))
        ps.append((hist.GetBinContent(b) - exp) / err)
    return cs, ps


def overlay_pulls(x, objs, edges, label, outbase, year, save_pdf,
                  pull_max=None, draw_lines=False, width=None):
    """Raw pull versus mass for every MVA bin, at native binning (independent
    points, nothing smoothed), from the PDF evaluated per bin. Markers only
    unless draw_lines."""
    keys = [k for k in _keys(edges) if objs.get(k)]
    if not keys:
        return

    if pull_max is None:
        pull_max = PULL_OVERLAY_MAX

    colors = _bin_colors(len(keys))
    keep = []

    graphs = []
    for i, k in enumerate(keys):
        cs, ps = _native_pulls(x, objs, k)
        if not ps:
            continue
        g = ROOT.TGraph(len(cs))
        for j in range(len(cs)):
            g.SetPoint(j, cs[j], ps[j])
        g.SetMarkerColor(colors[i])
        g.SetLineColor(colors[i])
        g.SetMarkerStyle(20)
        g.SetMarkerSize(0.4)
        g.SetLineWidth(1)
        graphs.append((k, g))

    bw = objs[keys[0]]["hist"].GetBinWidth(1)
    frame = ROOT.TH2F("ovpull_frame", "", 10, config.XLOW, config.XHIGH,
                      10, -pull_max, pull_max)
    frame.SetStats(0)
    frame.SetTitle(";m_{#mu#mu} [GeV];Pull")
    style.style_axes(frame)

    leg = style.legend(1.0 - PULL_RIGHT_MARGIN + 0.01, 0.30, 0.995, 0.88,
                       0.026)
    leg.SetHeader("MVA score")

    c = style.canvas("c_overlay_pulls",
                     width=PULL_CANVAS_W if width is None else width,
                     right=PULL_RIGHT_MARGIN, ticks=True)
    frame.Draw()

    # every pull has a unit error: one band instead of 4000 error bars
    band = ROOT.TBox(config.XLOW, -1.0, config.XHIGH, 1.0)
    band.SetFillColorAlpha(ROOT.kGray + 1, 0.35)
    band.SetLineWidth(0)
    band.Draw("same")
    keep.append(band)

    opt = "lp same" if draw_lines else "p same"
    for k, g in graphs:
        g.Draw(opt)
        lo, hi = k.split("_")
        leg.AddEntry(g, f"[{lo}, {hi}]", "p")

    for y in (0.0, 2.0, -2.0):
        ln = ROOT.TLine(config.XLOW, y, config.XHIGH, y)
        ln.SetLineColor(ROOT.kBlack if y == 0 else 11)
        ln.SetLineStyle(ROOT.kSolid if y == 0 else ROOT.kDashed)
        ln.SetLineWidth(2 if y == 0 else 1)
        ln.Draw("same")
        keep.append(ln)
    leg.AddEntry(band, "#pm1 (expected)", "f")

    leg.Draw()
    keep += [frame, leg] + [g for _, g in graphs] + [
        style.cms_label(c, year, scaled=True)]
    keep.append(style.text_lines(["H #rightarrow #mu#mu", label,
                                  f"raw pull, {bw:.2f} GeV bins"],
                                 style.PAD_LEFT_MARGIN + 0.04, 0.86))
    c.Update()
    style.save(c, f"{outbase}_overlay_pulls", save_pdf)
    del c


def pull_map(x, objs, edges, label, outbase, year, save_pdf,
             mrange=(115.0, 140.0), zmax=4.0):
    """2D map of the pull: mass at native binning on x, MVA bin on y.
    Vertical stripes: a mismatch common to every bin; patches in a few rows:
    an MVA-dependent one. Restricted to `mrange`: outside it the thin slices
    have empty bins, whose undefined pull would read as agreement."""
    keys = [k for k in _keys(edges) if objs.get(k)]
    if not keys:
        return

    ref = objs[keys[0]]["hist"]
    b_lo = ref.FindBin(mrange[0] + 1e-6)
    b_hi = ref.FindBin(mrange[1] - 1e-6)
    nx = b_hi - b_lo + 1

    h2 = ROOT.TH2D("pullmap", "", nx,
                   ref.GetBinLowEdge(b_lo),
                   ref.GetBinLowEdge(b_hi) + ref.GetBinWidth(b_hi),
                   len(keys), 0.0, float(len(keys)))
    h2.SetDirectory(0)

    for row, k in enumerate(keys, start=1):
        hist, pdf, norm = objs[k]["hist"], objs[k]["pdf"], objs[k]["norm"]
        for b, exp in signal.expected_counts(hist, pdf, x, norm, *mrange):
            err = hist.GetBinError(b)
            if err <= 0 or hist.GetBinContent(b) <= 0:
                continue
            h2.SetBinContent(b - b_lo + 1, row,
                             (hist.GetBinContent(b) - exp) / err)
        lo, hi = k.split("_")
        h2.GetYaxis().SetBinLabel(row, f"{lo}-{hi}")

    h2.SetStats(0)
    h2.SetTitle(";m_{#mu#mu} [GeV];MVA score;pull")
    h2.SetMinimum(-zmax)
    h2.SetMaximum(zmax)
    style.style_axes(h2)
    h2.GetZaxis().SetLabelFont(43)      # absolute px, as _style_ratio_axis
    h2.GetZaxis().SetLabelSize(16)

    # symmetric diverging palette: zero must read as neutral
    ROOT.gStyle.SetPalette(ROOT.kTemperatureMap)

    c = style.canvas("c_pullmap", right=0.16, ticks=True)
    h2.Draw("COLZ")
    keep = [h2, style.cms_label(c, year, scaled=True)]
    keep.append(style.text_lines(["H #rightarrow #mu#mu", label,
                                  f"pull, {ref.GetBinWidth(1):.2f} GeV bins"],
                                 style.PAD_LEFT_MARGIN + 0.04, 0.86))
    c.Update()
    style.save(c, f"{outbase}_pullmap", save_pdf)
    del c
    ROOT.gStyle.SetPalette(ROOT.kBird)      # restore


def oscillation_size(x, objs, edges, core=(120.0, 132.0)):
    """The mismatch per MVA bin at native binning, over the `core` window
    where every slice is populated. {key: {...}} with

    rms_pull      sqrt(<p^2>); 1 for a correct model.
    excess_pull   sqrt(<p^2> - 1). Not comparable across bins: a fixed
                  fractional mismatch grows as sqrt(N_eff).
    frac_rms      sqrt(<(r-1)^2> - <sigma^2/f^2>), the statistics-subtracted
                  RMS of Template/Fit - 1: comparable across bins, the one
                  for "which MVA bin is described worst".
    """
    out = {}
    for k in _keys(edges):
        if not objs.get(k):
            continue
        hist, pdf, norm = objs[k]["hist"], objs[k]["pdf"], objs[k]["norm"]
        sp2 = sr2 = sn2 = 0.0
        n = 0
        for b, f in signal.expected_counts(hist, pdf, x, norm, *core):
            err = hist.GetBinError(b)
            c = hist.GetBinContent(b)
            if err <= 0 or c <= 0:
                continue
            if f <= 0:
                continue
            sp2 += ((c - f) / err) ** 2
            sr2 += (c / f - 1.0) ** 2
            sn2 += (err / f) ** 2
            n += 1

        if n == 0:
            continue
        rms_pull = (sp2 / n) ** 0.5
        excess = max(sp2 / n - 1.0, 0.0) ** 0.5
        frac = max(sr2 / n - sn2 / n, 0.0) ** 0.5
        out[k] = {"n_bins": n, "rms_pull": rms_pull,
                  "excess_pull": excess, "frac_rms": frac,
                  "core": list(core)}
    return out


def plot_oscillation(osc, edges, label, outbase, year, save_pdf):
    """frac_rms and excess_pull versus MVA score."""
    keys = [k for k in _keys(edges) if k in osc]
    if not keys:
        return
    centres, widths = [], []
    for k in keys:
        lo, hi = (float(v) for v in k.split("_"))
        centres.append(0.5 * (lo + hi))
        widths.append(0.5 * (hi - lo))

    for name, ytitle, vals in (
            ("fracrms", "RMS of (Template/Fit #minus 1)",
             [osc[k]["frac_rms"] for k in keys]),
            ("excesspull", "#sqrt{#LTp^{2}#GT #minus 1}",
             [osc[k]["excess_pull"] for k in keys])):
        c = style.canvas(f"c_osc_{name}", ticks=True)
        g = _trend_graph(centres, widths, vals, [0.0] * len(keys))
        g.SetTitle(f";MVA score;{ytitle}")
        style.style_axes(g)
        g.GetXaxis().SetLimits(edges[0], edges[-1])
        g.SetMinimum(0.0)
        g.Draw("ap")
        keep = [g, style.cms_label(c, year, scaled=True)]
        note = ("statistics subtracted; comparable across bins"
                if name == "fracrms"
                else "grows as #sqrt{N_{eff}}; not comparable")
        keep.append(style.text_lines(["H #rightarrow #mu#mu", label, note],
                                     style.PAD_LEFT_MARGIN + 0.05, 0.86))
        c.Update()
        style.save(c, f"{outbase}_osc_{name}", save_pdf)
        del c


def plot_trends(results, edges, mvavar, label, outbase, year, save_pdf,
                inclusive=None):
    """sigma, mu, yield and N_eff versus MVA score."""
    keep = []
    centres, widths = [], []
    keys = []
    for i in range(len(edges) - 1):
        k = f"{edges[i]:.2f}_{edges[i + 1]:.2f}"
        if k not in results or results[k] is None:
            continue
        keys.append(k)
        centres.append(0.5 * (edges[i] + edges[i + 1]))
        widths.append(0.5 * (edges[i + 1] - edges[i]))

    if not keys:
        print("no successful fits to plot")
        return

    panels = [
        ("sigma", "#sigma [GeV]",
         [results[k]["params"]["sigma"]["value"] for k in keys],
         [results[k]["params"]["sigma"]["error"] for k in keys]),
        ("mu", "#mu [GeV]",
         [results[k]["params"]["mu"]["value"] for k in keys],
         [results[k]["params"]["mu"]["error"] for k in keys]),
        ("yield", "yield",
         [results[k]["yield"] for k in keys], [0.0] * len(keys)),
        ("neff", "N_{eff}",
         [results[k]["n_eff"] for k in keys], [0.0] * len(keys)),
        ("chi2", "#chi^{2}/ndf",
         [results[k]["chi2_ndf"] for k in keys], [0.0] * len(keys)),
    ]

    for name, ytitle, vals, errs in panels:
        c = style.canvas(f"c_{name}", ticks=True)
        g = _trend_graph(centres, widths, vals, errs)
        g.SetTitle(f";{mvavar};{ytitle}")
        style.style_axes(g)
        g.GetXaxis().SetLimits(edges[0], edges[-1])
        g.Draw("ap")
        keep.append(g)

        # inclusive reference, where it makes sense
        if inclusive and name in ("sigma", "mu"):
            ref = inclusive["params"][name]["value"]
            line = ROOT.TLine(edges[0], ref, edges[-1], ref)
            line.SetLineColor(style.fit_color())
            line.SetLineStyle(ROOT.kDashed)
            line.SetLineWidth(2)
            line.Draw("same")
            keep.append(line)

        keep.append(style.cms_label(c, year, scaled=True))
        lines = ["H #rightarrow #mu#mu", label]
        if inclusive and name in ("sigma", "mu"):
            lines.append("#color[2]{dashed: inclusive fit}")
        keep.append(style.text_lines(lines, style.PAD_LEFT_MARGIN + 0.05,
                                     0.86))
        c.Update()
        style.save(c, f"{outbase}_vs_mva_{name}", save_pdf)
        del c


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat",
                    choices=sorted(config.MC_LIST))
    ap.add_argument("-s", "--sig", default=None,
                    help="production mode; default = the dominant one for "
                         "the category")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--mvavar", default="discrMVA",
                    help="MVA branch name (default: %(default)s, as in "
                         "prepareFits.SELMVA)")
    ap.add_argument("--edges", nargs="+", type=float, default=None,
                    help="bin edges; default 0, 0.1, ... 1.0")
    ap.add_argument("--fix-tails", action="store_true",
                    help="fit the inclusive sample first, then hold "
                         "alphaL/nL/alphaR/nR at those values in every bin, "
                         "floating only mu and sigma. Use when the thin "
                         "high-MVA bins will not converge.")
    ap.add_argument("--basedir", default=prepareFits.ROOTFILES_DIR)
    ap.add_argument("--plotdir",
                    default=os.path.expanduser(
                        "~/public_html/HmumuFits/mva_bins"))
    ap.add_argument("--outdir", default="MVA_BINS",
                    help="JSON summary output directory")
    ap.add_argument("--pull-max", type=float, default=None,
                    help=f"y range of the pull overlay (default "
                         f"{PULL_OVERLAY_MAX:g})")
    ap.add_argument("--pull-width", type=int, default=PULL_CANVAS_W,
                    help=f"canvas width in px for the pull overlay "
                         f"(default {PULL_CANVAS_W}; the square plots stay "
                         f"at {style.CANVAS_W})")
    ap.add_argument("--pull-lines", action="store_true",
                    help="connect the pull points with lines (off by "
                         "default: 400 noisy points per series is "
                         "unreadable joined up)")
    ap.add_argument("--map-range", nargs=2, type=float,
                    default=[115.0, 140.0],
                    help="mass window for the 2D pull map (outside it the "
                         "thin slices have empty, undefined-pull bins)")
    ap.add_argument("--core", nargs=2, type=float, default=[120.0, 132.0],
                    help="mass window used for the oscillation-size metrics")
    ap.add_argument("--pdf", action="store_true")
    ap.add_argument("--bins-per-gev", type=float, default=None)
    args = ap.parse_args()

    if args.bins_per_gev:
        config.BINS_PER_GEV = args.bins_per_gev

    sig = args.sig or config.MC_LIST[args.category][0]
    # round: 0.1*i gives 0.30000000000000004
    edges = args.edges if args.edges else [round(0.1 * i, 10) for i in range(11)]
    edges = [round(e, 10) for e in edges]
    if len(edges) < 2:
        raise SystemExit("need at least two edges")

    nbins = int((config.XHIGH - config.XLOW) * config.BINS_PER_GEV)
    files = prepareFits.get_signal_files(sig, args.category, args.year,
                                         args.basedir)
    print(f"{len(files)} file(s) for {args.category} {sig} {args.year}")
    print(f"MVA variable: {args.mvavar}")
    print(f"edges: {edges}")

    catdir = os.path.join(args.plotdir, args.category)
    os.makedirs(catdir, exist_ok=True)
    x = ROOT.RooRealVar(f"mh{args.category}", "m_{#mu#mu}", config.XLOW, config.XHIGH)
    x.setRange("full", config.XLOW, config.XHIGH)

    base_tag = f"{args.category}_{args.year}_{sig}"

    # ---- inclusive fit: reference, and the tail source for --fix-tails ----
    print(f"\n--- inclusive ({edges[0]} <= {args.mvavar} < {edges[-1]}) ---")
    h_incl = mva_histo(files, edges[0], edges[-1], args.mvavar, nbins,
                       f"h_{base_tag}_incl", last=True)
    cat_lab = style.CAT_LABEL.get(args.category, args.category)
    sig_lab = style.MODE_LABEL.get(sig, sig)

    objs = {}
    inclusive, obj_incl = fit_bin(x, h_incl, f"{base_tag}_mvaincl",
                        [f"{cat_lab} inclusive",
                         f"MVA score: all",
                         f"Signal: {sig_lab}"],
                        catdir, args.year, args.pdf)

    fixed_tails = None
    if args.fix_tails:
        if inclusive is None:
            raise SystemExit("--fix-tails needs a successful inclusive fit")
        fixed_tails = {k: inclusive["params"][k]["value"] for k in TAIL_PARAMS}
        print("\nholding tails at the inclusive values: " +
              "  ".join(f"{k}={v:.3f}" for k, v in fixed_tails.items()))

    # ---- per-bin fits ------------------------------------------------------
    results = {}
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        key = f"{lo:.2f}_{hi:.2f}"
        print(f"\n--- {args.mvavar} in [{lo:.2f}, {hi:.2f}) ---")
        h = mva_histo(files, lo, hi, args.mvavar, nbins,
                      f"h_{base_tag}_{key}", last=(i == len(edges) - 2))
        tag = f"{base_tag}_mva{lo:.2f}to{hi:.2f}".replace(".", "p")
        closing = "]" if i == len(edges) - 2 else ")"
        results[key], objs[key] = fit_bin(
            x, h, tag,
            [f"{cat_lab}",
             f"MVA score: [{lo:.2f}, {hi:.2f}{closing}",
             f"Signal: {sig_lab}"],
            catdir, args.year, args.pdf, fixed_tails)

    # ---- trends and summary ----------------------------------------------
    trend_label = f"{cat_lab}, Signal: {sig_lab} ({args.year})"
    overlay_models(x, objs, results, edges, trend_label,
                   os.path.join(catdir, base_tag), args.year, args.pdf)
    overlay_pulls(x, objs, edges, trend_label,
                  os.path.join(catdir, base_tag), args.year, args.pdf,
                  args.pull_max, args.pull_lines, args.pull_width)

    pull_map(x, objs, edges, trend_label,
             os.path.join(catdir, base_tag), args.year, args.pdf,
             tuple(args.map_range))
    osc = oscillation_size(x, objs, edges, tuple(args.core))
    plot_oscillation(osc, edges, trend_label,
                     os.path.join(catdir, base_tag), args.year, args.pdf)

    plot_trends(results, edges, args.mvavar,
                f"{args.category} {sig} ({args.year})",
                os.path.join(catdir, base_tag), args.year, args.pdf,
                inclusive)

    os.makedirs(args.outdir, exist_ok=True)
    outjson = os.path.join(args.outdir, f"mvabins_{base_tag}.json")
    config.write_json(outjson, {
        "category": args.category, "sig": sig, "year": args.year,
        "mvavar": args.mvavar, "edges": edges,
        "fix_tails": bool(args.fix_tails), "fixed_tails": fixed_tails,
        "inclusive": inclusive, "bins": results, "oscillation": osc})

    # ---- table -----------------------------------------------------------
    print(f"\n{'bin':>14} {'yield':>10} {'N_eff':>10} {'mu':>9} "
          f"{'sigma':>8} {'chi2/ndf':>9} {'ok':>5}")
    tot = 0.0
    for key in _keys(edges):
        r = results.get(key)
        if r is None:
            print(f"{key:>14} {'--':>10}")
            continue
        tot += r["yield"]
        print(f"{key:>14} {r['yield']:>10.2f} {r['n_eff']:>10.0f} "
              f"{r['params']['mu']['value']:>9.3f} "
              f"{r['params']['sigma']['value']:>8.3f} "
              f"{r['chi2_ndf']:>9.2f} {str(r['ok']):>5}")
    if inclusive:
        print(f"{'inclusive':>14} {inclusive['yield']:>10.2f} "
              f"{inclusive['n_eff']:>10.0f} "
              f"{inclusive['params']['mu']['value']:>9.3f} "
              f"{inclusive['params']['sigma']['value']:>8.3f} "
              f"{inclusive['chi2_ndf']:>9.2f} "
              f"{str(inclusive['ok']):>5}")
        print(f"\nsum of bin yields = {tot:.2f}, inclusive = "
              f"{inclusive['yield']:.2f}  "
              f"(closure {tot / inclusive['yield']:.4f})")

    if osc:
        print(f"\nmismatch size over m in [{args.core[0]:.0f}, "
              f"{args.core[1]:.0f}] GeV at native binning")
        print(f"{'bin':>14} {'RMS pull':>10} {'excess':>8} {'frac RMS':>10}")
        for k in _keys(edges):
            if k not in osc:
                continue
            o = osc[k]
            print(f"{k:>14} {o['rms_pull']:>10.2f} {o['excess_pull']:>8.2f} "
                  f"{o['frac_rms']:>10.2%}")

    n_bad = sum(1 for r in results.values() if r and not r["ok"])
    if n_bad:
        print(f"\nWARNING: {n_bad} bin(s) flagged. If they are the high-MVA "
              f"thin ones, try --fix-tails.")
    print(f"\nwrote {outjson}")
    print(f"plots  {catdir}/{base_tag}_vs_mva_*.png")


if __name__ == "__main__":
    style.setup_style()
    main()
