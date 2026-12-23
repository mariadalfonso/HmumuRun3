"""
mcCoreFit.py -- fit the frozen background cores to the Drell-Yan MC.

Per BDT bin, the weighted DY MC (BKG_DY_TAGS in fitlib/prepareFits.py: QCD
DY, plus EWK Z in VBF) is fitted over the full window (no signal, so
unblinded) with three shapes (fitlib/backgroundModel/mcCore.py):

    mcexp   2Exp
    mcpow   2Pow
    mcdy    LO DY core x (1 + Cheb3)

Their values are frozen into the mcexp<n> / mcpow<n> / mcdy<n> candidates,
which bkgFit.py fits on data with only the correction exp(a1*T1 + ... +
an*Tn) floating, as flashgg's ggH (Background/test/fitDYshapes.cpp): only
the MC's SHAPE is used. A core is frozen only if its fit converged (status
1 kept: only the central values are used) and it passes the chi2 test
against the MC (bins merged to ~9 effective entries, fitlib/gof.py) at
p > --gof-pmin; too little MC for a degree of freedom fails. A core left
out has no candidates in bkgFit.py.

Writes <wsdir>/MCcore_<tag>.json (frozen values, fit quality, MC
provenance; default wsdir WS_<year>) and a plot per bin in --plotdir.

Usage (conda, ROOT >= 6.28), before bkgFit.py:

    python mcCoreFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
    python mcCoreFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --all-bkg-mc

--all-bkg-mc fits the total background MC (BKG_MC_TAGS, with tt, tW, VV)
instead, as flashgg does; the JSON records which.
"""

import argparse
import os
import random

import ROOT

from fitlib import config, style
from fitlib.backgroundModel import dyCore, mcCore
from fitlib.gof import (CHI2_MIN_BIN_SIGNIFICANCE, GOF_THRESHOLD,
                        chi2_test, pdf_histogram)

CORE_RGB = {"mcexp": (42, 120, 214), "mcpow": (235, 104, 52),
            "mcdy": (27, 175, 122)}
PLOT_BINS_PER_GEV = 1          # coarser than the fit, for a readable plot
MC_FILL_RGB = (214, 214, 214)  # MC as a filled histogram, not data points
MC_LINE_RGB = (140, 140, 140)  # its outline, so the step shape reads
MC_BAND_STYLE = 3354           # hatched MC stat. uncertainty
LO_RGB = (0, 0, 0)             # the bare LO DY core, before any fit
SUBSTEPS = 20                  # midpoint rule per plot bin
RANDOM_SPREAD = 0.05           # retry start: start +- this x the range


def rank(fit):
    """Better fit first: status 0, then status 1, then the lower NLL."""
    return (fit["status"] == 0, fit["status"] <= 1, -fit["nll"])


def fit_to_mc(pdf, pars, starts, ranges, data, tries, rng):
    """Fit pdf to the MC, retrying from random starts until status 0; the
    best try is kept, status 1 included (near-degenerate components spoil
    the errors, not the minimum). Returns its numbers and the live pdf."""
    opts = [ROOT.RooFit.Minimizer("Minuit2"), ROOT.RooFit.Save(True),
            ROOT.RooFit.SumW2Error(True), ROOT.RooFit.PrintLevel(-1),
            ROOT.RooFit.PrintEvalErrors(-1)]
    best = None
    for itry in range(tries):
        for v, s, (lo, hi) in zip(pars, starts, ranges):
            if itry == 0:
                v.setVal(s)
            else:
                d = RANDOM_SPREAD * (hi - lo) * rng.uniform(-1, 1)
                v.setVal(min(max(s + d, lo), hi))
        strat = ROOT.RooFit.Strategy(1 if itry == 0 else 2)
        pdf.fitTo(data, strat, *opts)
        res = pdf.fitTo(data, strat, *opts)
        cand = {"status": res.status(), "cov_qual": res.covQual(),
                "nll": res.minNll(), "edm": res.edm(), "try": itry,
                "params": {v.GetTitle(): {"value": v.getVal(),
                                          "error": v.getError()}
                           for v in pars}}
        if best is None or rank(cand) > rank(best):
            best = cand
        if cand["status"] == 0:
            break
    for v in pars:
        v.setVal(best["params"][v.GetTitle()]["value"])
    best.update(pdf=pdf, keep=pars)
    return best


def gof_vs_mc(x, h, pdf, npar):
    """chi2 of a core against the MC it was fitted to (fitlib/gof.py, sum
    w^2 errors, bins merged to ~9 effective entries). The expectation is
    normalised to the MC total, so ndf = bins - 1 - npar; no degree of
    freedom left gives p = 0."""
    total = h.Integral(1, h.GetNbinsX())
    h_pdf = pdf_histogram(x, h, pdf, total, f"hpdf_{pdf.GetName()}")
    return chi2_test(h, h_pdf, 0.0, 0.0, 1 + npar)


def shape_hist(func, name, nbins, total, col, line_style):
    """func(m) integrated in the plot bins, normalised to `total`."""
    h = ROOT.TH1D(name, "", nbins, config.XLOW, config.XHIGH)
    h.SetDirectory(0)
    for i in range(1, nbins + 1):
        lo, w = h.GetBinLowEdge(i), h.GetBinWidth(i)
        step = w / SUBSTEPS
        h.SetBinContent(i, step * sum(func(lo + (j + 0.5) * step)
                                      for j in range(SUBSTEPS)))
    h.Scale(total / h.Integral())
    h.SetLineColor(col)
    h.SetLineWidth(2)
    h.SetLineStyle(line_style)
    return h


def mc_hists(h, nbins, label):
    """The fitted MC histogram in the plot binning: filled, and its
    sum-w^2 uncertainty as a hatched band."""
    if h.GetNbinsX() % nbins:
        raise ValueError(f"{h.GetNbinsX()} fit bins do not rebin to {nbins}")
    filled = h.Rebin(h.GetNbinsX() // nbins, f"mc_fill_{label}")
    filled.SetDirectory(0)
    filled.SetFillColor(ROOT.TColor.GetColor(*MC_FILL_RGB))
    filled.SetLineColor(ROOT.TColor.GetColor(*MC_LINE_RGB))
    filled.SetLineWidth(1)
    band = filled.Clone(f"mc_band_{label}")
    band.SetDirectory(0)
    band.SetFillColor(ROOT.kGray + 2)
    band.SetFillStyle(MC_BAND_STYLE)
    band.SetLineWidth(0)
    band.SetMarkerSize(0)
    return filled, band


def gof_text(name, g, status=0):
    """'2Exp: chi2/ndf = 1.04, p = 0.27', the GOF against the MC"""
    if status > 1:
        return f"{name}: fit failed"
    if g["ndf"] <= 0:
        return f"{name}: low MC stats"
    p = "p < 0.001" if g["pvalue"] < 1e-3 else f"p = {g['pvalue']:.3f}"
    return f"{name}: #chi^{{2}}/ndf = {g['chi2_ndf']:.2f}, {p}"


def legend_label(model, f):
    """gof_text, and whether the core is frozen"""
    text = gof_text(mcCore.CORE_LABEL[model], f, f["status"])
    if f["status"] > 1:
        return text
    return f"{text}, {'pass' if f['gof_pass'] else '#bf{fail}'}"


def h_lines(values):
    """Dashed guide lines across the window; keep them alive."""
    out = []
    for v in values:
        ln = ROOT.TLine(config.XLOW, v, config.XHIGH, v)
        ln.SetLineStyle(2)
        ln.SetLineColor(ROOT.kGray + 2)
        ln.Draw()
        out.append(ln)
    return out


def mc_frame(x, h, name, nrows):
    """The upper frame with the MC (filled, hatched stat. band), and a
    legend of nrows rows: (frame, legend, MC histogram, keep)."""
    nplot = int((config.XHIGH - config.XLOW) * PLOT_BINS_PER_GEV)
    fr = x.frame(ROOT.RooFit.Bins(nplot))
    fill, band = mc_hists(h, nplot, name)
    fr.addTH1(fill, "hist")
    fr.addTH1(band, "E2")
    leg = style.legend(1 - style.PAD_RIGHT_MARGIN - 0.52, 0.88 - 0.055 * nrows,
                       1 - style.PAD_RIGHT_MARGIN - 0.03, 0.88, 0.027)
    leg.AddEntry(fill, "MC", "f")
    leg.AddEntry(band, "MC stat. unc.", "f")
    return fr, leg, fill, band


def draw_mc_frame(pad, fr, leg, lines, year):
    """mc_frame's result in the upper pad, with its annotation."""
    pad.cd()
    fr.SetTitle(f";;Weighted events / {1 / PLOT_BINS_PER_GEV:g} GeV")
    style._style_ratio_axis(fr.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    fr.GetYaxis().SetTitleOffset(1.45)
    # 10^n above 999, left of "CMS" and above the title
    ROOT.TGaxis.SetMaxDigits(3)
    ROOT.TGaxis.SetExponentOffset(-0.10, 0.01, "y")
    fr.GetXaxis().SetLabelSize(0)
    fr.GetXaxis().SetTitleSize(0)
    fr.SetMinimum(0.0)
    fr.SetMaximum(1.35 * fr.GetMaximum())
    fr.Draw()
    leg.Draw()
    style.cms_label(pad, year, full_year=True)
    style.text_lines(["H #rightarrow #mu#mu"] + lines,
                     style.PAD_LEFT_MARGIN + 0.05, 0.85)


def lower_axes(obj, title, lo, hi):
    """Titles, range and text sizes of a lower-pad frame."""
    obj.SetMinimum(lo)
    obj.SetMaximum(hi)
    obj.SetTitle(f";m_{{#mu#mu}} [GeV];{title}")
    obj.GetYaxis().SetNdivisions(505)
    style.style_axes(obj, style.RATIO_X_TITLE_OFFSET,
                     style.RATIO_Y_TITLE_OFFSET)


def plot_fits(x, data, h, name, curves, lines, year, outbase, pdf_too,
              unfitted=()):
    """The MC with fitted pdfs, pulls of the MC against each below.

    curves: [(key, pdf, colour, line style, legend text)]; unfitted:
    [(histogram, legend text)] drawn without pulls."""
    c, outer, pad1, pad2 = style.make_canvas_pads(f"c_{name}")
    fr, leg, *keep = mc_frame(x, h, name, 2 + len(unfitted) + len(curves))
    for hist, text in unfitted:
        fr.addTH1(hist, "hist")
        leg.AddEntry(hist, text, "l")
    # invisible points, the reference of the pulls
    data.plotOn(fr, ROOT.RooFit.Name("mc"),
                ROOT.RooFit.DataError(ROOT.RooAbsData.SumW2),
                ROOT.RooFit.Binning(keep[0].GetNbinsX()),
                ROOT.RooFit.Invisible())
    fr2 = x.frame()
    for key, pdf, col, line_style, text in curves:
        pdf.plotOn(fr, ROOT.RooFit.Name(key), ROOT.RooFit.LineColor(col),
                   ROOT.RooFit.LineWidth(2), ROOT.RooFit.LineStyle(line_style))
        leg.AddEntry(fr.findObject(key), text, "l")
        ph = fr.pullHist("mc", key)
        ph.SetLineColor(col)
        ph.SetMarkerColor(col)
        ph.SetMarkerSize(0.6)
        fr2.addPlotable(ph, "P")
    draw_mc_frame(pad1, fr, leg, lines + ["shape fit only"], year)

    pad2.cd()
    lower_axes(fr2, "Pull", -5, 5)
    fr2.Draw()
    keep += h_lines((0.0,))
    style.save(c, outbase, pdf_too)


def load_mc(args, binMVA):
    """The bin's DY (or total background) MC: (tag, what, x, histogram,
    RooDataHist, {era: (factor, files)})."""
    from fitlib.prepareFits import getHistoBkgMC

    tag = f"{args.category}_{binMVA}_{args.year}"
    nbins = int((config.XHIGH - config.XLOW) * config.BINS_PER_GEV)
    what = "DY MC" if args.dy_only else "background MC"
    print(f"\n===== {tag}: {what}, {config.XLOW:g}-"
          f"{config.XHIGH:g} GeV, {nbins} bins =====")
    h, eras = getHistoBkgMC(nbins, config.XLOW, config.XHIGH,
                            args.category, args.year, binMVA or "incl",
                            dy_only=args.dy_only)
    if h is None or h.Integral() <= 0:
        raise SystemExit(f"{tag}: no {what} in the window")
    x = ROOT.RooRealVar(f"mh{args.category}", "m_{#mu#mu}",
                        config.XLOW, config.XHIGH)
    data = ROOT.RooDataHist(f"mc_{tag}", what, ROOT.RooArgList(x), h)
    print(f"sum of weights {h.Integral():.1f}, "
          f"effective entries {h.GetEffectiveEntries():.0f}")
    return tag, what, x, h, data, eras


def run_bin(args, binMVA, rng):
    from fitlib.prepareFits import bkg_mc_tags

    tag, what, x, h, data, eras = load_mc(args, binMVA)
    fits, cores = {}, {}
    print(f"{'core':<7}{'npar':>5}{'NLL':>14}{'bins':>6}{'chi2/ndf':>10}"
          f"{'p(chi2)':>9}{'status':>8}{'try':>5}")
    for model in mcCore.CORES:
        pdf, pars = mcCore.make_fit_pdf(x, model, tag)
        _, starts, ranges = mcCore.CORES[model]
        f = fit_to_mc(pdf, pars, starts, ranges, data, args.tries, rng)
        f.update(gof_vs_mc(x, h, f["pdf"], len(f["params"])))
        converged = f["status"] <= 1
        f["gof_pass"] = f["pvalue"] > args.gof_pmin or args.gof_pmin <= 0
        ok = converged and f["gof_pass"]
        note = ("  <-- fit failed, left out" if not converged else
                f"  <-- {f['n_bins']} merged bins: low MC stats, "
                f"left out" if f["ndf"] <= 0 and not ok else
                f"  <-- fails GOF (p <= {args.gof_pmin:g}), left out"
                if not ok else
                "" if f["status"] == 0 else
                "  (covariance forced pos. def.; minimum kept)")
        print(f"{model:<7}{len(f['params']):>5}{f['nll']:>14.2f}"
              f"{f['n_bins']:>6}{f['chi2_ndf']:>10.3f}{f['pvalue']:>9.3f}"
              f"{f['status']:>8}{f['try']:>5}{note}")
        fits[model] = f
        if ok:
            cores[model] = {p: v["value"] for p, v in f["params"].items()}

    label = f"{args.category} {binMVA or 'incl'}"
    lo_core = shape_hist(
        dyCore.core_value, f"lo_core_{label}",
        int((config.XHIGH - config.XLOW) * PLOT_BINS_PER_GEV),
        data.sumEntries(), ROOT.TColor.GetColor(*LO_RGB), 2)
    plot_fits(x, data, h, label,
              [(m, f["pdf"], ROOT.TColor.GetColor(*CORE_RGB[m]), 1,
                legend_label(m, f)) for m, f in fits.items()],
              [label, what], args.year,
              os.path.join(args.plotdir, f"MCcore_{tag}"), args.pdf,
              [(lo_core, "LO DY core (not fitted)")])

    rec = {
        "provenance": config.provenance(
            args.category, binMVA, args.year,
            tag=tag, window=[config.XLOW, config.XHIGH],
            n_bins=h.GetNbinsX(),
            gof_pmin=args.gof_pmin,
            gof_min_bin_significance=CHI2_MIN_BIN_SIGNIFICANCE,
            dy_only=args.dy_only,
            mc_tags={era: bkg_mc_tags(args.category, era, args.dy_only)
                     for era in eras},
            era_factors={era: fac for era, (fac, _) in eras.items()},
            n_files={era: n for era, (_, n) in eras.items()}),
        "mc": {"sum_weights": h.Integral(),
               "effective_entries": h.GetEffectiveEntries()},
        "cores": cores,
        "fits": {m: {k: v for k, v in f.items() if k not in ("pdf", "keep")}
                 for m, f in fits.items()},
    }
    os.makedirs(args.wsdir, exist_ok=True)
    jf = os.path.join(args.wsdir, f"MCcore_{tag}.json")
    config.write_json(jf, rec)
    print(f"wrote {jf}  (cores: {', '.join(cores) or 'none'})")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat")
    ap.add_argument("-b", "--bin", nargs="+", default=["incl"],
                    help="BDT bin label(s), as given to bkgFit")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--wsdir", default=None,
                    help="where MCcore_<tag>.json goes (default WS_<year>)")
    ap.add_argument("--plotdir",
                    default=os.path.expanduser(
                        "~/public_html/HmumuFits/mc_core"))
    ap.add_argument("--pdf", action="store_true")
    ap.add_argument("--all-bkg-mc", action="store_true",
                    help="fit the cores to the total background MC "
                         "(BKG_MC_TAGS) instead of the Drell-Yan MC alone "
                         "(BKG_DY_TAGS); same output file, the JSON records "
                         "which")
    ap.add_argument("--gof-pmin", type=float, default=GOF_THRESHOLD,
                    help="freeze a core only if its chi2 p-value against "
                         "the MC exceeds this (default %(default)s, as "
                         "bkgFit.py on data); 0 keeps every converged fit")
    ap.add_argument("--tries", type=int, default=5,
                    help="fits per core from random starts, until status 0")
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()
    args.wsdir = args.wsdir or config.default_wsdir(args.year)
    args.dy_only = not args.all_bkg_mc

    style.setup_style()
    rng = random.Random(args.seed)
    for b in args.bin:
        run_bin(args, b, rng)


if __name__ == "__main__":
    main()
