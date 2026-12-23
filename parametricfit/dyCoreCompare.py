"""
dyCoreCompare.py -- compare Drell-Yan m_mumu shape predictions with the
FEWZ spline the fit uses now (fitlib/backgroundModel/fewz.py).

    key        label             source
    fewz_cur   FEWZ (current)    fitlib/backgroundModel/fewz_spline.root
    fewz_new   FEWZ (new)        fitlib/fewz_smooth.csv
    dyturbo    DYTurbo           fitlib/dyturbo_smooth.csv

--csv-dir reads the two CSVs from elsewhere. The CSVs (columns mass, sigma,
0.01 GeV apart) become
TSpline3s with knots every KNOT_STEP GeV, like the current file; that
reproduces the CSV to < 1e-5 in the fit window. The curves and fits use
only the SHAPE, each normalised over the window; DYcore_shapes.png also
labels each integral over the window relative to the current FEWZ (only
the current file states its units, pb/GeV) and the k of a fit of m^-k.

Plots, in --plotdir:

  DYcore_shapes.png          the three shapes, normalised to 1 over the
                             window, and their ratio to FEWZ (current);
                             needs no MC, so runs anywhere

and per BDT bin, with the DY MC (as mcCoreFit.py, unless --shapes-only):

  DYcore_raw_<tag>.png       MC with each shape normalised to it, not
                             fitted; below, shape / MC with the MC stat.
                             band. chi2 against the MC, ndf = bins - 1
  DYcore_bern<n>_<tag>.png   each shape x Bern_n fitted to the MC (as
                             fewzbern<n>, the order of --order), pulls
                             below, as the mc_core plots
  DYcore_<tag>.json          the chi2 / p values and fitted coefficients

The chi2 is fitlib/gof.py's, through mcCoreFit.gof_vs_mc: bins merged to
~9 effective MC entries each.

Usage, from parametricfit/ (conda, ROOT >= 6.28):

    python dyCoreCompare.py --shapes-only --plotdir ../../DY_core/plots
    python dyCoreCompare.py -c VBFcat -b bdt0 bdt1 bdt2 bdt3 -y Run3
    python dyCoreCompare.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
"""

import argparse
import os
import random
from datetime import datetime, timezone

import numpy as np
import ROOT

import mcCoreFit
from fitlib import config, style
from fitlib.backgroundModel import fewz
from fitlib.backgroundModel.bwz import (BERN_INIT, BERN_RANGE, BERN_STEP,
                                        bernstein)

DEFAULT_CSV_DIR = os.path.dirname(os.path.abspath(config.__file__))  # fitlib/
CSV_FILES = {"fewz_new": "fewz_smooth.csv", "dyturbo": "dyturbo_smooth.csv"}
KNOT_STEP = 0.25               # GeV between spline knots, as fewz_spline

# key -> (legend label, colour); the order is the drawing order
PREDICTIONS = {
    "fewz_cur": ("FEWZ (current)", (0, 0, 0)),
    "fewz_new": ("FEWZ (new)", (42, 120, 214)),
    "dyturbo": ("DYTurbo", (235, 104, 52)),
}
REFERENCE = "fewz_cur"

SHAPE_STEP = 0.05              # GeV, for the drawn curves
RATIO_RANGE = (0.82, 1.12)
PRINT_MASSES = (110, 115, 120, 125, 130, 135, 140, 145, 150)


def colour(key):
    return ROOT.TColor.GetColor(*PREDICTIONS[key][1])


def label(key):
    return PREDICTIONS[key][0]


def line_style(key):
    return 2 if key == REFERENCE else 1


# --------------------------------------------------------------- the shapes

def csv_spline(path, name):
    """TSpline3 through the CSV rows on the KNOT_STEP grid."""
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    m, y = d[:, 0], d[:, 1]
    on_grid = np.abs(m / KNOT_STEP - np.round(m / KNOT_STEP)) < 1e-6
    m, y = np.ascontiguousarray(m[on_grid]), np.ascontiguousarray(y[on_grid])
    if len(m) < 4 or np.any(y <= 0):
        raise RuntimeError(f"{path}: need >= 4 positive points on the "
                           f"{KNOT_STEP} GeV grid")
    return ROOT.TSpline3(name, m, y, len(m))


def load_predictions(csv_dir):
    """{key: TSpline3}, the current FEWZ first."""
    f = ROOT.TFile.Open(fewz.FEWZ_FILE)
    sp = f.Get(fewz.SPLINE).Clone(REFERENCE)
    f.Close()
    out = {REFERENCE: sp}
    for key, fname in CSV_FILES.items():
        out[key] = csv_spline(os.path.join(csv_dir, fname), key)
    for key, s in out.items():
        if not s.GetXmin() <= config.XLOW < config.XHIGH <= s.GetXmax():
            raise RuntimeError(f"{key} covers {s.GetXmin()}-{s.GetXmax()} "
                               f"GeV, not the window")
    return out


def density(sp, m):
    """sp normalised to 1 over the window, at the masses m."""
    step = (config.XHIGH - config.XLOW) / 8000
    grid = config.XLOW + (np.arange(8000) + 0.5) * step
    norm = step * sum(sp.Eval(v) for v in grid)
    return np.array([sp.Eval(v) for v in m]) / norm


def shape_stats(sp):
    """(integral over the window in the file's own units, k of a fit of
    m^-k, exponential slope in %/GeV); the fits are straight lines in
    ln(sigma) against ln(m) and m."""
    step = (config.XHIGH - config.XLOW) / 8000
    grid = config.XLOW + (np.arange(8000) + 0.5) * step
    y = np.array([sp.Eval(v) for v in grid])
    k = -np.polyfit(np.log(grid), np.log(y), 1)[0]
    slope = -100 * np.polyfit(grid, np.log(y), 1)[0]
    return step * y.sum(), k, slope


def plot_shapes(splines, outbase, pdf_too):
    """The normalised shapes and their ratio to the current FEWZ."""
    m = np.arange(config.XLOW, config.XHIGH + 1e-9, SHAPE_STEP)
    dens = {k: density(sp, m) for k, sp in splines.items()}

    print(f"\nshape / {label(REFERENCE)}, each normalised over "
          f"{config.XLOW:g}-{config.XHIGH:g} GeV")
    print("  m [GeV]" + "".join(f"{label(k):>16}" for k in splines
                                if k != REFERENCE))
    for mass in PRINT_MASSES:
        i = int(round((mass - config.XLOW) / SHAPE_STEP))
        print(f"  {mass:7.1f}" + "".join(
            f"{dens[k][i] / dens[REFERENCE][i]:16.4f}"
            for k in splines if k != REFERENCE))

    stats = {k: shape_stats(sp) for k, sp in splines.items()}
    sig_ref = stats[REFERENCE][0]
    win = f"{config.XLOW:g}-{config.XHIGH:g}"
    print(f"\n{'':16}{'integral ' + win:>18}{'/ ' + label(REFERENCE):>18}"
          f"{'k (m^-k)':>10}{'slope %/GeV':>13}")
    for k, (sig, kpow, slope) in stats.items():
        print(f"{label(k):16}{sig:18.4g}{sig / sig_ref:18.4g}{kpow:10.2f}"
              f"{slope:13.2f}")

    c, outer, pad1, pad2 = style.make_canvas_pads("c_shapes")
    keep = []
    pad1.cd()
    mg = ROOT.TMultiGraph()
    leg = style.legend(1 - style.PAD_RIGHT_MARGIN - 0.60, 0.42,
                       1 - style.PAD_RIGHT_MARGIN - 0.02, 0.70, 0.030)
    for k in splines:
        g = ROOT.TGraph(len(m), m, np.ascontiguousarray(dens[k]))
        g.SetLineColor(colour(k))
        g.SetLineWidth(2)
        mg.Add(g, "L")
        sig, kpow, _ = stats[k]
        norm = (f"#sigma = {sig:.3g} pb" if k == REFERENCE else
                f"#sigma/#sigma_{{cur}} = {sig / sig_ref:.3g}")
        leg.AddEntry(g, f"{label(k)}:  {norm},  k = {kpow:.2f}", "l")
        keep.append(g)
    leg.AddEntry(ROOT.nullptr, f"#sigma: integral over {win} GeV", "")
    leg.AddEntry(ROOT.nullptr, "k: fit of m^{-k} over the same range", "")
    mg.SetTitle(";;1/#sigma d#sigma/dm_{#mu#mu} [GeV^{-1}]")
    mg.Draw("A")
    mg.GetXaxis().SetLimits(config.XLOW, config.XHIGH)
    mg.GetXaxis().SetLabelSize(0)
    mg.SetMinimum(0.0)
    mg.SetMaximum(1.3 * max(d.max() for d in dens.values()))
    style._style_ratio_axis(mg.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    mg.GetYaxis().SetTitleOffset(1.45)
    leg.Draw()
    style.cms_label(pad1, None, warn=False)       # theory only: no lumi
    style.text_lines(["Drell-Yan m_{#mu#mu} shape",
                      f"normalised in {config.XLOW:g}-{config.XHIGH:g} GeV",
                      f"ratio to {label(REFERENCE)}"],
                     style.PAD_LEFT_MARGIN + 0.05, 0.85)

    pad2.cd()
    mg2 = ROOT.TMultiGraph()
    for k in splines:
        r = np.ascontiguousarray(dens[k] / dens[REFERENCE])
        g = ROOT.TGraph(len(m), m, r)
        g.SetLineColor(colour(k))
        g.SetLineWidth(2)
        mg2.Add(g, "L")
        keep.append(g)
    mg2.SetTitle(";m_{#mu#mu} [GeV];Ratio")
    mg2.Draw("A")
    mg2.GetXaxis().SetLimits(config.XLOW, config.XHIGH)
    mcCoreFit.lower_axes(mg2, "Ratio", *RATIO_RANGE)
    guides = mcCoreFit.h_lines((0.9, 1.1))

    style.save(c, outbase, pdf_too)
    del keep, guides


# ------------------------------------------------------------ against the MC

def make_pdfs(x, key, sp, order, tag):
    """(raw pdf, fitted pdf, its free coefficients) for one prediction.

    raw: the spline alone, no free parameter. fitted: spline x Bern_order,
    built as backgroundModel/fewz.py builds fewzbern<order>."""
    lo, hi = x.getMin(), x.getMax()
    core = fewz.spline_to_expr(sp, lo, hi)
    raw = fewz.precise_integration(ROOT.RooGenericPdf(
        f"{key}_raw_{tag}", label(key), core, ROOT.RooArgList(x)))
    pars = []
    for k in range(1, order + 1):
        v = ROOT.RooRealVar(f"{key}_c{k}_{tag}", f"c{k}", BERN_INIT,
                            *BERN_RANGE)
        v.setError(BERN_STEP)
        pars.append(v)
    args = ROOT.RooArgList(x)
    for v in pars:
        args.add(v)
    u = f"((@0-{lo!r})/{hi - lo!r})"
    coefs = ["1.0"] + [f"@{k}" for k in range(1, order + 1)]
    fitted = fewz.precise_integration(ROOT.RooGenericPdf(
        f"{key}_bern{order}_{tag}", f"{label(key)} x Bern{order}",
        f"{core}*{bernstein(u, coefs)}", args))
    return raw, fitted, pars


def plot_raw(x, h, splines, raw_gof, lines, year, outbase, pdf_too):
    """MC with each shape normalised to it (not fitted); shape / MC below,
    with the MC stat. uncertainty as a band around 1."""
    name = os.path.basename(outbase)
    c, outer, pad1, pad2 = style.make_canvas_pads(f"c_{name}")
    fr, leg, mc, band = mcCoreFit.mc_frame(x, h, name, 2 + len(splines))
    ratios = []
    for k, sp in splines.items():
        hs = mcCoreFit.shape_hist(sp.Eval, f"{k}_{name}", mc.GetNbinsX(),
                                  mc.Integral(), colour(k), line_style(k))
        fr.addTH1(hs, "hist")
        leg.AddEntry(hs, mcCoreFit.gof_text(label(k), raw_gof[k]), "l")
        r = hs.Clone(f"ratio_{k}_{name}")
        r.SetDirectory(0)
        r.Divide(mc)
        for i in range(1, r.GetNbinsX() + 1):
            r.SetBinError(i, 0)
        ratios.append(r)
    mcCoreFit.draw_mc_frame(pad1, fr, leg, lines + ["not fitted"], year)

    pad2.cd()
    rel = band.Clone(f"relband_{name}")
    rel.SetDirectory(0)
    for i in range(1, rel.GetNbinsX() + 1):
        v = mc.GetBinContent(i)
        rel.SetBinContent(i, 1.0)
        rel.SetBinError(i, mc.GetBinError(i) / v if v > 0 else 0)
    mcCoreFit.lower_axes(rel, "Shape / MC", *RATIO_RANGE)
    rel.Draw("E2")
    guides = mcCoreFit.h_lines((1.0,))
    for r in ratios:
        r.Draw("hist same")
    style.save(c, outbase, pdf_too)
    del guides


def run_bin(args, binMVA, splines, rng):
    tag, what, x, h, data, _ = mcCoreFit.load_mc(args, binMVA)
    raw_gof, fits, keep = {}, {}, []
    print(f"{'shape':<16}{'raw chi2/ndf':>13}{'p':>9}"
          f"{f'xBern{args.order} chi2/ndf':>20}{'p':>9}{'status':>8}"
          f"   coefficients")
    for k, sp in splines.items():
        raw, fitted, pars = make_pdfs(x, k, sp, args.order, tag)
        keep += [raw, fitted, pars]
        raw_gof[k] = mcCoreFit.gof_vs_mc(x, h, raw, 0)
        f = mcCoreFit.fit_to_mc(fitted, pars, [BERN_INIT] * len(pars),
                                [BERN_RANGE] * len(pars), data, args.tries,
                                rng)
        f["gof"] = mcCoreFit.gof_vs_mc(x, h, fitted, len(pars))
        fits[k] = f
        cs = " ".join(f"{p['value']:+.3f}" for p in f["params"].values())
        print(f"{label(k):<16}{raw_gof[k]['chi2_ndf']:>13.3f}"
              f"{raw_gof[k]['pvalue']:>9.3f}{f['gof']['chi2_ndf']:>20.3f}"
              f"{f['gof']['pvalue']:>9.3f}{f['status']:>8}   {cs}")

    lines = [f"{args.category} {binMVA or 'incl'}", what]
    plot_raw(x, h, splines, raw_gof, lines, args.year,
             os.path.join(args.plotdir, f"DYcore_raw_{tag}"), args.pdf)
    name = f"DYcore_bern{args.order}_{tag}"
    mcCoreFit.plot_fits(
        x, data, h, name,
        [(k, f["pdf"], colour(k), line_style(k),
          mcCoreFit.gof_text(f"{label(k)} #times Bern{args.order}",
                             f["gof"], f["status"]))
         for k, f in fits.items()],
        lines, args.year, os.path.join(args.plotdir, name), args.pdf)

    rec = {
        "provenance": {
            "written_utc": datetime.now(timezone.utc)
                           .isoformat(timespec="seconds"),
            "git_commit": config.git_commit(), "tag": tag,
            "window": [config.XLOW, config.XHIGH],
            "dy_only": args.dy_only, "order": args.order,
            "sources": {REFERENCE: fewz.FEWZ_FILE,
                        **{k: os.path.join(args.csv_dir, v)
                           for k, v in CSV_FILES.items()}},
        },
        "mc": {"sum_weights": h.Integral(),
               "effective_entries": h.GetEffectiveEntries()},
        "raw": raw_gof,
        f"bern{args.order}": {k: {kk: v for kk, v in f.items()
                                  if kk in
                                  ("status", "nll", "try", "params", "gof")}
                              for k, f in fits.items()},
    }
    jf = os.path.join(args.plotdir, f"DYcore_{tag}.json")
    config.write_json(jf, rec)
    print(f"wrote {jf}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat")
    ap.add_argument("-b", "--bin", nargs="+", default=["incl"],
                    help="BDT bin label(s), as given to mcCoreFit")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--csv-dir", default=DEFAULT_CSV_DIR,
                    help="folder with fewz_smooth.csv and dyturbo_smooth.csv "
                         "(default %(default)s)")
    ap.add_argument("--plotdir",
                    default=os.path.expanduser(
                        "~/public_html/HmumuFits/dy_core"))
    ap.add_argument("--shapes-only", action="store_true",
                    help="only DYcore_shapes.png, no MC")
    ap.add_argument("--order", type=int, default=3,
                    help="Bernstein order of the shape x Bern_n fit "
                         "(default %(default)s, as fewzbern3 in corePdf)")
    ap.add_argument("--all-bkg-mc", action="store_true",
                    help="compare with the total background MC instead of "
                         "the Drell-Yan MC alone")
    ap.add_argument("--tries", type=int, default=5)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--pdf", action="store_true")
    args = ap.parse_args()
    args.dy_only = not args.all_bkg_mc

    fewz.quiet_bin_integrator()
    style.setup_style()
    splines = load_predictions(args.csv_dir)
    plot_shapes(splines, os.path.join(args.plotdir, "DYcore_shapes"),
                args.pdf)
    if args.shapes_only:
        return
    rng = random.Random(args.seed)
    for b in args.bin:
        run_bin(args, b, splines, rng)


if __name__ == "__main__":
    main()
