"""
sigFitCond.py -- conditional signal fit: a double-sided Crystal Ball whose
width is set event by event from the per-event relative mass resolution.

Model
-----
    P(m, r) = P(m | r) * P(r)              r = sigma_m / m  (relative)

    P(m | r) = DSCB(m ; mean, sigma_CB(r), alphaL, nL, alphaR, nR)
    sigma_CB(r) = kappa * r * MH

    P(r)     = RooKeysPdf, from the MC distribution of r

r is a conditional observable, so P(r) cancels from the likelihood: mean,
the tails and kappa come from the conditional shape alone, and no
background resolution model is needed. P(r) is still built, to project the
model onto the mass axis for the plots (and for toys). Double-sided: the 1D
fits give alpha_lo ~ 1.35 and alpha_hi ~ 1.65, so both tails matter.

The numbers to look at
----------------------
    kappa ~ 1: the per-event error is calibrated in absolute terms (the 1D
    sigma 1.495 GeV for ggHcat 2024 and median r ~0.012 give 0.997).

    chi2/ndf of the projected model against the binned 1D DSCB fitted to
    the same events (--no-1d to skip): if the coherent wave through 121-135
    GeV does not flatten, the single width was not causing it.

Usage
-----
    python -m studies.sigFitCond -c ggHcat -y 2024 -b incl -s ggH
    python -m studies.sigFitCond -c ggHcat -y 2024 -b incl -s ggH --max-events 200000
    python -m studies.sigFitCond -c VBFcat -y Run3 -b incl -s qqH --pdf
"""

import argparse
import math
import os
from datetime import datetime, timezone

import numpy as np
import ROOT

from fitlib import config, signal, style
from fitlib import pdfDefinitions as pdefs
from fitlib.prepareFits import ROOTFILES_DIR, get_selection, get_signal_files


# ---------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------

MASSCOL = "HiggsCandCorrMass"
RELERRCOL = "HiggsCandCorrMassErr"      # relative, and paired with the above
WEIGHTCOL = "w_allSF"

# Range of r kept in the fit: wide, so it uses the 1D fit's events (the badly
# measured tail is what the conditional model handles better). r > 0 is the
# only hard limit; R_HI (~8x the median) bounds the RooRealVar and the
# kernel estimate. The fraction dropped is printed at load time.
R_LO, R_HI = 1e-4, 0.10

# narrower window used only for DRAWING the resolution distribution
R_PLOT_HI = 0.05
R_NBINS = 100

# The unbinned fit is O(N) per likelihood call and RooKeysPdf O(N) per
# evaluation, so both are capped; the 1D reference uses the same subsample.
MAX_EVENTS = 200000        # events loaded into the RooDataSet
KEYS_MAX = 30000           # events used to build the kernel estimate
KEYS_RHO = 1.0             # RooKeysPdf bandwidth scale

# kappa: fitted width / propagated per-event error, expected near 1; the
# range is wide so a gross mis-scaling shows rather than sits on a bound.
KAPPA_START, KAPPA_LO, KAPPA_HI = 1.0, 0.3, 3.0

# --offset: an intrinsic floor in quadrature, sigma_CB = sqrt((kappa*r*MH)^2
# + c^2), for a constant contribution the per-event error does not carry
# (angles, FSR, the beamspot); a significant c says the width is not
# proportional to r through the origin.
OFFSET_START, OFFSET_LO, OFFSET_HI = 0.3, 0.0, 2.0

MODES = config.MC_LIST

# ratio panel range
RATIO_Y_RANGE = (0.0, 2.0)


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------

def load_dataset(x, r, w, category, binMVA, year, sig, max_events, seed=0):
    """Unbinned, weighted RooDataSet in (m, r), through numpy."""
    try:
        files = get_signal_files(sig, category, year, ROOTFILES_DIR)
        cut = get_selection(category, binMVA or "incl")
    except (FileNotFoundError, ValueError) as e:
        raise SystemExit(str(e))
    if not files:
        raise SystemExit(f"no snapshots for {category} {sig} {year}")
    print(f"{len(files)} file(s):")
    for f in files:
        print(f"    {f}")

    df = ROOT.RDataFrame("events", files)
    cols = set(str(c) for c in df.GetColumnNames())
    for need in (MASSCOL, RELERRCOL):
        if need not in cols:
            raise SystemExit(f"input has no {need}")
    weighted = WEIGHTCOL in cols
    if not weighted:
        print(f"warning: no {WEIGHTCOL}, fitting unweighted")

    # exactly the 1D fit's selection ...
    df = (df.Filter("mc >= 10 && mc <= 15", "signal MC")
            .Filter(f"!std::isnan({MASSCOL})", "valid mass")
            .Filter(f"{MASSCOL} >= {config.XLOW} && {MASSCOL} < {config.XHIGH}",
                    "fit window"))
    if cut != "true":
        df = df.Filter(cut, "bdt bin")
    df_mass_only = df
    # ... plus the r window, which only this fit needs
    df = df.Filter(f"{RELERRCOL} > {R_LO} && {RELERRCOL} < {R_HI}",
                   "resolution window")

    take = [MASSCOL, RELERRCOL] + ([WEIGHTCOL] if weighted else [])
    arr = df.AsNumpy(columns=take)
    m_all = np.asarray(arr[MASSCOL], dtype=float)
    r_all = np.asarray(arr[RELERRCOL], dtype=float)
    w_all = (np.asarray(arr[WEIGHTCOL], dtype=float) if weighted
             else np.ones_like(m_all))

    n_tot = len(m_all)
    if n_tot == 0:
        raise SystemExit("no events survive the selection")

    # what the r window drops: the only selection difference from the 1D fit
    n_mass = df_mass_only.Count().GetValue()
    if n_mass:
        lost = n_mass - n_tot
        print(f"r window ({R_LO:g}, {R_HI:g}) keeps {n_tot} of {n_mass} "
              f"events in the mass window "
              f"({100.0 * lost / n_mass:.3f} % lost)")
        if lost and 100.0 * lost / n_mass > 0.1:
            print("  NOTE: this is the only selection difference from the "
                  "1D fit; widen R_HI to make them identical")

    # random subsample: the snapshots are ordered by era
    if n_tot > max_events:
        rng = np.random.default_rng(seed)
        idx = rng.choice(n_tot, size=max_events, replace=False)
        m_all, r_all, w_all = m_all[idx], r_all[idx], w_all[idx]
        # keep the total weight, so `norm` still means the expected yield
        w_all = w_all * (n_tot / float(max_events))
        print(f"subsampled {max_events} of {n_tot} events "
              f"(weights rescaled to preserve the yield)")

    data = build_dataset(x, r, w, m_all, r_all, w_all, category)

    print(f"loaded {data.numEntries()} entries, "
          f"sum of weights {data.sumEntries():.2f}")
    return data, m_all, r_all, w_all, files


def build_dataset(x, r, w, m_all, r_all, w_all, category):
    """RooDataSet from numpy arrays: RooDataSet.from_numpy where it works,
    else (older ROOT) a much slower row-by-row loop."""
    name = f"data_{category}"
    if hasattr(ROOT.RooDataSet, "from_numpy"):
        try:
            return ROOT.RooDataSet.from_numpy(
                {x.GetName(): m_all, r.GetName(): r_all, w.GetName(): w_all},
                ROOT.RooArgSet(x, r, w), name=name, weight_name=w.GetName())
        except Exception as exc:
            print(f"  from_numpy unavailable ({exc}); filling row by row")

    data = ROOT.RooDataSet(name, "data", ROOT.RooArgSet(x, r, w),
                           ROOT.RooFit.WeightVar(w))
    for mi, ri, wi in zip(m_all, r_all, w_all):
        x.setVal(float(mi))
        r.setVal(float(ri))
        data.add(ROOT.RooArgSet(x, r), float(wi))
    return data


def effective_entries(w_values):
    """N_eff = (sum w)^2 / sum w^2, the equivalent unweighted statistics."""
    sw = float(np.sum(w_values))
    sw2 = float(np.sum(np.square(w_values)))
    return (sw * sw / sw2) if sw2 > 0 else 0.0


def cache_path(wsdir, tag):
    return os.path.join(wsdir, f"cache_{tag}.npz")


def save_cache(wsdir, tag, m_all, r_all, w_all, files):
    os.makedirs(wsdir, exist_ok=True)
    p = cache_path(wsdir, tag)
    np.savez_compressed(p, m=m_all, r=r_all, w=w_all,
                        files=np.array(files, dtype=object))
    print(f"cached {len(m_all)} events -> {p}")


def load_cache(wsdir, tag):
    p = cache_path(wsdir, tag)
    if not os.path.isfile(p):
        return None
    d = np.load(p, allow_pickle=True)
    print(f"loaded {len(d['m'])} cached events from {p}")
    return d["m"], d["r"], d["w"], list(d["files"])


# ---------------------------------------------------------------------------
# model
# ---------------------------------------------------------------------------

def make_cond_pdf(x, r, tag, scale_unc=None, res_unc=None,
                  correlated=True, offset=False):
    """DSCB with a per-event width.

        mean        = (cb_mu + MH - MH_REF) * (1 + scale_unc * CMS_scale_m)
        sigma_CB(r) = kappa * r * MH * (1 + res_unc * CMS_res_m)

    MH, not the observable m: a width depending on m would make the
    conditional PDF's normalisation depend on m.
    """
    scale_unc = pdefs.SCALE_UNC if scale_unc is None else scale_unc
    res_unc = pdefs.RES_UNC if res_unc is None else res_unc

    nom = {
        "mu": ROOT.RooRealVar(f"cb_mu_{tag}", "cb_mu",
                              *pdefs.BOUNDS["mu"]),
        "kappa": ROOT.RooRealVar(f"cb_kappa_{tag}", "kappa",
                                 KAPPA_START, KAPPA_LO, KAPPA_HI),
        "alphaL": ROOT.RooRealVar(f"cb_alphaL_{tag}", "cb_alphaL",
                                  *pdefs.BOUNDS["alphaL"]),
        "nL": ROOT.RooRealVar(f"cb_nL_{tag}", "cb_nL", *pdefs.BOUNDS["nL"]),
        "alphaR": ROOT.RooRealVar(f"cb_alphaR_{tag}", "cb_alphaR",
                                  *pdefs.BOUNDS["alphaR"]),
        "nR": ROOT.RooRealVar(f"cb_nR_{tag}", "cb_nR", *pdefs.BOUNDS["nR"]),
    }

    mh = ROOT.RooRealVar("MH", "Higgs mass hypothesis", pdefs.MH_REF,
                         120.0, 130.0)
    mh.setConstant(True)

    nsuf = "" if correlated else f"_{tag}"
    nuis = {
        "scale": ROOT.RooRealVar(f"CMS_scale_m{nsuf}", "muon scale",
                                 0.0, -5.0, 5.0),
        "res": ROOT.RooRealVar(f"CMS_res_m{nsuf}", "muon resolution",
                               0.0, -5.0, 5.0),
    }

    mean = ROOT.RooFormulaVar(
        f"cb_mean_{tag}", "mean",
        f"(@0 + @1 - {pdefs.MH_REF})*(1 + {scale_unc}*@2)",
        ROOT.RooArgList(nom["mu"], mh, nuis["scale"]))

    if offset:
        nom["c0"] = ROOT.RooRealVar(f"cb_c0_{tag}", "c0",
                                    OFFSET_START, OFFSET_LO, OFFSET_HI)
        # sqrt((kappa*r*MH)^2 + c0^2), then the resolution nuisance
        sigma = ROOT.RooFormulaVar(
            f"cb_sigmaCond_{tag}", "sigmaCond",
            f"sqrt(@0*@0*@1*@1*@2*@2 + @3*@3)*(1 + {res_unc}*@4)",
            ROOT.RooArgList(nom["kappa"], r, mh, nom["c0"], nuis["res"]))
    else:
        # kappa * r * MH * (1 + res_unc * res)
        sigma = ROOT.RooFormulaVar(
            f"cb_sigmaCond_{tag}", "sigmaCond",
            f"@0*@1*@2*(1 + {res_unc}*@3)",
            ROOT.RooArgList(nom["kappa"], r, mh, nuis["res"]))

    pdf = ROOT.RooCrystalBall(
        f"crystal_ball_{tag}", "crystal_ball_conditional",
        x, mean, sigma, nom["alphaL"], nom["nL"], nom["alphaR"], nom["nR"])

    return pdf, {"nom": nom, "nuis": nuis, "mh": mh,
                 "func": {"mean": mean, "sigma": sigma},
                 "cfg": {"scale_unc": scale_unc, "res_unc": res_unc,
                         "correlated": correlated, "mh_ref": pdefs.MH_REF,
                         "offset": offset,
                         "model": ("conditional DSCB, sigma = "
                                   + ("sqrt((kappa*r*MH)^2 + c0^2)"
                                      if offset else "kappa*r*MH"))}}


def make_keys_pdf(r, r_values, w_values, tag, n_max=KEYS_MAX, rho=KEYS_RHO,
                  seed=0):
    """RooKeysPdf for the relative resolution, from a weighted subsample of
    at most n_max events (it sums a kernel over every event per
    evaluation). MirrorLeft: r is bounded below, and the kernel would leak
    past the boundary."""
    n = len(r_values)
    if n > n_max:
        rng = np.random.default_rng(seed)
        # weighted draw, so the subsample follows the weighted distribution
        p = np.clip(w_values, 0, None)
        p = p / p.sum() if p.sum() > 0 else None
        sel = rng.choice(n, size=n_max, replace=False, p=p)
        vals = r_values[sel]
        print(f"kernel estimate from {n_max} of {n} events "
              f"(weighted draw)")
    else:
        vals = r_values

    ds = ROOT.RooDataSet(f"rset_{tag}", "r", ROOT.RooArgSet(r))
    for v in vals:
        r.setVal(float(v))
        ds.add(ROOT.RooArgSet(r))

    keys = ROOT.RooKeysPdf(f"keys_r_{tag}", "keys_r", r, ds,
                           ROOT.RooKeysPdf.MirrorLeft, rho)
    return keys, ds


def mass_histo(m_values, w_values, name, nbins=None):
    """TH1 of the mass from the same arrays the unbinned fit uses, so the
    binned and unbinned chi2/ndf compare."""
    nbins = nbins or int((config.XHIGH - config.XLOW) * config.BINS_PER_GEV)
    h = ROOT.TH1D(name, "", nbins, config.XLOW, config.XHIGH)
    h.SetDirectory(0)
    h.Sumw2()
    for mi, wi in zip(m_values, w_values):
        h.Fill(float(mi), float(wi))
    return h


def fit_1d_reference(x1d, m_values, w_values, tag, label, plotdir, year,
                     save_pdf):
    """signal.fit_one's binned 1D fit on the same subsample (its own
    observable and tag, so the RooFit names do not clash)."""
    h = mass_histo(m_values, w_values, f"h1d_{tag}")
    out = signal.fit_one(x1d, h, f"{tag}_1d", label, plotdir,
                     freeze=False, year=year, save_pdf=save_pdf)
    if out is None:
        return None
    pdf1d, bundle, norm_var, record = out
    xs, ys, es, fs = binned_expectation(h, pdf1d, x1d, norm_var.getVal())
    return {"bins": (xs, ys, es, fs),
            "sigma": record["parameters"]["sigma"]["value"],
            "sigmaErr": record["parameters"]["sigma"]["error"],
            "mu": record["parameters"]["mu"]["value"],
            "muErr": record["parameters"]["mu"]["error"],
            "chi2_ndf": record["fit_quality"]["chi2_ndf"],
            "ok": record["fit_quality"]["ok"],
            "n_eff": record["normalization"]["effective_entries"],
            "record": record, "_keep": (bundle, pdf1d, h)}


def mismatch_metrics(data_y, data_e, fit_y):
    """The leftover mismatch:

    chi2_ndf    mean squared pull; scales with N, so compare fits on the
                same events only.
    pull_width  sqrt(<p^2>); 1 for a correct model. Same N dependence.
    frac_rms    sqrt(<(d/f - 1)^2> - <e^2/f^2>), the statistics-subtracted
                RMS of Template/Fit - 1; independent of N.
    runs_z      runs test on the pull signs: ~0 random, strongly negative
                for long same-sign stretches (coherent structure).
    acf1        lag-1 autocorrelation of the pulls, same question.
    """
    p, ratio_dev, stat_var = [], [], []
    for d, e, f in zip(data_y, data_e, fit_y):
        if e <= 0 or d <= 0 or f <= 0:
            continue
        p.append((d - f) / e)
        ratio_dev.append((d / f - 1.0) ** 2)
        stat_var.append((e / f) ** 2)
    n = len(p)
    if n < 5:
        return None

    chi2 = sum(v * v for v in p) / n
    frac = max(sum(ratio_dev) / n - sum(stat_var) / n, 0.0) ** 0.5

    signs = [1 if v > 0 else -1 for v in p]
    npos = sum(1 for sgn in signs if sgn > 0)
    nneg = n - npos
    runs = 1 + sum(1 for a, b in zip(signs, signs[1:]) if a != b)
    if npos and nneg:
        exp_runs = 1.0 + 2.0 * npos * nneg / n
        var = (2.0 * npos * nneg * (2.0 * npos * nneg - n)
               / (n * n * (n - 1.0)))
        z = (runs - exp_runs) / math.sqrt(var) if var > 0 else float("nan")
    else:
        z = float("nan")

    mean = sum(p) / n
    num = sum((p[i] - mean) * (p[i + 1] - mean) for i in range(n - 1))
    den = sum((v - mean) ** 2 for v in p)
    return {"n_bins": n, "chi2_ndf": chi2, "pull_width": chi2 ** 0.5,
            "frac_rms": frac, "runs": runs, "runs_z": z,
            "acf1": num / den if den > 0 else 0.0}


def binned_expectation(hist, pdf, x, norm):
    """(centres, contents, errors, expected) per bin, for the metrics."""
    xs, ys, es, fs = [], [], [], []
    for i, f in signal.expected_counts(hist, pdf, x, norm):
        xs.append(hist.GetBinCenter(i))
        ys.append(hist.GetBinContent(i))
        es.append(hist.GetBinError(i))
        fs.append(f)
    return xs, ys, es, fs


def plot_ratio_overlay(cond, ref1d, label, outbase, year, save_pdf):
    """Both Template/Fit curves on one panel: a flattened wave scatters
    about 1 where the 1D points still swing coherently."""
    keep = []
    frame = ROOT.TH1F("ovr_frame", ";m_{#mu#mu} [GeV];Template/Fit",
                      1, config.XLOW, config.XHIGH)
    frame.SetDirectory(0)
    frame.SetStats(0)
    frame.SetMinimum(0.80)
    frame.SetMaximum(1.20)
    style.style_axes(frame)

    c = style.canvas("c_ratio_overlay", ticks=True)
    frame.Draw()

    leg = style.legend(style.PAD_LEFT_MARGIN + 0.04, 0.72,
                       style.PAD_LEFT_MARGIN + 0.46, 0.86, 0.028)

    for (xs, ys, es, fs), col, name in (
            (cond, style.fit_color(), "conditional"),
            (ref1d, ROOT.kAzure + 2, "binned 1D")):
        g = ROOT.TGraphErrors()
        k = 0
        for xv, d, e, f in zip(xs, ys, es, fs):
            if e <= 0 or d <= 0 or f <= 0:
                continue
            g.SetPoint(k, xv, d / f)
            g.SetPointError(k, 0.0, e / f)
            k += 1
        g.SetMarkerStyle(style.DATA_MARKER_STYLE)
        g.SetMarkerSize(style.DATA_MARKER_SIZE)
        g.SetMarkerColor(col)
        g.SetLineColor(col)
        g.Draw("P SAME")
        leg.AddEntry(g, name, "p")
        keep.append(g)

    one = ROOT.TLine(config.XLOW, 1.0, config.XHIGH, 1.0)
    one.SetLineColor(ROOT.kBlack)
    one.SetLineWidth(2)
    one.Draw("same")
    leg.Draw()
    keep += [frame, leg, one, style.cms_label(c, year)]
    keep.append(style.text_lines(style.header_lines(label),
                                 style.PAD_LEFT_MARGIN + 0.04, 0.88))
    style.save(c, f"{outbase}_ratio_overlay", save_pdf)
    del c


# ---------------------------------------------------------------------------
# plots
# ---------------------------------------------------------------------------

def plot_mass_projection(x, r, data, pdf, nom, label, outbase, year,
                         save_pdf, n_eff=0.0, nbins=None):
    """Mass projection of the conditional model, with ratio and pull.

    The curve is the model averaged over the observed r (ProjWData), the
    conditional model's marginal mass prediction. The ratio uses the
    RooPlot's own histogram and RooCurve::average over each bin.
    """
    nbins = nbins or int((config.XHIGH - config.XLOW) * config.BINS_PER_GEV)
    x.setBins(nbins)

    frame = x.frame(ROOT.RooFit.Title(""))
    data.plotOn(frame, ROOT.RooFit.Name("dat"),
                ROOT.RooFit.MarkerStyle(style.DATA_MARKER_STYLE),
                ROOT.RooFit.MarkerSize(style.DATA_MARKER_SIZE),
                ROOT.RooFit.MarkerColor(ROOT.kBlack),
                ROOT.RooFit.LineColor(ROOT.kBlack),
                ROOT.RooFit.DataError(ROOT.RooAbsData.SumW2))
    pdf.plotOn(frame, ROOT.RooFit.Name("fit"),
               ROOT.RooFit.ProjWData(ROOT.RooArgSet(r), data),
               ROOT.RooFit.LineColor(style.fit_color()),
               ROOT.RooFit.LineWidth(2))

    n_float = sum(0 if v.isConstant() else 1 for v in nom.values())
    chi2_ndf = frame.chiSquare("fit", "dat", n_float)

    h = frame.getHist("dat")
    curve = frame.getCurve("fit")
    bw = (config.XHIGH - config.XLOW) / nbins

    ratio = ROOT.TH1D(f"ratio_{outbase.split('/')[-1]}", "",
                      nbins, config.XLOW, config.XHIGH)
    ratio.SetDirectory(0)
    # GetPointX/Y: GetPoint(i, x&, y&) needs ctypes in PyROOT
    bin_x, bin_y, bin_e, bin_f = [], [], [], []
    for i in range(h.GetN()):
        xv = h.GetPointX(i)
        yv = h.GetPointY(i)
        ey = h.GetErrorY(i)
        f = curve.average(xv - 0.5 * bw, xv + 0.5 * bw)
        bin_x.append(xv)
        bin_y.append(yv)
        bin_e.append(ey)
        bin_f.append(f)
        b = ratio.FindBin(xv)
        if yv <= 0 or f <= 0:
            ratio.SetBinContent(b, -999.0)
            ratio.SetBinError(b, 0.0)
            continue
        ratio.SetBinContent(b, yv / f)
        ratio.SetBinError(b, ey / f)

    style._style_lower_marker(ratio, line_width=False)
    ratio.GetYaxis().SetRangeUser(*RATIO_Y_RANGE)
    ratio.SetTitle(";m_{#mu#mu} [GeV];Template/Fit")
    style._style_ratio_axis(ratio.GetXaxis(), style.RATIO_X_TITLE_OFFSET)
    style._style_ratio_axis(ratio.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)

    pull_frame = signal.pull_frame_of(x, frame, ndiv=None, line_width=False)

    frame.SetTitle(f";;Events / {bw:.2f} GeV")
    style._style_ratio_axis(frame.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    frame.GetXaxis().SetLabelSize(0)
    frame.GetXaxis().SetTitleSize(0)
    frame.SetMaximum(1.1 * frame.GetMaximum()) # headroom

    signal._draw_panels(
        frame, ((ratio, "pe"), (pull_frame, "")), "c_cond", outbase, save_pdf,
        lambda pad: (
            _annotate(nom, chi2_ndf, data.sumEntries(), data.numEntries(),
                      n_eff, label),
            style.cms_label(pad, year),
            signal.fit_legend(frame,
                              model="DSCB model (#sigma = #kappa r M_{H})")),
        guide_width=False)
    return chi2_ndf, (bin_x, bin_y, bin_e, bin_f)


COND_LABELS = {"kappa": ("#kappa", ""), "c0": ("c_{0}", "GeV"),
               "mu": ("#mu", "GeV"),
               "alphaL": ("#alpha_{lo}", ""), "nL": ("n_{lo}", ""),
               "alphaR": ("#alpha_{high}", ""), "nR": ("n_{high}", "")}


def _annotate(nom, chi2_ndf, yield_, n_mc, n_eff, label):
    """Parameter block, kappa first. yield: the sum of weights (not fitted:
    the fit is not extended); N_MC: raw events; N_eff: (sum w)^2/sum w^2."""
    order = ["kappa"] + (["c0"] if "c0" in nom else []) + \
            ["mu", "alphaL", "nL", "alphaR", "nR"]
    return signal.param_block(nom, chi2_ndf, label,
                              [f"yield = {yield_:.1f}",
                               f"N_{{MC}} = {n_mc:.0f}",
                               f"N_{{eff}} = {n_eff:.0f}"],
                              order, COND_LABELS, y=0.86)


def plot_resolution(r, r_values, w_values, keys, label, outbase, year,
                    save_pdf, n_curve=400):
    """Validation of the kernel estimate: the weighted MC density of r
    (points) and the RooKeysPdf (line).

    The histogram is normalised over r's full range, as the pdf, and only
    the axis zoomed; the kernel is drawn as a TGraph (a RooPlot cannot be
    overlaid on a TH1).
    """
    nb = 2 * R_NBINS
    h = ROOT.TH1D("h_r", "", nb, R_LO, R_HI)     # FULL range, as the pdf
    h.SetDirectory(0)
    for v, w in zip(r_values, w_values):
        h.Fill(float(v), float(w))
    if h.Integral() > 0:
        h.Scale(1.0 / h.Integral() / h.GetBinWidth(1))   # -> density

    style._style_lower_marker(h, line_width=False)
    h.SetTitle(";#sigma_{m}/m;probability density")
    style.style_axes(h)
    h.GetXaxis().SetRangeUser(R_LO, R_PLOT_HI)   # zoom, do not renormalise

    # the kernel, evaluated point by point
    nset = ROOT.RooArgSet(r)
    saved = r.getVal()
    g = ROOT.TGraph(n_curve)
    step = (R_PLOT_HI - R_LO) / (n_curve - 1)
    ymax = h.GetMaximum()
    for i in range(n_curve):
        v = R_LO + i * step
        r.setVal(v)
        y = keys.getVal(nset)
        g.SetPoint(i, v, y)
        ymax = max(ymax, y)
    r.setVal(saved)
    g.SetLineColor(style.fit_color())
    g.SetLineWidth(3)

    h.SetMaximum(1.35 * ymax)

    c = style.canvas("c_res", ticks=True)
    h.Draw("pe")
    g.Draw("L SAME")

    leg = style.legend(1.0 - style.PAD_RIGHT_MARGIN - 0.42, 0.68,
                       1.0 - style.PAD_RIGHT_MARGIN - 0.03, 0.80, 0.028)
    leg.AddEntry(h, "MC (weighted)", "pe")
    leg.AddEntry(g, "RooKeysPdf (MirrorLeft)", "l")
    leg.Draw()

    med = float(np.median(r_values))
    latex = style.text_lines(style.header_lines(label)
                             + [f"median = {med:.5f}"],
                             style.PAD_LEFT_MARGIN + 0.05, 0.85)
    style.save(c, f"{outbase}_resolution", save_pdf)

    # how well does the kernel actually describe the points?
    dev = []
    for i in range(1, h.GetNbinsX() + 1):
        xv = h.GetBinCenter(i)
        if xv > R_PLOT_HI or h.GetBinContent(i) <= 0:
            continue
        r.setVal(xv)
        y = keys.getVal(nset)
        if y > 0:
            dev.append(h.GetBinContent(i) / y - 1.0)
    r.setVal(saved)
    if dev:
        rms = (sum(d * d for d in dev) / len(dev)) ** 0.5
        print(f"  kernel vs MC: RMS of (MC/kernel - 1) = {rms:.2%} "
              f"over {len(dev)} bins")

    del c, leg, g
    return h


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat",
                    choices=sorted(MODES))
    ap.add_argument("-b", "--bin", default="incl")
    ap.add_argument("-s", "--sig", default=None,
                    help="production mode; default = the first for the "
                         "category")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--max-events", type=int, default=MAX_EVENTS,
                    help=f"cap on the unbinned dataset (default "
                         f"{MAX_EVENTS}). An unbinned conditional fit is "
                         f"O(N) per likelihood call, so full statistics is "
                         f"impractical -- but the 1D reference runs on the "
                         f"same subsample, so the comparison stays fair")
    ap.add_argument("--keys-max", type=int, default=KEYS_MAX,
                    help=f"cap on the kernel estimate (default {KEYS_MAX}); "
                         f"RooKeysPdf is O(N) per evaluation")
    ap.add_argument("--keys-rho", type=float, default=KEYS_RHO,
                    help="RooKeysPdf bandwidth scale (default 1.0)")
    ap.add_argument("--offset", action="store_true",
                   help="add an intrinsic floor in quadrature, "
                        "sigma = sqrt((kappa*r*MH)^2 + c0^2). Tests "
                        "whether the width really is proportional to the "
                        "per-event error through the origin.")
    ap.add_argument("--resume", action="store_true",
                   help="reuse the cached events and the fitted parameters "
                        "from a previous run of the same tag, and skip "
                        "both the RDataFrame pass and the fit. For "
                        "iterating on the plots.")
    ap.add_argument("--refit", action="store_true",
                   help="with --resume, reuse the cached events but fit "
                        "again")
    ap.add_argument("--no-cache", action="store_true",
                   help="do not write the event cache")
    ap.add_argument("--no-1d", action="store_true",
                    help="skip the binned 1D reference fit. It runs on the "
                         "SAME subsample, which is the point: it makes "
                         "chi2/ndf comparable without either fit needing "
                         "full statistics")
    ap.add_argument("--no-keys", action="store_true",
                    help="skip the kernel estimate; the conditional fit "
                         "does not need it, only the plots and toys do")
    ap.add_argument("--free-nuis", action="store_true",
                    help="leave the scale/resolution nuisances floating "
                         "(they are degenerate with mu and kappa -- for "
                         "debugging only)")
    ap.add_argument("--wsdir", default="WS_COND")
    ap.add_argument("--plotdir",
                    default=os.path.expanduser(
                        "~/public_html/HmumuFits/signal_fits_cond"))
    ap.add_argument("--pdf", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    style.setup_style()
    sig = args.sig or MODES[args.category][0]
    tag = f"{args.category}_{args.bin}_{args.year}_{sig}"
    label = f"{args.category} {args.bin} {sig}"

    print(f"category : {args.category}"
          f"\nbin      : {args.bin}"
          f"\nyear     : {args.year}"
          f"\nsample   : {sig}"
          f"\nmass     : {MASSCOL}"
          f"\nrel. err : {RELERRCOL}  in ({R_LO}, {R_HI})"
          f"\nmodel    : DSCB, sigma_CB = kappa * r * MH")

    # ---- observables --------------------------------------------------
    x = ROOT.RooRealVar(f"mh{args.category}", "m_{#mu#mu}",
                        config.XLOW, config.XHIGH)
    x.setRange("full", config.XLOW, config.XHIGH)
    r = ROOT.RooRealVar("massRelErr", "#sigma_{m}/m", R_LO, R_HI)
    w = ROOT.RooRealVar("wgt", "weight", 1.0, -1e9, 1e9)

    cached = load_cache(args.wsdir, tag) if args.resume else None
    if cached is not None:
        m_all, r_all, w_all, files = cached
        data = build_dataset(x, r, w, m_all, r_all, w_all, args.category)
        print(f"rebuilt dataset: {data.numEntries()} entries, "
              f"sum of weights {data.sumEntries():.2f}")
    else:
        data, m_all, r_all, w_all, files = load_dataset(
            x, r, w, args.category, args.bin, args.year, sig,
            args.max_events, args.seed)
        if not args.no_cache:
            save_cache(args.wsdir, tag, m_all, r_all, w_all, files)

    n_eff = effective_entries(w_all)
    print(f"  N_MC  (raw events fitted) = {len(m_all)}")
    print(f"  N_eff (statistical power) = {n_eff:.0f}")
    print(f"  yield (sum of weights)    = {data.sumEntries():.2f}"
          "   <- expected signal events, not a fitted quantity")

    # ---- model ---------------------------------------------------------
    pdf, bundle = make_cond_pdf(x, r, tag, offset=args.offset)
    nom, nuis = bundle["nom"], bundle["nuis"]

    # the nuisances are degenerate with mu and kappa: pinned for the MC fit,
    # released afterwards
    for v in nuis.values():
        v.setVal(0.0)
        v.setConstant(not args.free_nuis)

    fitopts = [
        ROOT.RooFit.Minimizer("Minuit2"),
        ROOT.RooFit.Strategy(2),
        ROOT.RooFit.Save(True),
        ROOT.RooFit.Range("full"),
        # r is CONDITIONAL: P(r) cancels and never enters the likelihood
        ROOT.RooFit.ConditionalObservables(ROOT.RooArgSet(r)),
        # errors of a weighted UNBINNED fit
        ROOT.RooFit.AsymptoticError(True),
        ROOT.RooFit.PrintLevel(-1),
    ]
    jf = os.path.join(args.wsdir, f"SignalCond_{tag}_params.json")
    prev = None
    if args.resume and not args.refit and os.path.isfile(jf):
        prev = config.read_json(jf)

    # a cached fit is only valid for the same model (offset, parameters)
    if prev:
        stored_offset = prev.get("shape_model", {}).get("offset", False)
        stored_pars = set(prev.get("parameters", {}))
        wanted_pars = set(nom)
        if stored_offset != bool(args.offset) or stored_pars != wanted_pars:
            print(f"\ncached fit in {jf} is for a different model "
                  f"(offset={stored_offset}, parameters={sorted(stored_pars)});"
                  f"\nrefitting instead of restoring it")
            prev = None

    if prev:
        print(f"\nrestoring the fit from {jf} (no refit)")
        for k, v in nom.items():
            if k in prev["parameters"]:
                v.setVal(prev["parameters"][k]["value"])
                v.setError(prev["parameters"][k]["error"])
        q = prev["fit_quality"]
        status, cov, edm = q["status"], q["cov_qual"], q["edm"]
        parked, ok = q["params_at_bound"], q["ok"]
    else:
        print("\nfitting (conditional on r)...")
        pdf.fitTo(data, *fitopts)
        result = pdf.fitTo(data, *fitopts)
        status, cov, edm = result.status(), result.covQual(), result.edm()
        parked = [k for k, v in nom.items()
                  if not v.isConstant() and signal.near_bound(v)]
        ok = status == 0 and cov == 3 and not parked

    print(f"\n  kappa  = {nom['kappa'].getVal():7.4f} "
          f"+/- {nom['kappa'].getError():.4f}"
          "      <-- expect ~1 if the per-event error is calibrated")
    print(f"  mu     = {nom['mu'].getVal():7.3f} "
          f"+/- {nom['mu'].getError():.3f}")
    if "c0" in nom:
        c0, c0e = nom["c0"].getVal(), nom["c0"].getError()
        signif = f"{c0 / c0e:.1f} sigma from zero" if c0e > 0 else "no error"
        print(f"  c0     = {c0:7.4f} +/- {c0e:.4f} GeV      <-- {signif}")
    for k in ("alphaL", "nL", "alphaR", "nR"):
        print(f"  {k:6s} = {nom[k].getVal():7.3f} "
              f"+/- {nom[k].getError():.3f}")
    print(f"  status={status} covQual={cov} edm={edm:.2e}"
          + ("" if ok else "   <-- CHECK THIS FIT"))
    if parked:
        print(f"  !! at bound: {', '.join(parked)}")

    # ---- save the fit now, before anything that can fail ---------------
    # (chi2_ndf and the 1D reference are filled in afterwards)
    os.makedirs(args.wsdir, exist_ok=True)
    record = {
        "provenance": {
            "written_utc": datetime.now(timezone.utc)
                           .isoformat(timespec="seconds"),
            "git_commit": config.git_commit(),
            "category": args.category, "bin": args.bin,
            "year": args.year, "sig": sig, "files": files,
            "mass_column": MASSCOL, "relerr_column": RELERRCOL,
            "r_range": [R_LO, R_HI],
            "n_entries": data.numEntries(),
            "max_events": args.max_events,
            "keys_max": args.keys_max, "keys_rho": args.keys_rho,
            "conditional": True,
        },
        "shape_model": bundle["cfg"],
        "parameters": {k: {"value": v.getVal(), "error": v.getError(),
                           "min": v.getMin(), "max": v.getMax(),
                           "at_bound": signal.near_bound(v)}
                       for k, v in nom.items()},
        "normalization": {"sum_weights": data.sumEntries(),
                          "n_mc": data.numEntries(),
                          "n_eff": n_eff,
                          "note": ("sum_weights is the expected signal "
                                   "yield; this fit is not extended, so "
                                   "it is not a fitted quantity")},
        "fit_quality": {"chi2_ndf": None, "status": status,
                        "cov_qual": cov, "edm": edm,
                        "params_at_bound": parked, "ok": ok},
        "reference_1d": None,
    }
    config.write_json(jf, record)
    print(f"saved the fit to {jf} (chi2 and the 1D reference follow)")

    # ---- resolution kernel --------------------------------------------
    keys = None
    if not args.no_keys:
        print()
        keys, _ = make_keys_pdf(r, r_all, w_all, tag,
                                   args.keys_max, args.keys_rho, args.seed)

    # ---- plots ---------------------------------------------------------
    plotdir = os.path.join(args.plotdir, args.category)
    outbase = os.path.join(plotdir, f"cond_{tag}")
    chi2_ndf, cond_bins = plot_mass_projection(
        x, r, data, pdf, nom, label, outbase, args.year, args.pdf,
        n_eff=n_eff)
    print(f"\n  chi2/ndf (projected) = {chi2_ndf:.3f}"
          "     <-- compare with the 1D DSCB on the same sample")
    if keys is not None:
        plot_resolution(r, r_all, w_all, keys, label, outbase, args.year,
                        args.pdf)

    # ---- the binned 1D reference, on the same events -------------------
    ref = None
    if not args.no_1d:
        print("\n--- binned 1D reference (same subsample) ---")
        x1d = ROOT.RooRealVar(f"mh{args.category}_1d", "m_{#mu#mu}",
                              config.XLOW, config.XHIGH)
        x1d.setRange("full", config.XLOW, config.XHIGH)
        ref = fit_1d_reference(x1d, m_all, w_all, tag, label, plotdir,
                               args.year, args.pdf)

    if ref:
        # the conditional width of the typical (median r) event
        kap = nom["kappa"].getVal()
        r_med = float(np.median(r_all))
        sig_eff = kap * r_med * pdefs.MH_REF
        if "c0" in nom:
            sig_eff = (sig_eff ** 2 + nom["c0"].getVal() ** 2) ** 0.5
        print("\n" + "=" * 62)
        print(f"{'':<22}{'conditional':>18}{'binned 1D':>18}")
        print("-" * 62)
        print(f"{'N_MC (raw)':<22}{data.numEntries():>18d}"
              f"{data.numEntries():>18d}")
        print(f"{'N_eff':<22}{n_eff:>18.0f}{ref['n_eff']:>18.0f}")
        print(f"{'yield (sum w)':<22}{data.sumEntries():>18.2f}"
              f"{data.sumEntries():>18.2f}")
        print(f"{'mu [GeV]':<22}{nom['mu'].getVal():>18.4f}"
              f"{ref['mu']:>18.4f}")
        print(f"{'width [GeV]':<22}{sig_eff:>18.4f}{ref['sigma']:>18.4f}")
        print(f"{'chi2/ndf':<22}{chi2_ndf:>18.3f}"
              f"{ref['chi2_ndf']:>18.3f}")
        print("=" * 62)
        print(f"conditional width = kappa * median(r) * MH "
              f"= {kap:.4f} * {r_med:.5f} * {pdefs.MH_REF:g}")
        mc_ = mismatch_metrics(cond_bins[1], cond_bins[2], cond_bins[3])
        m1_ = mismatch_metrics(ref["bins"][1], ref["bins"][2],
                               ref["bins"][3])
        if mc_ and m1_:
            print()
            print(f"{'bins used':<22}{mc_['n_bins']:>18d}"
                  f"{m1_['n_bins']:>18d}")
            print(f"{'pull width':<22}{mc_['pull_width']:>18.3f}"
                  f"{m1_['pull_width']:>18.3f}")
            print(f"{'frac RMS of T/F':<22}{mc_['frac_rms']:>17.2%}"
                  f"{m1_['frac_rms']:>18.2%}")
            print(f"{'runs test z':<22}{mc_['runs_z']:>+18.1f}"
                  f"{m1_['runs_z']:>+18.1f}")
            print(f"{'lag-1 acf':<22}{mc_['acf1']:>+18.3f}"
                  f"{m1_['acf1']:>+18.3f}")
            print("=" * 62)
            print("frac RMS is statistics-independent: it is the honest "
                  "'how wrong is\nthe shape' number. runs z and the "
                  "autocorrelation say whether what\nis left is "
                  "STRUCTURED (both far from 0) or just noise (both ~0).")

            better_frac = mc_["frac_rms"] < m1_["frac_rms"]
            flatter = abs(mc_["runs_z"]) < abs(m1_["runs_z"])
            print(f"\n  shape mismatch     : "
                  f"{'smaller' if better_frac else 'LARGER'} "
                  f"({mc_['frac_rms']:.2%} vs {m1_['frac_rms']:.2%})")
            print(f"  coherent structure : "
                  f"{'weaker' if flatter else 'NOT weaker'} "
                  f"(|z| {abs(mc_['runs_z']):.1f} vs "
                  f"{abs(m1_['runs_z']):.1f})")

        plot_ratio_overlay(cond_bins, ref["bins"], label, outbase,
                           args.year, args.pdf)

    # ---- freeze and write ----------------------------------------------
    norm = data.sumEntries()
    for v in nom.values():
        v.setConstant(True)
    for v in nuis.values():
        v.setConstant(False)
    norm_var = ROOT.RooRealVar(f"{pdf.GetName()}_norm",
                               f"{pdf.GetName()}_norm", norm)
    norm_var.setConstant(True)

    ws = ROOT.RooWorkspace("w", "workspace")
    getattr(ws, "import")(pdf)
    getattr(ws, "import")(norm_var)
    if keys is not None:
        getattr(ws, "import")(keys)
    wsfile = os.path.join(args.wsdir, f"SignalCond_{tag}_workspace.root")
    ws.writeToFile(wsfile)

    record["fit_quality"]["chi2_ndf"] = chi2_ndf
    record["normalization"]["sum_weights"] = norm
    record["metrics"] = {
        "conditional": mismatch_metrics(cond_bins[1], cond_bins[2],
                                        cond_bins[3]),
        "binned_1d": (mismatch_metrics(ref["bins"][1], ref["bins"][2],
                                       ref["bins"][3]) if ref else None),
    }
    record["reference_1d"] = ({"mu": ref["mu"], "sigma": ref["sigma"],
                               "chi2_ndf": ref["chi2_ndf"],
                               "ok": ref["ok"], "n_eff": ref["n_eff"]}
                              if ref else None)
    config.write_json(jf, record)

    print(f"\nwrote {wsfile}")
    print(f"wrote {jf}")
    print(f"plots {outbase}_{{ratio,pull,resolution}}.png")
    observables = {x.GetName(), r.GetName()}
    floating = [v.GetName() for v in ws.allVars()
                if not v.isConstant() and v.GetName() not in observables]
    print(f"floating in workspace: {floating or '(none)'}")
    if not ok:
        print("WARNING: this fit is flagged, check the plots")


if __name__ == "__main__":
    main()
