"""
signal.py -- the signal shape fit: the model, one fit of one histogram
(fit_one) and its ratio / pull plots (plot_fit).

The style and the fit window come from style.py and config.py, looked up as
module attributes at call time. Study hooks: sigFitDCBG assigns
signal.make_signal_pdf, signal.PARAM_ORDER and signal.PARAM_LABEL;
fitMVABins assigns style.header_lines.
"""

import os

import ROOT

from . import config, style
from . import pdfDefinitions as pdefs

def make_signal_pdf(x, tag, scale_unc=pdefs.SCALE_UNC, res_unc=pdefs.RES_UNC,
                    correlated=True):
    """The DSCB with MH hypothesis + scale/resolution nuisances, from
    pdfDefinitions.create_signal_pdf (the model makeWorkspaces.py rebuilds
    in the Combine container). A hook: fit_shape looks it up here at call
    time. Returns (pdf, bundle).
    """
    return pdefs.create_signal_pdf(x, tag, scale_unc=scale_unc,
                                   res_unc=res_unc, correlated=correlated)


def near_bound(var, tol=0.01):
    """True if a floating parameter ended up parked on a limit."""
    lo, hi = var.getMin(), var.getMax()
    if hi <= lo:
        return False
    frac = (var.getVal() - lo) / (hi - lo)
    return frac < tol or frac > (1.0 - tol)


PARAM_ORDER = ("mu", "sigma", "alphaL", "nL", "alphaR", "nR")
PARAM_LABEL = {
    "mu":     ("#mu",            "GeV"),
    "sigma":  ("#sigma",         "GeV"),
    "alphaL": ("#alpha_{lo}",    ""),
    "nL":     ("n_{lo}",         ""),
    "alphaR": ("#alpha_{high}",  ""),
    "nR":     ("n_{high}",       ""),
}


def fmt_with_unc(label, val, unc, unit=""):
    """value +/- uncertainty with precision matched to the uncertainty."""
    if unc < 0.025:
        s = f"{label} = {val:.3f} #pm {unc:.3f}"
    elif unc < 0.250:
        s = f"{label} = {val:.2f} #pm {unc:.2f}"
    elif unc < 2.500:
        s = f"{label} = {val:.1f} #pm {unc:.1f}"
    else:
        s = f"{label} = {val:.0f} #pm {unc:.0f}"
    return s + (f" {unit}" if unit else "")


def expected_counts(hist, pdf, x, norm, lo=config.XLOW, hi=config.XHIGH):
    """[(bin, expected count)] for the bins strictly inside [lo, hi): norm *
    the normalised density at the bin centre * the bin width. x is restored.
    """
    b_lo, b_hi = range_bins(hist, lo, hi)
    nset = ROOT.RooArgSet(x)
    saved = x.getVal()
    out = []
    for i in range(b_lo, b_hi + 1):
        x.setVal(hist.GetBinCenter(i))
        out.append((i, norm * pdf.getVal(nset) * hist.GetBinWidth(i)))
    x.setVal(saved)
    return out


def _make_ratio(hist, pdf, x, norm):
    """Template/Fit per bin, inside the fit window."""
    b_lo, b_hi = range_bins(hist)
    ratio = ROOT.TH1D(f"ratio_{hist.GetName()}", "",
                      b_hi - b_lo + 1,
                      hist.GetBinLowEdge(b_lo),
                      hist.GetBinLowEdge(b_hi) + hist.GetBinWidth(b_hi))
    ratio.SetDirectory(0)
    for i, expected in expected_counts(hist, pdf, x, norm):
        j = i - b_lo + 1
        content = hist.GetBinContent(i)
        # Empty data bin set to off-scale so nothing is drawn.
        if content <= 0 or expected <= 0:
            ratio.SetBinContent(j, -999.0)
            ratio.SetBinError(j, 0.0)
            continue
        ratio.SetBinContent(j, content / expected)
        ratio.SetBinError(j, hist.GetBinError(i) / expected)
    return ratio


def param_block(nom, chi2_ndf, label, head, keys, labels, y=0.85):
    """Header lines (style.header_lines(label)) on the left; on the right the
    `head` lines, then each nom[k] for k in keys with labels[k] = (label,
    unit), flagged at a bound, then chi2/ndf. Returns the TLatex, for the
    caller to keep alive until the canvas is written."""
    latex = ROOT.TLatex()
    latex.SetNDC()
    latex.SetTextFont(42)
    latex.SetTextSize(style.ANN_TEXT_SIZE)

    left = style.PAD_LEFT_MARGIN + 0.05
    y0, dy = 0.85, style.LINE_SPACING * style.ANN_TEXT_SIZE
    for i, line in enumerate(style.header_lines(label)):
        latex.DrawLatex(left, y0 - i * dy, line)

    latex.SetTextSize(style.PARAM_TEXT_SIZE)
    latex.SetTextAlign(12)
    right = 1.0 - style.PAD_RIGHT_MARGIN - 0.36
    lines = list(head)
    for k in keys:
        v = nom[k]
        lab, unit = labels[k]
        txt = fmt_with_unc(lab, v.getVal(), v.getError(), unit)
        if near_bound(v):
            txt += " #color[2]{(bound)}"
        lines.append(txt)
    lines.append(f"#chi^{{2}}/ndf = {chi2_ndf:.2f}")
    pdy = style.LINE_SPACING * style.PARAM_TEXT_SIZE
    for i, line in enumerate(lines):
        latex.DrawLatex(right, y - i * pdy, line)
    return latex


def _annotate(nom, chi2_ndf, norm, n_eff, label):
    """Category / yield / fitted-parameter block on the upper pad."""
    return param_block(nom, chi2_ndf, label,
                       [f"yield = {norm:.1f}", f"N_{{eff}} = {n_eff:.0f}"],
                       PARAM_ORDER, PARAM_LABEL)


def fit_legend(frame, x1=None, y1=None, x2=None, y2=None,
               model="DSCB model", data="Simulation"):
    """Legend for a mass-fit panel: the points, then the curve, taken off
    the RooPlot by their plotOn names ("dat", "fit")."""
    x1 = style.PAD_LEFT_MARGIN + 0.03 if x1 is None else x1
    x2 = style.PAD_LEFT_MARGIN + 0.25 if x2 is None else x2
    y2 = 0.65 if y2 is None else y2
    y1 = 0.5 if y1 is None else y1

    leg = style.legend(x1, y1, x2, y2, 0.034)
    d = frame.findObject("dat")
    f = frame.findObject("fit")
    if d:
        leg.AddEntry(d, data, "pe")
    if f:
        leg.AddEntry(f, model, "l")
    leg.Draw()
    return leg


def pull_frame_of(x, frame, ndiv=409, line_width=True):
    """RooPlot of the "dat" vs "fit" pulls of frame, for the lower pad.

    An empty data bin has zero error and an undefined pull, which RooFit
    sets to 0: those points are removed."""
    pull_frame = x.frame(ROOT.RooFit.Title(""))
    pull_hist = frame.pullHist("dat", "fit")
    for _i in range(pull_hist.GetN() - 1, -1, -1):
        if (pull_hist.GetErrorYhigh(_i) <= 0.0
                and pull_hist.GetErrorYlow(_i) <= 0.0):
            pull_hist.RemovePoint(_i)
    style._style_lower_marker(pull_hist, line_width)
    pull_frame.addPlotable(pull_hist, "P")
    pull_frame.SetMinimum(-6.0)
    pull_frame.SetMaximum(6.0)
    pull_frame.GetYaxis().SetTitle("#frac{Template#minusFit}{#deltaTemplate}")
    pull_frame.GetXaxis().SetTitle("m_{#mu#mu} [GeV]")
    if ndiv is not None:
        pull_frame.GetYaxis().SetNdivisions(ndiv)
    style._style_ratio_axis(pull_frame.GetXaxis(), style.RATIO_X_TITLE_OFFSET)
    style._style_ratio_axis(pull_frame.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    return pull_frame


def _draw_panels(frame, lowers, name, outbase, save_pdf, upper,
                 guide_width=True):
    """<outbase>_ratio and <outbase>_pull: frame on the upper pad with
    upper(pad) drawn over it, and lowers = ((ratio, opt), (pull, opt)) below
    with a line at 1 (0) and the style.RATIO_GUIDES (PULL_GUIDES)."""
    os.makedirs(os.path.dirname(outbase), exist_ok=True)
    for kind, (lower, draw), central, guides in zip(
            ("ratio", "pull"), lowers, (1.0, 0.0),
            (style.RATIO_GUIDES, style.PULL_GUIDES)):
        canvas, outer, pad1, pad2 = style.make_canvas_pads(f"{name}_{kind}")
        pad1.cd()
        frame.Draw()
        keep = upper(pad1)

        pad2.cd()
        lower.Draw(draw)
        lines = [ROOT.TLine(config.XLOW, v, config.XHIGH, v)
                 for v in (central,) + tuple(guides)]
        lines[0].SetLineColor(style.fit_color())
        lines[0].SetLineWidth(2)
        for ln in lines[1:]:
            ln.SetLineColor(11)
            if guide_width:
                ln.SetLineWidth(1)
            ln.SetLineStyle(ROOT.kDashed)
        for ln in lines:
            ln.Draw("same")

        canvas.Update()
        canvas.SaveAs(f"{outbase}_{kind}.png")
        if save_pdf:
            canvas.SaveAs(f"{outbase}_{kind}.pdf")
        del keep, lines, pad1, pad2, outer, canvas


def plot_fit(x, data, pdf, nom, hist, label, outbase, n_float, norm, n_eff,
             year=None, save_pdf=False, scale=1.0):
    """Write two 2-panel canvases and return chi2/ndf.

    <outbase>_ratio.pdf/.png   fit + Template/Fit
    <outbase>_pull.pdf/.png    fit + pull

    scale: the full-year yield over the MC integral. When it is not 1 the
    template is drawn scaled by it and labelled with the data luminosity,
    so the plot shows the yield the workspace carries; the pulls, ratio and
    chi2 do not change under a constant scale.
    """
    if scale != 1.0:
        hist = hist.Clone(f"{hist.GetName()}_full_year")
        hist.SetDirectory(0)
        hist.Scale(scale)
        data = ROOT.RooDataHist(f"{data.GetName()}_full_year", "data",
                                ROOT.RooArgList(x), hist)
        norm *= scale
    frame = x.frame(ROOT.RooFit.Title(""))
    data.plotOn(frame, ROOT.RooFit.Name("dat"),
                ROOT.RooFit.MarkerStyle(style.DATA_MARKER_STYLE),
                ROOT.RooFit.MarkerSize(style.DATA_MARKER_SIZE),
                ROOT.RooFit.MarkerColor(ROOT.kBlack),
                ROOT.RooFit.LineColor(ROOT.kBlack),
                ROOT.RooFit.LineWidth(style.DATA_LINE_WIDTH),
                ROOT.RooFit.DataError(ROOT.RooAbsData.SumW2))
    pdf.plotOn(frame, ROOT.RooFit.Name("fit"),
               ROOT.RooFit.LineColor(style.fit_color()),
               ROOT.RooFit.LineWidth(2))

    chi2_ndf = frame.chiSquare("fit", "dat", n_float)

    frame.SetTitle(f";;Events / {hist.GetBinWidth(1):.2f} GeV")
    # Absolute fonts on both pads, with the same y title offset.
    style._style_ratio_axis(frame.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    frame.GetXaxis().SetLabelSize(0)      # shared axis: labels on lower pad
    frame.GetXaxis().SetTitleSize(0)
    frame.SetMaximum(1.1 * frame.GetMaximum())   # headroom

    ratio = _make_ratio(hist, pdf, x, norm)
    style._style_lower_marker(ratio)
    ratio.GetYaxis().SetTitle("Template/Fit")
    ratio.GetXaxis().SetTitle("m_{#mu#mu} [GeV]")
    ratio.GetYaxis().SetRangeUser(0.0, 2.0)
    ratio.GetYaxis().SetNdivisions(505)
    style._style_ratio_axis(ratio.GetXaxis(), style.RATIO_X_TITLE_OFFSET)
    style._style_ratio_axis(ratio.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)

    pull_frame = pull_frame_of(x, frame)
    _draw_panels(frame, ((ratio, "pe"), (pull_frame, "")), "c", outbase,
                 save_pdf, lambda pad: (
                     _annotate(nom, chi2_ndf, norm, n_eff, label),
                     style.cms_label(pad, year, full_year=(scale != 1.0)),
                     fit_legend(frame)))
    return chi2_ndf


# ---------------------------------------------------------------------------
# the fit
# ---------------------------------------------------------------------------

def range_bins(hist, lo=config.XLOW, hi=config.XHIGH):
    """First and last bin strictly inside [lo, hi) (FindBin(hi) is the bin
    starting at hi, outside the window)."""
    return hist.FindBin(lo + 1e-6), hist.FindBin(hi - 1e-6)


def range_integral(hist, lo=config.XLOW, hi=config.XHIGH):
    """Integral strictly inside [lo, hi), whatever the histogram range."""
    b_lo, b_hi = range_bins(hist, lo, hi)
    return hist.Integral(b_lo, b_hi)


def effective_entries(hist, lo=config.XLOW, hi=config.XHIGH):
    """N_eff = (sum content)^2 / sum(error^2), inside the fit window.

    From the bin errors: TH1::GetEffectiveEntries() is meaningless for a
    histogram filled with SetBinContent (e.g. RooAbsData::createHistogram).
    """
    b_lo, b_hi = range_bins(hist, lo, hi)
    s = sum(hist.GetBinContent(i) for i in range(b_lo, b_hi + 1))
    s2 = sum(hist.GetBinError(i) ** 2 for i in range(b_lo, b_hi + 1))
    return (s * s / s2) if s2 > 0 else 0.0


def fit_shape(x, hist, tag, fixed=None):
    """Two-pass Minuit2 fit of make_signal_pdf to hist, the parameters in
    `fixed` ({name: value}) held constant. Returns (data, pdf, bundle,
    result)."""
    data = ROOT.RooDataHist(f"datahist_{tag}", "data", ROOT.RooArgList(x), hist)
    pdf, bundle = make_signal_pdf(x, tag)
    nom, nuis = bundle["nom"], bundle["nuis"]

    # Nuisances pinned at nominal: they are exactly degenerate with
    # cb_mu / cb_sigma, a flat direction for the fit.
    for v in nuis.values():
        v.setVal(0.0)
        v.setConstant(True)
    for k, val in (fixed or {}).items():
        nom[k].setVal(val)
        nom[k].setConstant(True)

    fitopts = [
        ROOT.RooFit.Minimizer("Minuit2"),
        ROOT.RooFit.Strategy(2),
        ROOT.RooFit.Save(True),
        ROOT.RooFit.Range("full"),
        # weighted BINNED data: SumW2Error (AsymptoticError is for unbinned)
        ROOT.RooFit.SumW2Error(True),
        ROOT.RooFit.PrintLevel(-1),
    ]
    pdf.fitTo(data, *fitopts)                # first pass
    return data, pdf, bundle, pdf.fitTo(data, *fitopts)   # refit


def fit_one(x, hist, tag, title, plotdir, freeze=True, year=None,
            save_pdf=False, yield_info=None):
    """Fit one histogram. Returns (pdf, bundle, norm_var, record) or None.

    `yield_info` (from sigFit.run_category) carries the signal yield extrapolated
    to the full year; it replaces the MC integral in the norm and the JSON,
    and the plot draws the template scaled to it.
    """
    norm = range_integral(hist)
    n_eff = effective_entries(hist)
    if norm <= 0:
        print(f"  !! empty histogram for {tag}, skipping")
        return None

    data, pdf, bundle, result = fit_shape(x, hist, tag)
    nom, nuis = bundle["nom"], bundle["nuis"]

    n_float = sum(0 if v.isConstant() else 1 for v in nom.values())
    sig_yield = norm if yield_info is None else yield_info["value"]
    chi2_ndf = plot_fit(x, data, pdf, nom, hist, title,
                        f"{plotdir}/signal_{tag}", n_float, norm, n_eff,
                        year=year, save_pdf=save_pdf, scale=sig_yield / norm)

    status, cov, edm = result.status(), result.covQual(), result.edm()
    parked = [k for k, v in nom.items() if near_bound(v)]
    ok = (status == 0 and cov == 3 and not parked)

    print(f"  mu     = {nom['mu'].getVal():7.3f} +/- {nom['mu'].getError():.3f}")
    print(f"  sigma  = {nom['sigma'].getVal():7.3f} +/- {nom['sigma'].getError():.3f}")
    print(f"  norm   = {norm:10.2f}   (N_eff = {n_eff:.1f})")
    if yield_info is not None:
        print(f"  yield  = {sig_yield:10.2f}   extrapolated to {year} "
              f"(x{sig_yield / norm:.3f})")
    print(f"  chi2/ndf = {chi2_ndf:6.3f}   status={status} covQual={cov} "
          f"edm={edm:.2e}")
    if parked:
        print(f"  !! parameters at bound: {', '.join(parked)}")
    if not ok:
        print("  <-- CHECK THIS FIT")

    try:
        corr_mu_sigma = result.correlation(nom["mu"], nom["sigma"])
    except Exception:
        corr_mu_sigma = None

    record = {
        "parameters": {
            k: {"value": v.getVal(), "error": v.getError(),
                "min": v.getMin(), "max": v.getMax(),
                "at_bound": near_bound(v)}
            for k, v in nom.items()
        },
        "shape_model": {
            "formula_mean":
                f"(cb_mu + MH - {pdefs.MH_REF})*(1 + {bundle['cfg']['scale_unc']}*CMS_scale_m)",
            "formula_sigma":
                f"cb_sigma*(1 + {bundle['cfg']['res_unc']}*CMS_res_m)",
            **bundle["cfg"],
        },
        "normalization": {
            "integral": sig_yield,          # the datacard rate
            "effective_entries": n_eff,
            **({"mc_integral": norm, "extrapolation": yield_info}
               if yield_info is not None else {}),
        },
        "fit_quality": {
            "chi2_ndf": chi2_ndf,
            "status": status,
            "cov_qual": cov,
            "edm": edm,
            "n_float": n_float,
            "params_at_bound": parked,
            "corr_mu_sigma": corr_mu_sigma,
            "ok": ok,
        },
    }

    norm_var = ROOT.RooRealVar(f"{pdf.GetName()}_norm",
                               f"{pdf.GetName()}_norm", sig_yield)
    norm_var.setConstant(True)

    if freeze:
        for v in nom.values():          # shape from MC is now fixed ...
            v.setConstant(True)
        for v in nuis.values():         # ... nuisances released for Combine
            v.setConstant(False)

    return pdf, bundle, norm_var, record
