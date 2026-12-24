"""Blinded background fit of the sidebands (110-120, 130-150 GeV), with an
F-test-selected envelope. In conda (ROOT >= 6.28).

    python bkgFit.py -c ggHcat -y Run3 -b incl
    python bkgFit.py -c ggHcat -y Run3 -b bdt2 --single            # the best
    python bkgFit.py -c ggHcat -y Run3 -b bdt2 --single bwzredux2  # this one

  1. Per family, the lowest order whose successor is not justified at
     p < F_THRESHOLD, among the orders with a chi2 p-value above
     GOF_THRESHOLD; a family with none is left out. Families: the six of the
     Run 2 note's bias study, more with --all-run2 and --extra-models (mc*:
     run mcCoreFit.py first).
  2. The envelope is every family's pick, ordered by NLL + 0.5 * npar.
     --single keeps one function instead (family_choice is unchanged); it
     overwrites the JSON in --wsdir.

Minuit status 1 (valid minimum, Hessian forced positive-definite) counts as
converged unless --strict-status.

Writes, for makeWorkspaces.py, with tag = <cat>_<bin>_<year>:

    Bkg_<tag>_params.json   envelope, every candidate's fit, the yield
    Bkg_<tag>_data.root     TH1D data_<tag>, the full-range data

and in <plotdir>/<cat>/ the envelope plot and the table of fits.
"""

import argparse
import math
import os

import ROOT

from fitlib import bkgTable, config, style
from fitlib.backgroundModel import bwz, integration, mcCore
from fitlib.gof import (CHI2_MIN_BIN_SIGNIFICANCE, GOF_THRESHOLD,
                        chi2_test, pdf_histogram)
from fitlib import pdfDefinitions as pdefs


integration.quiet_bin_integrator()

# Narrower than the analysis's 115-135, to leave 30 of the 40 GeV to the shape.
SR_LO, SR_HI = 120.0, 130.0
R_SB_LOW = "sbLow"
R_SB_HIGH = "sbHigh"
R_FULL = "full"

# one more parameter only if 2 dNLL gives p below this
F_THRESHOLD = 0.05
# per free parameter on the NLL, as RooMultiPdf does in Combine
NLL_PENALTY_PER_PAR = 0.5
# 1: valid minimum, Hessian forced positive-definite; the NLL is fine
ACCEPT_STATUS = (0, 1)

NORM_RANGE = (0.2, 5.0)  # x the extrapolated yield, in Combine

# filled for data; style.DATA_MARKER_STYLE (open) is MC
DATA_MARKER_STYLE = 20

MAIN_Y_TITLE_OFFSET = 1.8
RATIO_LO, RATIO_HI = 0.85, 1.15
RATIO_NDIV = 503


def load_data(category, binMVA, year, nbins):
    from fitlib.prepareFits import getHisto
    h = getHisto(nbins, config.XLOW, config.XHIGH, category, year,
                 binMVA or "incl")
    h.SetDirectory(0)
    return h


def setup_ranges(x):
    """Name the sidebands, the SR and the full range; returns the sideband
    union as a range list."""
    x.setRange(R_FULL, config.XLOW, config.XHIGH)
    x.setRange(R_SB_LOW, config.XLOW, SR_LO)
    x.setRange(R_SB_HIGH, SR_HI, config.XHIGH)
    return f"{R_SB_LOW},{R_SB_HIGH}"


def sideband_bins(h):
    """Bin indices inside the sideband"""
    out = []
    for i in range(1, h.GetNbinsX() + 1):
        c = h.GetBinCenter(i)
        if config.XLOW <= c < SR_LO or SR_HI <= c < config.XHIGH:
            out.append(i)
    return out


def full_yield(n_sb, fit):
    """Full-window yield from the sideband count"""
    f_sb = fit["sb_fraction"]
    return n_sb / f_sb if f_sb > 0 else n_sb


def fit_candidate(x, data, name, tag, sb_range, mc_core=None, seed=None,
                  accept=ACCEPT_STATUS):
    """Fit one candidate to the sideband, from its default start and from
    `seed` (seed_values), keeping the better; retried if its status is not in
    `accept`. Returns a dict: NLL, status, parameters, sideband fraction."""
    pdf, keep = pdefs.create_bkg_pdf(x, tag, name, mc_core)
    npar = pdefs.BKG_NPAR[name]
    pars = keep["params"]

    common = [ROOT.RooFit.Minimizer("Minuit2"),
              ROOT.RooFit.Save(True),
              ROOT.RooFit.Range(sb_range),
              ROOT.RooFit.SumW2Error(True),
              ROOT.RooFit.PrintLevel(-1),
              ROOT.RooFit.PrintEvalErrors(-1)]

    def run(strategy=2, offset=False):
        opts = common + [ROOT.RooFit.Strategy(strategy)]
        if offset:
            opts.append(ROOT.RooFit.Offset(True))
        pdf.fitTo(data, *opts)
        return pdf.fitTo(data, *opts)

    def state():
        return {p.GetName(): (p.getVal(), p.getError()) for p in pars}

    def load(vals):
        for p in pars:
            if p.GetName() in vals:
                v, e = vals[p.GetName()]
                p.setVal(min(max(v, p.getMin()), p.getMax()))
                if e is not None:
                    p.setError(e)

    def rank(r):
        return (r.status() not in accept, r.minNll())

    init = state()
    res, start = run(), "default"
    if seed:
        kept = state()
        load(init)
        load({k: (v, None) for k, v in seed.items()})
        res_seed = run()
        if rank(res_seed) < rank(res):
            res, start = res_seed, "seeded"
        else:
            load(kept)

    # Not converged: retry from there with the NLL offset (O(1) differences,
    # not a rounding-limited O(1e6) NLL), then with strategy 1. The offset NLL
    # is put back on the common scale by one unoffset evaluation.
    nll_val = res.minNll()
    if res.status() not in accept:
        nll_fn = pdf.createNLL(data, ROOT.RooFit.Range(sb_range))
        ref = nll_fn.getVal()
        base = start
        for strategy, label in ((2, "offset"), (1, "offset, strategy 1")):
            kept = state()
            res_try = run(strategy, offset=True)
            nll_try = nll_val + nll_fn.getVal() - ref
            if ((res_try.status() not in accept, nll_try)
                    < (res.status() not in accept, nll_val)):
                res, nll_val, ref = res_try, nll_try, nll_fn.getVal()
                start = f"{base}, retried ({label})"
            else:
                load(kept)
            if res.status() in accept:
                break

    # fraction of the PDF in the sideband: the yield is n_sb over this
    nset = ROOT.RooArgSet(x)
    itg_sb = pdf.createIntegral(nset, ROOT.RooFit.NormSet(nset),
                                ROOT.RooFit.Range(sb_range)).getVal()

    return {"name": name, "pdf": pdf, "keep": keep, "npar": npar,
            "params": param_record(keep["params"]), "start": start,
            "nll": nll_val, "status": res.status(),
            "cov_qual": res.covQual(), "edm": res.edm(),
            "sb_fraction": itg_sb, "result": res}


def param_record(pars):
    return {p.GetName(): {"value": p.getVal(), "error": p.getError(),
                          "min": p.getMin(), "max": p.getMax()}
            for p in pars}


def sideband_chi2(x, h, pdf, sb_idx, norm_full, npar):
    """chi2 over the sideband bins, low-significance ones merged (gof.py)"""
    threshold = CHI2_MIN_BIN_SIGNIFICANCE
    h_pdf = pdf_histogram(x, h, pdf, norm_full, f"hpdf_{pdf.GetName()}")
    rec = chi2_test(h, h_pdf, SR_LO, SR_HI, npar, threshold)
    if rec["ndf"] <= 0:
        print(f"  warning: {pdf.GetName()} left {rec['n_bins']} merged chi2 "
              f"bins for {npar} parameters -- no degrees of freedom")
    rec.update({"n_bins_raw": len(sb_idx), "chi2_threshold": threshold})
    return rec


# Bernstein parameters are <prefix><k>_<tag>
BERN_COEF = {"bernstein": "bern_c", "bwzbern": "bwzbern_c",
             "fewzbern": "fewzbern_c", "dyturbo_bern": "dyturbo_bern_c",
             "landbern": "landbern_c"}
# exp / pow sums: the fraction of the order below's terms
SUM_FRAC = {"exp2": "exp_c1", "exp3": "exp_c2",
            "pow2": "frac1", "pow3": "frac2"}
SEED_FRAC = 0.99


def lower_order():
    """{member: the order below it}"""
    return {hi: (fam, lo) for fam, mem in pdefs.BKG_FAMILIES.items()
            for lo, hi in zip(mem, mem[1:])}


def seed_values(name, family, prev, tag):
    """A start for `name` at the fit of `prev`, the order below. Shared
    parameters keep their values. Bernstein: degree elevation, the same
    polynomial. exp / pow sums: prev keeps SEED_FRAC of the weight, since an
    exact copy is a stationary point. Others: a new coefficient at 0 is exact."""
    vals = {n: p["value"] for n, p in prev["params"].items()}
    if family in BERN_COEF:
        # each c'_k averages two c_k = p_k^2 >= 0, so the root exists
        pre = BERN_COEF[family]
        n = 0
        while f"{pre}{n + 1}_{tag}" in vals:
            n += 1
        b = [1.0] + [vals[f"{pre}{k}_{tag}"] ** 2 for k in range(1, n + 1)]
        for k, c in enumerate(bwz.elevate(b)[1:], 1):
            vals[f"{pre}{k}_{tag}"] = math.sqrt(c)
    elif name in SUM_FRAC:
        vals[f"{SUM_FRAC[name]}{tag}"] = SEED_FRAC
    return vals


def ftest(fits, family, failed=None, gof_ok=None):
    """(pick, steps): the lowest order passing gof_ok whose successor is not
    justified by 2 dNLL against chi2(difference in npar). A failed fit above
    the pick ends the chain."""
    failed = failed or {}
    gof_ok = gof_ok or (lambda n: True)
    names = [n for n in family if n in fits or n in failed]
    steps = []
    chosen = None
    for hi in names:
        if hi in failed:
            if chosen is not None:
                steps.append({"from": chosen, "to": hi, "failed": True,
                              "status": failed[hi]["status"]})
                break
            continue
        if not gof_ok(hi):
            steps.append({"from": chosen, "to": hi, "gof_failed": True,
                          "gof_pvalue": fits[hi]["pvalue"]})
            continue
        if chosen is None:
            chosen = hi
            continue
        lo = chosen
        dnll = fits[lo]["nll"] - fits[hi]["nll"]
        dnpar = fits[hi]["npar"] - fits[lo]["npar"]
        if dnpar <= 0:
            continue
        # a higher order cannot fit worse
        chi2 = max(2.0 * dnll, 0.0)
        p = ROOT.TMath.Prob(chi2, dnpar)
        steps.append({"from": lo, "to": hi, "2dNLL": chi2,
                      "dnpar": dnpar, "pvalue": p,
                      "justified": p < F_THRESHOLD})
        if p < F_THRESHOLD:
            chosen = hi
        else:
            break
    return chosen, steps


def blind_box(y_lo, y_hi):
    """The grey box over the blinded SR"""
    box = ROOT.TBox(SR_LO, y_lo, SR_HI, y_hi)
    box.SetFillColorAlpha(ROOT.kGray, 0.35)
    box.SetLineWidth(0)
    box.Draw("same")
    return box


def bin_centres(bw):
    xv = config.XLOW + 0.5 * bw
    while xv < config.XHIGH:
        yield xv
        xv += bw


def ratio_graph(graph, ref, bw, points):
    """Fill `graph` with y / ref, ref the curve averaged over the bin. Points
    with ref <= 0, or y <= 0 with an error, are left out."""
    k = 0
    for xv, yv, ey in points:
        f = ref.average(xv - 0.5 * bw, xv + 0.5 * bw)
        if f <= 0 or (ey is not None and yv <= 0):
            continue
        graph.SetPoint(k, xv, yv / f)
        if ey is not None:
            graph.SetPointError(k, 0.0, ey / f)
        k += 1
    return graph


def plot_envelope(x, data, fits, envelope, best, label, outbase, year,
                  sb_range, save_pdf, nbins, n_sb, labels=None,
                  best_tag="best"):
    """Data without the SR, every envelope member, and the ratio to the best.

    Each curve needs its yield (NumEvent) and NormRange(full): RooFit would
    normalise to the sideband range the fit left on x."""
    labels = labels or {}
    frame = x.frame(ROOT.RooFit.Title(""))
    data.plotOn(frame, ROOT.RooFit.Name("dat"),
                ROOT.RooFit.CutRange(sb_range),
                ROOT.RooFit.MarkerStyle(DATA_MARKER_STYLE),
                ROOT.RooFit.MarkerSize(style.DATA_MARKER_SIZE),
                ROOT.RooFit.MarkerColor(ROOT.kBlack),
                ROOT.RooFit.LineColor(ROOT.kBlack),
                ROOT.RooFit.DataError(ROOT.RooAbsData.SumW2))

    # CutRange only zeroes the SR points: remove them
    hdat = frame.getHist("dat")
    for i in reversed(range(hdat.GetN())):
        if SR_LO <= hdat.GetPointX(i) < SR_HI:
            hdat.RemovePoint(i)

    cols = [style.fit_color(), ROOT.kAzure + 2, ROOT.kGreen + 2,
            ROOT.kOrange + 7, ROOT.kViolet + 1, ROOT.kTeal + 3]
    for i, nm in enumerate(envelope):
        fits[nm]["pdf"].plotOn(
            frame, ROOT.RooFit.Name(nm),
            ROOT.RooFit.Range(R_FULL),
            ROOT.RooFit.NormRange(R_FULL),
            ROOT.RooFit.Normalization(full_yield(n_sb, fits[nm]),
                                      ROOT.RooAbsReal.NumEvent),
            ROOT.RooFit.LineColor(cols[i % len(cols)]),
            ROOT.RooFit.LineStyle(ROOT.kSolid if nm == best
                                  else ROOT.kDashed),
            ROOT.RooFit.LineWidth(2))

    bw = (config.XHIGH - config.XLOW) / nbins
    frame.SetTitle(f";;Events / {bw:.2f} GeV")
    style._style_ratio_axis(frame.GetYaxis(), MAIN_Y_TITLE_OFFSET)
    frame.GetXaxis().SetLabelSize(0)
    frame.GetXaxis().SetTitleSize(0)
    frame.SetMinimum(0.0)
    frame.SetMaximum(1.35 * frame.GetMaximum())

    cbest = frame.getCurve(best)
    g = ratio_graph(ROOT.TGraphErrors(), cbest, bw,
                    [(hdat.GetPointX(i), hdat.GetPointY(i), hdat.GetErrorY(i))
                     for i in range(hdat.GetN())])
    g.SetMarkerStyle(DATA_MARKER_STYLE)
    g.SetMarkerSize(style.DATA_MARKER_SIZE)
    g.SetMarkerColor(ROOT.kBlack)
    g.SetLineColor(ROOT.kBlack)
    rgraphs = [g]
    for i, nm in enumerate(envelope):
        if nm == best:
            continue
        c = frame.getCurve(nm)
        gr = ratio_graph(ROOT.TGraph(), cbest, bw,
                         [(xv, c.average(xv - 0.5 * bw, xv + 0.5 * bw), None)
                          for xv in bin_centres(bw)])
        gr.SetLineColor(cols[i % len(cols)])
        gr.SetLineStyle(ROOT.kDashed)
        gr.SetLineWidth(2)
        rgraphs.append(gr)

    rframe = ROOT.TH1F("rframe", "", 1, config.XLOW, config.XHIGH)
    rframe.SetDirectory(0)
    rframe.SetStats(0)
    rframe.SetMinimum(RATIO_LO)
    rframe.SetMaximum(RATIO_HI)
    rframe.SetTitle(";m_{#mu#mu} [GeV];Data/Template")
    style._style_ratio_axis(rframe.GetXaxis(), style.RATIO_X_TITLE_OFFSET)
    style._style_ratio_axis(rframe.GetYaxis(), style.RATIO_Y_TITLE_OFFSET)
    rframe.GetYaxis().SetNdivisions(RATIO_NDIV)

    canvas, outer, pad1, pad2 = style.make_canvas_pads("c_bkg")
    pad1.cd()
    frame.Draw()

    box = blind_box(0.0, frame.GetMaximum())
    frame.Draw("same")

    keep = [box]
    latex = style.latex(style.ANN_TEXT_SIZE)
    dy = style.LINE_SPACING * style.ANN_TEXT_SIZE
    for i, ln in enumerate(style.header_lines(label) +
                           [f"blinded {SR_LO:g}-{SR_HI:g} GeV"]):
        latex.DrawLatex(style.PAD_LEFT_MARGIN + 0.05, 0.85 - i * dy, ln)
    keep.append(latex)

    # from the text block to the frame's edge
    leg = style.legend(style.PAD_LEFT_MARGIN + 0.31,
                       1 - style.PAD_TOP_MARGIN - 0.04
                       - 0.048 * (len(envelope) + 1),
                       1 - style.PAD_RIGHT_MARGIN - 0.01,
                       1 - style.PAD_TOP_MARGIN - 0.04, 0.026)
    leg.SetMargin(0.12)
    leg.AddEntry(frame.getHist("dat"), "Data (sideband)", "pe")
    for nm in envelope:
        leg.AddEntry(frame.getCurve(nm),
                     labels.get(nm, pdefs.model_label(nm))
                     + (f"  ({best_tag})" if nm == best else ""), "l")
    leg.Draw()
    keep.append(leg)
    keep.append(style.cms_label(pad1, year, full_year=True))

    pad2.cd()
    rframe.Draw()
    for gr in rgraphs[1:]:
        gr.Draw("L SAME")
    rgraphs[0].Draw("P SAME")
    one = ROOT.TLine(config.XLOW, 1.0, config.XHIGH, 1.0)
    one.SetLineColor(style.fit_color())
    one.SetLineWidth(2)
    one.Draw("same")
    rbox = blind_box(RATIO_LO, RATIO_HI)
    rframe.Draw("axis same")
    keep += [one, rbox] + rgraphs

    canvas.Update()
    style.save(canvas, f"{outbase}_envelope", save_pdf)
    del keep, pad1, pad2, outer, canvas


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat",
                    choices=sorted(config.MC_LIST))
    ap.add_argument("-b", "--bin", default="incl",
                    help="BDT bin label; pass \"\" to reproduce the "
                         "double-underscore tag the existing datacards use")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--all-run2", action="store_true",
                    help="every family of the Run 2 note's Sec. 5.3 "
                         "(RUN2_FAMILIES), not only the six of its bias "
                         "study (DEFAULT_FAMILIES): adds bwzbern, "
                         "bernstein, expconst, powconst")
    ap.add_argument("--extra-models", action="store_true",
                    help="add the families beyond the Run 2 note "
                         "(EXTRA_FAMILIES in pdfDefinitions): dyexp, "
                         "dypow, dyturbo_bern, epoly, powpoly, and "
                         "mcexp/mcpow/mcdy if mcCoreFit.py has run")
    ap.add_argument("--candidates", nargs="+", default=None,
                    help="fit exactly these members instead (overrides "
                         "--all-run2 and --extra-models)")
    ap.add_argument("--wsdir", default=None,
                    help="fit JSONs and workspaces (default WS_<year>)")
    ap.add_argument("--mc-core", default=None,
                    help="frozen MC cores from mcCoreFit.py (default "
                         "<wsdir>/MCcore_<tag>.json, if it exists)")
    ap.add_argument("--no-mc-core", action="store_true",
                    help="with --extra-models: leave out the "
                         "mcexp/mcpow/mcdy families")
    ap.add_argument("--strict-status", action="store_true",
                    help="Minuit status 0 only (default: 0 or 1, a valid "
                         "minimum whose covariance was forced "
                         "positive-definite)")
    ap.add_argument("--plotdir", default=None,
                    help="default ~/public_html/HmumuFits/bkg_fits")
    ap.add_argument("--single", nargs="?", const="best", default=None,
                    metavar="MODEL",
                    help="one function instead of the envelope: the best "
                         "fit (lowest penalised NLL), or MODEL (a fitted "
                         "candidate passing the GOF, normally one of the "
                         "family picks the single-function bias test used)")
    ap.add_argument("--pdf", action="store_true")
    ap.add_argument("--bins-per-gev", type=float, default=None)
    args = ap.parse_args()
    args.accept = (0,) if args.strict_status else ACCEPT_STATUS
    args.wsdir = args.wsdir or config.default_wsdir(args.year)
    args.plotdir = args.plotdir or os.path.expanduser(
        "~/public_html/HmumuFits/bkg_fits")
    return args


def load_mc_core(args, tag):
    """(file, frozen MC cores or None)"""
    mc_file = args.mc_core or os.path.join(args.wsdir, f"MCcore_{tag}.json")
    mc_core = None
    if not (args.candidates or args.extra_models):
        print("\nMC cores : not used (Run 2 families; --extra-models "
              "adds the MC-tuned cores)")
    elif args.no_mc_core:
        print("\nMC cores : off (--no-mc-core)")
    elif os.path.isfile(mc_file):
        mc_rec = config.read_json(mc_file)
        config.check_selection(mc_rec["provenance"], args.category,
                                args.bin, os.path.basename(mc_file))
        mc_core = mc_rec["cores"] or None
        print(f"\nMC cores : {', '.join(mc_core or []) or 'none'} "
              f"from {mc_file}")
    elif args.mc_core:
        raise SystemExit(f"--mc-core {args.mc_core}: no such file")
    else:
        print(f"\nMC cores : none ({mc_file} not found; run mcCoreFit.py "
              f"for the mcexp/mcpow/mcdy families)")
    return mc_file, mc_core


def fit_all(args, x, data, h, tag, sb_range, sb_idx, n_sb, mc_core):
    """Fit every candidate. Returns (fits, failed): converged or not."""
    def available(nm):
        return not mcCore.is_member(nm) or \
            nm.rstrip("0123456789") in (mc_core or {})
    if args.candidates:
        names = args.candidates
    else:
        names = pdefs.family_members(
            (pdefs.RUN2_FAMILIES if args.all_run2 else pdefs.DEFAULT_FAMILIES)
            + (pdefs.EXTRA_FAMILIES if args.extra_models else []))
    absent = [nm for nm in names if not available(nm)]
    if args.candidates and absent:
        raise SystemExit(f"no MC core for {absent}; run mcCoreFit.py")
    names = [nm for nm in names if available(nm)]
    print(f"\nfitting {len(names)} candidates on the sideband")
    print(f"{'model':<15}{'npar':>5}{'NLL':>14}{'chi2/ndf':>10}"
          f"{'p(chi2)':>9}{'f_sb':>8}{'status':>8}")
    fits, failed = {}, {}
    below = lower_order()
    for nm in names:
        fam, prev = below.get(nm, (None, None))
        seed = (seed_values(nm, fam, fits[prev], tag) if prev in fits
                else None)
        try:
            f = fit_candidate(x, data, nm, tag, sb_range, mc_core, seed,
                              args.accept)
        except Exception as exc:
            print(f"{nm:<15}  failed: {exc}")
            failed[nm] = {"status": -1, "error": str(exc)}
            continue
        f.update(sideband_chi2(x, h, f["pdf"], sb_idx,
                               full_yield(n_sb, f), f["npar"]))
        ok = f["status"] in args.accept
        flag = "" if f["status"] == 0 and f["cov_qual"] == 3 else "  <-- check"
        if ok and f["status"] == 1:
            flag += "  (kept: valid minimum, covariance forced)"
        if f["start"].startswith("seeded"):
            flag += "  (from the order below)"
        if "retried" in f["start"]:
            flag += "  (" + f["start"].split("retried ", 1)[1].strip("()") \
                + " retry)"
        print(f"{nm:<15}{f['npar']:>5}{f['nll']:>14.2f}"
              f"{f['chi2_ndf']:>10.3f}{f['pvalue']:>9.3f}"
              f"{f['sb_fraction']:>8.3f}{f['status']:>8}{flag}")
        (fits if ok else failed)[nm] = f

    if failed:
        print("\nWARNING: failed fits, excluded from the envelope: "
              + ", ".join(f"{nm} (status {f['status']})"
                          for nm, f in failed.items()))
    if not fits:
        raise SystemExit("no candidate fitted")
    return fits, failed


def pick_families(fits, failed, gof_ok):
    """Each family's F-test pick: (chosen, ftests, rejected)"""
    print(f"\nF-test within families (p < {F_THRESHOLD} justifies the "
          f"extra parameter), over the orders with GOF p > {GOF_THRESHOLD}")
    chosen, ftests, rejected = {}, {}, {}
    for fam, members in pdefs.BKG_FAMILIES.items():
        pick, steps = ftest(fits, members, failed, gof_ok)
        tried = [n for n in members if n in fits]
        if pick is None:
            if tried:  # no order passes the GOF
                rejected[fam] = {n: fits[n]["pvalue"] for n in tried}
                print(f"  {fam:<12} no order passes the GOF ("
                      + ", ".join(f"{n} p={fits[n]['pvalue']:.4f}"
                                  for n in tried) + "): not used")
            continue
        chosen[fam] = pick
        ftests[fam] = steps
        for st in steps:
            if st.get("gof_failed"):
                print(f"  {fam:<12} {'':>6}    {st['to']:<6} GOF "
                      f"p={st['gof_pvalue']:.4f}: skipped")
                continue
            if st.get("failed"):
                print(f"  {fam:<12} {st['from']:>6} -> {st['to']:<6} "
                      f"fit failed (status {st['status']}): stop here")
                continue
            print(f"  {fam:<12} {st['from']:>6} -> {st['to']:<6} "
                  f"2dNLL={st['2dNLL']:7.2f} dnpar={st['dnpar']} "
                  f"p={st['pvalue']:.4f}  "
                  f"{'justified' if st['justified'] else 'NOT justified'}")
        print(f"  {fam:<12} -> {pick}  (GOF p={fits[pick]['pvalue']:.4f})")
    if not chosen:
        raise SystemExit("no candidate passed the goodness-of-fit cut; "
                         "inspect the fits before lowering GOF_THRESHOLD")
    return chosen, ftests, rejected


def rank_picks(fits, chosen):
    """The picks by NLL + penalty; index 0 gives the yield and the ratio."""
    for f in fits.values():
        f["nll_pen"] = f["nll"] + NLL_PENALTY_PER_PAR * f["npar"]
    picks = sorted(set(chosen.values()), key=lambda n: fits[n]["nll_pen"])
    print(f"\npenalised NLL = NLL + {NLL_PENALTY_PER_PAR:g} * npar")
    for nm in picks:
        print(f"  {nm:<15} {fits[nm]['nll_pen']:14.2f}  "
              f"(+{fits[nm]['nll_pen'] - fits[picks[0]]['nll_pen']:.2f})")
    print(f"\nenvelope : {', '.join(picks)}   (best fit: {picks[0]})")
    return picks


def single_member(args, fits, failed, picks, gof_ok):
    """--single: the one function used instead of the envelope"""
    best = picks[0] if args.single == "best" else args.single
    if best not in fits:
        raise SystemExit(f"--single {best}: not fitted"
                         + (f" (status {failed[best]['status']})"
                            if best in failed else
                            f"; fitted: {', '.join(fits)}"))
    if not gof_ok(best):
        raise SystemExit(f"--single {best}: GOF p = "
                         f"{fits[best]['pvalue']:.4f} <= {GOF_THRESHOLD}")
    if best not in picks:
        print(f"  !! --single {best} is not a family pick "
              f"({', '.join(picks)}): the single-function bias test "
              f"did not fit with it")
    print(f"single   : {best}   (--single; no envelope, the multipdf "
          f"gets this one member)")
    return best


def main():
    args = parse_args()
    if args.candidates:
        model_set = "candidates"
    else:
        model_set = ("run2" if args.all_run2 else "bias6") + (
            "+extra" if args.extra_models else "")

    style.setup_style()
    if args.bins_per_gev:
        config.BINS_PER_GEV = args.bins_per_gev
    nbins = int((config.XHIGH - config.XLOW) * config.BINS_PER_GEV)

    # as in makeWorkspaces.py
    tag = f"{args.category}_{args.bin}_{args.year}"
    label = f"{args.category} {args.bin or 'incl'} data"

    print(f"category : {args.category}"
          f"\nbin      : {args.bin or '(empty)'}"
          f"\nyear     : {args.year}"
          f"\ntag      : {tag}"
          f"\nwindow   : {config.XLOW:g}-{config.XHIGH:g} GeV, {nbins} bins"
          f"\nblinded  : {SR_LO:g}-{SR_HI:g} GeV"
          f"\nsideband : {config.XLOW:g}-{SR_LO:g} + {SR_HI:g}-{config.XHIGH:g} GeV")

    h = load_data(args.category, args.bin, args.year, nbins)
    x = pdefs.observable(args.category)
    sb_range = setup_ranges(x)
    data = ROOT.RooDataHist(f"datahist_{tag}", "data",
                            ROOT.RooArgList(x), h)

    sb_idx = sideband_bins(h)
    n_sb = sum(h.GetBinContent(i) for i in sb_idx)
    n_full = h.Integral(1, h.GetNbinsX())
    print(f"\nevents   : {n_full:.0f} in the window, {n_sb:.0f} in the "
          f"sideband ({100 * n_sb / n_full:.1f} %)")
    print(f"sideband bins used for chi2: {len(sb_idx)} of {nbins}")

    mc_file, mc_core = load_mc_core(args, tag)
    fits, failed = fit_all(args, x, data, h, tag, sb_range, sb_idx, n_sb,
                           mc_core)

    def gof_ok(nm):
        return fits[nm]["pvalue"] > GOF_THRESHOLD
    chosen, ftests, rejected = pick_families(fits, failed, gof_ok)
    picks = rank_picks(fits, chosen)  # best first
    best, envelope = picks[0], picks
    if args.single:
        best = single_member(args, fits, failed, picks, gof_ok)
        envelope = [best]

    # not the observed total, which would unblind
    f_sb = fits[best]["sb_fraction"]
    norm_val = full_yield(n_sb, fits[best])
    spread = [full_yield(n_sb, fits[nm]) for nm in picks
              if fits[nm]["sb_fraction"] > 0]
    print(f"\nnorm     : {norm_val:.1f} from {best} "
          f"(sideband {n_sb:.0f} / f_sb {f_sb:.4f})")
    if len(spread) > 1:
        print(f"           {'family-pick' if args.single else 'envelope'}"
              f" spread {min(spread):.1f} - {max(spread):.1f}  "
              f"({100 * (max(spread) - min(spread)) / norm_val:.1f} %)")
        if args.single:
            print("           with --single, Combine floats the norm of "
                  "one function;\n           the shape part of this "
                  "spread is the bias test's to cover")
        else:
            print("           this spread is the extrapolation uncertainty; "
                  "Combine\n           profiles it through the floating "
                  "norm and pdfindex")

    outbase = os.path.join(args.plotdir, args.category, f"bkg_{tag}")
    plot_envelope(x, data, fits, [best] + [n for n in picks if n != best],
                  best, label, outbase,
                  args.year, sb_range, args.pdf, nbins, n_sb,
                  best_tag="used" if args.single else "best")

    # a TH1D: every ROOT version reads it, unlike a RooDataHist
    os.makedirs(args.wsdir, exist_ok=True)
    datafile = os.path.join(args.wsdir, f"Bkg_{tag}_data.root")
    fout = ROOT.TFile(datafile, "RECREATE")
    h.Write(f"data_{tag}")
    fout.Close()
    print(f"\nwrote {datafile}")

    rec = {
        "provenance": config.provenance(
            args.category, args.bin, args.year,
            tag=tag, window=[config.XLOW, config.XHIGH], n_bins=nbins,
            blind_region=[SR_LO, SR_HI],
            f_threshold=F_THRESHOLD, gof_threshold=GOF_THRESHOLD,
            accepted_status=list(args.accept),
            nll_penalty_per_par=NLL_PENALTY_PER_PAR,
            bernstein_coefficients=pdefs.BERN_COEFFICIENTS,
            landau_width=pdefs.empirical.S_FIXED,
            core_files=pdefs.CORE_FILES,
            model_set=model_set,
            background_model="single" if args.single else "envelope",
            observable=x.GetName(), data_file=os.path.basename(datafile)),
        "data": {"n_full": n_full, "n_sideband": n_sb,
                 "n_sideband_bins": len(sb_idx)},
        "candidates": {nm: {k: v for k, v in f.items()
                            if k not in ("pdf", "keep", "result")}
                       for nm, f in fits.items()},
        "failed_fits": {nm: f["status"] for nm, f in failed.items()},
        "ftest": ftests,
        "family_choice": chosen,
        "envelope": envelope,
        # the envelope without --single
        "family_picks": picks,
        "rejected_by_gof": rejected,
        "best": best,
        # so makeWorkspaces.py does not need the MC
        "mc_core": {"file": mc_file, "cores": mc_core} if mc_core else None,
        "normalization": {"value": norm_val, "sideband_count": n_sb,
                          "sb_fraction": f_sb, "norm_range": NORM_RANGE,
                          "envelope_spread": [min(spread), max(spread)]
                          if len(spread) > 1 else None},
    }
    jf = os.path.join(args.wsdir, f"Bkg_{tag}_params.json")
    config.write_json(jf, rec)
    print(f"wrote {jf}")
    print(f"plots {outbase}_envelope.png")
    table = bkgTable.write_table(args.wsdir, args.category, args.year,
                                 args.plotdir, args.pdf)
    if table:
        print(f"table {table}")
    bin_arg = args.bin or '""'
    sig = os.path.join(args.wsdir, f"Signal_{tag}_params.json")
    if not os.path.isfile(sig):
        print(f"\nnote: {sig} is missing; buildWorkspace.py needs it "
              f"(sigFit.py --wsdir {args.wsdir})")
    print(f"\nnext, inside the Combine container:\n  python buildWorkspace.py "
          f"-c {args.category} -b {bin_arg} -y {args.year} "
          f"--wsdir {args.wsdir}")


if __name__ == "__main__":
    main()
