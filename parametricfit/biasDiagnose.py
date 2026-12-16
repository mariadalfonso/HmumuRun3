"""
biasDiagnose.py -- why a cell of the biasStudy.py --mode single matrix
fails: for each (truth, fit function), one toy (or the truth's Asimov),
the S+B and the background-only fits of that function to it, and the
cell's pull and mu_fit distributions from all its toy fits.

    python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS_5bins
    python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS_5bins \
        --truth exp2 --fit bwzredux3 --toy 3
    python biasDiagnose.py -c ggHcat -b bdt0 bdt1 -y Run3 \
        --outdir BIAS_5bins --asimov

Runs in the Combine container, from parametricfit/, after biasStudy.py
--mode single (it reads <outdir>/<tag>_single/: meta.json, the workspace,
the toys and the fit files).

Per cell, one plot <plotdir>/<cat>/bias_diag_<tag>_<r>[_asimov]/
<truth>__fit_<fit>.png with four panels:

  mass       the toy (points), the truth's background (red; the shape the
             toy was generated from), the S+B fit (blue) and its
             background (dashed blue), and the background-only fit of the
             same function, r = 0 (orange)
  residual   per bin, the toy minus the S+B fit (points), the fitted minus
             the truth's background (blue line) and the injected signal
             (grey): where the fitted background misses the truth under
             the peak, mu_fit makes up for it
  pulls      the Bias of every combine toy fit of the cell, with its mean
             and median (mean >> median: a few fits gone wrong; a shifted
             peak: a real bias), and the chi2 p of those fits
             (biasStudy.py's gof_*.json): the fraction above 0.01, the
             median
  mu_fit     combine's mu_fit of every toy, on this fit's r range (mu_inj
             +/- --r-width sigma_r, default 20), and how many combine fits
             sit at an edge of their own range (the run's, +/- 30 sigma_r
             by default): their minimum is outside it, their pull
             meaningless

and the numbers: mu_fit with its MINOS errors and the Bias they give (the
error facing mu_inj), combine's mu_fit of the same toy (and its chi2 p),
the integrals of (fitted - truth background) and of the injected signal
over 120-130 GeV, and the binned chi2 and p of both fits
(toyGof.chi2_pvalue in the --plot-bin-width bins, sparse ones merged;
ndf = merged bins - floating parameters, r among them only for S+B).

The fit is a RooFit fit of the channel's S+B pdf, the index frozen to the
fit function and the others' parameters frozen (as biasStudy.py does), MH
and the constrained nuisances fixed at nominal: combine also profiles
those, so mu_fit agrees with combine's only approximately.

--asimov fits the truth's Asimov (expected S+B at mu_inj, nuisances
nominal) instead of a toy: the bias the shape difference alone gives. It
prints the matrix of these expected Biases, sigma_mu the MINOS error
facing mu_inj as in the toys' pulls (with Hesse's symmetric error for
comparison, and as the fallback where MINOS finds no crossing), and the
matrices of the chi2 p of the S+B and the background-only fits two ways:
the template goodness of fit of ATL-PHYS-PUB-2020-028, Sec. 3.3.3 (p of
the Asimov's chi2, the shapes' mismatch alone; lenient) and the p a
typical toy would get (p of chi2 + ndf; stricter, the toy fits agree
with it). The numbers go to <outdir>/<tag>_single/diag_asimov_<tag>_<r>.json.
Its plots show only the chi2 p of combine's S+B toy fits (the template p
is ~1 for any shape the data cannot tell apart, however biased).
"""

import argparse
import glob
import math
import os

import ROOT

import biasStudy as bs
from fitlib import config, style, toyGof
from fitlib.gof import GOF_THRESHOLD

WINDOW = (120.0, 130.0)     # the signal window the integrals are over
NSUB = 20                   # grid points per plot bin for the curves
TRUTH_RGB = (200, 30, 30)
FIT_RGB = (31, 90, 180)
BONLY_RGB = (230, 120, 0)
SIG_RGB = (190, 190, 190)
R_WIDTH = 20.0              # this fit's r range: mu_inj +/- R_WIDTH sigma_r


# ---------------------------------------------------------------------------
# the model
# ---------------------------------------------------------------------------

class Model:
    """The pieces of a text2workspace workspace the diagnosis needs.

    x        the observable
    add      the channel's extended S+B RooAddPdf
    terms    [(pdf, yield, is_background)] of `add`
    r        the signal strength
    fixed    the constrained nuisances and MH: fixed at nominal here
    """

    def __init__(self, w, x, add, terms, members, set_index, r, fixed,
                 names):
        self.x, self.add, self.terms = x, add, terms
        self.set_index, self.r = set_index, r
        self.fixed, self.names = fixed, names
        self.nset = ROOT.RooArgSet(x)
        params = bs.member_params(members, self.nset,
                                  keep={r.GetName()} | set(fixed))
        self.frozen = bs.others_frozen(params)
        self.vars = {v.GetName(): v for v in w.allVars()}
        self.start = {n: (v.getVal(), v.isConstant())
                      for n, v in self.vars.items()}

    def reset(self):
        """Every parameter back to the workspace's (pre-fit) value."""
        for n, (val, const) in self.start.items():
            v = self.vars[n]
            v.setConstant(False)
            v.setVal(val)
            v.setConstant(const)
        for n in self.fixed:
            if n in self.vars:
                self.vars[n].setConstant(True)

    def select(self, i):
        """Function i, the others' parameters frozen."""
        self.set_index(i)
        for n in self.frozen[i]:
            if n in self.vars:
                self.vars[n].setConstant(True)

    def density(self, xs, background=None):
        """Expected events per GeV at each x in xs: all terms, or only the
        background (True) or only the signal (False) ones."""
        out = [0.0] * len(xs)
        for pdf, coef, is_bkg in self.terms:
            if background is not None and is_bkg != background:
                continue
            n = coef.getVal()
            for k, v in enumerate(xs):
                self.x.setVal(v)
                out[k] += n * pdf.getVal(self.nset)
        return out


def load_model(t2w, tag):
    w, multi, x, add = bs.load_channel(t2w, tag)
    members = [multi.getPdf(i) for i in range(multi.getNumPdfs())]
    terms = [(p, c, bool(p.dependsOn(multi)))
             for p, c in zip(add.pdfList(), add.coefList())]
    index = w.cat(f"pdfindex_{tag}")
    # constant, so the minimizer never sees it: ROOT 6.22's RooMinimizerFcn
    # can throw removing a floating category from its parameter list
    index.setConstant(True)
    fixed = sorted(bs.constrained_nuisances(w)) + ["MH"]
    names = [bs.short_name(p.GetName(), tag) for p in members]
    return Model(w, x, add, terms, members, index.setIndex, w.var("r"),
                 fixed, names)


# ---------------------------------------------------------------------------
# data and fit
# ---------------------------------------------------------------------------

def read_toy(path, k, x):
    """Toy k (1-based, as combine counts) of a GenerateOnly --saveToys
    file, binned in x's binning."""
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        raise SystemExit(f"cannot open {path}")
    ds = f.Get(f"toys/toy_{k}")
    if not ds:
        raise SystemExit(f"{path}: no toys/toy_{k}")
    dh = ROOT.RooDataHist(f"toy_{k}_binned", "toy", ROOT.RooArgSet(x), ds)
    f.Close()
    return dh


def asimov(model):
    """The expected S+B of the current state, binned in x's binning."""
    return model.add.generateBinned(ROOT.RooArgSet(model.x),
                                    ROOT.RooFit.ExpectedData())


def fit(model, data, minos=False):
    """S+B fit of the current function to data. Returns (status, mu,
    Hesse error on mu, MINOS errors (lo, hi) on mu). The MINOS
    errors are the likelihood crossings, 2 Delta NLL = 1 with the other
    parameters profiled, lo <= 0 <= hi: run only with minos=True (else
    None, None), and None for a side MINOS did not find."""
    nll = model.add.createNLL(data, ROOT.RooFit.Extended(True),
                              ROOT.RooFit.Offset(True))
    m = ROOT.RooMinimizer(nll)
    m.setMinimizerType("Minuit2")
    m.setPrintLevel(-1)
    m.setPrintEvalErrors(-1)
    m.setStrategy(1)
    m.minimize("Minuit2", "Migrad")
    m.minimize("Minuit2", "Migrad")
    m.hesse()
    hesse = model.r.getError()
    lo = hi = None
    if minos:
        m.minos(ROOT.RooArgSet(model.r))
        if model.r.hasAsymError():
            lo, hi = model.r.getErrorLo(), model.r.getErrorHi()
            lo = lo if lo < 0 else None
            hi = hi if hi > 0 else None
    res = m.save()
    return (res.status(), model.r.getVal(), hesse, (lo, hi))


def side_error(mu, r_inj, minos_err, rrange):
    """The error on mu on the side facing r_inj, as biasStudy.py takes it
    from combine's fits: the upper MINOS error if mu < r_inj, else the
    lower one. None if MINOS found no crossing on that side, or found it
    at an edge of the r range (the minimum of the likelihood on that side
    is outside it). Returns (sigma, side)."""
    side = "hi" if mu < r_inj else "lo"
    lo, hi = minos_err
    e = hi if side == "hi" else lo
    if e is None:
        return None, side
    edge = bs.EDGE_FRAC * (rrange[1] - rrange[0])
    bound = mu + e
    if bound > rrange[1] - edge or bound < rrange[0] + edge:
        return None, side
    return abs(e), side


def fit_bonly(model, data):
    """Background-only fit of the current function to data over the full
    range: r fixed at 0, everything else as in fit(). Returns the status
    and the number of parameters it floated (r not among them); r is
    floating again afterwards."""
    r = model.r
    const = r.isConstant()
    r.setRange(min(r.getMin(), 0.0), max(r.getMax(), 0.0))
    r.setVal(0.0)
    r.setConstant(True)
    status = fit(model, data)[0]
    npar = free_params(model)
    r.setConstant(const)
    return status, npar


def free_params(model):
    """The parameters a fit floats (the observable aside): the chi2 ndf
    subtracts them."""
    xname = model.x.GetName()
    return sum(1 for v in model.vars.values()
               if not v.isConstant() and v.GetName() != xname)


def grid(lo, hi, nbins, nsub=NSUB):
    """Midpoints of nsub sub-intervals of every plot bin."""
    step = (hi - lo) / float(nbins * nsub)
    return [lo + (k + 0.5) * step for k in range(nbins * nsub)], step


def per_bin(dens, nsub, step):
    """Events per plot bin from densities on the grid."""
    return [sum(dens[b * nsub:(b + 1) * nsub]) * step
            for b in range(len(dens) // nsub)]


def window_integral(xs, dens, step, lo=WINDOW[0], hi=WINDOW[1]):
    return sum(d for v, d in zip(xs, dens) if lo <= v < hi) * step


# ---------------------------------------------------------------------------
# what combine found for the cell
# ---------------------------------------------------------------------------

def cell_gof(outdir, prefix):
    """The chi2 p-values of the cell's combine toy fits (biasStudy.py's
    gof_<fit stem>.json): {seed: {iToy: p}}, empty if there are none."""
    out = {}
    for path in sorted(glob.glob(os.path.join(outdir,
                                              f"gof_{prefix}_s*.json"))):
        seed = int(path[:-len(".json")].rsplit("_s", 1)[1])
        toys = config.read_json(path).get("toys", {})
        out[seed] = {int(k): v[2] for k, v in toys.items()}
    return out


def diag_rrange(meta, key, r_inj, width):
    """This script's r range: r_inj -/+ width * sigma_r, sigma_r the one
    biasStudy.py found, the lower edge kept at the run's if that was
    raised to the S+B >= 0 floor; the run's own range if it was not made
    from sigma_r (--rrange, or the fallback)."""
    lo, hi = meta["rrange"][key]
    if meta["rrange_source"][key] != "asimov":
        return [lo, hi], "the bias run's"
    run_width = meta["r_width"][key]
    sig = (hi - r_inj) / run_width
    new_lo = r_inj - width * sig
    if lo > r_inj - run_width * sig + 1e-6 * sig:     # floored
        new_lo = max(new_lo, lo)
    return [new_lo, r_inj + width * sig], f"#pm{width:g} #sigma_{{r}}"


def combine_cell(outdir, prefix, seed, rrange, ntoys, args):
    """Combine's toy fits of the cell: (pulls, every toy's mu_fit, the
    dropped toys {reason: count}, the cell's combine_* numbers)."""
    files = sorted(glob.glob(os.path.join(outdir, f"fit_{prefix}_s*.root")))
    rows = {path: bs.read_singles(path) for path in files}
    pulls, _, _, drop = bs.pulls_of(rows, args.inject, rrange, ntoys)
    mus = [t["best"] for toys in rows.values() for t in toys.values()
           if "best" in t]
    own = os.path.join(outdir, f"fit_{prefix}_s{seed}.root")
    gof = cell_gof(outdir, prefix)
    return pulls, mus, drop, {
        "combine_mu": (None if args.asimov else
                       rows.get(own, {}).get(args.toy, {}).get("best")),
        "combine_mean_pull": sum(pulls) / len(pulls) if pulls else None,
        "combine_median_pull": toyGof.median(pulls) if pulls else None,
        "combine_toys": len(mus),
        "combine_chi2_p": (None if args.asimov else
                           gof.get(seed, {}).get(args.toy)),
        "combine_gof": toyGof.summarize_p(
            [p for toys in gof.values() for p in toys.values()])}


# ---------------------------------------------------------------------------
# plot
# ---------------------------------------------------------------------------

def color(rgb):
    return ROOT.TColor.GetColor(*rgb)


def label(pad, right):
    """CMS Internal on the left and `right` on the right, above the frame."""
    t = style.latex(0.05)
    y = 1 - 0.75 * pad.GetTopMargin()
    t.DrawLatex(pad.GetLeftMargin(), y, "#bf{CMS} #it{Internal}")
    t.SetTextAlign(31)
    t.SetTextSize(0.042)
    t.DrawLatex(1 - pad.GetRightMargin(), y, right)
    return t


def axis_sizes(h, size=0.05):
    for ax in (h.GetXaxis(), h.GetYaxis()):
        ax.SetTitleSize(size)
        ax.SetLabelSize(0.9 * size)
    h.GetYaxis().SetTitleOffset(1.4)


def draw_cell(d, outbase, pdf):
    """The four panels of one cell; `d` holds everything to draw."""
    style.setup_style()
    c = ROOT.TCanvas(f"c_{os.path.basename(outbase)}", "", 1300, 850)
    keep = []
    p_mass = ROOT.TPad("p_mass", "", 0.0, 0.32, 0.64, 1.0)
    p_res = ROOT.TPad("p_res", "", 0.0, 0.0, 0.64, 0.32)
    p_pull = ROOT.TPad("p_pull", "", 0.64, 0.5, 1.0, 1.0)
    p_mu = ROOT.TPad("p_mu", "", 0.64, 0.0, 1.0, 0.5)
    for p in (p_mass, p_res, p_pull, p_mu):
        p.SetLeftMargin(0.13)
        p.SetRightMargin(0.04)
        c.cd()
        p.Draw()
    p_mass.SetTopMargin(0.09)
    p_mass.SetBottomMargin(0.02)
    p_res.SetTopMargin(0.03)
    p_res.SetBottomMargin(0.30)
    for p in (p_pull, p_mu):
        p.SetTopMargin(0.09)
        p.SetBottomMargin(0.16)
        p.SetLeftMargin(0.16)

    edges = d["edges"]
    width = edges[1] - edges[0]

    # --- mass
    p_mass.cd()
    h = d["data"]
    h.SetMarkerStyle(20)
    h.SetMarkerSize(0.6)
    h.SetLineColor(ROOT.kBlack)
    hi = max(h.GetMaximum(), max(d["truth_b"]))
    lo_y = min(h.GetBinContent(b) for b in range(1, h.GetNbinsX() + 1))
    h.SetMaximum(hi + 0.6 * (hi - lo_y))
    h.SetMinimum(max(0.0, lo_y - 0.15 * (hi - lo_y)))
    h.GetYaxis().SetTitle(f"events / {width:g} GeV")
    h.GetXaxis().SetLabelSize(0)
    h.GetYaxis().SetTitleSize(0.05)
    h.GetYaxis().SetLabelSize(0.045)
    h.GetYaxis().SetTitleOffset(1.25)
    h.Draw("E1")

    def curve(values, rgb, lstyle, name):
        g = ROOT.TGraph(len(d["xs"]))
        g.SetName(name)
        for k, (v, y) in enumerate(zip(d["xs"], values)):
            g.SetPoint(k, v, y * width)
        g.SetLineColor(color(rgb))
        g.SetLineStyle(lstyle)
        g.SetLineWidth(2)
        g.Draw("L same")
        keep.append(g)
        return g

    # the B-only fit first, under the others: it sits close to them away
    # from the peak
    g_b0 = curve(d["dens_fit_b0"], BONLY_RGB, 1, "g_b0")
    g_tb = curve(d["dens_truth_b"], TRUTH_RGB, 1, "g_tb")
    g_fsb = curve(d["dens_fit_sb"], FIT_RGB, 1, "g_fsb")
    g_fb = curve(d["dens_fit_b"], FIT_RGB, 2, "g_fb")
    h.Draw("E1 same")
    leg = style.legend(0.52, 0.62, 0.95, 0.89, 0.042)
    leg.AddEntry(h, d["data_label"], "pe")
    leg.AddEntry(g_tb, f"truth background: {d['truth']}", "l")
    leg.AddEntry(g_fsb, f"fit S+B: {d['fit']}", "l")
    leg.AddEntry(g_fb, "fit, its background", "l")
    leg.AddEntry(g_b0, f"B-only fit (#mu = 0): {d['fit']}", "l")
    leg.Draw()
    keep.append(leg)
    lat = style.latex(0.036)
    x0, y0 = 0.50, 0.57
    for k, line in enumerate(d["text"]):
        lat.DrawLatex(x0, y0 - 0.048 * k, line)
    keep.append(lat)
    keep.append(label(p_mass, d["header"]))

    # --- residual
    p_res.cd()
    res = h.Clone("h_res")
    res.SetDirectory(0)
    for b in range(1, res.GetNbinsX() + 1):
        res.SetBinContent(b, h.GetBinContent(b) - d["fit_sb"][b - 1])
        res.SetBinError(b, h.GetBinError(b))
    sig = ROOT.TH1D("h_sig", "", len(edges) - 1, edges[0], edges[-1])
    db = ROOT.TH1D("h_db", "", len(edges) - 1, edges[0], edges[-1])
    for hh in (sig, db):
        hh.SetDirectory(0)
    for b in range(1, sig.GetNbinsX() + 1):
        sig.SetBinContent(b, d["truth_s"][b - 1])
        db.SetBinContent(b, d["fit_b"][b - 1] - d["truth_b"][b - 1])
    vals = ([res.GetBinContent(b) + s * res.GetBinError(b)
             for b in range(1, res.GetNbinsX() + 1) for s in (-1, 1)]
            + [db.GetBinContent(b) for b in range(1, db.GetNbinsX() + 1)]
            + [sig.GetMaximum()])
    span = max(abs(v) for v in vals) * 1.15 or 1.0
    res.SetMaximum(span)
    res.SetMinimum(-span)
    res.GetYaxis().SetTitle("events")
    res.GetXaxis().SetTitle("m_{#mu#mu} [GeV]")
    for ax, size in ((res.GetXaxis(), 0.11), (res.GetYaxis(), 0.10)):
        ax.SetTitleSize(size)
        ax.SetLabelSize(0.09)
    res.GetYaxis().SetTitleOffset(0.55)
    res.GetYaxis().SetNdivisions(505)
    res.Draw("E1")
    sig.SetFillColor(color(SIG_RGB))
    sig.SetLineColor(color(SIG_RGB))
    sig.Draw("HIST same")
    db.SetLineColor(color(FIT_RGB))
    db.SetLineWidth(2)
    db.Draw("HIST same")
    zero = ROOT.TLine(edges[0], 0, edges[-1], 0)
    zero.SetLineStyle(3)
    zero.Draw()
    res.Draw("E1 same")
    leg2 = style.legend(0.15, 0.78, 0.95, 0.96, 0.075)
    leg2.SetNColumns(3)
    leg2.AddEntry(res, "data - fit S+B", "pe")
    leg2.AddEntry(db, "fit B - truth B", "l")
    leg2.AddEntry(sig, f"signal, #mu = {d['r_inj']:g}", "f")
    leg2.Draw()
    keep += [res, sig, db, zero, leg2]

    # --- pulls of the cell
    p_pull.cd()
    pulls = d["pulls"]
    if pulls:
        lo = min(-5.0, math.floor(min(pulls)))
        hi = max(5.0, math.ceil(max(pulls)))
        hp = ROOT.TH1D("h_pulls", ";Bias = (#mu_{fit} - #mu_{inj}) / "
                       "#sigma_{#mu};toys", 50, lo, hi)
        hp.SetDirectory(0)
        for p in pulls:
            hp.Fill(p)
        hp.SetFillColor(color(bs.PULL_FILL_RGB))
        hp.SetLineColor(color(bs.PULL_LINE_RGB))
        hp.SetMaximum(1.8 * hp.GetMaximum())     # room for the text
        axis_sizes(hp)
        hp.Draw("HIST")
        keep.append(hp)
        n = len(pulls)
        lines = [f"{d['truth']} toys, fit {d['fit']}",
                 f"valid fits: {n} / {n + sum(d['drop'].values())}",
                 "mean %+.2f, median %+.2f" % (d["pull_mean"],
                                               d["pull_median"])]
        dropped = ", ".join(f"{k} {v}" for k, v in d["drop"].items() if v)
        if dropped:
            lines.append(f"dropped: {dropped}")
        g = d["gof"]
        lines.append("#chi^{2} p > %g: %.0f%% of %d, median p %.2g"
                     % (g["threshold"], 100 * g["frac_pass"], g["n"],
                        g["median_p"]) if g.get("n") else
                     "#chi^{2} p: none (no gof_*.json)")
        t = style.latex(0.045)
        for k, line in enumerate(lines):
            t.DrawLatex(0.20, 0.85 - 0.06 * k, line)
        keep.append(t)
    else:
        t = ROOT.TLatex(0.2, 0.5, "no combine fits for this cell")
        t.SetNDC()
        t.Draw()
        keep.append(t)

    # --- mu_fit of the cell
    p_mu.cd()
    lo, hi = d["rplot"]             # this fit's range; combine's is d["rrange"]
    hm = ROOT.TH1D("h_mu", ";#mu_{fit} (combine);toys", 60, lo, hi)
    hm.SetDirectory(0)
    for v in d["mus"]:
        hm.Fill(min(max(v, lo + 1e-9), hi - 1e-9))
    outside = sum(1 for v in d["mus"] if v < lo or v > hi)
    hm.SetFillColor(color(bs.PULL_FILL_RGB))
    hm.SetLineColor(color(bs.PULL_LINE_RGB))
    hm.SetMaximum(1.8 * max(hm.GetMaximum(), 1))   # room for the text
    axis_sizes(hm)
    hm.Draw("HIST")
    l_inj = ROOT.TLine(d["r_inj"], 0, d["r_inj"], hm.GetMaximum())
    l_inj.SetLineColor(color(TRUTH_RGB))
    l_inj.SetLineStyle(2)
    l_inj.SetLineWidth(2)
    l_inj.Draw()
    clo, chi = d["rrange"]
    edge = bs.EDGE_FRAC * (chi - clo)
    at_edge = sum(1 for v in d["mus"] if v < clo + edge or v > chi - edge)
    t = style.latex(0.045)
    t.DrawLatex(0.20, 0.85, f"this fit and the axis: [{lo:.3g}, {hi:.3g}] "
                            f"({d['rnote']})")
    t.DrawLatex(0.20, 0.79, f"combine: [{clo:.3g}, {chi:.3g}], at an edge "
                            f"{at_edge} / {len(d['mus'])}")
    lines = [f"#mu_{{inj}} = {d['r_inj']:g} (red)"
             + (", median #mu_{fit} = %.3g" % toyGof.median(d["mus"])
                if d["mus"] else "")]
    if outside:
        lines.append(f"off the axis (in the end bins): {outside}")
    for k, line in enumerate(lines):
        t.DrawLatex(0.20, 0.73 - 0.06 * k, line)
    keep += [hm, l_inj, t]

    c.cd()
    style.save(c, outbase, pdf)
    return at_edge


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def fit_cell(model, data, h, i, j, xs, step, drange, r_inj):
    """The background-only and the S+B fit of function j to data: (the
    cell's fit numbers, the S+B, its background and the B-only densities
    on the grid)."""
    # background only, over the full range (r = 0): the chi2 counts the
    # free parameters, r not among them
    model.reset()
    model.select(j)
    b0_status, b0_npar = fit_bonly(model, data)
    fit_b0 = model.density(xs)
    b0_chi2, b0_ndf, b0_p = toyGof.chi2_pvalue(
        h, per_bin(fit_b0, NSUB, step), b0_npar)
    model.reset()
    model.select(j)
    model.r.setRange(*drange)
    model.r.setVal(r_inj)
    status, mu, err, (lo_e, hi_e) = fit(model, data, minos=True)
    # sigma_mu: the MINOS error facing mu_inj, as the toys' pulls take it
    sig, side = side_error(mu, r_inj, (lo_e, hi_e), drange)
    sig_src = "minos_" + side
    if sig is None:
        sig, sig_src = err, "hesse"
        print(f"  !! {model.names[i]} <- {model.names[j]}: no MINOS crossing "
              f"on the {side} side; the Bias uses the Hesse error")
    fit_sb = model.density(xs)
    fit_b = model.density(xs, True)
    # toyGof's chi2 in the plot bins: r and the free parameters counted
    # (MH and the constrained nuisances are fixed here)
    chi2, ndf, pval = toyGof.chi2_pvalue(h, per_bin(fit_sb, NSUB, step),
                                         free_params(model))
    c = {"mu": mu, "mu_err": err, "mu_err_lo": lo_e, "mu_err_hi": hi_e,
         "sigma_mu": sig, "sigma_mu_from": sig_src, "status": status,
         "bias": (mu - r_inj) / sig if sig > 0 else float("nan"),
         "bias_hesse": (mu - r_inj) / err if err > 0 else float("nan"),
         "chi2": chi2, "ndf": ndf, "pvalue": pval,
         "bonly_status": b0_status, "bonly_chi2": b0_chi2,
         "bonly_ndf": b0_ndf, "bonly_pvalue": b0_p,
         "pvalue_typical": typical_p(chi2, ndf),
         "bonly_pvalue_typical": typical_p(b0_chi2, b0_ndf)}
    return c, fit_sb, fit_b, fit_b0


def cell_text(c, asimov):
    """The lines of numbers on the mass panel, from the cell's numbers."""
    win = "%g-%g GeV" % WINDOW
    mu, lo_e, hi_e = c["mu"], c["mu_err_lo"], c["mu_err_hi"]
    mu_line = ("#mu_{fit} = %.3f^{%+.3f}_{%+.3f}" % (mu, hi_e, lo_e)
               if lo_e is not None and hi_e is not None else
               "#mu_{fit} = %.3f #pm %.3f (Hesse)" % (mu, c["mu_err"]))
    cmu, cp, g = c["combine_mu"], c["combine_chi2_p"], c["combine_gof"]
    if asimov:
        # only the S+B fits to the toys: not the Asimov's own chi2 p (~1
        # for any shape the data cannot tell apart), and no B-only line
        # (combine fits no B-only toys)
        gof_lines = [
            "S+B: #chi^{2} p %.2g (toy median), %.0f%% > %g"
            % (g["median_p"], 100 * g["frac_pass"], g["threshold"])
            if g.get("n") else "S+B: #chi^{2} p of the toys: no toy fits"]
    else:
        b0_flag = ("" if c["bonly_status"] == 0
                   else f" (status {c['bonly_status']})")
        gof_lines = [
            "S+B: #chi^{2} / ndf = %.0f / %d, p = %.2g" % (
                c["chi2"], max(c["ndf"], 1), c["pvalue"]),
            "B only: #chi^{2} / ndf = %.0f / %d, p = %.2g%s" % (
                c["bonly_chi2"], max(c["bonly_ndf"], 1), c["bonly_pvalue"],
                b0_flag)]
    text = [
        mu_line + ", Bias %+.2f (status %d)" % (c["bias"], c["status"]),
        ("" if cmu is None else
         "combine, same toy: #mu_{fit} = %.3f" % cmu
         + ("" if cp is None else ", #chi^{2} p = %.2g" % cp)),
        "B_{fit} - B_{truth} in %s: %+.0f events" % (win, c["delta_b_window"]),
        "S(#mu_{inj}) in %s: %.0f events" % (win, c["s_window"]),
    ] + gof_lines
    return [t for t in text if t]


def fmt_p(p):
    """A p-value for the printout; "-" when there is none (ndf <= 0)."""
    return "-" if p is None else f"{p:.2g}"


def cell_line(truth, fitname, c, asimov):
    """The cell's line of the printout."""
    p_sb, p_b0 = ((c["pvalue_typical"], c["bonly_pvalue_typical"]) if asimov
                  else (c["pvalue"], c["bonly_pvalue"]))
    cmu, g = c["combine_mu"], c["combine_gof"]
    return (f"  {truth:>10} <- {fitname:<10} mu {c['mu']:+8.3f} +- "
            f"{c['sigma_mu']:6.3f} ({c['sigma_mu_from']}; "
            f"Hesse {c['mu_err']:.3f})  Bias {c['bias']:+6.2f}"
            + ("" if cmu is None else f" (combine {cmu:+8.3f})")
            + f"  dB(window) {c['delta_b_window']:+9.0f}"
              f"  S {c['s_window']:7.0f}"
            + f"  p{' (typical toy)' if asimov else ''} "
              f"S+B {fmt_p(p_sb)} B-only {fmt_p(p_b0)}"
            + "  combine pulls: mean "
            + ("%+7.2f median %+6.2f" % (c["combine_mean_pull"],
                                         c["combine_median_pull"])
               if c["combine_mean_pull"] is not None else "   -")
            + f"  at r edge {c['combine_at_r_edge']}/{c['combine_toys']}"
            + ("  combine p>%g: %.0f%%" % (g["threshold"],
                                           100 * g["frac_pass"])
               if g.get("n") else ""))


def diagnose_tag(tag, args):
    outdir = bs.tag_outdir(tag, args)
    meta = bs.load_meta(outdir, tag, "run biasStudy.py --mode single first")
    if meta is None:
        return None
    key = bs.rlabel(args.inject)
    if key not in meta["rrange"]:
        print(f"\n=== {tag} === no toys at r = {args.inject:g}")
        return None
    rrange = meta["rrange"][key]            # the combine fits'
    drange, rnote = diag_rrange(meta, key, args.inject, args.r_width)
    model = load_model(meta["workspace"], tag)
    names = model.names
    fits = [j for j in meta["fits"] if not args.fit or names[j] in args.fit]
    truths = [i for i in range(len(names))
              if not args.truth or names[i] in args.truth]
    x = model.x
    if args.fit_bins:
        x.setBins(args.fit_bins)
    lo, hi = x.getMin(), x.getMax()
    nplot = int(round((hi - lo) / args.plot_bin_width))
    edges = [lo + k * (hi - lo) / nplot for k in range(nplot + 1)]
    xs, step = grid(lo, hi, nplot)

    category = tag.split("_")[0]
    sub = f"bias_diag_{tag}_{key}" + ("_asimov" if args.asimov else "")
    plotdir = os.path.join(args.plotdir, category, sub)
    os.makedirs(plotdir, exist_ok=True)
    print(f"\n=== {tag}, r = {args.inject:g} ===")
    print(f"  workspace : {meta['workspace']}")
    print(f"  fixed     : {', '.join(model.fixed)} (at nominal)")
    print(f"  r range   : [{drange[0]:.3g}, {drange[1]:.3g}] here, "
          f"[{rrange[0]:.3g}, {rrange[1]:.3g}] in the combine fits")
    print(f"  plots     : {plotdir}/")
    table = {}
    for i in truths:
        truth = names[i]
        seed = args.seed + 1000 * i + args.job
        toys = os.path.join(outdir, f"toys_gen{i}_{key}_s{seed}.root")
        # the truth: its background and signal, at the pre-fit values
        model.reset()
        model.select(i)
        model.r.setVal(args.inject)
        truth_b = model.density(xs, True)
        truth_s = model.density(xs, False)
        s_win = window_integral(xs, truth_s, step)
        if args.asimov:
            data = asimov(model)
            data_label = f"Asimov of {truth}, #mu = {args.inject:g}"
        else:
            if not os.path.isfile(toys):
                print(f"  {truth}: no {toys}; skipped")
                continue
            data = read_toy(toys, args.toy, x)
            data_label = f"{truth} toy {args.toy} (job s{seed})"
        h = toyGof.binned(data, x, edges, f"h_data_{i}")
        for j in fits:
            fitname = names[j]
            c, fit_sb, fit_b, fit_b0 = fit_cell(model, data, h, i, j, xs,
                                                step, drange, args.inject)
            c["delta_b_window"] = (window_integral(xs, fit_b, step)
                                   - window_integral(xs, truth_b, step))
            c["s_window"] = s_win
            pulls, mus, drop, combine = combine_cell(
                outdir, f"gen{i}_fit{j}_{key}", seed, rrange, meta["ntoys"],
                args)
            c.update(combine)
            d = {"edges": edges, "xs": xs,
                 "data": h.Clone(f"h_{i}_{j}"), "data_label": data_label,
                 "truth": truth, "fit": fitname, "r_inj": args.inject,
                 "dens_truth_b": truth_b, "dens_fit_sb": fit_sb,
                 "dens_fit_b": fit_b, "dens_fit_b0": fit_b0,
                 "truth_b": per_bin(truth_b, NSUB, step),
                 "truth_s": per_bin(truth_s, NSUB, step),
                 "fit_b": per_bin(fit_b, NSUB, step),
                 "fit_sb": per_bin(fit_sb, NSUB, step),
                 "pulls": pulls, "pull_mean": c["combine_mean_pull"],
                 "pull_median": c["combine_median_pull"], "mus": mus,
                 "drop": drop, "gof": c["combine_gof"],
                 "rrange": rrange, "rplot": drange, "rnote": rnote,
                 "text": cell_text(c, args.asimov),
                 "header": f"{tag}, #mu_{{inj}} = {args.inject:g}"}
            c["combine_at_r_edge"] = draw_cell(d, os.path.join(
                plotdir, f"{truth}__fit_{fitname}"), args.pdf)
            table.setdefault(fitname, {})[truth] = c
            print(cell_line(truth, fitname, c, args.asimov))
    if args.asimov and table:
        print_expected(table, names, truths, args.threshold)
        config.write_json(
            os.path.join(outdir, f"diag_asimov_{tag}_{key}.json"),
            {"tag": tag, "r_inj": args.inject, "r_range": rrange,
             "r_range_here": drange, "fixed_at_nominal": model.fixed,
             "cells": table})
    return table


def typical_p(chi2, ndf):
    """The chi2 p a typical toy would get from the chi2 of a fit to the
    Asimov (the shapes' mismatch alone): a toy adds its Poisson scatter,
    ndf on average, so p(chi2 + ndf; ndf)."""
    if chi2 is None or ndf is None or ndf <= 0:
        return None
    return ROOT.TMath.Prob(chi2 + ndf, ndf)


def print_expected(table, names, truths, threshold):
    """The --asimov matrices, per fit and truth: the expected Bias (MINOS
    and Hesse), and the template and typical-toy chi2 p of the S+B and the
    background-only fit."""
    cols = [names[i] for i in truths]

    def matrix(title, key, fmt, bad):
        print(f"\n  {title}")
        print("  " + " " * 12 + "".join(f"{c:>11}" for c in cols))
        for fitname, row in table.items():
            cells = []
            for c in cols:
                v = row.get(c, {}).get(key)
                if v is None or v != v:
                    cells.append(f"{'-':>11}")
                else:
                    cells.append(fmt % v + ("*" if bad(v) else " "))
            print(f"  {fitname:<12}" + "".join(cells))

    matrix("expected Bias from the Asimov of each truth, sigma_mu the MINOS "
           "error facing mu_inj (rows: fit, columns: truth; * = above the "
           "threshold)", "bias", "%+10.2f", lambda b: abs(b) >= threshold)
    matrix("the same with the Hesse (symmetric) error, for comparison",
           "bias_hesse", "%+10.2f", lambda b: abs(b) >= threshold)
    fallback = [(f, t) for f, row in table.items() for t, c in row.items()
                if c.get("sigma_mu_from") == "hesse"]
    if fallback:
        print("  Hesse error used (no MINOS crossing facing mu_inj): "
              + ", ".join(f"{t} <- {f}" for f, t in fallback))
    for fit, key in (("S+B fit", "pvalue"),
                     ("background-only fit (r = 0)", "bonly_pvalue")):
        matrix(f"chi2 p of the {fit} to the Asimov, template (ATLAS "
               f"note; * = below {GOF_THRESHOLD:g})", key, "%10.2g",
               lambda p: p < GOF_THRESHOLD)
        matrix(f"chi2 p of the {fit}, typical toy (p of chi2 + ndf; "
               f"* = below {GOF_THRESHOLD:g})", key + "_typical", "%10.2g",
               lambda p: p < GOF_THRESHOLD)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat")
    ap.add_argument("-b", "--bins", nargs="+", required=True)
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--outdir", default="BIAS",
                    help="biasStudy.py's --outdir (default BIAS)")
    ap.add_argument("--plotdir",
                    default=os.path.expanduser("~/public_html/HmumuFits/bias"))
    ap.add_argument("--inject", type=float, default=1.0)
    ap.add_argument("--truth", nargs="+", default=None, metavar="NAME",
                    help="only these truths (default all)")
    ap.add_argument("--fit", nargs="+", default=None, metavar="NAME",
                    help="only these fit functions (default all)")
    ap.add_argument("--toy", type=int, default=1,
                    help="which toy of the job to fit (1-based, default 1)")
    ap.add_argument("--job", type=int, default=0,
                    help="which job's toys: seed = --seed + 1000*truth + job "
                         "(default 0, the first)")
    ap.add_argument("--seed", type=int, default=12345,
                    help="biasStudy.py's --seed (default 12345)")
    ap.add_argument("--asimov", action="store_true",
                    help="fit the truth's Asimov instead of a toy, and print "
                         "the matrix of expected Biases")
    ap.add_argument("--r-width", type=float, default=R_WIDTH, metavar="N",
                    help="this fit's r range, and the mu_fit axis: mu_inj "
                         "+/- N sigma_r, sigma_r biasStudy.py's (default "
                         "%g; the combine fits keep their own)" % R_WIDTH)
    ap.add_argument("--fit-bins", type=int, default=None,
                    help="bins of the observable for the fit (default: the "
                         "workspace's)")
    ap.add_argument("--plot-bin-width", type=float, default=1.0,
                    help="GeV per plot bin (default 1)")
    ap.add_argument("--threshold", type=float, default=bs.PULL_THRESHOLD)
    ap.add_argument("--pdf", action="store_true")
    ap.set_defaults(mode="single")          # for bs.tag_outdir
    args = ap.parse_args()
    for b in args.bins:
        diagnose_tag(f"{args.category}_{b}_{args.year}", args)


if __name__ == "__main__":
    main()
