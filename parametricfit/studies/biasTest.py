"""
biasTest.py -- the background-bias test with RooFit alone: no Combine, no
RooMultiPdf. An independent check of bkgFit.py + biasStudy.py --mode single.

Shared with the chain: the PDFs (fitlib/), and the fits being checked.
Written again here: the S+B model, the fit, the toys, the pull.

    Bias = (S_fit - S_inj) / sigma_S, sigma_S the MINOS error facing S_inj

Steps
-----
closure   every function fitted to its own Asimov (|Bias| < 0.05), and with
          --ntoys to its own toys (pull mean 0, width 1): is the fit sound?
minima    the chain's sideband fits against --starts random starts: did
          bkgFit.py find the best minimum, or a copy of the order below?
template  the ATLAS spurious signal (ATL-PHYS-PUB-2020-028): S+B fits to a
          background-only template, mH scanned over 120-130 GeV. A function
          passes if |S| < 20% of its error at every mH, after taking off 1
          sigma of the template's own statistics, and chi2 p > 1% with the
          template's errors
matrix    truth x fit matrix, on Asimovs or with --ntoys on toys; --compare
          puts it next to biasStudy.py's bias_<tag>_<r>_matrix.json
toys      Combine's own toys refitted here, toy by toy against its fits

Input (one of)
--------------
(nothing)             a synthetic spectrum: FEWZ x Bern3, --nbkg events
--template FILE:HIST  a background histogram, scaled to --nbkg if given
--json FILE           Bkg_<tag>_params.json of bkgFit.py. The signal is the
                      Signal_<tag>_params.json next to it (or --signal). The
                      data file is read by minima and --truth-fits best
                      only, and its 120-130 GeV bins are dropped on reading.

--truth-fits: the sideband fits the truths are made from, "chain" (the
JSON's, or bkgFit.fit_candidate run here) or "best" (the lowest minimum of
the random starts). The two matrices differ where the chain missed one.

Not as in Combine: the lnN uncertainties are left out, CMS_scale_m and
CMS_res_m are fixed unless --nuisances (always floating in toys), and toys
are generated with those two at nominal.

--bin-width: a binned likelihood takes the PDF at the bin centre, which
biases S by an amount ~ width^2 x sqrt(events). Compare closure at 0.05
with the bins Combine's toys have (toys prints them).

--coarse-norm: the PDFs written as formulas (bwz*, landbern, pow) are
normalised numerically, and fitlib/ now does it to 1e-10. This goes back to
RooFit's default, ~3e-6 off: at 1e6 events ~0.04 in Bias (pow3 0.18), and
now and then a failed fit. The difference is what that cost older results.

Usage (conda or any ROOT >= 6.28, from parametricfit/)
-----
    python -m studies.biasTest closure --ntoys 200 -j 6
    python -m studies.biasTest minima -j 6
    python -m studies.biasTest template --template hists.root:bkg --nbkg 7e5
    python -m studies.biasTest matrix --json WS/Bkg_ggHcat_bdt0_Run3_params.json \\
        --compare BIAS/ggHcat_bdt0_Run3_single/bias_ggHcat_bdt0_Run3_r1p00_matrix.json
    python -m studies.biasTest matrix --json ... --lumi-scale 0.45   # Run 2 size
    python -m studies.biasTest toys --json ... \\
        --combine BIAS/ggHcat_bdt0_Run3_single --truth exp3 --fit bwzredux3

Writes <outdir>/<step>_<tag>.json and, for template and matrix, a .png.
"""

import argparse
import glob
import math
import multiprocessing
import os
import re

import numpy as np
import ROOT

from fitlib import config, style
from fitlib import pdfDefinitions as pdefs
from fitlib.backgroundModel import dyBern, integration

ROOT.gROOT.SetBatch(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
integration.quiet_bin_integrator()
RF = ROOT.RooFit

LO, HI = config.XLOW, config.XHIGH
NBINS = 400             # 0.1 GeV: the sideband fits, as bkgFit.py
SR_LO, SR_HI = 120.0, 130.0                         # blinded, as bkgFit.py


def centres(nbins):
    return LO + (np.arange(nbins) + 0.5) * (HI - LO) / nbins


CENTRES = centres(NBINS)
IN_SR = (CENTRES > SR_LO) & (CENTRES < SR_HI)
SB_RANGE = "btLow,btHigh"

DEFAULT_FUNCTIONS = ["bwzredux3", "bwzgamma", "fewzbern3", "exp3", "pow3",
                     "landbern3"]
SYNTH_COEFS = (0.95, 0.93, 0.97)    # FEWZ x Bern3's c_k = p_k^2
SYNTH_SIGNAL = {"mu": 125.0, "sigma": 1.7, "alphaL": 1.5, "nL": 5.0,
                "alphaR": 1.5, "nR": 5.0}

MISSED = 0.1            # 2 Delta NLL: a better minimum / the same fit
CLOSURE = 0.05          # |Bias| of a function on its own Asimov
AGREE = 0.05            # |Bias here - Combine's|, beyond the toys' error
MIN_CHI2_P = 0.01
RANGE_SIGMAS = 30.0     # S range, in sqrt(B) under the peak
EDGE_FRAC = 1e-3        # an interval this close to the range edge is at it
MH_SCAN = [120.0 + i for i in range(11)]


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------

def signal_from_json(path):
    """{mode: yield, DSCB parameters, shape uncertainties} of sigFit.py"""
    rec = config.read_json(path, missing="give --signal")
    out = {}
    for mode, r in sorted(rec["fits"].items()):
        if "parameters" in r:
            shape = r.get("shape_model", {})
            out[mode] = {
                "yield": r["normalization"]["integral"],
                "pars": {k: v["value"] for k, v in r["parameters"].items()},
                "scale_unc": shape.get("scale_unc"),
                "res_unc": shape.get("res_unc")}
    if not out:
        raise SystemExit(f"{path}: no fitted signal mode")
    return out


def histogram(path, name):
    """(contents, errors^2) of a TH1 over the fit window, on the 0.1 GeV
    bins"""
    f = ROOT.TFile.Open(path)
    h = f.Get(name) if f and not f.IsZombie() else None
    if not h:
        raise SystemExit(f"no {name} in {path}")
    val, err2 = np.zeros(NBINS), np.zeros(NBINS)
    for i in range(1, h.GetNbinsX() + 1):
        if LO < h.GetBinCenter(i) < HI:
            if h.GetBinWidth(i) > 1.001 * (HI - LO) / NBINS:
                raise SystemExit(f"{name}: bins wider than 0.1 GeV")
            k = int((h.GetBinCenter(i) - LO) / (HI - LO) * NBINS)
            val[k] += h.GetBinContent(i)
            err2[k] += h.GetBinError(i) ** 2
    f.Close()
    return val, err2


def load_config(args):
    """Everything the fits need, as plain numbers (it goes to the worker
    processes): tag, signal, nbkg, the functions, `spectrum` (the sideband
    fits' data, None for the synthetic one) and `chain`, the JSON's fits."""
    cfg = {"tag": "synthetic", "category": "ggHcat", "mc_core": None,
           "spectrum": None, "err2": None, "chain": None,
           "nuisances": args.nuisances or args.step == "toys",
           "nbins": int(round((HI - LO) / args.bin_width)),
           "coarse_norm": args.coarse_norm}
    functions, nbkg, sigfile = DEFAULT_FUNCTIONS, 1e6, args.signal
    if args.json:
        rec = config.read_json(args.json, missing="run bkgFit.py first")
        prov, wsdir = rec["provenance"], os.path.dirname(args.json)
        cfg.update(tag=prov["tag"], category=prov["category"],
                   mc_core=(rec["mc_core"] or {}).get("cores"),
                   chain=rec["candidates"])
        nbkg = rec["normalization"]["value"]
        sigfile = sigfile or os.path.join(
            wsdir, f"Signal_{cfg['tag']}_params.json")
        if not args.functions:      # those of the --members families cards
            import bkgOrders
            from fitlib import makeWorkspaces
            # JSONs from before bkgFit.py --single have the envelope only
            if "family_picks" not in rec:
                rec["family_picks"] = rec["envelope"]
            functions = makeWorkspaces.bkg_members(
                rec, "families", bkgOrders.orders_for(cfg["tag"]), args.json)
        if args.step == "minima" or args.truth_fits == "best":
            cfg["spectrum"], _ = histogram(
                os.path.join(wsdir, prov["data_file"]), f"data_{cfg['tag']}")
            cfg["spectrum"][IN_SR] = 0.0            # stay blind
    elif args.template:
        path, _, name = args.template.rpartition(":")
        cfg["spectrum"], cfg["err2"] = histogram(path, name)
        cfg["tag"] = re.sub(r"\W", "_", name)
        nbkg = cfg["spectrum"].sum()
    if args.nbkg:
        nbkg = args.nbkg
    if args.template:
        scale = nbkg / cfg["spectrum"].sum()
        cfg["spectrum"] = cfg["spectrum"] * scale
        cfg["err2"] = cfg["err2"] * scale ** 2
    if sigfile:
        cfg["signal"] = signal_from_json(sigfile)
    else:
        cfg["signal"] = {"sig": {"yield": args.nsig, "pars": SYNTH_SIGNAL,
                                 "scale_unc": None, "res_unc": None}}
    cfg["functions"] = args.functions or functions
    unknown = [f for f in cfg["functions"] if f not in pdefs.BKG_NPAR]
    if unknown:
        raise SystemExit(f"unknown functions {unknown}; known: "
                         f"{', '.join(sorted(pdefs.BKG_NPAR))}")
    if args.json:
        pdefs.check_cores(prov, cfg["functions"], args.json)
    # the event counts of the toys and Asimovs, not of the sideband fits
    cfg["nbkg"] = nbkg * args.lumi_scale
    cfg["nsig"] = args.lumi_scale * sum(s["yield"]
                                        for s in cfg["signal"].values())
    return cfg


# ---------------------------------------------------------------------------
# the model and its fits
# ---------------------------------------------------------------------------

class BiasModel:
    """S x signal + B x background(function), one function at a time."""

    def __init__(self, cfg):
        self.cfg, self.tag = cfg, cfg["tag"]
        # the signal goes through a workspace so that the modes share MH
        # and the two nuisances
        w = self.w = ROOT.RooWorkspace("biasTest")
        x = pdefs.observable(cfg["category"])
        pdfs, yields = ROOT.RooArgList(), []
        for mode, s in cfg["signal"].items():
            pdf, bundle = pdefs.create_signal_pdf(
                x, f"{self.tag}_{mode}", s["scale_unc"], s["res_unc"])
            for k, v in bundle["nom"].items():
                v.setVal(s["pars"][k])
                v.setConstant(True)
            getattr(w, "import")(pdf, RF.RecycleConflictNodes(),
                                 RF.Silence())
            pdfs.add(w.pdf(pdf.GetName()))
            yields.append(s["yield"])
        self.fracs = [ROOT.RooRealVar(f"frac_{i}", "", y / sum(yields))
                      for i, y in enumerate(yields[:-1])]
        self.sig = (ROOT.RooAddPdf("signal", "", pdfs,
                                   ROOT.RooArgList(*self.fracs))
                    if self.fracs else pdfs.at(0))
        self.sig_pdfs = pdfs
        self.mh = w.var("MH")
        self.nuis = [w.var(n) for n in ("CMS_scale_m", "CMS_res_m")]
        self.constraints = [ROOT.RooGaussian(
            f"{v.GetName()}_constraint", "", v, RF.RooConst(0.0),
            RF.RooConst(1.0)) for v in self.nuis]
        for v in self.nuis:
            v.setVal(0.0)
            v.setConstant(not cfg["nuisances"])

        self.x = w.var(x.GetName())
        self.x.setBins(NBINS)
        self.x.setRange("btLow", LO, SR_LO)
        self.x.setRange("btHigh", SR_HI, HI)
        self.nset = ROOT.RooArgSet(self.x)
        self.bkg = pdefs.PDFDefinitions.create_bkg_pdfs(self.x, self.tag,
                                                        cfg["mc_core"])
        if cfg["coarse_norm"]:
            for name, pdf in (*self.bkg["pdfs"].items(),
                              *self.bkg["components"].items()):
                if name not in dyBern.NPAR:
                    pdf.setIntegratorConfig()   # RooFit's default
        self.S = ROOT.RooRealVar("S", "signal events", 0.0, -1.0, 1.0)
        self.B = ROOT.RooRealVar("B", "background events", cfg["nbkg"],
                                 0.2 * cfg["nbkg"], 5.0 * cfg["nbkg"])
        self.models = {}
        if cfg["spectrum"] is not None:
            self.spectrum = np.array(cfg["spectrum"])
        else:                               # synthetic
            self.set({f"fewzbern_c{k}_{self.tag}": c
                      for k, c in enumerate(SYNTH_COEFS, 1)}, "fewzbern3")
            self.spectrum = cfg["nbkg"] * self.shape("fewzbern3")

    # ---- shapes and data -------------------------------------------------
    def pars(self, name):
        """The function's floating parameters"""
        return [v for v in self.bkg["pdfs"][name].getParameters(self.nset)
                if not v.isConstant()]

    def values(self, name):
        return {p.GetName(): p.getVal() for p in self.pars(name)}

    def set(self, values, name):
        for p in self.pars(name):
            v = values[p.GetName()]
            if not p.getMin() <= v <= p.getMax():
                p.setRange(min(p.getMin(), v), max(p.getMax(), v))
            p.setVal(v)

    def shape(self, name=None, nbins=NBINS):
        """Fraction per bin of a function at its current parameters, or of
        the signal: density at the bin centre x bin width"""
        pdf = self.bkg["pdfs"][name] if name else self.sig
        out = np.empty(nbins)
        for i, m in enumerate(centres(nbins)):
            self.x.setVal(m)
            out[i] = pdf.getVal(self.nset)
        return out * (HI - LO) / nbins

    def data(self, contents):
        h = ROOT.TH1D("h_biasTest", "", len(contents), LO, HI)
        h.SetDirectory(0)
        for i, v in enumerate(contents):
            h.SetBinContent(i + 1, v)
            h.SetBinError(i + 1, math.sqrt(max(v, 0.0)))
        return ROOT.RooDataHist("d_biasTest", "", ROOT.RooArgList(self.x), h)

    # ---- the S+B fit -----------------------------------------------------
    def fit(self, name, start, data, s0, expected, s_range=None):
        """S+B fit of `name` from `start`, S from s0. expected: the
        background per bin, for the S range (RANGE_SIGMAS, and never where
        S + B < 0) unless s_range gives it. Returns S, its MINOS errors
        (None where not found), the Hesse error and the Minuit status."""
        if s_range is None:
            sig = self.shape(nbins=len(expected))
            peak = sig > 1e-6 * sig.max()
            core = sig > 0.05 * sig.max()
            half = RANGE_SIGMAS * math.sqrt(expected[core].sum())
            floor = -0.9 * (expected[peak] / sig[peak]).min()
            s_range = (max(s0 - half, floor), s0 + half)
        self.set(start, name)
        self.S.setRange(*s_range)
        self.S.setVal(s0)
        self.S.setError(0.02 * (s_range[1] - s_range[0]))
        self.B.setVal(expected.sum())
        self.B.setError(math.sqrt(expected.sum()))
        for v in self.nuis:
            v.setVal(0.0)
        if name not in self.models:
            self.models[name] = ROOT.RooAddPdf(
                f"model_{name}", "",
                ROOT.RooArgList(self.sig, self.bkg["pdfs"][name]),
                ROOT.RooArgList(self.S, self.B))
        opts = [RF.Extended(True), RF.Offset(True)]
        if self.cfg["nuisances"]:
            opts.append(RF.ExternalConstraints(
                ROOT.RooArgSet(*self.constraints)))
        nll = self.models[name].createNLL(data, *opts)
        m = minimizer(nll)
        # again with strategy 2 if MINOS fails: the fit had stopped short
        for strategy in (1, 2):
            m.setStrategy(strategy)
            m.minimize("Minuit2", "Migrad")
            m.minimize("Minuit2", "Migrad")
            m.hesse()
            status, hesse = m.save().status(), self.S.getError()
            self.S.removeAsymError()
            m.minos(ROOT.RooArgSet(self.S))
            if self.S.hasAsymError():
                break
        best, lo, hi = self.S.getVal(), self.S.getErrorLo(), \
            self.S.getErrorHi()
        edge = EDGE_FRAC * (s_range[1] - s_range[0])
        if not self.S.hasAsymError():
            lo = hi = 0.0
        return {"S": best, "hesse": hesse, "status": status,
                "lo": -lo if lo < 0 and best + lo > s_range[0] + edge
                else None,
                "hi": hi if hi > 0 and best + hi < s_range[1] - edge
                else None}

    def chi2_p(self, name, start, contents, err2=None):
        """chi2 p-value of the background-only fit of `name` to the full
        range, 1 GeV bins, with the errors err2 of contents, else Poisson"""
        pdf = self.bkg["pdfs"][name]
        self.set(start, name)
        nll = pdf.createNLL(self.data(contents), RF.Offset(True))
        m = minimizer(nll)
        m.minimize("Minuit2", "Migrad")
        exp = contents.sum() * self.shape(name, len(contents))
        exp, obs, var = (a.reshape(int(HI - LO), -1).sum(1) for a in (
            exp, contents, exp if err2 is None else err2))
        ok = var > 0
        return ROOT.TMath.Prob(
            float(((obs - exp)[ok] ** 2 / var[ok]).sum()),
            int(ok.sum()) - 1 - pdefs.BKG_NPAR[name])

    def template_error(self, name, contents, err2):
        """Error on S from the bin errors err2 of a template, at the current
        fit of `name`, its shape fixed: ATLAS's SumW2 error"""
        f = np.array([self.shape(nbins=len(contents)),
                      self.shape(name, len(contents))])
        mu = self.S.getVal() * f[0] + self.B.getVal() * f[1]
        cov = np.linalg.inv((f * contents / mu ** 2) @ f.T)
        return math.sqrt((cov @ ((f * err2 / mu ** 2) @ f.T) @ cov)[0, 0])

    # ---- the sideband fits -----------------------------------------------
    def family_fits(self, wanted, starts, seed):
        """The sideband fits of one family's `wanted` members, the chain's
        and the best of `starts` random starts: {name: record}."""
        fam = pdefs.FAMILY_OF[wanted[0]]
        members = pdefs.BKG_FAMILIES[fam]
        members = members[:max(map(members.index, wanted)) + 1]
        data = self.data(self.spectrum)
        out, below = {}, None
        for name in members:
            chain = self.chain_fit(name, fam, below, data)
            if chain is None:               # not in the JSON
                continue
            rec = {"family": fam, "chain": chain["values"],
                   "status": chain["status"], "start": chain["start"]}
            nll = self.bkg["pdfs"][name].createNLL(data, RF.Range(SB_RANGE),
                                                   RF.Offset(True))
            self.set(chain["values"], name)
            ref, y_chain = nll.getVal(), self.sr_fraction(name)
            # 2 Delta NLL the chain gained over the order below
            rec["gain"] = (2 * (below["nll"] - chain["nll"]) if below
                           else None)
            rec["below"] = below["name"] if below else None
            rec["best"], best = chain["values"], ref
            rng = np.random.default_rng([seed, len(out)])
            for k in range(starts if name in wanted else 0):
                if k:                       # the first from the chain's fit
                    for p in self.pars(name):
                        p.setVal(random_start(p, self.tag, rng))
                m = minimizer(nll)
                m.minimize("Minuit2", "Migrad")
                m.minimize("Minuit2", "Migrad")
                if nll.getVal() < best - 1e-4:
                    best, rec["best"] = nll.getVal(), self.values(name)
            self.set(rec["best"], name)
            rec["missed"] = 2 * (ref - best)
            # what that does to the yield predicted in 120-130 GeV
            fb, n_sb = self.sr_fraction(name), self.spectrum[~IN_SR].sum()
            y0, y1 = (n_sb * f / (1 - f) for f in (y_chain, fb))
            rec["sr_shift"] = (y1 - y0) / math.sqrt(y1)
            if name in wanted:
                out[name] = rec
            below = {"name": name, **chain}
        return out

    def chain_fit(self, name, fam, below, data):
        """The chain's sideband fit of `name`: the JSON's, or bkgFit.py's
        fit_candidate run here, seeded as it is there."""
        if self.cfg["chain"] is not None:
            c = self.cfg["chain"].get(name)
            return c and {"values": {n: p["value"]
                                     for n, p in c["params"].items()},
                          "nll": c["nll"], "status": c["status"],
                          "start": c["start"], "params": c["params"]}
        import bkgFit
        seed = (bkgFit.seed_values(name, fam, below, self.tag) if below
                else None)
        r = bkgFit.fit_candidate(self.x, data, name, self.tag,
                                 bkgFit.setup_ranges(self.x),
                                 self.cfg["mc_core"], seed)
        return {"values": {n: p["value"] for n, p in r["params"].items()},
                "nll": r["nll"], "status": r["status"], "start": r["start"],
                "params": r["params"]}

    def sr_fraction(self, name):
        return self.shape(name)[IN_SR].sum()


def minimizer(nll):
    m = ROOT.RooMinimizer(nll)
    m.setPrintLevel(-1)
    m.setPrintEvalErrors(-1)
    m.setStrategy(1)
    return m


# where random_start draws: (pattern of the parameter's name, low, high)
START_RANGES = [(r"exp_c\d|frac\d|.*_f", 0.0, 1.0),    # fractions
                (r"exp_p\d", -0.3, 0.05),              # slopes, per GeV
                (r"p\d", -19.0, 5.0),                  # powers
                (r"bwzredux_[ab]", -3.0, 3.0),
                (r"bwzredux_c", 0.5, 5.0),
                (r"\w*bern_c\d", 0.0, 2.0),            # c_k = p_k^2
                (r"bwz\w*_a", -0.1, 0.1),
                (r"epoly_a\d", -3.0, 3.0),
                (r"powpoly_a0", -19.0, 5.0),
                (r"powpoly_a\d", -3.0, 3.0)]


def random_start(p, tag, rng):
    key = p.GetName().replace(tag, "").rstrip("_")
    lo, hi = next(((a, b) for pat, a, b in START_RANGES
                   if re.fullmatch(pat, key)), (p.getMin(), p.getMax()))
    return rng.uniform(max(lo, p.getMin()), min(hi, p.getMax()))


# ---------------------------------------------------------------------------
# the pull
# ---------------------------------------------------------------------------

def pull(fit, s_inj):
    """(S_fit - S_inj) / the error facing S_inj, None without that error"""
    d = fit["S"] - s_inj
    err = fit["hi"] if d < 0 else fit["lo"]
    return d / err if err else None


def summary_of(pulls, n):
    """Mean and width of the valid pulls of n toys, with their errors"""
    p = np.array([v for v in pulls if v is not None])
    s = {"n_toys": n, "n_valid": len(p)}
    if len(p) > 1:
        rms = p.std(ddof=1)
        s.update(bias=p.mean(), bias_err=rms / math.sqrt(len(p)),
                 median=float(np.median(p)), rms=rms,
                 rms_err=rms / math.sqrt(2 * len(p)))
    return {k: v if isinstance(v, int) else float(v) for k, v in s.items()}


# ---------------------------------------------------------------------------
# worker processes: a BiasModel each
# ---------------------------------------------------------------------------

_MODEL = None


def init_worker(cfg):
    global _MODEL
    _MODEL = BiasModel(cfg)


def run_jobs(cfg, func, jobs, nproc):
    """[func(*job)], in order, on nproc processes"""
    nproc = min(nproc, len(jobs))
    if nproc <= 1:
        init_worker(cfg)
        return [func(*j) for j in jobs]
    ctx = multiprocessing.get_context("spawn")      # ROOT does not fork
    with ctx.Pool(nproc, init_worker, (cfg,)) as pool:
        return pool.starmap(func, jobs, chunksize=1)


def job_family(wanted, starts, seed):
    return _MODEL.family_fits(wanted, starts, seed)


def job_cell(fit, truth, params, r_inj, ntoys, seed):
    """Truth's Asimov (ntoys 0) or toys, with S = r_inj x nsig injected,
    fitted with `fit`. A truth's toys are the same for every function."""
    cfg, s_inj = _MODEL.cfg, r_inj * _MODEL.cfg["nsig"]
    _MODEL.set(params[truth], truth)
    b = cfg["nbkg"] * _MODEL.shape(truth, cfg["nbins"])
    total = b + s_inj * _MODEL.shape(nbins=cfg["nbins"])

    def one(contents):
        return _MODEL.fit(fit, params[fit], _MODEL.data(contents), s_inj, b)
    if not ntoys:
        f = one(total)
        p = pull(f, s_inj)
        return {**f, "n_toys": 1, "n_valid": int(p is not None),
                **({} if p is None else {"bias": p, "bias_err": 0.0,
                                         "sigma": f["hi"] or f["lo"]})}
    rng = np.random.default_rng([seed, cfg["functions"].index(truth)])
    fits = [one(rng.poisson(total)) for _ in range(ntoys)]
    s = summary_of([pull(f, s_inj) for f in fits], ntoys)
    errs = [f["hi"] for f in fits if f["hi"]]
    s["sigma"] = float(np.median(errs)) if errs else None
    return s


def job_scan(fit, start):
    """The spurious signal of `fit` on the background-only template at every
    MH_SCAN point, and the template's chi2 p-value"""
    scale = _MODEL.cfg["nbkg"] / _MODEL.spectrum.sum()
    t, err2 = _MODEL.spectrum * scale, _MODEL.cfg["err2"]
    if err2 is not None:
        err2 = err2 * scale ** 2
    data, points = _MODEL.data(t), []
    for mh in MH_SCAN:
        _MODEL.mh.setVal(mh)
        points.append(_MODEL.fit(fit, start, data, 0.0, t))
        points[-1]["template_error"] = (
            0.0 if err2 is None else _MODEL.template_error(fit, t, err2))
    _MODEL.mh.setVal(pdefs.MH_REF)
    return {"points": points, "chi2_p": _MODEL.chi2_p(fit, start, t, err2)}


# ---------------------------------------------------------------------------
# the steps: each returns (record for the JSON, whether it passed)
# ---------------------------------------------------------------------------

def sideband_fits(cfg, args, starts):
    """{function: family_fits record}, a job per family"""
    fams = {}
    for f in cfg["functions"]:
        fams.setdefault(pdefs.FAMILY_OF[f], []).append(f)
    out = {}
    for res in run_jobs(cfg, job_family, [(w, starts, args.seed)
                                          for w in fams.values()], args.jobs):
        out.update(res)
    return out


def truth_params(cfg, args):
    """{function: parameters} the truths are generated from, and the fits
    start at"""
    if cfg["chain"] is not None and args.truth_fits == "chain":
        missing = [f for f in cfg["functions"] if f not in cfg["chain"]]
        if missing:
            raise SystemExit(f"{args.json} has no converged fit of "
                             f"{', '.join(missing)}")
        return {f: {n: p["value"]
                    for n, p in cfg["chain"][f]["params"].items()}
                for f in cfg["functions"]}
    best = args.truth_fits == "best"
    fits = sideband_fits(cfg, args, args.starts if best else 0)
    return {f: r[args.truth_fits] for f, r in fits.items()}


def step_closure(cfg, args):
    params = truth_params(cfg, args)
    names = cfg["functions"]
    asimov = run_jobs(cfg, job_cell, [(f, f, params, r, 0, args.seed)
                                      for f in names for r in args.inject],
                      args.jobs)
    toys = (run_jobs(cfg, job_cell, [(f, f, params, r, args.ntoys, args.seed)
                                     for f in names for r in args.inject],
                     args.jobs) if args.ntoys else [None] * len(asimov))
    print(f"\n{'function':<11}{'r_inj':>6}{'Asimov':>9}{'pull mean':>16}"
          f"{'pull width':>15}{'valid':>10}")
    out, good = [], True
    for (f, r), a, t in zip([(f, r) for f in names for r in args.inject],
                            asimov, toys):
        ok = "bias" in a and abs(a["bias"]) < CLOSURE
        line = f"{f:<11}{r:>6g}" + ("%+9.3f" % a["bias"] if "bias" in a
                                    else "        -")
        if t and "bias" in t:
            ok &= (abs(t["bias"]) < 3 * t["bias_err"]
                   and abs(t["rms"] - 1) < 3 * t["rms_err"]
                   and t["n_valid"] >= 0.9 * t["n_toys"])
            line += (f"{t['bias']:+9.3f} +- {t['bias_err']:.3f}"
                     f"{t['rms']:8.3f} +- {t['rms_err']:.3f}"
                     f"{t['n_valid']:>5}/{t['n_toys']}")
        elif t:
            ok = False
        print(line + ("" if ok else "   <-- check"))
        out.append({"function": f, "r_inj": r, "asimov": a, "toys": t,
                    "pass": bool(ok)})
        good &= ok
    print(f"pass: |Asimov| < {CLOSURE}; toys within 3 errors of mean 0 and "
          "width 1, 90% valid")
    return {"functions": out}, bool(good)


def step_minima(cfg, args):
    fits = sideband_fits(cfg, args, args.starts)
    print(f"\n{'function':<11}{'status':>7}{'gain on order below':>21}"
          f"{'missed 2dNLL':>14}{'120-130 yield':>15}")
    for f, r in fits.items():
        copy = r["gain"] is not None and r["gain"] < MISSED
        note = ("" if r["missed"] < MISSED else
                f"   <-- a copy of {r['below']}" if copy else
                "   <-- not the best minimum")
        gain = "-" if r["gain"] is None else "%.2f" % r["gain"]
        print(f"{f:<11}{r['status']:>7}{gain:>21}{r['missed']:>14.2f}"
              f"{r['sr_shift']:>+10.2f} rtN" + note)
    print(f"pass: missed 2dNLL < {MISSED}, over {args.starts} starts. "
          "120-130 yield: the shift from the chain's fit to the best one, "
          "in sqrt(N)")
    return {"fits": fits}, all(r["missed"] < MISSED for r in fits.values())


def step_template(cfg, args):
    args.truth_fits = "best"            # only the starting points
    params = truth_params(cfg, args)
    names = cfg["functions"]
    scans = run_jobs(cfg, job_scan, [(f, params[f]) for f in names],
                     args.jobs)
    at125 = MH_SCAN.index(125.0)
    out, noise = {}, []
    print(f"\n{'function':<11}{'npar':>5}{'S/sigma at 125':>16}"
          f"{'max |S|/sigma':>15}{'at mH':>7}{'less 1 sigma_T':>16}"
          f"{'sigma':>8}{'sigma_T':>9}{'chi2 p':>10}")
    for f, s in zip(names, scans):
        ratio = [pull(p, 0.0) for p in s["points"]]
        # |S| less 1 sigma of the template, over the same error
        less = [None if v is None else abs(v) * max(
            0.0, 1 - p["template_error"] / max(abs(p["S"]), 1e-9))
            for v, p in zip(ratio, s["points"])]
        valid = [(abs(v), mh) for v, mh in zip(ratio, MH_SCAN)
                 if v is not None]
        worst = max(valid) if valid else (float("nan"), 0.0)
        max_less = max([v for v in less if v is not None],
                       default=float("nan"))
        ok = (len(valid) == len(MH_SCAN) and max_less < args.threshold
              and s["chi2_p"] > MIN_CHI2_P)
        r125, p125 = ratio[at125], s["points"][at125]
        sigma = p125["hi"] or p125["lo"] or p125["hesse"]
        print(f"{f:<11}{pdefs.BKG_NPAR[f]:>5}"
              + ("%+16.3f" % r125 if r125 is not None else "-".rjust(16))
              + f"{worst[0]:>15.3f}{worst[1]:>7.0f}{max_less:>16.3f}"
              f"{sigma:>8.0f}{p125['template_error']:>9.0f}"
              f"{s['chi2_p']:>10.2g}" + ("" if ok else "   <-- fails"))
        noise.append(p125["template_error"] / sigma)
        out[f] = {**s, "ratio": ratio, "max_ratio": worst[0],
                  "max_ratio_less_1sigma": max_less, "pass": bool(ok)}
    print(f"pass: |S|/sigma < {args.threshold:g} at every mH in "
          f"{MH_SCAN[0]:g}-{MH_SCAN[-1]:g} GeV, less 1 sigma_T (the "
          f"template's statistics), and chi2 p > {MIN_CHI2_P}")
    noise = float(np.median(noise))
    if cfg["err2"] is not None:
        neff = cfg["spectrum"].sum() ** 2 / cfg["err2"].sum()
        print(f"template: {neff / cfg['nbkg']:.0f} x the statistics of "
              f"{cfg['nbkg']:.3g} events")
    plot_scan(out, noise, args.threshold, cfg["tag"],
              os.path.join(args.outdir, f"template_{cfg['tag']}"))
    # a study of the functions, not of the code: at least one must be usable
    return ({"mh": MH_SCAN, "threshold": args.threshold,
             "template_noise": noise, "functions": out},
            any(v["pass"] for v in out.values()))


def step_matrix(cfg, args):
    """The matrix, in the layout of biasStudy.py's bias_*_matrix.json"""
    import biasStudy
    params, names = truth_params(cfg, args), cfg["functions"]
    r = args.inject[0]
    cells = run_jobs(cfg, job_cell, [(f, t, params, r, args.ntoys, args.seed)
                                     for f in names for t in names],
                     args.jobs)
    matrix = {f: {} for f in names}
    for (f, t), c in zip([(f, t) for f in names for t in names], cells):
        c["pass"] = "bias" in c and abs(c["bias"]) < args.threshold
        matrix[f][t] = c
    functions = {}
    for f, row in matrix.items():
        vals = {t: abs(c["bias"]) for t, c in row.items() if "bias" in c}
        sigma = row[f].get("sigma")
        functions[f] = {
            "max_abs_bias": max(vals.values()) if vals else None,
            "worst_truth": max(vals, key=vals.get) if vals else None,
            "pass": all(c["pass"] for c in row.values()),
            "significance": cfg["nsig"] / sigma if sigma else None}
    usable = [f for f in names if functions[f]["pass"]]
    rec = {"tag": cfg["tag"], "mode": "single", "r_inj": r,
           "threshold": args.threshold,
           "metric": "mean" if args.ntoys else "Asimov",
           "truth_fits": args.truth_fits, "nbkg": cfg["nbkg"],
           "nsig": cfg["nsig"], "bin_width": (HI - LO) / cfg["nbins"],
           "truths": names, "fits": names,
           "matrix": matrix, "functions": functions, "usable": usable,
           "chosen": max(usable, key=lambda f: functions[f]["significance"]
                         or 0.0) if usable else None}
    print(f"\n{rec['metric']} Bias, r_inj = {r:g}, B = {cfg['nbkg']:.4g}, "
          f"S(r = 1) = {cfg['nsig']:.4g}, truths from the {args.truth_fits} "
          "sideband fits")
    print_cells(matrix, names, lambda c, f, t: "%+.2f%s" % (
        c["bias"], "" if c["pass"] else "*") if "bias" in c else "-")
    print(f"* = |Bias| >= {args.threshold:g}")
    low = [f"{f} on {t} ({c['n_valid']}/{c['n_toys']})" for f in names
           for t, c in matrix[f].items() if c["n_valid"] < 0.9 * c["n_toys"]]
    if low:
        print("!! few valid fits: " + ", ".join(low))
    biasStudy.plot_matrix(rec, os.path.join(
        args.outdir, f"matrix_{cfg['tag']}"), False)
    if not args.compare:
        return rec, True
    good = compare(rec, config.read_json(args.compare))
    return rec, good


def compare(here, combine):
    """Print here - Combine per cell; True if every shared cell agrees to
    AGREE beyond twice the statistical error"""
    names = [f for f in here["fits"] if f in combine["matrix"]]
    if not names:
        raise SystemExit("--compare: no function in common")
    diff, bad = {}, 0
    for f in names:
        for t in names:
            a = here["matrix"][f][t]
            b = combine["matrix"][f].get(t, {})
            if "bias" in a and "bias" in b:
                d = a["bias"] - b["bias"]
                err = math.hypot(a["bias_err"], b["bias_err"])
                diff[f, t] = (d, abs(d) < AGREE + 2 * err)
                bad += not diff[f, t][1]
    print(f"\nBias here minus Combine's ({combine['metric']} of its toys)")
    print_cells(here["matrix"], names, lambda c, f, t: "%+.2f%s" % (
        diff[f, t][0], "" if diff[f, t][1] else "*")
        if (f, t) in diff else "-")
    print(f"* = differs by more than {AGREE} + 2 statistical errors: "
          f"{bad} of {len(diff)} cells")
    here["compare"] = {f"{f}|{t}": d for (f, t), (d, _) in diff.items()}
    return bool(diff) and not bad


def toy_data(ds, nbins):
    """A Combine toy to fit: as it is if Combine binned it (its points sit
    at its own bin centres), else in nbins bins"""
    x = ds.get().find(_MODEL.x.GetName())
    if ds.numEntries() <= 5000 and ds.sumEntries() > 1.5 * ds.numEntries():
        return ds.reduce(RF.SelectVars(ROOT.RooArgSet(x)))
    h = ROOT.TH1D("h_toy", "", nbins, LO, HI)
    h.SetDirectory(0)
    ds.fillHistogram(h, ROOT.RooArgList(x))
    return _MODEL.data([h.GetBinContent(n + 1) for n in range(nbins)])


def step_toys(cfg, args):
    """Combine's toys of one cell, fitted here from the same start and in
    the same r range"""
    import biasStudy
    from bkgOrders import short_name
    params = truth_params(cfg, args)
    meta = config.read_json(os.path.join(args.combine, "meta.json"))
    names = [short_name(n, cfg["tag"]) for n in meta["envelope"]]
    for n in (args.truth, args.fit):
        if n not in names:
            raise SystemExit(f"{n} is not in this run: {', '.join(names)}")
    i, j = names.index(args.truth), names.index(args.fit)
    r_inj = args.inject[0]
    key, s1 = biasStudy.rlabel(r_inj), cfg["nsig"]
    rrange = meta["rrange"][key]
    init_worker(cfg)
    b = cfg["nbkg"] * np.ones(NBINS) / NBINS    # only its sum is used
    rows, entries = [], []
    for path in sorted(glob.glob(os.path.join(
            args.combine, f"toys_gen{i}_{key}_s*.root"))):
        fitfile = path.replace(f"toys_gen{i}_", f"fit_gen{i}_fit{j}_")
        if not os.path.isfile(fitfile):
            continue
        theirs = biasStudy.read_singles(fitfile)
        f = ROOT.TFile.Open(path)
        for k in sorted(theirs):
            ds = f.Get(f"toys/toy_{k}")
            c = theirs[k]
            if len(rows) >= (args.ntoys or 100) or not ds or "best" not in c:
                continue
            data = toy_data(ds, cfg["nbins"])
            fit = _MODEL.fit(args.fit, params[args.fit], data, r_inj * s1, b,
                             [r * s1 for r in rrange])
            entries.append(ds.numEntries())
            comb = {"S": c["best"], "lo": c["best"] - c["lo"] if "lo" in c
                    else None, "hi": c["hi"] - c["best"] if "hi" in c
                    else None}
            rows.append({"toy": k, "file": os.path.basename(path),
                         "r": fit["S"] / s1, "r_combine": c["best"],
                         "pull": pull(fit, r_inj * s1),
                         "pull_combine": pull(comb, r_inj),
                         "sigma": fit["hesse"] / s1})
        f.Close()
    both = [r for r in rows if r["pull"] is not None
            and r["pull_combine"] is not None]
    if not both:
        raise SystemExit(f"no toy fitted by both in {args.combine}")
    dr = np.array([(r["r"] - r["r_combine"]) / r["sigma"] for r in both])
    dp = np.array([r["pull"] - r["pull_combine"] for r in both])
    far = [r for r, d in zip(both, dr) if abs(d) > 0.1]
    print(f"\n{args.truth} toys fitted with {args.fit}: {len(both)} of "
          f"{len(rows)} toys fitted by both")
    print(f"  Combine's toys have {min(entries)}-{max(entries)} entries: "
          + ("binned, %.2g GeV" % ((HI - LO) / max(entries))
             if max(entries) <= 5000 else "unbinned"))
    print(f"  mean pull      here {np.mean([r['pull'] for r in both]):+.3f}"
          f"   Combine {np.mean([r['pull_combine'] for r in both]):+.3f}"
          f"   difference {dp.mean():+.3f}")
    print(f"  r here - r Combine, in sigma: median {np.median(dr):+.3f}, "
          f"largest {dr[np.abs(dr).argmax()]:+.3f}; {len(far)} toy(s) "
          "beyond 0.1" + (": " + ", ".join(
              f"{r['file']} toy {r['toy']}" for r in far[:5]) if far else ""))
    print(f"pass: |difference of the means| < {AGREE}")
    return ({"truth": args.truth, "fit": args.fit, "toys": rows},
            bool(abs(dp.mean()) < AGREE))


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

def print_cells(matrix, names, text):
    wid = max(9, max(map(len, names)) + 1)
    print("fit / truth".ljust(12) + "".join(n.rjust(wid) for n in names))
    for f in names:
        print(f.ljust(12) + "".join(text(matrix[f][t], f, t).rjust(wid)
                                    for t in names))


def plot_scan(res, noise, threshold, tag, outbase):
    """S/sigma against mH, a line per function, the threshold in grey"""
    c = style.canvas("c_scan")
    top = 1.6 * max([threshold] + [abs(v) for r in res.values()
                                   for v in r["ratio"] if v is not None])
    frame = ROOT.TH1F("f_scan", ";m_{H} [GeV];S_{spur} / #sigma_{S}", 1,
                      MH_SCAN[0] - 0.5, MH_SCAN[-1] + 0.5)
    frame.SetDirectory(0)
    frame.SetStats(0)
    frame.SetMinimum(-top)
    frame.SetMaximum(top)
    style.style_axes(frame)
    frame.Draw("AXIS")
    band = ROOT.TBox(MH_SCAN[0] - 0.5, -threshold, MH_SCAN[-1] + 0.5,
                     threshold)
    band.SetFillColor(ROOT.TColor.GetColor(228, 228, 228))
    band.Draw()
    leg = style.legend(0.20, 0.76, 0.92, 0.90, 0.032)
    leg.SetNColumns(3)
    keep = [frame, band, leg]
    for i, (f, r) in enumerate(res.items()):
        g = ROOT.TGraph()
        for mh, v in zip(MH_SCAN, r["ratio"]):
            if v is not None:
                g.SetPoint(g.GetN(), mh, v)
        g.SetLineColor(style.color(i))
        g.SetMarkerColor(style.color(i))
        g.SetMarkerStyle(20 + i % 10)
        g.SetLineWidth(2)
        g.Draw("LP same")
        leg.AddEntry(g, pdefs.model_label(f), "lp")
        keep.append(g)
    leg.Draw()
    frame.Draw("AXIS same")
    note = f"{tag}, band: #pm{threshold:g}"
    if noise:
        note += f", template statistics: #pm{noise:.2f}"
    style.text_lines([note], 0.20, 0.17, 0.030)
    style.save(c, outbase)


STEPS = {"closure": step_closure, "minima": step_minima,
         "template": step_template, "matrix": step_matrix, "toys": step_toys}


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("step", choices=STEPS)
    src = ap.add_mutually_exclusive_group()
    src.add_argument("--json", help="bkgFit.py's Bkg_<tag>_params.json")
    src.add_argument("--template", metavar="FILE:HIST",
                     help="a background histogram, bins of 0.1 GeV or less")
    ap.add_argument("--signal", help="sigFit.py's Signal_<tag>_params.json "
                    "(default: next to --json, else a 1.7 GeV DSCB)")
    ap.add_argument("--functions", nargs="+", metavar="NAME",
                    help="default: the --json bin's families cards, else "
                         + " ".join(DEFAULT_FUNCTIONS))
    ap.add_argument("--nbkg", type=float, help="background events, 110-150 "
                    "GeV (default: the input's; synthetic 1e6)")
    ap.add_argument("--nsig", type=float, default=1000.0,
                    help="signal events at r = 1 without a signal JSON "
                         "(default 1000)")
    ap.add_argument("--lumi-scale", type=float, default=1.0,
                    help="scale both yields: 0.45 is Run 2 / Run 3")
    ap.add_argument("--inject", nargs="+", type=float, default=[1.0],
                    help="r injected (default 1; closure takes several)")
    ap.add_argument("--bin-width", type=float, default=0.05, metavar="GEV",
                    help="bins of the Asimovs and toys (default 0.05). The "
                         "PDF is taken at\nthe bin centre, a bias that "
                         "grows as width^2 x sqrt(events)")
    ap.add_argument("--coarse-norm", action="store_true",
                    help="RooFit's default integration, as fitlib/ had it "
                         "before (~3e-6 off)")
    ap.add_argument("--ntoys", type=int, default=0,
                    help="toys per cell (default 0: Asimov only; the step "
                         "toys: at most this many, default 100)")
    ap.add_argument("--truth-fits", choices=("chain", "best"), default=None,
                    help="default: chain with --json, else best")
    ap.add_argument("--starts", type=int, default=25,
                    help="random starts per sideband fit (default 25)")
    ap.add_argument("--threshold", type=float, default=0.20,
                    help="max |Bias|, or |S|/sigma in template (default "
                         "0.20)")
    ap.add_argument("--nuisances", action="store_true",
                    help="float CMS_scale_m and CMS_res_m, constrained")
    ap.add_argument("--compare", metavar="FILE",
                    help="matrix: biasStudy.py's bias_*_matrix.json")
    ap.add_argument("--combine", metavar="DIR",
                    help="toys: biasStudy.py's <outdir>/<tag>_single")
    ap.add_argument("--truth", help="toys: the generating function")
    ap.add_argument("--fit", help="toys: the fitted function")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("-j", "--jobs", type=int, default=1,
                    help="processes (default 1)")
    ap.add_argument("--outdir", default="BIASTEST")
    args = ap.parse_args()
    if args.step == "template" and args.json:
        ap.error("template needs --template (or the synthetic spectrum): "
                 "the data are blinded")
    if args.step == "toys" and not (args.json and args.combine and args.truth
                                    and args.fit):
        ap.error("toys needs --json, --combine, --truth and --fit")
    if args.step != "closure" and len(args.inject) > 1:
        ap.error(f"{args.step} takes one --inject")
    if args.truth_fits is None:
        args.truth_fits = "chain" if args.json else "best"

    cfg = load_config(args)
    os.makedirs(args.outdir, exist_ok=True)
    print(f"biasTest {args.step}: {cfg['tag']}, "
          f"{', '.join(cfg['functions'])}")
    rec, good = STEPS[args.step](cfg, args)
    out = os.path.join(args.outdir, f"{args.step}_{cfg['tag']}.json")
    config.write_json(out, {**rec, "step": args.step, "pass": good,
                            "git_commit": config.git_commit(),
                            "arguments": vars(args)})
    print(f"\n{args.step}: {'PASS' if good else 'FAIL'}   (wrote {out})")
    return 0 if good else 1


if __name__ == "__main__":
    raise SystemExit(main())
