"""
pdfDefinitions.py -- the signal DSCB and every background candidate, the
families and their labels. The bern / exp / pow families are built here,
the others in dyCore, bwz, fewz, agnostic and mcCore.
"""
import ROOT
from ROOT import RooRealVar, RooBernstein
from ROOT import RooExponential, RooAddPdf, RooGenericPdf, RooArgList, RooFormulaVar

from . import agnostic, bwz, config, dyCore, fewz, mcCore


class PDFDefinitions:
    """Centralized PDF definitions for background fits"""

    @staticmethod
    def create_bkg_pdfs(x, tag, mc_core=None):
        """Every background candidate in x, with its own parameters.

        mc_core: the frozen MC cores ({model: {param: value}}, from
        mcCoreFit.py); without it the mcexp/mcpow/mcdy families are absent.

        Returns {'pdfs', 'params', 'components', 'formulas'}: hold on to all
        of it, or PyROOT deletes the objects the pdfs point to.
        """
        params, pdfs, components, formulas = {}, {}, {}, {}

        # ===== BERNSTEIN: c0 = 1, c_k = bern_c<k>^2 >= 0 (bwz.BERN_RANGE) ==
        params['bern_c0'] = RooRealVar(f'bern_c0_{tag}', 'bern_c0', 1.)
        coefs = [params['bern_c0']]
        for k in range(1, 6):
            p = bwz.add_var(params, tag, f'bern_c{k}', bwz.BERN_INIT,
                            bwz.BERN_RANGE, bwz.BERN_STEP)
            formulas[f'bern_sq{k}'] = RooFormulaVar(
                f'bern_sq{k}_{tag}', f'bern_c{k}^2', '@0*@0', RooArgList(p))
            coefs.append(formulas[f'bern_sq{k}'])
        for o in range(1, 6):
            args = RooArgList()
            for c in coefs[:o + 1]:
                args.add(c)
            pdfs[f'bern{o}'] = RooBernstein(f'bern{o}_{tag}', f'bern{o}', x,
                                            args)

        # ===== SUMS OF 1-3 EXPONENTIALS / POWER LAWS =====
        # the object names (underscores or not) are those of the existing
        # workspaces; keep them
        def var(key, name, *val):
            params[key] = RooRealVar(f'{name}{tag}', name, *val)

        def fractions(kind, c1, c2):
            formulas[f'{kind}_frac1'] = RooFormulaVar(
                f"{kind}_frac1{tag}", "@0", RooArgList(c1))
            formulas[f'{kind}_frac2'] = RooFormulaVar(
                f"{kind}_frac2{tag}", "(1-@0)*@1", RooArgList(c1, c2))

        def sums(kind, sep, comps):
            fr = [formulas[f'{kind}_frac1'], formulas[f'{kind}_frac2']]
            pdfs[f'{kind}1'] = comps[0]
            for n in (2, 3):
                pdfs[f'{kind}{n}'] = RooAddPdf(
                    f'{kind}{n}{sep}{tag}', f'{kind}{n}',
                    RooArgList(*comps[:n]), RooArgList(*fr[:n - 1]))

        for k, val in enumerate([(-0.0207, -10., 10.), (-1e-2, -10, 10),
                                 (-1e-3, -10, 10)], 1):
            var(f'exp_p{k}', f'exp_p{k}', *val)
        for k in (1, 2):
            var(f'exp_c{k}', f'exp_c{k}', 0.5, 0., 1.)
        fractions('exp', params['exp_c1'], params['exp_c2'])
        exps = [RooExponential(f'exp1_{tag}', 'exp1', x, params['exp_p1'])] + [
            RooExponential(f'single_exp{k}{tag}', f'single_exp{k}', x,
                           params[f'exp_p{k}']) for k in (2, 3)]
        components.update(zip(['pdf_exp1', 'pdf_single_exp2',
                               'pdf_single_exp3'], exps))
        sums('exp', '', exps)

        var('frac1', 'frac1', 0.3, 0., 1.)
        var('frac2', 'frac2', 0.5, 0., 1.)
        fractions('pow', params['frac1'], params['frac2'])
        for k, val in enumerate([(-2.555, -10., 10.), (-8., -20., 10.),
                                 (-10., -20., 10.)], 1):
            var(f'pow_p{k}', f'p{k}', *val)
        pows = [RooGenericPdf(f'{nm}_{tag}', nm, 'TMath::Power(@0,@1)',
                              RooArgList(x, params[f'pow_p{k}']))
                for k, nm in enumerate(['pow1', 'pow2comp', 'pow3comp'], 1)]
        components.update(zip(['pdf_pow1', 'pdf_pow2_comp', 'pdf_pow3_comp'],
                              pows))
        sums('pow', '_', pows)

        # ===== the other families =====
        # dyCore: DY core x correction; bwz: BWZ, Run 2 note eqs. 5.1-5.4;
        # fewz: FEWZ x Bern, 5.5; agnostic: exp/pow + const, Landau x Bern,
        # 5.9-5.11; mcCore: MC-tuned core x correction
        for mod in (dyCore, bwz, fewz, agnostic):
            more_pdfs, more_params = mod.create_pdfs(x, tag)
            pdfs.update(more_pdfs)
            params.update(more_params)
        if mc_core:
            mc_pdfs, mc_params = mcCore.create_pdfs(x, tag, mc_core)
            pdfs.update(mc_pdfs)
            params.update(mc_params)

        return {'pdfs': pdfs, 'params': params, 'components': components,
                'formulas': formulas}


def observable(category, window=None):
    """The mass observable over `window` (default the fit window), named as
    sigFit.py, bkgFit.py and bwsHrare.py expect, with the range "full"."""
    window = window or (config.XLOW, config.XHIGH)
    x = RooRealVar(f"mh{category}", "m_{#mu#mu}", *window)
    x.setRange("full", *window)
    return x


# ---------------------------------------------------------------------------
# Helpers for the parametricfit scripts (sigFit, bkgFit, makeWorkspaces).
# ---------------------------------------------------------------------------

MH_REF = 125.0            # reference mass the shape is fitted at

# TODO: fractional uncertainties folded into the shape formulas.
# Replace with Run 3 muon POG numbers, or from objScaleSmear() variations.
SCALE_UNC = 0.002         # 0.2% muon momentum scale
RES_UNC = 0.05            # 5% muon momentum resolution

# signal starting values and bounds
BOUNDS = {
    "mu":     (MH_REF, 120.0, 130.0),
    "sigma":  (2.0,      0.5,   6.0),
    "alphaL": (1.5,      0.1,   3.0),
    "nL":     (5.0,      0.1,  50.0),
    "alphaR": (1.5,      0.1,   3.0),
    "nR":     (5.0,      0.1,  50.0),
}

# background candidates and their number of FREE parameters (F-test, ndf)
BKG_NPAR = {
    **{f"bern{o}": o for o in range(1, 6)},        # bern_c0 is constant
    **{f"exp{n}": 2 * n - 1 for n in (1, 2, 3)},
    **{f"pow{n}": 2 * n - 1 for n in (1, 2, 3)},
    **dyCore.NPAR,
    **bwz.NPAR,
    **fewz.NPAR,
    **agnostic.NPAR,
    **mcCore.NPAR,                      # only with an MC core file
}

# candidates that are nested within one another, for the F-test
BKG_FAMILIES = {
    "bernstein": [f"bern{o}" for o in range(1, 6)],
    "exponential": [f"exp{n}" for n in (1, 2, 3)],
    "power": [f"pow{n}" for n in (1, 2, 3)],
    **dyCore.FAMILIES,                  # dyexp, dypow
    **bwz.FAMILIES,                     # bwzbern, bwzgamma, bwzredux
    **fewz.FAMILIES,                    # fewzbern
    **agnostic.FAMILIES,                # expconst, powconst, landbern
    **mcCore.FAMILIES,                  # mcexp, mcpow, mcdy
}
# {member: family}
FAMILY_OF = {m: f for f, ms in BKG_FAMILIES.items() for m in ms}

# The families of the Run 2 note, Sec. 5.3 (bkgFit.py --all-run2): the
# physics-inspired 5.1-5.5 and the agnostic 5.6-5.11.
RUN2_FAMILIES = [
    "bwzbern", "bwzgamma", "bwzredux", "fewzbern",          # 5.1-5.5
    "bernstein", "exponential", "power",                    # 5.6-5.8
    "expconst", "powconst", "landbern",                     # 5.9-5.11
]
# bkgFit.py's default: the six families of the Run 2 note's single-function
# bias study (Sec. 6.4.1, Fig. 6.20).
DEFAULT_FAMILIES = [
    "bwzredux", "bwzgamma", "fewzbern",                     # 5.3-5.5
    "exponential", "power", "landbern",                     # 5.7, 5.8, 5.11
]
assert set(DEFAULT_FAMILIES) <= set(RUN2_FAMILIES)
# Beyond the Run 2 note (bkgFit.py --extra-models): the LO DY core and the
# MC-tuned cores, each x a fitted correction.
EXTRA_FAMILIES = [*dyCore.FAMILIES, *mcCore.FAMILIES]
assert sorted(RUN2_FAMILIES + EXTRA_FAMILIES) == sorted(BKG_FAMILIES)


def family_members(families):
    """Every candidate of the given BKG_FAMILIES, in order."""
    return [nm for fam in families for nm in BKG_FAMILIES[fam]]


def member_order(name):
    """bern5 -> 5, fewzbern3 -> 3; a member without a number (bwz,
    bwzgamma) -> 0"""
    digits = name[len(name.rstrip("0123456789")):]
    return int(digits) if digits else 0


def family_member(fam, order):
    """("fewzbern", 3) -> "fewzbern3": the member of that order"""
    found = [m for m in BKG_FAMILIES[fam] if member_order(m) == order]
    if not found:
        raise ValueError(f"{fam} has no order {order}: "
                         f"{', '.join(BKG_FAMILIES[fam])}")
    return found[0]


# How the Bernstein parameters enter (c_k = p_k^2, bwz.py), recorded in
# every fit JSON's provenance ("bernstein_coefficients")
BERN_COEFFICIENTS = "squared"


# Plot labels, short forms of the Run 2 note's names (Fig. 6.19, Table
# 6.13), ROOT TLatex; {n} is the member's trailing number (an order, or the
# terms of a sum for S-Exp / S-Pow).
FAMILY_LABEL = {
    "bwzbern": "BWZ #times Bern{n}",
    "bwzgamma": "BWZGamma",
    "bwzredux": "BWZRedux{n}",
    "fewzbern": "FEWZ #times Bern{n}",
    "bernstein": "Bern{n}",
    "exponential": "S-Exp{n}",
    "power": "S-Pow{n}",
    "expconst": "Exp + const",
    "powconst": "Pow + const",
    "landbern": "Landau #times Bern{n}",
    "dyexp": "DY #times ExpCheb{n}",
    "dypow": "DY #times Pow{n}",
    "mcexp": "MC 2Exp #times ExpCheb{n}",
    "mcpow": "MC 2Pow #times ExpCheb{n}",
    "mcdy": "MC DY #times ExpCheb{n}",
}
# members whose name has no number, or a different function at order 0
MEMBER_LABEL = {"bwz": "BWZ"}


def model_label(name):
    """bern5 -> "Bern5", exp2 -> "S-Exp2", fewzbern3 -> "FEWZ #times Bern3";
    unknown names as given."""
    if name in MEMBER_LABEL:
        return MEMBER_LABEL[name]
    fam = FAMILY_OF.get(name)
    if fam not in FAMILY_LABEL:
        return name
    return FAMILY_LABEL[fam].format(n=name[len(name.rstrip("0123456789")):])


COMBINE_LIB = "/code/HiggsAnalysis/CombinedLimit/build/lib/" \
              "libHiggsAnalysisCombinedLimit.so"

_combine_loaded = False


def load_combine(path=None, quiet=False):
    """Load the Combine library, once."""
    global _combine_loaded
    if _combine_loaded:
        return True
    ok = ROOT.gSystem.Load(path or COMBINE_LIB) >= 0
    _combine_loaded = ok
    if not ok and not quiet:
        print(f"warning: could not load {path or COMBINE_LIB}")
    return ok


def dscb_class():
    """RooCrystalBall if this ROOT has it, else Combine's RooDoubleCBFast
    (same function, same arguments). Returns (class, name)."""
    cls = getattr(ROOT, "RooCrystalBall", None)
    if cls is not None:
        return cls, "RooCrystalBall"
    load_combine(quiet=True)
    cls = getattr(ROOT, "RooDoubleCBFast", None)
    if cls is None:
        raise RuntimeError("no double-sided Crystal Ball: no RooCrystalBall "
                           f"and RooDoubleCBFast not loadable from {COMBINE_LIB}")
    return cls, "RooDoubleCBFast"


def create_signal_pdf(x, tag, scale_unc=None, res_unc=None, correlated=True):
    """DSCB on BOUNDS, with the mass hypothesis and the two
    shape nuisances in its mean and width:

        mean  = (cb_mu + MH - MH_REF) * (1 + scale_unc * CMS_scale_m)
        sigma =  cb_sigma             * (1 + res_unc   * CMS_res_m)

    CMS_scale_m / CMS_res_m are unit Gaussians, degenerate with cb_mu /
    cb_sigma: the caller pins them for the MC fit and releases them after.
    Returns (pdf, bundle) with bundle = nom / nuis / mh / func / cfg.
    """
    scale_unc = SCALE_UNC if scale_unc is None else scale_unc
    res_unc = RES_UNC if res_unc is None else res_unc
    cls, cls_name = dscb_class()

    nom = {k: RooRealVar(f"cb_{k}_{tag}", f"cb_{k}", *BOUNDS[k])
           for k in ("mu", "sigma", "alphaL", "alphaR", "nL", "nR")}

    mh = RooRealVar("MH", "Higgs mass hypothesis", MH_REF, 120., 130.)
    mh.setConstant(True)
    nsuf = "" if correlated else f"_{tag}"
    nuis = {"scale": RooRealVar(f"CMS_scale_m{nsuf}", "muon scale", 0., -5., 5.),
            "res": RooRealVar(f"CMS_res_m{nsuf}", "muon resolution", 0., -5., 5.)}
    mean = ROOT.RooFormulaVar(f"cb_mean_{tag}", "mean",
                              f"(@0 + @1 - {MH_REF})*(1 + {scale_unc}*@2)",
                              RooArgList(nom['mu'], mh, nuis['scale']))
    sigma = ROOT.RooFormulaVar(f"cb_sigmaEff_{tag}", "sigmaEff",
                               f"@0*(1 + {res_unc}*@1)",
                               RooArgList(nom['sigma'], nuis['res']))
    # bwsHrare.py looks it up as crystal_ball_<tag>
    pdf = cls(f"crystal_ball_{tag}", "crystal_ball", x, mean, sigma,
              nom['alphaL'], nom['nL'], nom['alphaR'], nom['nR'])

    return pdf, {"nom": nom, "nuis": nuis, "mh": mh,
                 "func": {"mean": mean, "sigma": sigma},
                 "cfg": {"scale_unc": scale_unc, "res_unc": res_unc,
                         "correlated": correlated, "mh_ref": MH_REF,
                         "pdf_class": cls_name,
                         "model": "double-sided Crystal Ball"}}


def create_bkg_pdf(x, tag, name, mc_core=None):
    """One background candidate by name, with its own (fresh) parameters.

    mc_core: the frozen MC cores, needed for the mcexp/mcpow/mcdy members.

    Returns (pdf, keep); keep["params"] are its FLOATING parameters.
    """
    if name not in BKG_NPAR:
        raise KeyError(f"unknown background model '{name}'; "
                       f"known: {sorted(BKG_NPAR)}")
    out = PDFDefinitions.create_bkg_pdfs(x, tag, mc_core)
    if name not in out['pdfs']:
        raise KeyError(f"'{name}' needs its MC core (mcCoreFit.py), "
                       f"which was not given")
    pdf = out['pdfs'][name]
    free = {p.GetName() for p in pdf.getParameters(ROOT.RooArgSet(x))
            if not p.isConstant()}
    pars = [v for v in out['params'].values() if v.GetName() in free]
    return pdf, {"params": pars, "pdf": pdf, "all": out}
