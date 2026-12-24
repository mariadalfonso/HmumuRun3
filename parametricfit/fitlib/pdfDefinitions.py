"""The signal PDF, and the background families with their members and labels.
The background PDFs are in backgroundModel/.
"""
import ROOT
from ROOT import RooArgList, RooRealVar

from . import config
from .backgroundModel import (bwz, dyBern, dyCore, empirical,
                              integration, mcCore)


class PDFDefinitions:

    @staticmethod
    def create_bkg_pdfs(x, tag, mc_core=None):
        """Every background candidate in x, with its own parameters.

        mc_core: frozen MC cores (mcCoreFit.py), else no mcexp/mcpow/mcdy.
        Keep the whole returned dict, or PyROOT deletes the pdfs' inputs."""
        pdfs, params, components, formulas = empirical.create_sum_pdfs(x, tag)

        for mod in (dyCore, bwz, dyBern, empirical):
            more_pdfs, more_params = mod.create_pdfs(x, tag)
            pdfs.update(more_pdfs)
            params.update(more_params)
        if mc_core:
            mc_pdfs, mc_params = mcCore.create_pdfs(x, tag, mc_core)
            pdfs.update(mc_pdfs)
            params.update(mc_params)
        integration.set_integration_precision(
            [*pdfs.values(), *components.values()])

        return {'pdfs': pdfs, 'params': params, 'components': components,
                'formulas': formulas}


def observable(category, window=None):
    """The mass observable, with a range named "full" set"""
    window = window or (config.XLOW, config.XHIGH)
    x = RooRealVar(f"mh{category}", "m_{#mu#mu}", *window)
    x.setRange("full", *window)
    return x


MH_REF = 125.0

# TODO: replace with Run 3 muon POG numbers, or objScaleSmear() variations
SCALE_UNC = 0.002  # muon momentum scale
RES_UNC = 0.05  # muon momentum resolution

# start, min, max
BOUNDS = {
    "mu":     (MH_REF, 120.0, 130.0),
    "sigma":  (2.0,      0.5,   6.0),
    "alphaL": (1.5,      0.1,   3.0),
    "nL":     (5.0,      0.1,  50.0),
    "alphaR": (1.5,      0.1,   3.0),
    "nR":     (5.0,      0.1,  50.0),
}

# number of free parameters
BKG_NPAR = {
    **{f"bern{o}": o for o in range(1, 6)},        # bern_c0 is constant
    **{f"exp{n}": 2 * n - 1 for n in (1, 2, 3)},
    **{f"pow{n}": 2 * n - 1 for n in (1, 2, 3)},
    **dyCore.NPAR,
    **bwz.NPAR,
    **dyBern.NPAR,
    **empirical.NPAR,
    **mcCore.NPAR,  # needs an MC core file
}

# nested members, for the F-test
BKG_FAMILIES = {
    "bernstein": [f"bern{o}" for o in range(1, 6)],
    "exponential": [f"exp{n}" for n in (1, 2, 3)],
    "power": [f"pow{n}" for n in (1, 2, 3)],
    **dyCore.FAMILIES,                  # dyexp, dypow
    **bwz.FAMILIES,                     # bwzbern, bwzgamma, bwzredux
    **dyBern.FAMILIES,                  # fewzbern, dyturbo_bern
    **empirical.FAMILIES,               # expconst, powconst, landbern,
                                        # epoly, powpoly
    **mcCore.FAMILIES,                  # mcexp, mcpow, mcdy
}
FAMILY_OF = {m: f for f, ms in BKG_FAMILIES.items() for m in ms}

# Run 2 note, Sec. 5.3 (bkgFit.py --all-run2)
RUN2_FAMILIES = [
    "bwzbern", "bwzgamma", "bwzredux", "fewzbern",          # 5.1-5.5
    "bernstein", "exponential", "power",                    # 5.6-5.8
    "expconst", "powconst", "landbern",                     # 5.9-5.11
]
# bkgFit.py's default: the note's single-function bias study (Sec. 6.4.1)
DEFAULT_FAMILIES = [
    "bwzredux", "bwzgamma", "fewzbern",                     # 5.3-5.5
    "exponential", "power", "landbern",                     # 5.7, 5.8, 5.11
]
assert set(DEFAULT_FAMILIES) <= set(RUN2_FAMILIES)
# beyond the note (bkgFit.py --extra-models)
EXTRA_FAMILIES = [*dyCore.FAMILIES, "dyturbo_bern", "epoly", "powpoly",
                  *mcCore.FAMILIES]
assert sorted(RUN2_FAMILIES + EXTRA_FAMILIES) == sorted(BKG_FAMILIES)


def family_members(families):
    return [nm for fam in families for nm in BKG_FAMILIES[fam]]


def member_order(name):
    """bern5 -> 5; bwz -> 0"""
    digits = name[len(name.rstrip("0123456789")):]
    return int(digits) if digits else 0


def family_member(fam, order):
    """("fewzbern", 3) -> "fewzbern3"."""
    found = [m for m in BKG_FAMILIES[fam] if member_order(m) == order]
    if not found:
        raise ValueError(f"{fam} has no order {order}: "
                         f"{', '.join(BKG_FAMILIES[fam])}")
    return found[0]


# c_k = p_k^2, recorded in every fit JSON
BERN_COEFFICIENTS = "squared"
# the core each family is built on, recorded in every fit JSON
CORE_FILES = {"dyexp": dyCore.CORE_CSV, "dypow": dyCore.CORE_CSV,
              **dyBern.CORES}


def check_cores(prov, names, what):
    """Stop if `what`'s fits of `names` were made with other cores."""
    rec = prov.get("core_files", {})
    old = [n for n in names if FAMILY_OF.get(n) in CORE_FILES
           and rec.get(FAMILY_OF[n]) != CORE_FILES[FAMILY_OF[n]]]
    if old:
        raise SystemExit(f"{what}: {', '.join(old)} fitted with another core "
                         f"than the present one; rerun bkgFit.py (or "
                         f"corePdfFit.py), in a new --wsdir")


# plot labels (Run 2 note, Table 6.13); {n}: the member's number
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
    "dyturbo_bern": "DYTurbo #times Bern{n}",
    "dyexp": "DY #times epoly{n}",
    "dypow": "DY #times Pow{n}",
    "epoly": "epoly{n}",
    "powpoly": "PowPoly{n}",
    "mcexp": "MC 2Exp #times epoly{n}",
    "mcpow": "MC 2Pow #times epoly{n}",
    "mcdy": "MC DY #times epoly{n}",
}
MEMBER_LABEL = {"bwz": "BWZ"}


def model_label(name):
    """fewzbern3 -> "FEWZ #times Bern3"; unknown names as given"""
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
    global _combine_loaded
    if _combine_loaded:
        return True
    ok = ROOT.gSystem.Load(path or COMBINE_LIB) >= 0
    _combine_loaded = ok
    if not ok and not quiet:
        print(f"warning: could not load {path or COMBINE_LIB}")
    return ok


def dscb_class():
    """(class, name): RooCrystalBall, or Combine's identical RooDoubleCBFast"""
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
    """The signal DSCB, (pdf, bundle):

        mean  = (cb_mu + MH - MH_REF) * (1 + scale_unc * CMS_scale_m)
        sigma =  cb_sigma             * (1 + res_unc   * CMS_res_m)

    The nuisances are degenerate with cb_mu / cb_sigma: fix them in the
    MC fit."""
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
    pdf = cls(f"crystal_ball_{tag}", "crystal_ball", x, mean, sigma,
              nom['alphaL'], nom['nL'], nom['alphaR'], nom['nR'])

    return pdf, {"nom": nom, "nuis": nuis, "mh": mh,
                 "func": {"mean": mean, "sigma": sigma},
                 "cfg": {"scale_unc": scale_unc, "res_unc": res_unc,
                         "correlated": correlated, "mh_ref": MH_REF,
                         "pdf_class": cls_name,
                         "model": "double-sided Crystal Ball"}}


def create_bkg_pdf(x, tag, name, mc_core=None):
    """One background candidate by name: (pdf, keep), keep["params"] its
    floating parameters."""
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
