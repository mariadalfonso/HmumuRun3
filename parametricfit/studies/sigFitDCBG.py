"""
sigFitDCBG.py -- signal fits with a double-sided Crystal Ball PLUS a wider
Gaussian, to test whether the oscillation in the single-CB pull goes away.

HiggsCandCorrMass mixes eta topologies with different mass resolutions, so
the lineshape is a sum of narrow and broad components; a single DSCB is too
wide at the peak and too narrow on the shoulders (the wave through 121-135
GeV in the ratio panel).

Model
-----
    f = fcore * DSCB(mean, sigma)  +  (1 - fcore) * Gauss(mean, rwide*sigma)

A shared mean, and the Gaussian width a ratio rwide >= 1 of sigma: two free
widths could swap the components' roles (an exact degeneracy). The wide
width is built from the same sigma formula, so it follows CMS_res_m too.
Eight free parameters instead of six: watch N_eff and the "(bound)" flags.

Everything else (plots, JSON, CLI) is sigFit.py, through the signal.py
hooks. The PDF keeps the name crystal_ball_<tag> that makeWorkspaces.py expects.

Usage
-----
    python -m studies.sigFitDCBG --selftest
    python -m studies.sigFitDCBG -c ggHcat -y 2024 -b incl -s ggH

    # then compare against the single-CB fit
    python sigFit.py     -c ggHcat -y 2024 -b incl -s ggH
"""

import os
import sys

import ROOT

from fitlib import signal, style
from fitlib import pdfDefinitions as pdefs
import sigFit


# ---------------------------------------------------------------------------
# extra parameters
# ---------------------------------------------------------------------------
# fcore  fraction of the yield in the DSCB core
# rwide  sigma_wide / sigma_core, >= 1 by construction
EXTRA_BOUNDS = {
    "fcore": (0.85, 0.20, 1.00),
    "rwide": (2.50, 1.00, 10.0),
}

EXTRA_LABELS = {
    "fcore": ("f_{core}", ""),
    "rwide": ("#sigma_{wide}/#sigma", ""),
}

# order of the parameter block on the plot
PARAM_ORDER = ("mu", "sigma", "alphaL", "nL", "alphaR", "nR",
               "fcore", "rwide")


# ---------------------------------------------------------------------------
# the PDF
# ---------------------------------------------------------------------------

def make_signal_pdf(x, tag, scale_unc=pdefs.SCALE_UNC, res_unc=pdefs.RES_UNC,
                    correlated=True):
    """DSCB + wider Gaussian, sharing the mean and the resolution nuisance;
    the signature and (pdf, bundle) of signal.make_signal_pdf."""
    nom = {}
    for k, (start, lo, hi) in pdefs.BOUNDS.items():
        nom[k] = ROOT.RooRealVar(f"cb_{k}_{tag}", f"cb_{k}", start, lo, hi)
    for k, (start, lo, hi) in EXTRA_BOUNDS.items():
        nom[k] = ROOT.RooRealVar(f"cb_{k}_{tag}", f"cb_{k}", start, lo, hi)

    mh = ROOT.RooRealVar("MH", "Higgs mass hypothesis", pdefs.MH_REF, 120.0, 130.0)
    mh.setConstant(True)

    nsuf = "" if correlated else f"_{tag}"
    nuis = {
        "scale": ROOT.RooRealVar(f"CMS_scale_m{nsuf}", "muon scale", 0.0, -5.0, 5.0),
        "res": ROOT.RooRealVar(f"CMS_res_m{nsuf}", "muon resolution", 0.0, -5.0, 5.0),
    }

    mean = ROOT.RooFormulaVar(
        f"cb_mean_{tag}", "mean",
        f"(@0 + @1 - {pdefs.MH_REF})*(1 + {scale_unc}*@2)",
        ROOT.RooArgList(nom["mu"], mh, nuis["scale"]),
    )
    sigma = ROOT.RooFormulaVar(
        f"cb_sigmaEff_{tag}", "sigmaEff",
        f"@0*(1 + {res_unc}*@1)",
        ROOT.RooArgList(nom["sigma"], nuis["res"]),
    )
    # the wide component tracks sigma, so it follows CMS_res_m too
    sigma_wide = ROOT.RooFormulaVar(
        f"cb_sigmaWide_{tag}", "sigmaWide", "@0*@1",
        ROOT.RooArgList(sigma, nom["rwide"]),
    )

    core = ROOT.RooCrystalBall(
        f"dscb_core_{tag}", "dscb_core",
        x, mean, sigma,
        nom["alphaL"], nom["nL"], nom["alphaR"], nom["nR"],
    )
    wide = ROOT.RooGaussian(
        f"gauss_wide_{tag}", "gauss_wide", x, mean, sigma_wide,
    )

    # makeWorkspaces.py looks up crystal_ball_<tag> and <pdfname>_norm
    pdf = ROOT.RooAddPdf(
        f"crystal_ball_{tag}", "dscb_plus_gauss",
        ROOT.RooArgList(core, wide),
        ROOT.RooArgList(nom["fcore"]),
    )

    bundle = {
        "nom": nom,
        "nuis": nuis,
        "mh": mh,
        "func": {"mean": mean, "sigma": sigma, "sigma_wide": sigma_wide},
        # components must stay referenced or PyROOT collects them
        "components": {"core": core, "wide": wide},
        "cfg": {"scale_unc": scale_unc, "res_unc": res_unc,
                "correlated": correlated, "mh_ref": pdefs.MH_REF,
                "model": "DSCB + Gaussian"},
    }
    return pdf, bundle


LABELS = dict(signal.PARAM_LABEL)
LABELS.update(EXTRA_LABELS)


# the signal.py hooks, looked up at call time; installed at import
signal.make_signal_pdf = make_signal_pdf
signal.PARAM_ORDER = PARAM_ORDER
signal.PARAM_LABEL = LABELS


def _default_arg(flag, value):
    """Default for a sigFit.main flag, so the two models do not overwrite
    each other's workspaces and plots."""
    if flag not in sys.argv:
        sys.argv.extend([flag, value])


if __name__ == "__main__":
    _default_arg("--wsdir", "WS_DSCBG")
    _default_arg("--plotdir",
                 os.path.expanduser("~/public_html/HmumuFits/signal_fits_dscbg"))
    print("model: DSCB + wider Gaussian "
          "(8 free parameters; sigFit.py is 6)")
    style.setup_style()
    sigFit.main()
