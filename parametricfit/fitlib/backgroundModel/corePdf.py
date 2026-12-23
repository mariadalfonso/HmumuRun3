"""The Run 2 note's core-PDF (Sec. 6.4.2):

    B_bin(m) = core(m; theta) * SMF_bin(m; c_bin)

theta is shared by every bin of the category; the SMF (shape modifier) is a
Bernstein polynomial per bin, first coefficient 1. The core is an envelope of
three 3-parameter functions (CORES), so the bins also share one index.
Coefficients are >= 0: negative ones made the product cross zero in trial steps.

Names, shared across the combined card when they carry <cat>_core_<year>:

    core parameters, PDFs   <name>_<cat>_core_<year>
    index                   pdfindex_<cat>_core_<year>
    SMF parameters          smf_<core>_c<k>_<tag>
    bin members             core_<core>_<tag>
"""

import ROOT

from .. import pdfDefinitions as pdefs

CORES = ["bwzredux3", "fewzbern3", "exp2"]
POSITIVE_RANGE = (0.0, 10.0)  # SMF coefficients
SMF_INIT, SMF_RANGE, SMF_STEP = 1.0, POSITIVE_RANGE, 0.05


def core_tag(category, year):
    return f"{category}_core_{year}"


def index_name(category, year):
    return f"pdfindex_{core_tag(category, year)}"


def member_name(core, tag):
    return f"core_{core}_{tag}"


def create_core(x, category, year, core):
    """The shared core function; build it once and use it in every bin."""
    if core not in pdefs.BKG_NPAR:
        raise KeyError(f"unknown core '{core}'")
    pdf, keep = pdefs.create_bkg_pdf(x, core_tag(category, year), core)
    if pdf.InheritsFrom("RooAddPdf"):
        # in a product, a RooAddPdf would read its fraction as of unnormalised
        # terms (1.4% off for exp2)
        pdf.fixCoefNormalization(ROOT.RooArgSet(x))
    return pdf, keep


def create_smf(x, core, tag, order):
    """The bin's Bernstein SMF: (pdf, free parameters, keep)"""
    c0 = ROOT.RooRealVar(f"smf_{core}_c0_{tag}", "c0", 1.0)
    c0.setConstant(True)
    coefs = ROOT.RooArgList(c0)
    free = []
    for k in range(1, order + 1):
        v = ROOT.RooRealVar(f"smf_{core}_c{k}_{tag}", f"c{k}",
                            SMF_INIT, *SMF_RANGE)
        v.setError(SMF_STEP)
        coefs.add(v)
        free.append(v)
    if order == 0:
        pdf = ROOT.RooUniform(f"smf_{core}_{tag}", "smf", ROOT.RooArgSet(x))
    else:
        pdf = ROOT.RooBernstein(f"smf_{core}_{tag}", "smf", x, coefs)
    return pdf, free, [c0, coefs]


def create_member(x, core_pdf, core, tag, order):
    """core x SMF for one bin: (pdf, SMF parameters, keep)"""
    smf, free, keep = create_smf(x, core, tag, order)
    prod = ROOT.RooProdPdf(member_name(core, tag), f"{core} x SMF",
                           ROOT.RooArgList(core_pdf, smf))
    return prod, free, keep + [smf]


def npar(core, order):
    return pdefs.BKG_NPAR[core] + order
