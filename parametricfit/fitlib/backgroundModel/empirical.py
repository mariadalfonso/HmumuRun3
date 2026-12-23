"""
empirical.py -- the empirical models, the Run 2 note's "agnostic models"
(Sec. 5.3.2), every parameter floating on the data:

    Bernstein                bern1 ... bern5                           (5.6)
    Sum of 1-3 exponentials  exp1 ... exp3                             (5.7)
    Sum of 1-3 power laws    pow1 ... pow3                             (5.8)
    Exponential + constant   f + (1 - f) e^(a (m - 125))              (5.9)
    Power law + constant     f + (1 - f) (m/125)^a                     (5.10)
    Landau x Bern_n          Landau(m; mZ, s) * Bern_n(m)              (5.11)

5.9 and 5.10 are written about 125 GeV, not as the note's e^(a m) and m^a:
the same shapes (the constant only rescales f), but literally the falling
term is ~1e-11 for a power law, and Minuit could not fit f.

Landau is TMath::Landau at mZ, as in the note, with its width FIXED at
S_FIXED; Bern_n is bwz.py's Bernstein (c_0 = 1, c_k = p_k^2). The window
cannot measure the width: 110-150 GeV is the far tail, ~ 1/(m - mZ)^2
whatever the width (s = 0.1-2 GeV changes the shape by 1-4%, which the
Bernstein absorbs). Floating, it came out unconstrained with status 1,
the F-test counted a parameter with no shape, and the bias study found
landbern biased. S_FIXED = 1 GeV is among the widths the data chose. With
no free width, the family starts at landbern1. NPAR and FAMILIES here list
these three; bern, exp and pow are listed in pdfDefinitions.py:

    family     members                         free parameters
    expconst   expconst                        f, a          (2)
    powconst   powconst                        f, a          (2)
    landbern   landbern1 ... landbern4         c1..cn        (n)
"""

import functools

from ROOT import (RooAddPdf, RooArgList, RooBernstein, RooExponential,
                  RooFormulaVar, RooGenericPdf, RooRealVar)

from .bwz import (BERN_INIT, BERN_RANGE, BERN_STEP, add_var, bern_products,
                  window_u)
from .dyCore import MZ

MREF = 125.0
MAX_ORDER = 4               # landbern1-4

# start value, range and first Minuit step of every parameter
F_INIT, F_RANGE, F_STEP = 0.05, (0.0, 1.0), 0.01        # the constant
EA_INIT, EA_RANGE, EA_STEP = -0.05, (-1.0, 1.0), 1e-3   # e^(a (m-125))
PA_INIT, PA_RANGE, PA_STEP = -5.0, (-50.0, 50.0), 0.05  # (m/125)^a
S_FIXED = 1.0                 # Landau width, GeV, fixed (docstring)

NPAR = {"expconst": 2, "powconst": 2,
        **{f"landbern{n}": n for n in range(1, MAX_ORDER + 1)}}
FAMILIES = {"expconst": ["expconst"],
            "powconst": ["powconst"],
            "landbern": [f"landbern{n}" for n in range(1, MAX_ORDER + 1)]}


def create_sum_pdfs(x, tag):
    """Every bern / exp / pow candidate in x (5.6-5.8).

    Returns (pdfs, params, components, formulas): hold on to all of it, or
    PyROOT deletes the objects the pdfs point to.
    """
    params, pdfs, components, formulas = {}, {}, {}, {}

    # ===== BERNSTEIN: c0 = 1, c_k = bern_c<k>^2 >= 0 (BERN_RANGE) ==
    params['bern_c0'] = RooRealVar(f'bern_c0_{tag}', 'bern_c0', 1.)
    coefs = [params['bern_c0']]
    for k in range(1, 6):
        p = add_var(params, tag, f'bern_c{k}', BERN_INIT, BERN_RANGE,
                    BERN_STEP)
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
    return pdfs, params, components, formulas


def create_pdfs(x, tag):
    """Every expconst / powconst / landbern candidate in x.

    Returns (pdfs, params), keyed like PDFDefinitions.create_bkg_pdfs.
    """
    params, pdfs = {}, {}
    var = functools.partial(add_var, params, tag)

    # ---- exponential + constant (5.9) ----------------------------------
    f = var("expconst_f", F_INIT, F_RANGE, F_STEP)
    a = var("expconst_a", EA_INIT, EA_RANGE, EA_STEP)
    pdfs["expconst"] = RooGenericPdf(
        f"expconst_{tag}", "expconst",
        f"(@1+(1-@1)*exp(@2*(@0-{MREF!r})))", RooArgList(x, f, a))

    # ---- power law + constant (5.10) -----------------------------------
    f = var("powconst_f", F_INIT, F_RANGE, F_STEP)
    a = var("powconst_a", PA_INIT, PA_RANGE, PA_STEP)
    pdfs["powconst"] = RooGenericPdf(
        f"powconst_{tag}", "powconst",
        f"(@1+(1-@1)*TMath::Power(@0/{MREF!r},@2))", RooArgList(x, f, a))

    # ---- Landau, and Landau x Bern_n (5.11) ----------------------------
    # the width a constant in the formula: nothing for Minuit or Combine
    # to float, and the same shape in every workspace
    bern = [var(f"landbern_c{k}", BERN_INIT, BERN_RANGE, BERN_STEP)
            for k in range(1, MAX_ORDER + 1)]
    landau = f"TMath::Landau(@0,{MZ!r},{S_FIXED!r})"
    pdfs.update(bern_products(x, tag, "landbern", landau, [x], bern,
                              window_u(x)))
    return pdfs, params
