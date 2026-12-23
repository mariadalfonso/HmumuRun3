"""The empirical ("agnostic") models of the Run 2 note, Sec. 5.3.2:

    bern1-5      Bernstein                                              (5.6)
    exp1-3       sum of exponentials                                    (5.7)
    pow1-3       sum of power laws                                      (5.8)
    expconst     f + (1 - f) e^(a (m - 125))                            (5.9)
    powconst     f + (1 - f) (m/125)^a                                  (5.10)
    landbern1-4  Landau(m; mZ, S_FIXED) * Bern_n(m)                     (5.11)

and beyond it, dyCore.py's families without the core:

    epoly1-4     exp(a1*T1(t) + ... + an*Tn(t))
    powpoly1-4   m^P(t), P of degree n - 1

t is the window mapped onto [-1, 1]. epoly1 is exp1 and powpoly1 is pow1. The
log of each is linear in the a's, so the background-only NLL has one minimum.

5.9 and 5.10 are written about 125 GeV, or f is ~1e-11 and cannot be fitted.
The Landau width is fixed: the window sees only the tail, and a free width was
unconstrained and biased the fits. NPAR and FAMILIES leave out bern, exp and
pow, which are in pdfDefinitions.py.
"""

import functools
import math

from ROOT import (RooAddPdf, RooArgList, RooBernstein, RooExponential,
                  RooFormulaVar, RooGenericPdf, RooRealVar)

from .bwz import (BERN_INIT, BERN_RANGE, BERN_STEP, add_var, bern_products,
                  window_u)
from .dyCore import COEF_RANGE, MZ, cheb_t, cheb_terms, exp_cheb

MREF = 125.0
MAX_ORDER = 4

# start, range and first Minuit step
F_INIT, F_RANGE, F_STEP = 0.05, (0.0, 1.0), 0.01  # the constant
EA_INIT, EA_RANGE, EA_STEP = -0.05, (-1.0, 1.0), 1e-3
PA_INIT, PA_RANGE, PA_STEP = -5.0, (-50.0, 50.0), 0.05
S_FIXED = 1.0  # Landau width, GeV
POWER_RANGE = (-20.0, 20.0)  # powpoly_a0; the other a's: COEF_RANGE

NPAR = {"expconst": 2, "powconst": 2,
        **{f"{fam}{n}": n for fam in ("landbern", "epoly", "powpoly")
           for n in range(1, MAX_ORDER + 1)}}
FAMILIES = {"expconst": ["expconst"],
            "powconst": ["powconst"],
            **{fam: [f"{fam}{n}" for n in range(1, MAX_ORDER + 1)]
               for fam in ("landbern", "epoly", "powpoly")}}


def create_sum_pdfs(x, tag):
    """(pdfs, params, components, formulas) of bern, exp and pow; keep all"""
    params, pdfs, components, formulas = {}, {}, {}, {}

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

    # sums of exponentials / power laws; the names are those of existing
    # workspaces, keep them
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


def power_terms(lo, hi):
    """log(m^P) as terms f_k(m), linear in the a's. T_k(t)*log(m) would nearly
    cancel one another in the window, so f_k is made orthogonal to a constant
    and to f_0 ... f_(k-1), and scaled to 1. a0 stays the power of m."""
    n = 200
    grid = [math.cos(math.pi * (i + 0.5) / n) for i in range(n)]
    logm = [math.log(0.5 * (lo + hi + (hi - lo) * t)) for t in grid]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))
    # each: coefficients of 1, T_0*log(m), T_1*log(m), ... and grid values
    basis = [([1.0] + [0.0] * MAX_ORDER, [1.0] * n)]
    for k in range(MAX_ORDER):
        coef = [float(i == k + 1) for i in range(MAX_ORDER + 1)]
        val = [math.cos(k * math.acos(t)) * v for t, v in zip(grid, logm)]
        for _ in range(2):  # twice, against rounding
            for c, v in basis:
                r = dot(val, v) / dot(v, v)
                coef = [a - r * b for a, b in zip(coef, c)]
                val = [a - r * b for a, b in zip(val, v)]
        scale = max(map(abs, val)) if k else 1.0
        basis.append(([a / scale for a in coef], [a / scale for a in val]))
    cheb = ["1"] + cheb_terms(cheb_t("@0", lo, hi))
    return [f"({c[0]!r}+log(@0)*("
            + "+".join(f"{a!r}*{tk}" for a, tk in zip(c[1:k + 2], cheb))
            + "))" for k, (c, _) in enumerate(basis[1:])]


def create_poly_pdfs(x, tag):
    """(pdfs, params) of epoly and powpoly"""
    lo, hi = x.getMin(), x.getMax()
    cheb = cheb_terms(cheb_t("@0", lo, hi))
    power = power_terms(lo, hi)
    params, pdfs = {}, {}

    def var(name, limits=COEF_RANGE):
        params[name] = RooRealVar(f"{name}_{tag}", name, 0., *limits)
        return params[name]

    a = [var(f"epoly_a{i}") for i in range(1, MAX_ORDER + 1)]
    b = [var("powpoly_a0", POWER_RANGE)] + [
        var(f"powpoly_a{i}") for i in range(1, MAX_ORDER)]
    for n in range(1, MAX_ORDER + 1):
        pdfs[f"epoly{n}"] = exp_cheb(x, f"epoly{n}", tag, "1", cheb, a[:n])
        expo = " + ".join(f"@{i}*{term}" for i, term in
                          enumerate(power[:n], 1))
        pdfs[f"powpoly{n}"] = RooGenericPdf(
            f"powpoly{n}_{tag}", f"powpoly{n}", f"exp({expo})",
            RooArgList(x, *b[:n]))
    return pdfs, params


def create_pdfs(x, tag):
    """(pdfs, params) of the families in FAMILIES"""
    params, pdfs = {}, {}
    var = functools.partial(add_var, params, tag)

    f = var("expconst_f", F_INIT, F_RANGE, F_STEP)
    a = var("expconst_a", EA_INIT, EA_RANGE, EA_STEP)
    pdfs["expconst"] = RooGenericPdf(
        f"expconst_{tag}", "expconst",
        f"(@1+(1-@1)*exp(@2*(@0-{MREF!r})))", RooArgList(x, f, a))

    f = var("powconst_f", F_INIT, F_RANGE, F_STEP)
    a = var("powconst_a", PA_INIT, PA_RANGE, PA_STEP)
    pdfs["powconst"] = RooGenericPdf(
        f"powconst_{tag}", "powconst",
        f"(@1+(1-@1)*TMath::Power(@0/{MREF!r},@2))", RooArgList(x, f, a))

    bern = [var(f"landbern_c{k}", BERN_INIT, BERN_RANGE, BERN_STEP)
            for k in range(1, MAX_ORDER + 1)]
    landau = f"TMath::Landau(@0,{MZ!r},{S_FIXED!r})"
    pdfs.update(bern_products(tag, "landbern", landau, [x], bern,
                              window_u(x)))

    poly_pdfs, poly_params = create_poly_pdfs(x, tag)
    return {**pdfs, **poly_pdfs}, {**params, **poly_params}
