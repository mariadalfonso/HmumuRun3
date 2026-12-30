"""Families on a core fitted to the background MC and frozen (flashgg's setup):

    background(m) = core_MC(m) * exp(a1*T1(t) + ... + an*Tn(t))

    mcexp  f*exp(b1*t + b2*t^2 + b3*t^3) + (1-f)*exp(b4*t)          (2Exp)
    mcpow  f*x^-(b1 + b2*d + b3*d^2) + (1-f)*x^-b4                  (2Pow)
    mcdy   LO DY core (dyCore.py) * (1 + c1*T1 + c2*T2 + c3*T3)

t = the window mapped onto [-1, 1], x = m/125, d = x - 1, f = 1/(1+exp(-theta)).
mcCoreFit.py fits the cores; only the correction floats on data.
"""

from ROOT import RooArgList, RooGenericPdf, RooRealVar

from . import dyCore, integration

MAX_ORDER = 4
COEF_RANGE = dyCore.COEF_RANGE

# (parameter names, start values, ranges) for the MC fit
CORES = {
    "mcexp": (["theta", "b1", "b2", "b3", "b4"],
              [0.0, -1.0, 0.0, 0.0, -0.3],
              [(-10, 10), (-20, 20), (-20, 20), (-20, 20), (-20, 20)]),
    "mcpow": (["theta", "b1", "b2", "b3", "b4"],
              [0.0, 4.0, 0.0, 0.0, 6.0],
              [(-10, 10), (-50, 50), (-200, 200), (-1000, 1000), (-50, 50)]),
    "mcdy": (["c1", "c2", "c3"],
             [0.0, 0.0, 0.0],
             [(-2, 2), (-2, 2), (-2, 2)]),
}
CORE_LABEL = {"mcexp": "2Exp", "mcpow": "2Pow", "mcdy": "DY core #times Cheb3"}

# number of free parameters
NPAR = {f"{c}{n}": n for c in CORES for n in range(1, MAX_ORDER + 1)}
FAMILIES = {c: [f"{c}{n}" for n in range(1, MAX_ORDER + 1)] for c in CORES}


def core_expr(model, p, m, lo, hi):
    """The core as a formula string in `m`; p: one term per parameter"""
    t = dyCore.cheb_t(m, lo, hi)
    if model == "mcexp":
        th, b1, b2, b3, b4 = p
        f = f"(1/(1+exp(-{th})))"
        return (f"({f}*exp({b1}*{t}+{b2}*{t}*{t}+{b3}*{t}*{t}*{t})"
                f"+(1-{f})*exp({b4}*{t}))")
    if model == "mcpow":
        th, b1, b2, b3, b4 = p
        f = f"(1/(1+exp(-{th})))"
        x = f"({m}/{dyCore.MREF!r})"
        d = f"({x}-1)"
        return (f"({f}*TMath::Power({x},-({b1}+{b2}*{d}+{b3}*{d}*{d}))"
                f"+(1-{f})*TMath::Power({x},-{b4}))")
    if model == "mcdy":
        c1, c2, c3 = p
        T = dyCore.cheb_terms(t)
        corr = f"(1+{c1}*{T[0]}+{c2}*{T[1]}+{c3}*{T[2]})"
        # the correction can dip below zero far from the MC
        return f"({dyCore.core_expr(m)}*TMath::Max({corr},1e-9))"
    raise KeyError(f"unknown MC core '{model}' (have {sorted(CORES)})")


def make_fit_pdf(x, model, tag):
    """The core with floating parameters: (pdf, parameters)"""
    names, starts, ranges = CORES[model]
    pars = [RooRealVar(f"{model}_core_{n}_{tag}", n, s, *r)
            for n, s, r in zip(names, starts, ranges)]
    args = RooArgList(x)
    for v in pars:
        args.add(v)
    refs = [f"@{i + 1}" for i in range(len(pars))]
    expr = core_expr(model, refs, "@0", x.getMin(), x.getMax())
    pdf = RooGenericPdf(f"{model}_core_{tag}", f"{model} core", expr, args)
    integration.set_integration_precision([pdf])
    return pdf, pars


def frozen_expr(model, values, m, lo, hi):
    """The core with its MC-fit values ({name: value}) written in"""
    names = CORES[model][0]
    missing = [n for n in names if n not in values]
    if missing:
        raise KeyError(f"MC core '{model}' lacks {missing}")
    return core_expr(model, [repr(float(values[n])) for n in names],
                     m, lo, hi)


def create_pdfs(x, tag, mc_core):
    """(pdfs, params) of every member whose core is in mc_core"""
    lo, hi = x.getMin(), x.getMax()
    cheb = dyCore.cheb_terms(dyCore.cheb_t("@0", lo, hi))
    pdfs, params = {}, {}
    for model in CORES:
        if model not in mc_core:
            continue
        core = frozen_expr(model, mc_core[model], "@0", lo, hi)
        for n in range(1, MAX_ORDER + 1):
            params[f"{model}_a{n}"] = RooRealVar(
                f"{model}_a{n}_{tag}", f"{model}_a{n}", 0., *COEF_RANGE)
        for n in range(1, MAX_ORDER + 1):
            pdfs[f"{model}{n}"] = dyCore.exp_cheb(
                x, f"{model}{n}", tag, core, cheb,
                [params[f"{model}_a{i}"] for i in range(1, n + 1)])
    return pdfs, params


def is_member(name):
    return name.rstrip("0123456789") in CORES
