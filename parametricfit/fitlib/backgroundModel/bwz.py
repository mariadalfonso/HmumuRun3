"""The Breit-Wigner Z families of the Run 2 note (Sec. 5.3.1), mZ and GZ fixed.

    bwz        GZ e^(a m) / ((m - mZ)^2 + (GZ/2)^2)                    (5.4)
    bwzbern<n> bwz * Bern_n(m)                                         (5.1)
    bwzgamma   f * bwz + (1 - f) e^(a m) / m^2                         (5.2)
    bwzredux3  GZ e^(a t + b t^2) / ((m - mZ)^c + (GZ/2)^c)            (5.3)
    bwzredux2  the same with b = 0
    bwzredux1  the same with b = 0, c = 2

t is the mass mapped onto [-1, 1]: in m, a and b are almost fully correlated
and Minuit's covariance fails. Bern_n is written out on the window mapped onto
[0, 1], c_0 = 1, c_k = p_k^2 >= 0. All are formula strings in standard RooFit
classes, so they work in conda and in Combine.
"""

import functools
import math

from ROOT import RooArgList, RooGenericPdf, RooRealVar

from .dyCore import GZ, MZ

MAX_ORDER = 4
REDUX_ORDERS = (1, 2, 3)

# start, range and first Minuit step; the default step moves the exponent by 6
A_INIT, A_RANGE, A_STEP = 0.0, (-0.5, 0.5), 1e-3  # per GeV
F_INIT, F_RANGE, F_STEP = 0.1, (0.0, 1.0), 0.02  # BW fraction
C_INIT, C_RANGE, C_STEP = 2.0, (0.5, 5.0), 0.05  # BW exponent
# BWZRedux's exponent, in t
RA_INIT, RA_RANGE, RA_STEP = 0.0, (-20.0, 20.0), 0.02
RB_INIT, RB_RANGE, RB_STEP = 0.0, (-10.0, 10.0), 0.02
# Bernstein p_k of every family. Squared, since signed coefficients let toy
# fits drive the background negative; start at 1, away from dc_k/dp_k = 0.
BERN_INIT, BERN_RANGE, BERN_STEP = 1.0, (-5.0, 5.0), 0.05

NPAR = {"bwz": 1,
        **{f"bwzbern{n}": 1 + n for n in range(1, MAX_ORDER + 1)},
        "bwzgamma": 2,
        **{f"bwzredux{n}": n for n in REDUX_ORDERS}}
FAMILIES = {"bwzbern": ["bwz"] + [f"bwzbern{n}"
                                  for n in range(1, MAX_ORDER + 1)],
            "bwzgamma": ["bwzgamma"],
            "bwzredux": [f"bwzredux{n}" for n in REDUX_ORDERS]}

_GZ, _MZ, _HALF = repr(GZ), repr(MZ), repr(GZ / 2.0)


def _bw(m, expo, c=None):
    """GZ e^(expo) / ((m - mZ)^c + (GZ/2)^c), c = 2 by default"""
    if c is None:
        den = f"(({m}-{_MZ})*({m}-{_MZ})+{_HALF}*{_HALF})"
    else:
        den = f"(TMath::Power({m}-{_MZ},{c})+TMath::Power({_HALF},{c}))"
    return f"({_GZ}*exp({expo})/{den})"


def bernstein(u, coefs):
    """sum_k coefs[k]^2 C(n,k) u^k (1-u)^(n-k); coefs are formula terms"""
    n = len(coefs) - 1
    terms = []
    for k, ck in enumerate(coefs):
        t = ([f"{math.comb(n, k)}*{ck}*{ck}"] + [u] * k
             + [f"(1-{u})"] * (n - k))
        terms.append("*".join(t))
    return "(" + "+".join(terms) + ")"


def elevate(c):
    """Coefficients of the same Bernstein polynomial at one degree higher"""
    n = len(c) - 1
    c = list(c) + [0.0]
    out = [c[0]]
    for k in range(1, n + 2):
        r = k / (n + 1)
        out.append(r * c[k - 1] + (1 - r) * c[k])
    return out


def window_u(x):
    """The window mapped onto [0, 1], as a formula term"""
    lo, hi = x.getMin(), x.getMax()
    return f"((@0-{lo!r})/{hi - lo!r})"


def add_var(params, tag, key, init, rng, step):
    params[key] = v = RooRealVar(f"{key}_{tag}", key, init, *rng)
    v.setError(step)  # first Minuit step
    return v


def bern_products(tag, name, shape, base, bern, u):
    """{<name>n: shape x Bern_n}, n = 1..len(bern). base: the arguments of
    `shape`, x first."""
    pdfs = {}
    for n in range(1, len(bern) + 1):
        args = RooArgList()
        for v in list(base) + bern[:n]:
            args.add(v)
        coefs = ["1.0"] + [f"@{len(base) + i}" for i in range(n)]
        pdfs[f"{name}{n}"] = RooGenericPdf(
            f"{name}{n}_{tag}", f"{name}{n}",
            f"{shape}*{bernstein(u, coefs)}", args)
    return pdfs


def create_pdfs(x, tag):
    """(pdfs, params) of every member in x"""
    lo, hi = x.getMin(), x.getMax()
    params, pdfs = {}, {}
    var = functools.partial(add_var, params, tag)

    a = var("bwzbern_a", A_INIT, A_RANGE, A_STEP)
    bern = [var(f"bwzbern_c{k}", BERN_INIT, BERN_RANGE, BERN_STEP)
            for k in range(1, MAX_ORDER + 1)]
    pdfs["bwz"] = RooGenericPdf(f"bwz_{tag}", "bwz", _bw("@0", "@1*@0"),
                                RooArgList(x, a))
    pdfs.update(bern_products(tag, "bwzbern", _bw("@0", "@1*@0"),
                              [x, a], bern, window_u(x)))

    a = var("bwzgamma_a", A_INIT, A_RANGE, A_STEP)
    f = var("bwzgamma_f", F_INIT, F_RANGE, F_STEP)
    pdfs["bwzgamma"] = RooGenericPdf(
        f"bwzgamma_{tag}", "bwzgamma",
        f"(@2*{_bw('@0', '@1*@0')}+(1-@2)*exp(@1*@0)/(@0*@0))",
        RooArgList(x, a, f))

    a = var("bwzredux_a", RA_INIT, RA_RANGE, RA_STEP)
    b = var("bwzredux_b", RB_INIT, RB_RANGE, RB_STEP)
    c = var("bwzredux_c", C_INIT, C_RANGE, C_STEP)
    t = f"((@0-{0.5 * (lo + hi)!r})/{0.5 * (hi - lo)!r})"
    pdfs["bwzredux1"] = RooGenericPdf(
        "bwzredux1_" + tag, "bwzredux1",
        _bw("@0", f"@1*{t}"), RooArgList(x, a))
    pdfs["bwzredux2"] = RooGenericPdf(
        "bwzredux2_" + tag, "bwzredux2",
        _bw("@0", f"@1*{t}", "@2"), RooArgList(x, a, c))
    pdfs["bwzredux3"] = RooGenericPdf(
        "bwzredux3_" + tag, "bwzredux3",
        _bw("@0", f"@1*{t}+@2*{t}*{t}", "@3"), RooArgList(x, a, b, c))

    return pdfs, params
