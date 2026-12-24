"""The Drell-Yan core families, core(m) * correction(m):

    dyexp<n>  core * exp(a1*T1(t) + ... + an*Tn(t))
    dypow<n>  core * (m/125)^(a0 + a1*t + ... + a(n-1)*t^(n-1))

t is the window mapped onto [-1, 1]. The core is the DYTurbo prediction,
fitlib/dyturbo_smooth.csv; it has no free parameter. csv_expr, also used by
dyBern.py, writes a CSV as exp(polynomial in t): a spline makes the fits 20
times slower and follows the CSV's own noise.

core_value and core_expr are the LO core, which mcCore.py's mcdy still uses:
the q qbar -> gamma*/Z -> mu mu cross section for u, d, s with their parton
luminosities, ported from flashggFinalFit's RooDYCore.cc.
"""

import bisect
import csv
import functools
import math
import os

from ROOT import RooArgList, RooGenericPdf, RooRealVar

CSV_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CORE_CSV = "dyturbo_smooth.csv"
CSV_DEGREE = 9  # within 3e-5 of the DYTurbo CSV, 8e-4 of the FEWZ one
MAX_ORDER = 4
MREF = 125.0  # the cores are 1 here
COEF_RANGE = (-10.0, 10.0)  # start at 0

# number of free parameters
NPAR = {**{f"dyexp{n}": n for n in range(1, MAX_ORDER + 1)},
        **{f"dypow{n}": n for n in range(1, MAX_ORDER + 1)}}
FAMILIES = {"dyexp": [f"dyexp{n}" for n in range(1, MAX_ORDER + 1)],
            "dypow": [f"dypow{n}" for n in range(1, MAX_ORDER + 1)]}

LUMI_RANGE = (70.0, 190.0)
# (charge, weak isospin T3, Chebyshev coefficients of the luminosity)
QUARKS = {
    "u": (2. / 3., 0.5, [5.65683e+06, -203204, 1628.22, -7.19829, 0.0182027,
                         -2.47312e-05, 1.40276e-08]),
    "d": (-1. / 3., -0.5, [4.62365e+06, -166744, 1337.52, -5.91684, 0.0149719,
                           -2.03548e-05, 1.15522e-08]),
    "s": (-1. / 3., -0.5, [2.68735e+06, -100109, 816.659, -3.64815,
                           0.00928968, -1.26864e-05, 7.22469e-09]),
}
ALPHA = 1. / 137.035999
GF = 1.1663787e-5
MZ = 91.1876
GZ = 2.4952
SW2 = 0.23126


def _kappa():
    return 2 ** 0.5 * GF * MZ ** 2 / (4 * math.pi * ALPHA)


def _couplings(q, t3):
    """(photon, interference, Z) coefficients"""
    vq, aq = t3 - 2 * SW2 * q, t3
    vl, al = -0.5 + 2 * SW2, -0.5
    return q * q, -2 * q * vl * vq, (al * al + vl * vl) * (aq * aq + vq * vq)


def core_value(m):
    """The LO core, unnormalised, as RooDYCore::evaluate()"""
    lo, hi = LUMI_RANGE
    u = (2 * m - (lo + hi)) / (hi - lo)
    s = m * m
    d = (s - MZ ** 2) ** 2 + GZ ** 2 * MZ ** 2
    k = _kappa()
    chi_z, chi_int = k * k * s * s / d, k * s * (s - MZ ** 2) / d
    val = 0.0
    for q, t3, c in QUARKS.values():
        lum = sum(ci * math.cos(i * math.acos(u)) for i, ci in enumerate(c))
        a, b, z = _couplings(q, t3)
        val += lum * (a + b * chi_int + z * chi_z) / s
    return val if val > 0 else 1e-12


def _cheb_to_power(c):
    t = [[1.0], [0.0, 1.0]]
    while len(t) < len(c):  # T(n+1) = 2x T(n) - T(n-1)
        nxt = [0.0] + [2 * v for v in t[-1]]
        for i, v in enumerate(t[-2]):
            nxt[i] -= v
        t.append(nxt)
    out = [0.0] * len(c)
    for ci, tn in zip(c, t):
        for k, v in enumerate(tn):
            out[k] += ci * v
    return out


def _horner(coefs, var):
    s = repr(coefs[-1])
    for c in reversed(coefs[:-1]):
        s = f"({c!r}+{var}*{s})"
    return s


def core_expr(m="@0"):
    """The LO core as a formula string in `m`, 1 at MREF"""
    lo, hi = LUMI_RANGE
    u = f"((2*{m}-{lo + hi!r})/{hi - lo!r})"
    per_coupling = [[0.0] * 7 for _ in range(3)]
    for q, t3, c in QUARKS.values():
        pw = _cheb_to_power(c)
        for j, g in enumerate(_couplings(q, t3)):
            for k, v in enumerate(pw):
                per_coupling[j][k] += g * v
    p_gam, p_int, p_z = (_horner(p, u) for p in per_coupling)
    mz2, k = MZ ** 2, _kappa()
    s = f"({m}*{m})"
    d = f"(({s}-{mz2!r})*({s}-{mz2!r})+{GZ ** 2 * mz2!r})"
    chi_int = f"({k!r}*{s}*({s}-{mz2!r})/{d})"
    chi_z = f"({k * k!r}*{s}*{s}/{d})"
    norm = core_value(MREF)
    return f"(({p_gam}+{p_int}*{chi_int}+{p_z}*{chi_z})/{s}/{norm!r})"


@functools.lru_cache(maxsize=None)
def csv_coefs(name, lo, hi, n_nodes=400):
    """Chebyshev coefficients in t of a CSV's log(sigma) over [lo, hi], from
    its values at the Chebyshev nodes"""
    with open(os.path.join(CSV_DIR, name)) as fh:
        rows = [(float(m), math.log(float(s)))
                for m, s in list(csv.reader(fh))[1:]]
    if not rows[0][0] <= lo < hi <= rows[-1][0]:
        raise RuntimeError(f"{name} does not cover {lo}-{hi} GeV")
    masses = [m for m, _ in rows]
    th = [math.pi * (j + 0.5) / n_nodes for j in range(n_nodes)]
    y = []
    for a in th:
        m = 0.5 * (lo + hi) + 0.5 * (hi - lo) * math.cos(a)
        i = min(bisect.bisect_right(masses, m), len(rows) - 1)
        (m0, y0), (m1, y1) = rows[i - 1], rows[i]
        y.append(y0 + (y1 - y0) * (m - m0) / (m1 - m0))
    return [(1 if k == 0 else 2) / n_nodes
            * sum(v * math.cos(k * a) for v, a in zip(y, th))
            for k in range(CSV_DEGREE + 1)]


def csv_expr(name, lo, hi, m="@0"):
    """fitlib/<name>'s shape over [lo, hi] as a formula string in `m`, 1 at
    MREF"""
    pw = _cheb_to_power(csv_coefs(name, lo, hi))
    t = (2 * MREF - (lo + hi)) / (hi - lo)
    pw[0] -= sum(c * t ** k for k, c in enumerate(pw))
    return f"exp({_horner(pw, cheb_t(m, lo, hi))})"


def cheb_t(m, lo, hi):
    """`m` mapped onto [-1, 1], as a formula term"""
    return f"((2*{m}-{lo + hi!r})/{hi - lo!r})"


def cheb_terms(t):
    """T1..T4 written out: cos(n*acos(t)) is NaN for |t| > 1"""
    return [t, f"(2*{t}*{t}-1)", f"(4*{t}*{t}*{t}-3*{t})",
            f"(8*{t}*{t}*{t}*{t}-8*{t}*{t}+1)"]


def exp_cheb(x, name, tag, core, cheb, coefs):
    """core x exp(a1 T1 + ... + an Tn)"""
    args = RooArgList(x)
    for v in coefs:
        args.add(v)
    arg = " + ".join(f"@{i}*{cheb[i - 1]}" for i in range(1, len(coefs) + 1))
    return RooGenericPdf(f"{name}_{tag}", name, f"{core}*exp({arg})", args)


def create_pdfs(x, tag):
    """(pdfs, params) of every member in x"""
    lo, hi = x.getMin(), x.getMax()
    core = csv_expr(CORE_CSV, lo, hi)
    t = cheb_t("@0", lo, hi)
    cheb = cheb_terms(t)

    params, pdfs = {}, {}
    for n in range(1, MAX_ORDER + 1):
        params[f"dyexp_a{n}"] = RooRealVar(f"dyexp_a{n}_{tag}", f"dyexp_a{n}",
                                           0., *COEF_RANGE)
        params[f"dypow_a{n - 1}"] = RooRealVar(f"dypow_a{n - 1}_{tag}",
                                               f"dypow_a{n - 1}",
                                               0., *COEF_RANGE)
    for n in range(1, MAX_ORDER + 1):
        pdfs[f"dyexp{n}"] = exp_cheb(
            x, f"dyexp{n}", tag, core, cheb,
            [params[f"dyexp_a{i}"] for i in range(1, n + 1)])

        coefs = RooArgList(x)
        for i in range(n):
            coefs.add(params[f"dypow_a{i}"])
        expo = " + ".join(f"@{i + 1}" + f"*{t}" * i for i in range(n))
        pdfs[f"dypow{n}"] = RooGenericPdf(
            f"dypow{n}_{tag}", f"dypow{n}",
            f"{core}*TMath::Power(@0/{MREF!r},{expo})", coefs)
    return pdfs, params
