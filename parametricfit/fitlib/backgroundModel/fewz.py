"""FEWZ x Bernstein (Run 2 note, eq. 5.5): fewzbern<n> = spline(m) * Bern_n(m).

The spline is the FEWZ Drell-Yan prediction (NNLO QCD, NLO EW), unsmeared, from
flashggFinalFit (LPC-HH, Background/DYshapes/fewz_spline.root, commit f7924bd).
It is written out as a piecewise cubic formula, so the PDF is a RooGenericPdf
and workspaces do not need the file. Bern_n is bwz.py's.

RooFit's default integration is ~8e-4 off on this formula, which biases fits,
and adaptive ones jump. So each pdf carries a fixed midpoint rule
(RooBinIntegrator, INT_BINS), ~2e-8 off; Combine uses it too.
"""

import ctypes
import functools
import os

from ROOT import RooFit, RooMsgService, TFile

from .bwz import (BERN_INIT, BERN_RANGE, BERN_STEP, add_var, bern_products,
                  window_u)

FEWZ_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "fewz_spline.root")
SPLINE = "fewz_spline"
MREF = 125.0  # the spline is 1 here
MAX_ORDER = 4

INT_METHOD = "RooBinIntegrator"
INT_BINS = 4000  # 0.01 GeV over 110-150

NPAR = {f"fewzbern{n}": n for n in range(1, MAX_ORDER + 1)}
FAMILIES = {"fewzbern": list(NPAR)}


@functools.lru_cache(maxsize=None)
def spline_expr(lo, hi, m="@0"):
    """The FEWZ spline over [lo, hi] as a formula string"""
    f = TFile.Open(FEWZ_FILE)
    if not f or f.IsZombie():
        raise RuntimeError(f"cannot open {FEWZ_FILE}")
    sp = f.Get(SPLINE)
    if not sp:
        raise RuntimeError(f"{FEWZ_FILE} has no {SPLINE}")
    expr = spline_to_expr(sp, lo, hi, m)
    f.Close()
    return expr


def spline_to_expr(sp, lo, hi, m="@0"):
    """A TSpline3 over [lo, hi] as a formula string in `m`, 1 at MREF: one
    cubic per knot interval"""
    if not sp.GetXmin() <= lo < hi <= sp.GetXmax():
        raise RuntimeError(f"fit window {lo}-{hi} GeV is outside the "
                           f"spline {sp.GetName()} ({sp.GetXmin()}-"
                           f"{sp.GetXmax()} GeV)")
    norm = sp.Eval(MREF)
    pieces = []
    for i in range(sp.GetNp() - 1):
        x0, y, b, c, d = (ctypes.c_double() for _ in range(5))
        sp.GetCoeff(i, x0, y, b, c, d)
        x1, y1 = ctypes.c_double(), ctypes.c_double()
        sp.GetKnot(i + 1, x1, y1)
        if x1.value > lo and x0.value < hi:
            pieces.append((x0.value, x1.value,
                           *(v.value / norm for v in (y, b, c, d))))

    terms = []
    for k, (x0, x1, y, b, c, d) in enumerate(pieces):
        cond = []
        if k > 0:
            cond.append(f"({m}>={x0!r})")
        if k < len(pieces) - 1:
            cond.append(f"({m}<{x1!r})")
        dx = f"({m}-{x0!r})"
        poly = f"({y!r}+{dx}*({b!r}+{dx}*({c!r}+{dx}*{d!r})))"
        terms.append("*".join(cond + [poly]))
    return "(" + "+".join(terms) + ")"


def precise_integration(pdf):
    """Attach the fixed integrator; it is stored in workspaces with the pdf."""
    cfg = pdf.specialIntegratorConfig(True)
    cfg.method1D().setLabel(INT_METHOD)
    cfg.getConfigSection(INT_METHOD).setRealValue("numBins", INT_BINS)
    return pdf


_QUIET = False


def quiet_bin_integrator():
    """Hide RooFit's Integration warnings, keep the errors: RooBinIntegrator
    warns at every integral it builds. Call once per process."""
    global _QUIET
    if _QUIET:
        return
    ms = RooMsgService.instance()
    for i in range(ms.numStreams()):
        st = ms.getStream(i)
        if st.minLevel <= RooFit.WARNING:
            st.removeTopic(RooFit.Integration)
    ms.addStream(RooFit.ERROR, RooFit.Topic(RooFit.Integration))
    _QUIET = True


def create_pdfs(x, tag):
    """(pdfs, params) of every member in x"""
    lo, hi = x.getMin(), x.getMax()
    core = spline_expr(lo, hi)
    params = {}
    bern = [add_var(params, tag, f"fewzbern_c{k}", BERN_INIT, BERN_RANGE,
                    BERN_STEP) for k in range(1, MAX_ORDER + 1)]
    pdfs = bern_products(tag, "fewzbern", core, [x], bern, window_u(x))
    for pdf in pdfs.values():
        precise_integration(pdf)
    return pdfs, params
