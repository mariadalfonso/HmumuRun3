"""
fewz.py -- the FEWZ x Bernstein family of the Run 2 H->mumu analysis note.

    FEWZ x Bern_n(m) = FEWZ-spline(m) * Bern_n(m)                      (5.5)

The FEWZ Drell-Yan prediction (NNLO QCD, NLO EW) in bins of m_mumu,
interpolated by a cubic spline, times a Bernstein polynomial that absorbs
the non-Z/gamma* backgrounds and the detector effects (Run 2 note, Sec.
5.3.1). The spline is fixed; only the Bernstein coefficients float.

The spline is the TSpline3 `fewz_spline` in fewz_spline.root next to this
file, copied unchanged from flashggFinalFit (LPC-HH),
Background/DYshapes/fewz_spline.root, commit f7924bd: 280 knots, 0.25 GeV
apart, over 95-165 GeV. The file also holds `fewz_spline_smear`, which
flashgg uses; we take the unsmeared one, as the note leaves the detector
effects to the Bernstein. Within 110-150 GeV the two differ by < 1%.

The spline is written out as a piecewise cubic formula from its own
coefficients (exact to rounding), so the PDF is a plain RooGenericPdf: the
same code in conda, in the Combine container and in Combine, and the
workspace does not need this file.

    family    members                      free parameters
    fewzbern  fewzbern1 ... fewzbern4      Bernstein c1..cn    (n)

Bern_n is the same Bernstein as bwz.py: on the fit window mapped onto
[0, 1], first coefficient fixed to 1, the others c_k = p_k^2 (never
negative; bwz.BERN_RANGE).

The normalisation is numeric and must be accurate AND smooth in the
coefficients. RooFit's default (Romberg, 20 steps) is ~8e-4 off this
161-piece formula, by an amount that varies with the coefficients, which
biases fits of ~1e6 events; adaptive Gauss-Kronrod jumps where its
subdivision changes, and Minuit then fails to converge. So every FEWZ pdf
uses the midpoint rule on INT_BINS bins (RooBinIntegrator): exactly linear
in the c_k, and ~2e-8 off. The setting is stored with the pdf, so Combine
uses it too.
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
MREF = 125.0                # the spline is divided by its value here
MAX_ORDER = 4               # fewzbern1-4

# the normalisation integral: see the docstring
INT_METHOD = "RooBinIntegrator"   # fixed midpoint rule: no adaptive jumps
INT_BINS = 4000             # 0.01 GeV over 110-150: ~2e-8 off, ~2 ms each

NPAR = {f"fewzbern{n}": n for n in range(1, MAX_ORDER + 1)}
FAMILIES = {"fewzbern": list(NPAR)}


@functools.lru_cache(maxsize=None)
def spline_expr(lo, hi, m="@0"):
    """The FEWZ spline over [lo, hi] as a formula string in `m`, 1 at MREF
    (spline_to_expr on fewz_spline)."""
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
    """Any TSpline3 over [lo, hi] as a formula string in `m`, 1 at MREF.

    One cubic per knot interval that overlaps the window,
    y + b*dx + c*dx^2 + d*dx^3 with dx = m - x_knot (TSpline3::GetCoeff);
    the first and last pieces carry on past the window edges.
    """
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
    """Give `pdf` its own numeric integrator (INT_METHOD on INT_BINS
    bins), kept with it when it is written to a workspace."""
    cfg = pdf.specialIntegratorConfig(True)
    cfg.method1D().setLabel(INT_METHOD)
    cfg.getConfigSection(INT_METHOD).setRealValue("numBins", INT_BINS)
    return pdf


_QUIET = False


def quiet_bin_integrator():
    """Hide RooFit's Integration WARNINGs, keep its Integration ERRORs.

    RooBinIntegrator warns ("substituting default binning of INT_BINS
    bins") at every integral it builds: expected, but it floods the log.
    The message has no object to filter on, so the topic is removed from
    the streams that print WARNING and a new stream prints it from ERROR
    up. Only the printing changes. Call once per process, from a script.
    """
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
    """Every fewzbern candidate in x. Returns (pdfs, params), keyed like
    PDFDefinitions.create_bkg_pdfs."""
    lo, hi = x.getMin(), x.getMax()
    core = spline_expr(lo, hi)
    params = {}
    bern = [add_var(params, tag, f"fewzbern_c{k}", BERN_INIT, BERN_RANGE,
                    BERN_STEP) for k in range(1, MAX_ORDER + 1)]
    pdfs = bern_products(x, tag, "fewzbern", core, [x], bern, window_u(x))
    for pdf in pdfs.values():
        precise_integration(pdf)
    return pdfs, params
