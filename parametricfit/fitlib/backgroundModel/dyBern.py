"""A Drell-Yan prediction x Bernstein, core(m) * Bern_n(m):

    fewzbern<n>      FEWZ, fitlib/fewz_smooth.csv        (Run 2 note, eq. 5.5)
    dyturbo_bern<n>  DYTurbo, fitlib/dyturbo_smooth.csv

The cores are written as formulas by dyCore.csv_expr; Bern_n is bwz.py's. The
FEWZ CSV replaced flashggFinalFit's fewz_spline.root (see dyCoreCompare.py),
whose ~0.3% noise no Bernstein can absorb.
"""

from . import dyCore
from .bwz import (BERN_INIT, BERN_RANGE, BERN_STEP, add_var, bern_products,
                  window_u)

CORES = {"fewzbern": "fewz_smooth.csv", "dyturbo_bern": dyCore.CORE_CSV}
MAX_ORDER = 4

FAMILIES = {fam: [f"{fam}{n}" for n in range(1, MAX_ORDER + 1)]
            for fam in CORES}
NPAR = {name: n for names in FAMILIES.values()
        for n, name in enumerate(names, 1)}


def create_pdfs(x, tag):
    """(pdfs, params) of every member in x"""
    lo, hi = x.getMin(), x.getMax()
    pdfs, params = {}, {}
    for fam, csv_name in CORES.items():
        bern = [add_var(params, tag, f"{fam}_c{k}", BERN_INIT, BERN_RANGE,
                        BERN_STEP) for k in range(1, MAX_ORDER + 1)]
        pdfs.update(bern_products(tag, fam, dyCore.csv_expr(csv_name, lo, hi),
                                  [x], bern, window_u(x)))
    return pdfs, params
