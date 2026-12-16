"""
config.py -- settings shared by every script of the chain: the fit window,
its binning, the production modes per category, the luminosity lookup and
the git commit recorded in the outputs.

BINS_PER_GEV is read at call time, so sigFit.py --bins-per-gev (or a study)
can override it by assigning config.BINS_PER_GEV.
"""

import json
import os
import subprocess
from datetime import datetime, timezone

from . import bdtBins

XLOW, XHIGH = 110.0, 150.0
BINS_PER_GEV = 10         # 0.1 GeV bins, as analysis/FITS/SIGfits.py. Closure
                          # scan: 0.1-0.5 GeV unbiased on sigma, 1 GeV +2%.

MC_LIST = {
    "ggHcat":  ["ggH", "qqH", "VH", "ttH"],
    "VBFcat":  ["ggH", "qqH", "VH", "ttH"],
    "Zinvcat": ["qqH", "VH", "ttH"],
    "VLcat":   ["VH", "ttH"],
    "VHcat":   ["VH", "ttH"],
    "TTLcat":  ["VH", "ttH"],
    "TTHcat":  ["VH", "ttH"],
}


def get_lumi(year, full_year=False):
    """Integrated luminosity (fb^-1) for a year.

    By default that of the signal MC (Run3 -> 2022-2024); full_year=True
    that of the data (Run3 -> 2022-2026). prepareFits is imported lazily,
    so --selftest does not need it.
    """
    from .prepareFits import (get_lumi as _get_lumi, SIGNAL_YEAR_GROUPS,
                              DATA_YEAR_GROUPS)
    return _get_lumi(year, DATA_YEAR_GROUPS if full_year
                     else SIGNAL_YEAR_GROUPS)


def default_wsdir(year):
    """WS_<year>: where every step of the chain reads and writes for a year
    when --wsdir is not given, e.g. WS_Run3, WS_2024."""
    return f"WS_{str(year).lstrip('_')}"


def git_commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return "unknown"


def read_json(path, missing=None):
    """The JSON at path; with `missing`, stop with that hint if it is absent."""
    if missing and not os.path.isfile(path):
        raise SystemExit(f"missing {path}; {missing}")
    with open(path) as fh:
        return json.load(fh)


def write_json(path, obj):
    """Write obj as sorted, indented JSON."""
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)


def provenance(category, binMVA, year, **extra):
    """The provenance block of a fit JSON: when, which commit, the bin and
    its BDT cut (bdtBins.selection_record), then `extra`."""
    return {"written_utc": datetime.now(timezone.utc)
                           .isoformat(timespec="seconds"),
            "git_commit": git_commit(),
            "category": category, "bin": binMVA, "year": year,
            **bdtBins.selection_record(category, binMVA), **extra}
