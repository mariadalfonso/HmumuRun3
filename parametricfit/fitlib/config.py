"""Settings shared by the chain: fit window, binning, production modes,
luminosity, and the JSON outputs.

BINS_PER_GEV is read at call time, so a script can override it.
"""

import json
import os
import subprocess
from datetime import datetime, timezone

from . import bdtBins

XLOW, XHIGH = 110.0, 150.0
BINS_PER_GEV = 10  # closure: 0.1-0.5 GeV unbiased on sigma, 1 GeV +2%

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
    """fb^-1 of the signal MC's years, or of the data's with full_year.
    prepareFits is imported lazily: --selftest does not need it."""
    from .prepareFits import (get_lumi as _get_lumi, SIGNAL_YEAR_GROUPS,
                              DATA_YEAR_GROUPS)
    return _get_lumi(year, DATA_YEAR_GROUPS if full_year
                     else SIGNAL_YEAR_GROUPS)


def default_wsdir(year):
    """Default --wsdir of every step"""
    return f"WS_{str(year).lstrip('_')}"


def git_commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return "unknown"


def read_json(path, missing=None):
    """The JSON at path; `missing`: stop with this hint if it is absent"""
    if missing and not os.path.isfile(path):
        raise SystemExit(f"missing {path}; {missing}")
    with open(path) as fh:
        return json.load(fh)


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)


def provenance(category, binMVA, year, **extra):
    """The provenance block of a fit JSON"""
    return {"written_utc": datetime.now(timezone.utc)
                           .isoformat(timespec="seconds"),
            "git_commit": git_commit(),
            "category": category, "bin": binMVA, "year": year,
            **bdtBins.selection_record(category, binMVA), **extra}
