"""Settings shared by the chain: fit window, binning, production modes,
luminosity, BDT-bin cuts, and the JSON outputs.

BINS_PER_GEV is read at call time, so a script can override it.
"""

import json
import os
import subprocess
from datetime import datetime, timezone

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


# ---- the BDT-bin cuts

BINS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "bdt_bins.json")

# BDT-bin cuts of the categories not in BINS_FILE (optimizeBins.py --apply).
# VLcat: 1 W->e; 2 Z->ee; 3 W->mu; 4 Z->mumu
SELMVA_DEFAULT = {
    "ggHcat":  {"bdt2":"discrMVA>=0.78", "bdt1":"discrMVA>=0.5 && discrMVA<0.78",
                "bdt0":"discrMVA<0.5",   "incl":"true", "":"true"},
    "VBFcat":  {"bdt3":"discrMVA>=0.96", "bdt2":"discrMVA>=0.90 && discrMVA<0.96",
                "bdt1":"discrMVA>=0.72 && discrMVA<0.90",
                "bdt0":"discrMVA<0.72",  "incl":"true", "":"true"},
    "VLcat":   {"bdt3":"discrMVA>=0.80", "bdt2":"discrMVA>=0.68 && discrMVA<0.80",
                "bdt1":"discrMVA>=0.34 && discrMVA<0.68",
                "bdt0":"discrMVA<0.34",  "incl":"true", "":"true"},
    "Zinvcat": {"bdt2":"discrMVA>=0.98", "bdt1":"discrMVA>=0.72 && discrMVA<0.98",
                "bdt0":"discrMVA<0.72",  "incl":"true", "":"true"},
    "VHcat":   {"bdt2":"discrMVA>=0.90", "bdt1":"discrMVA>=0.50 && discrMVA<0.90",
                "bdt0":"discrMVA<0.50",  "incl":"true", "":"true"},
    "TTHcat":  {"bdt2":"discrMVA>=0.94", "bdt1":"discrMVA>=0.78 && discrMVA<0.94",
                "bdt0":"discrMVA<0.78",  "incl":"true", "":"true"},
    # TODO: not synced. analysis/FITS has bdt2 >= 0.58 and an empty bdt1
    # (>= 0.58 && < 0.36); two bins until that is fixed.
    "TTLcat":  {"bdt1":"discrMVA>=0.54", "bdt0":"discrMVA<0.54",
                "incl":"true", "":"true"},
}
INCLUSIVE = {"incl": "true", "": "true"}


def read_bins_file(path=BINS_FILE):
    """{category: entry}, {} without the file"""
    return read_json(path) if os.path.isfile(path) else {}


def _load():
    selmva = {c: dict(v) for c, v in SELMVA_DEFAULT.items()}
    source = {c: "SELMVA_DEFAULT (fitlib/config.py)" for c in selmva}
    for cat, entry in read_bins_file().items():
        selmva[cat] = {**entry["bins"], **INCLUSIVE}
        source[cat] = (f"fitlib/bdt_bins.json ({len(entry['bins'])} bins, "
                       f"applied {entry.get('applied_utc', '?')})")
    return selmva, source


SELMVA, SELMVA_SOURCE = _load()


def get_selection(category, binMVA):
    """The RDataFrame filter of a (category, BDT bin)"""
    if category not in SELMVA:
        raise ValueError(f"Unknown category {category}")
    cuts = SELMVA[category]
    if binMVA not in cuts:
        raise ValueError(f"Unknown BDT bin '{binMVA}' for category {category} "
                         f"(have: {sorted(cuts)}; source "
                         f"{SELMVA_SOURCE[category]})")
    return cuts[binMVA]


def selection_record(category, binMVA):
    return {"selection": get_selection(category, binMVA or ""),
            "selection_source": SELMVA_SOURCE.get(category)}


def check_selection(prov, category, binMVA, what):
    """Stop if `what` was made with another cut than the one in force."""
    cur = get_selection(category, binMVA or "")
    rec = prov.get("selection")
    if rec != cur:
        raise SystemExit(
            f"{what} was made with the cut {rec!r}, but {category} "
            f"{binMVA} is now {cur!r} ({SELMVA_SOURCE.get(category)}).\n"
            "Rerun the chain for the new cuts (in a new --wsdir), or restore "
            "the cuts it was made with.")


def provenance(category, binMVA, year, **extra):
    """The provenance block of a fit JSON"""
    return {"written_utc": datetime.now(timezone.utc)
                           .isoformat(timespec="seconds"),
            "git_commit": git_commit(),
            "category": category, "bin": binMVA, "year": year,
            **selection_record(category, binMVA), **extra}
