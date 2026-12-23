"""The BDT-bin cuts (SELMVA), and the check that a fit was made with them.

A category's cuts come from fitlib/bdt_bins.json (optimizeBins.py --apply;
commit it) if listed there, else from SELMVA_DEFAULT. Every fit records its
cut, and check_selection() stops on a different one.
"""

import json
import os

BINS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "bdt_bins.json")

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
    if not os.path.isfile(path):
        return {}
    with open(path) as fh:
        return json.load(fh)


def _load():
    selmva = {c: dict(v) for c, v in SELMVA_DEFAULT.items()}
    source = {c: "SELMVA_DEFAULT (fitlib/bdtBins.py)" for c in selmva}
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
