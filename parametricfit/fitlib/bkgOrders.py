"""
bkgOrders.py -- the background-function orders selected for each bin, and
the helper that records them from a bias-study run.

fitlib/bkg_orders.json, tracked in git, one entry per tag
(<cat>_<bin>_<year>):

    "ggHcat_bdt1_Run3": {
        "order":    {"exponential": 3, "fewzbern": 3, "power": 3, ...},
        "chosen":   "exp3",             # the bias study's choice, or null
        "evidence": "BIAS_bdt1_exp3",   # the run behind the selection
        "carddir":  "WS_Run3_5bins_bdt1exp3",   # the cards it ran on
        "note":     "...",              # optional
        "updated":  "2026-12-02"
    }

"order" lists every family with more than one order that the run had, so
the selection does not move if a later bkgFit.py changes an F-test pick.
buildWorkspace.py --members families builds each bin with its entry's
orders (a family the entry does not list keeps the bin's F-test pick);
--order on its command line overrides the file for that family, and
--ftest ignores the file. "chosen" is a record of the decision: nothing
builds the limit cards from it yet.

No ROOT here, so this runs anywhere (submit node, conda, the container):

    python -m fitlib.bkgOrders                       # the table
    python -m fitlib.bkgOrders --from-run BIAS_bdt1_exp3 --chosen report
    python -m fitlib.bkgOrders --from-run BIAS_bdt3_order3 --chosen fewzbern3 \\
        --note "passes at 300 toys; 1000-toy check pending"

--from-run reads, for each bin the run has (or each of -b), the functions
of its --mode single study (<run>/<tag>_single/meta.json) and the bin's
F-test families from the cards the run used (Bkg_<tag>_params.json next
to meta.json's card), and writes that bin's entry. --chosen NAME sets the
choice, --chosen report takes the one the run's report made (null if no
function passed); without --chosen the entry's choice is null. Commit the
file with the decision.
"""

import argparse
import datetime
import glob
import json
import os

ORDERS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "bkg_orders.json")


def read(path=ORDERS_FILE):
    """{tag: entry} of the orders file, {} if there is none."""
    if not os.path.isfile(path):
        return {}
    with open(path) as fh:
        return json.load(fh)


def write(entries, path=ORDERS_FILE):
    """Write the whole file (sorted, so git diffs stay small)."""
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(entries, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


def orders_for(tag, path=ORDERS_FILE):
    """{family: order} of the tag's entry, {} if the file has none."""
    entry = read(path).get(tag) or {}
    return {fam: int(n) for fam, n in (entry.get("order") or {}).items()}


def split_member(name):
    """exp3 -> ("exp", 3); bwzgamma -> ("bwzgamma", None)"""
    stem = name.rstrip("0123456789")
    return stem, (int(name[len(stem):]) if stem != name else None)


def short_name(pdf_name, tag):
    """exp3_ggHcat_bdt1_Run3 -> exp3, as biasStudy.short_name"""
    return pdf_name.replace(f"_{tag}", "").replace(tag, "")


def read_json(path):
    with open(path) as fh:
        return json.load(fh)


def run_tags(run, bins=None):
    """[(tag, meta)] of the --mode single studies in a bias-study outdir"""
    out = []
    for path in sorted(glob.glob(os.path.join(run, "*_single", "meta.json"))):
        meta = read_json(path)
        tag = meta.get("tag") or os.path.basename(
            os.path.dirname(path))[:-len("_single")]
        if bins and not any(f"_{b}_" in f"_{tag}_" for b in bins):
            continue
        out.append((tag, meta))
    return out


def report_choice(run, tag):
    """(chosen, its max |Bias|, the matrix file) from the run's report;
    (None, None, None) if it has not run."""
    found = sorted(glob.glob(os.path.join(run, f"{tag}_single",
                                          f"bias_{tag}_*_matrix.json")))
    if not found:
        return None, None, None
    path = next((p for p in found if p.endswith("_r1p00_matrix.json")),
                found[0])
    m = read_json(path)
    chosen = m.get("chosen")
    worst = ((m.get("functions") or {}).get(chosen) or {}).get(
        "max_abs_bias") if chosen else None
    return chosen, worst, path


def entry_from_run(run, tag, meta):
    """The tag's entry (without the choice) from a --mode single run"""
    if meta.get("mode", "single") != "single":
        raise SystemExit(f"{run}: {tag} is not a --mode single study")
    names = [short_name(n, tag) for n in meta["envelope"]]
    carddir = os.path.dirname(meta["card"])
    bkg = os.path.join(carddir, f"Bkg_{tag}_params.json")
    if not os.path.isfile(bkg):
        raise SystemExit(f"{run}: no {bkg} (the cards the run used) to tell "
                         "the families of its functions")
    # family of each member, by the stem of the bin's F-test picks
    fam_of_stem = {split_member(pick)[0]: fam
                   for fam, pick in read_json(bkg)["family_choice"].items()}
    order = {}
    for nm in names:
        stem, n = split_member(nm)
        if n is None:
            continue                    # one member only (bwzgamma, ...)
        fam = fam_of_stem.get(stem)
        if fam is None:
            print(f"  !! {tag}: {nm} is not of a family with an F-test pick "
                  f"in {bkg}; not recorded")
            continue
        order[fam] = n
    return names, {"order": order, "evidence": os.path.basename(
        os.path.normpath(run)), "carddir": os.path.basename(carddir)}


def describe(entry):
    order = ", ".join(f"{f}={n}" for f, n in sorted(
        (entry.get("order") or {}).items()))
    return order or "-"


def print_table(entries):
    if not entries:
        print("no entries: every bin builds with its F-test picks")
        return
    rows = [("tag", "orders", "chosen", "evidence", "updated")]
    for tag in sorted(entries):
        e = entries[tag]
        rows.append((tag, describe(e), e.get("chosen") or "-",
                     e.get("evidence") or "-", e.get("updated") or "-"))
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    for r in rows:
        print("  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip())
    notes = [(t, entries[t]["note"]) for t in sorted(entries)
             if entries[t].get("note")]
    for tag, note in notes:
        print(f"  {tag}: {note}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--file", default=ORDERS_FILE,
                    help="the orders file (default fitlib/bkg_orders.json)")
    ap.add_argument("--from-run", metavar="OUTDIR", default=None,
                    help="record the orders of this biasStudy.py / "
                         "submitBias.py --outdir")
    ap.add_argument("-b", "--bins", nargs="+", default=None,
                    help="with --from-run: only these bins of the run")
    ap.add_argument("--chosen", default=None, metavar="NAME|report|none",
                    help="with --from-run: the chosen function, 'report' "
                         "for the run's own choice, 'none' (the default)")
    ap.add_argument("--note", default=None,
                    help="with --from-run: a note kept with the entry")
    ap.add_argument("--dry-run", action="store_true",
                    help="with --from-run: print the entries, write nothing")
    args = ap.parse_args()

    entries = read(args.file)
    if not args.from_run:
        if args.bins or args.chosen or args.note:
            ap.error("-b, --chosen and --note need --from-run")
        print_table(entries)
        return

    found = run_tags(args.from_run, args.bins)
    if not found:
        raise SystemExit(f"{args.from_run}: no --mode single study"
                         + (f" for {' '.join(args.bins)}" if args.bins
                            else ""))
    named = args.chosen not in (None, "report", "none")
    if named and len(found) > 1:
        ap.error(f"--chosen {args.chosen} names one function: pick the bin "
                 f"with -b ({', '.join(t for t, _ in found)})")
    today = datetime.date.today().isoformat()
    for tag, meta in found:
        names, entry = entry_from_run(args.from_run, tag, meta)
        if args.chosen == "report":
            chosen, worst, path = report_choice(args.from_run, tag)
            if path is None:
                raise SystemExit(f"{args.from_run}: {tag} has no report yet "
                                 "(bias_*_matrix.json); run it, or name the "
                                 "function with --chosen")
            entry["chosen"] = chosen
            if chosen and worst is not None:
                entry["chosen_max_abs_bias"] = round(worst, 3)
        elif named:
            if args.chosen not in names:
                raise SystemExit(f"--chosen {args.chosen}: not a function of "
                                 f"{tag} in {args.from_run} "
                                 f"({', '.join(names)})")
            entry["chosen"] = args.chosen
        else:
            entry["chosen"] = None
        old = entries.get(tag)
        if args.note:
            entry["note"] = args.note
        elif old and old.get("note") and old.get("evidence") == \
                entry["evidence"]:
            entry["note"] = old["note"]     # same run: keep its note
        entry["updated"] = today
        print(f"{tag}: {describe(entry)}; chosen {entry['chosen'] or '-'}  "
              f"(from {entry['evidence']}, cards {entry['carddir']})")
        if old:
            print(f"  was: {describe(old)}; chosen {old.get('chosen') or '-'}"
                  f"  (from {old.get('evidence') or '-'})")
        entries[tag] = entry
    if args.dry_run:
        print(f"\n(dry run, {args.file} not written)")
        return
    write(entries, args.file)
    print(f"\nwrote {args.file}: commit it with the decision")


if __name__ == "__main__":
    main()
