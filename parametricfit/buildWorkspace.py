"""
buildWorkspace.py -- from the fit JSONs to the Combine workspace, in one go.

    python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --wsdir WS_Run3

Step 2 of the chain (README), inside the Combine container, after sigFit.py
and bkgFit.py have run in conda:

  1. fitlib/makeWorkspaces.py for each bin
  2. fitlib/bwsHrare.py for each bin: <wsdir>/datacard_<tag>.txt and
     <wsdir>/workspace_<tag>_workspace.root
  3. combineCards.py over the bins (more than one bin only):
     <wsdir>/datacard_<name>.txt
  4. text2workspace.py: <wsdir>/<name>.root

then writes the yields of every bin to <wsdir>/Yields_<name>.json, prints them,
and prints the combine commands for the expected limit and significance.

<name> is <category>_<bins>_<year>, e.g. ggHcat_bdt_Run3 for bdt0 bdt1 bdt2
(--name overrides); for one bin it is that bin's tag.

--members families builds a second set, for biasStudy.py --mode single:
the multipdf holds every family's F-test pick in that bin (each passing
the goodness of fit), and every file name gets _families
(Bkg_<tag>_families_workspace.root, datacard_<tag>_families.txt,
<name>_families.root); the envelope files are not touched. Each bin's
orders come from fitlib/bkg_orders.json (the bias study's selection,
recorded by python -m fitlib.bkgOrders --from-run <outdir>), a family it
does not list at its F-test pick. --order FAMILY=N (alias --bern-order)
fixes a family with several orders at N in every bin, over the file;
--ftest ignores the file, --orders-file points elsewhere. A bin where
that order did not converge, fails the goodness of fit or has no pick of
the family leaves the family out. Each bin's "orders :" line says where
every order came from.

--members core builds the Run 2 core-PDF (corePdfFit.py's
Bkg_<tag>_core_params.json) as *_core files. The bins share the core's
parameters and ONE index, pdfindex_<cat>_core_<year>, which the combined
card declares once (combineCards.py refuses a discrete nuisance shared
across bins).

Run from parametricfit/: the shapes paths in the cards are relative to
it, so run combine from here too.
"""

import argparse
import os
import re
import subprocess
import sys

from fitlib import bdtBins, bkgOrders, config
from fitlib import makeWorkspaces as mws
from fitlib import pdfDefinitions as pdefs
from fitlib.backgroundModel import corePdf

HERE = os.path.dirname(os.path.abspath(__file__))

MH = "125"
# discrete profiling, as in biasStudy.py and the Combine documentation
COMBINE_OPTS = [
    "--cminDefaultMinimizerStrategy", "0",
    "--X-rtd", "MINIMIZER_freezeDisassociatedParams",
    "--X-rtd", "MINIMIZER_multiMin_hideConstants",
    "--X-rtd", "MINIMIZER_multiMin_maskConstraints",
    "--X-rtd", "MINIMIZER_multiMin_maskChannels=2",
]


def in_container():
    return bool(os.environ.get("APPTAINER_CONTAINER")
                or os.environ.get("SINGULARITY_CONTAINER"))


def suffix(args):
    """'' for the envelope, '_families' or '_core' for --members"""
    return mws.MEMBERS_SUFFIX[args.members]


def chain_name(args):
    """ggHcat_bdt_Run3 for bdt0 bdt1 bdt2, ggHcat_incl_2024 for one bin
    (+ _families or _core with --members families or core)."""
    if args.name:
        return args.name + suffix(args)
    if len(args.bins) == 1:
        label = args.bins[0]
    elif all(re.fullmatch(r"bdt\d+", b) for b in args.bins):
        label = "bdt"
    else:
        label = "_".join(args.bins)
    return f"{args.category}_{label}_{args.year}{suffix(args)}"


def tags(args):
    return [f"{args.category}_{b}_{args.year}" for b in args.bins]


def rel(path):
    """path relative to parametricfit/, as the cards and combine see it"""
    return os.path.relpath(path, HERE)


def shown(path):
    """path relative to parametricfit/ if it is inside it, else as is"""
    r = os.path.relpath(path, HERE)
    return path if r.startswith("..") else r


def run(cmd, args, cwd=HERE, stdout=None):
    print(f"\n$ (cd {os.path.relpath(cwd, HERE)}) {' '.join(cmd)}", flush=True)
    if args.dry_run:
        return
    subprocess.run(cmd, cwd=cwd, stdout=stdout, check=True)


# ---------------------------------------------------------------------------
# steps
# ---------------------------------------------------------------------------

def cli_orders(args):
    """{family: order} of --order, for every bin of -b."""
    try:
        return mws.parse_orders(args.order)
    except ValueError as exc:
        raise SystemExit(str(exc))


def check_order(fam, n, what):
    """The member name of FAMILY at order n; stop, saying what gave it,
    unless the family has several orders and n is one of them."""
    try:
        mws.parse_orders([f"{fam}={n}"])
    except ValueError as exc:
        raise SystemExit(f"{what}: {str(exc).split(': ', 1)[1]}")
    return pdefs.family_member(fam, int(n))


def use_orders_file(args):
    """The orders file applies to --members families, unless --ftest."""
    return args.members == "families" and not args.ftest


def bin_orders(args, tag, cli):
    """{family: order} for one bin: the orders file's entry for the tag
    (fitlib/bkgOrders.py), with --order's (cli) on top. A family in
    neither keeps the bin's F-test pick."""
    filed = (bkgOrders.orders_for(tag, args.orders_file)
             if use_orders_file(args) else {})
    out = dict(filed)
    out.update(cli)
    path = os.path.join(args.wsdir, f"Bkg_{tag}_params.json")
    picks = (mws.read_json(path)["family_choice"] if os.path.isfile(path)
             else {})
    parts = []
    for fam in sorted(out):
        where = "command line" if fam in cli else shown(args.orders_file)
        nm = check_order(fam, out[fam], f"{where}: {tag}: {fam}={out[fam]}")
        if picks and fam not in picks:
            note = "; no F-test pick in this bin, left out"
        elif picks.get(fam, nm) != nm:
            note = f"; F-test pick {picks[fam]}"
        else:
            note = ""
        parts.append(f"{nm} ({'command line' if fam in cli else 'file'}"
                     f"{note})")
    print(f"orders   : {tag}: "
          + (", ".join(parts) if parts else "every family's F-test pick"))
    return out


def make_workspaces(args):
    cli = cli_orders(args) if args.members == "families" else {}
    if use_orders_file(args):
        print(f"orders   : {shown(args.orders_file)}"
              + ("" if os.path.isfile(args.orders_file)
                 else " (none yet: F-test picks)"))
    for b, tag in zip(args.bins, tags(args)):
        orders = (bin_orders(args, tag, cli) if args.members == "families"
                  else {})
        opt = (["--order"] + [f"{f}={n}" for f, n in orders.items()]
               if orders else [])
        run([sys.executable, "-m", "fitlib.makeWorkspaces", "-c", args.category,
             "-b", b, "-y", args.year, "--wsdir", args.wsdir,
             "--members", args.members] + opt, args)


def make_cards(args):
    ws, sfx = rel(args.wsdir), suffix(args)
    for b, tag in zip(args.bins, tags(args)):
        # --output goes into the shapes lines as given: relative to here
        run([sys.executable, "-m", "fitlib.bwsHrare",
             f"--whichCat={args.category}", f"--whichBIN={b}",
             f"--whichYear={args.year}",
             f"--inputFileSig={ws}/Signal_{tag}_workspace.root",
             f"--inputFileBKG={ws}/Bkg_{tag}{sfx}_workspace.root",
             f"--output={ws}/workspace_{tag}{sfx}_workspace.root",
             f"--datCardName={ws}/datacard_{tag}{sfx}.txt"]
            + ([f"--pdfIndex={corePdf.index_name(args.category, args.year)}"]
               if args.members == "core" else []), args)


def combine_cards(args):
    """combineCards.py prefixes each shapes path with its card's directory,
    so it runs next to the cards (bare file names, no prefix).

    The core-PDF's bins share ONE discrete index, which combineCards.py
    refuses ("Cannot currently correlate discrete nuisances across
    categories"). So for --members core it merges copies of the bin cards
    without their `<index> discrete` line, and the combined card declares
    the index once. text2workspace then finds the same RooCategory in every
    bin's workspace and merges it, as it does the core parameters."""
    card = os.path.join(args.wsdir, f"datacard_{chain_name(args)}.txt")
    cards = [f"datacard_{t}{suffix(args)}.txt" for t in tags(args)]
    shared = (corePdf.index_name(args.category, args.year)
              if args.members == "core" else None)
    inputs = cards
    if shared:
        inputs = [c.replace(".txt", "_nodiscrete.txt") for c in cards]
    cmd = ["combineCards.py"] + [f"{b}={c}" for b, c in zip(args.bins, inputs)]
    print(f"\n   > {rel(card)}")
    if args.dry_run:
        if shared:
            print(f"   (merging copies without '{shared} discrete', "
                  "declared once in the combined card)")
        run(cmd, args, cwd=args.wsdir)
        return
    if shared:
        for src, dst in zip(cards, inputs):
            with open(os.path.join(args.wsdir, src)) as fh:
                kept = [ln for ln in fh if ln.split() != [shared, "discrete"]]
            with open(os.path.join(args.wsdir, dst), "w") as fh:
                fh.writelines(kept)
    try:
        with open(card, "w") as fh:
            run(cmd, args, cwd=args.wsdir, stdout=fh)
    finally:
        if shared:
            for dst in inputs:
                os.remove(os.path.join(args.wsdir, dst))
    # guard: a doubled prefix if combineCards ever adds the card directory
    ws = rel(args.wsdir)
    with open(card) as fh:
        text = fh.read()
    fixed = text.replace(f"{ws}/{ws}/", f"{ws}/")
    if shared:
        fixed = fixed.rstrip("\n") + f"\n{shared} discrete\n"
    if fixed != text:
        with open(card, "w") as fh:
            fh.write(fixed)


def text2workspace(args):
    name, ws = chain_name(args), rel(args.wsdir)
    run(["text2workspace.py", "-m", MH, f"{ws}/datacard_{name}.txt",
         "-o", f"{ws}/{name}.root"], args)


# ---------------------------------------------------------------------------
# yields
# ---------------------------------------------------------------------------

def check_inputs(args):
    """Every bin's fit outputs were made with the BDT cut in force now
    (fitlib/bdtBins.py), before anything is built from them."""
    for b, tag in zip(args.bins, tags(args)):
        names = [f"Signal_{tag}_params.json", f"Bkg_{tag}_params.json"]
        if args.members == "core":
            names.append(f"Bkg_{tag}_core_params.json")
        for nm in names:
            path = os.path.join(args.wsdir, nm)
            if os.path.isfile(path):
                bdtBins.check_selection(mws.read_json(path)["provenance"],
                                        args.category, b, nm)
    print(f"BDT cuts : {bdtBins.SELMVA_SOURCE.get(args.category)}")


def write_yields(args):
    name = chain_name(args)
    out = {"name": name, "category": args.category, "year": args.year,
           "bins": {}}
    tot_sig, tot_bkg = {}, 0.0
    for b, tag in zip(args.bins, tags(args)):
        sj = os.path.join(args.wsdir, f"Signal_{tag}_params.json")
        bj = os.path.join(args.wsdir, f"Bkg_{tag}_core_params.json"
                          if args.members == "core" else
                          f"Bkg_{tag}_params.json")
        entry = {}
        if os.path.isfile(sj):
            srec = mws.read_json(sj)
            by_mode = srec["yields"]["by_mode"]
            out.setdefault("lumi_fb", sum(srec["provenance"]["lumi"].values()))
            entry["signal"] = {"by_mode": by_mode,
                               "total": sum(by_mode.values())}
            out["window"] = srec["yields"]["window"]
            for s, v in by_mode.items():
                tot_sig[s] = tot_sig.get(s, 0.0) + v
        if os.path.isfile(bj):
            brec = mws.read_json(bj)
            norm = brec["normalization"]
            entry["background"] = {
                # blinded: the sideband count extrapolated over the window
                # with the best envelope member
                "total": norm["value"],
                "sideband_count": norm["sideband_count"],
                "best": brec["best"],
                "envelope": brec.get("envelope", brec.get("members")),
                "envelope_spread": norm.get("envelope_spread"),
            }
            out["window"] = brec["provenance"]["window"]
            tot_bkg += norm["value"]
        entry["inputs"] = [os.path.basename(p) for p in (sj, bj)
                           if os.path.isfile(p)]
        out["bins"][b] = entry
    out["total"] = {"signal": {"by_mode": tot_sig,
                               "total": sum(tot_sig.values())},
                    "background": tot_bkg}

    print_yields(out)
    path = os.path.join(args.wsdir, f"Yields_{name}.json")
    if args.dry_run:
        print(f"\n(dry run, {path} not written)")
        return
    config.write_json(path, out)
    print(f"\nwrote {path}")


def print_yields(out):
    w = out.get("window", ["?", "?"])
    modes = list(out["total"]["signal"]["by_mode"])
    head = ["bin"] + modes + ["signal", "background"]
    rows = []
    for b, e in list(out["bins"].items()) + [("total", None)]:
        if e is None:
            s, bkg = out["total"]["signal"], out["total"]["background"]
        else:
            s, bkg = e.get("signal", {}), e.get("background", {}).get("total")
        by = s.get("by_mode", {})
        rows.append([b] + ["%.2f" % by[m] if m in by else "-" for m in modes]
                    + ["%.2f" % s["total"] if "total" in s else "-",
                       "%.0f" % bkg if bkg else "-"])
    widths = [max(len(r[i]) for r in rows + [head]) for i in range(len(head))]
    print(f"\n=== {out['name']}: yields over {w[0]}-{w[1]} GeV, "
          f"{out.get('lumi_fb', 0):.2f} fb^-1 ===")
    for r in [head] + rows:
        print("  " + "  ".join(c.rjust(n) for c, n in zip(r, widths)))


def print_next(args):
    name, ws = chain_name(args), rel(args.wsdir)
    opts = " ".join(COMBINE_OPTS)
    if args.members == "core":
        print(f"\nnext, from parametricfit/ (blinded, -t -1; the core-PDF "
              f"bins share {corePdf.index_name(args.category, args.year)}):\n"
              f"  combine -M Significance -m {MH} -t -1 --expectSignal 1 "
              f"-d {ws}/{name}.root -n _{name}_sig {opts}\n"
              f"  python -u biasStudy.py --mode core -c {args.category} "
              f"-b {' '.join(args.bins)} -y {args.year} --carddir {ws} "
              f"--ntoys 2000 -j 10   (needs --members families too)")
        return
    if args.members != "envelope":
        print(f"\nnext, from parametricfit/ (single-function bias study):\n"
              f"  python -u biasStudy.py --mode single -c {args.category} "
              f"-b {' '.join(args.bins)} -y {args.year} --carddir {ws} "
              f"--ntoys 2000 -j 10")
        return
    print(f"\nnext, from parametricfit/ (blinded, -t -1):\n"
          f"  combine -M AsymptoticLimits -m {MH} -t -1 --run expected "
          f"--rMin 0 -d {ws}/{name}.root -n _{name} {opts}\n"
          f"  combine -M Significance -m {MH} -t -1 --expectSignal 1 "
          f"-d {ws}/{name}.root -n _{name}_sig {opts}\n"
          f"  python -u biasStudy.py -c {args.category} "
          f"-b {' '.join(args.bins)} -y {args.year} --carddir {ws} "
          f"--ntoys 1000 -j 10")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat")
    ap.add_argument("-b", "--bins", nargs="+", default=["incl"])
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--wsdir", default=None,
                    help="fit JSONs and workspaces (default WS_<year>)")
    ap.add_argument("--name", default=None,
                    help="name of the combined card and workspace "
                         "(default <category>_<bins>_<year>)")
    ap.add_argument("--members", choices=("envelope", "families", "core"),
                    default="envelope",
                    help="multipdf members: the envelope (default); every "
                         "family's F-test pick, as *_families files for "
                         "biasStudy.py --mode single; or the core-PDF of "
                         "corePdfFit.py, as *_core files, the bins sharing "
                         "the core and its index")
    ap.add_argument("--order", "--bern-order", dest="order", nargs="+",
                    default=[], metavar="FAMILY=N",
                    help="with --members families: the order of a family "
                         "in every bin, e.g. fewzbern=4 exponential=3 "
                         "power=3 (any family with several orders; "
                         "default: each bin's own F-test pick)")
    ap.add_argument("--orders-file", default=bkgOrders.ORDERS_FILE,
                    help="with --members families: each bin's selected "
                         "orders (default fitlib/bkg_orders.json, written "
                         "by python -m fitlib.bkgOrders --from-run); a "
                         "family it does not list keeps the bin's F-test "
                         "pick, --order overrides it")
    ap.add_argument("--ftest", action="store_true",
                    help="with --members families: ignore the orders file, "
                         "every family at its F-test pick (then --order)")
    ap.add_argument("--dry-run", action="store_true",
                    help="print the commands, run nothing")
    args = ap.parse_args()
    args.orders_file = os.path.abspath(args.orders_file)
    if args.order and args.members != "families":
        ap.error("--order needs --members families")

    args.wsdir = os.path.abspath(os.path.join(
        HERE, args.wsdir or config.default_wsdir(args.year)))
    if not in_container() and not args.dry_run:
        raise SystemExit(
            "run this inside the Combine container (leave conda first):\n"
            "  singularity shell --cleanenv -B /work -B /ceph --nv "
            "/work/submit/jaeyserm/software/docker/"
            "combine-standalone_v9.2.1.sif")

    check_inputs(args)
    make_workspaces(args)
    make_cards(args)
    if len(args.bins) > 1:
        combine_cards(args)
    text2workspace(args)
    write_yields(args)
    print_next(args)


if __name__ == "__main__":
    main()
