"""
makeWorkspaces.py -- one bin's Combine inputs, from the fit JSONs: the
models, then the datacard.

Runs inside the Combine container: rebuilds the PDFs from the numbers
sigFit.py and bkgFit.py wrote (and the data from bkgFit.py's TH1D) with
the container's classes, and writes, with tag = "<cat>_<bin>_<year>":

    Signal_<tag>_workspace.root   crystal_ball_<tag>_<mode>  (+ _norm)
    Bkg_<tag>_workspace.root      multipdf_<tag>_bkg, pdfindex_<tag>,
                                  multipdf_<tag>_bkg_norm, datahist_<tag>
    datacard_<tag>.txt            the card (write_datacard), and
    workspace_<tag>_workspace.root   what it points to: all of the above

The last three get _families or _core with --members families or core.

--members families: every family's F-test pick (bkgFit.py's
family_choice), for biasStudy.py --mode single; --order (passed per bin by
buildWorkspace.py) replaces a family's pick by that order.
--members core: the core-PDF of corePdfFit.py (Bkg_<tag>_core_params.json),
its core parameters and index pdfindex_<cat>_core_<year> named for the
category so the bins share them.

Why the split: the container's ROOT (6.22) has no RooCrystalBall and may
not read RooFit objects of a newer ROOT, and before 6.28
Range("sbLow,sbHigh") normalises each sideband separately. Numbers and a
TH1D cross versions safely; nothing is refitted here. sigFit.py's
Signal_<tag>_workspace.root is OVERWRITTEN with the container-readable one.

Usage (inside the Combine container, from parametricfit/)
-----
    python -m fitlib.makeWorkspaces -c ggHcat -b incl -y 2024 --wsdir WS_2024
    python -m fitlib.makeWorkspaces -c ggHcat -b incl -y 2024 --only card
    python -m fitlib.makeWorkspaces -c ggHcat -b bdt0 -y Run3 --members families

buildWorkspace.py runs it for every bin; call it directly only to debug.
"""

import argparse
import os

import ROOT

from . import config
from . import pdfDefinitions as pdefs
from .backgroundModel import corePdf

ROOT.gROOT.SetBatch(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)


def read_json(path):
    return config.read_json(path, missing="run the conda fit step first")


# file-name suffix of each --members choice
MEMBERS_SUFFIX = {"envelope": "", "families": "_families", "core": "_core"}


def pin(var, value, const=True):
    """Set a parameter to its fitted value. setVal clamps silently to the
    range, so if a value sits outside the rebuilt bounds (they should
    match the fit's), widen the range rather than move the value."""
    lo, hi = var.getMin(), var.getMax()
    if not lo <= value <= hi:
        print(f"  note: {var.GetName()} = {value:.4g} outside "
              f"[{lo:g}, {hi:g}]; widening the range")
        var.setRange(min(lo, value), max(hi, value))
    var.setVal(value)
    var.setConstant(const)


def build_signal(category, tag, sigjson, wsfile):
    """One frozen DSCB per production mode, with the shape nuisances left
    floating for Combine -- the same content sigFit.py writes."""
    rec = read_json(sigjson)
    x = pdefs.observable(category, rec["provenance"]["fit_range"])
    w = ROOT.RooWorkspace("w", "workspace")
    keep = []
    for mode, r in sorted(rec["fits"].items()):
        if "parameters" not in r:
            print(f"  {mode}: {r.get('skipped', 'no fit')}, skipping")
            continue
        cfg = r.get("shape_model", {})
        pdf, bundle = pdefs.create_signal_pdf(
            x, f"{tag}_{mode}", scale_unc=cfg.get("scale_unc"),
            res_unc=cfg.get("res_unc"),
            correlated=cfg.get("correlated", True))
        for k, v in bundle["nom"].items():
            pin(v, r["parameters"][k]["value"])
        for v in bundle["nuis"].values():
            v.setVal(0.0)
            v.setConstant(False)
        norm = ROOT.RooRealVar(f"{pdf.GetName()}_norm",
                               f"{pdf.GetName()}_norm",
                               r["normalization"]["integral"])
        norm.setConstant(True)
        getattr(w, "import")(pdf, ROOT.RooFit.Silence())
        getattr(w, "import")(norm, ROOT.RooFit.Silence())
        keep.append((pdf, bundle, norm))
        print(f"  {pdf.GetName():<40} norm {norm.getVal():10.3f}  "
              f"({bundle['cfg']['pdf_class']})")
        if not r.get("fit_quality", {}).get("ok", True):
            print("    !! sigFit flagged this fit; check it before use")
    if not keep:
        raise SystemExit(f"no fitted signal modes in {sigjson}")
    w.writeToFile(wsfile)
    print(f"wrote {wsfile}")


def passes_gof(rec, name):
    """True if candidate `name` of a bkgFit.py JSON converged and passes
    its goodness of fit."""
    c = rec["candidates"].get(name)
    return c is not None and c["pvalue"] > rec["provenance"]["gof_threshold"]


def bkg_members(rec, members, orders=None, source=""):
    """The multipdf members, in pdfindex order. "envelope": bkgFit.py's
    envelope, best first (one function after bkgFit.py --single).
    "families": every family's pick, best first (family_picks). orders
    {family: N} replaces a family's pick by its order-N member; one that
    fails the goodness of fit in this bin (or did not converge) drops its
    family, as does a family with no pick here, both with a warning."""
    if members == "envelope":
        return list(rec["envelope"])
    env = list(rec["family_picks"])
    cand = rec["candidates"]
    gof = rec["provenance"]["gof_threshold"]
    choice = dict(rec["family_choice"])
    for fam, n in (orders or {}).items():
        if fam not in choice:
            print(f"  !! --order {fam}={n}: no F-test pick in "
                  f"{source or 'the JSON'}; {fam} left out of this bin")
            continue
        nm = pdefs.family_member(fam, n)
        why = ("no converged fit" if nm not in cand else
               None if passes_gof(rec, nm) else
               "GOF p=%.4f <= %g" % (cand[nm]["pvalue"], gof))
        if why:
            print(f"  !! --order {fam}={n}: {nm} has {why} in "
                  f"{source or 'the JSON'}; {fam} left out of this bin")
            del choice[fam]
            continue
        choice[fam] = nm
    fam_of = pdefs.FAMILY_OF
    return [choice[fam_of[n]] for n in env if fam_of[n] in choice]


def build_bkg(category, tag, bkgjson, wsdir, wsfile, members="envelope",
              orders=None):
    """The RooMultiPdf, each member at its sideband-fit values with its
    parameters floating, plus the floating norm and the data."""
    rec = read_json(bkgjson)
    prov = rec["provenance"]
    x = pdefs.observable(category, prov["window"])
    names = bkg_members(rec, members, orders, bkgjson)

    mc_core = (rec["mc_core"] or {}).get("cores")   # mc* members
    keep, store = [], ROOT.RooArgList()
    for nm in names:
        pdf, k = pdefs.create_bkg_pdf(x, tag, nm, mc_core)
        pin_all(k["params"], rec["candidates"][nm]["params"], bkgjson, nm)
        store.add(pdf)
        keep.append((pdf, k))

    cat = ROOT.RooCategory(f"pdfindex_{tag}", f"pdfindex_{tag}")
    write_bkg(tag, x, cat, store, rec, wsdir, wsfile, names,
              "" if members == "envelope" else
              f"   (all families; envelope = {', '.join(rec['envelope'])})")


def build_core_bkg(category, tag, corejson, wsdir, wsfile):
    """The core-PDF of corePdfFit.py: one member per core, core x this
    bin's SMF, at the fitted values with the parameters floating. The core
    parameters and the index carry the category's name, not the bin's, so
    text2workspace merges them across the bins of the combined card."""
    rec = read_json(corejson)
    prov = rec["provenance"]
    x = pdefs.observable(category, prov["window"])
    year = prov["year"]
    keep, store = [], ROOT.RooArgList()
    for core in rec["members"]:
        core_pdf, ck = corePdf.create_core(x, category, year, core)
        pin_all(ck["params"], rec["core_params"][core], corejson, core)
        pdf, smf, k = corePdf.create_member(x, core_pdf, core, tag,
                                            prov["smf_order"])
        pin_all(smf, rec["smf_params"][core], corejson, f"{core} SMF")
        store.add(pdf)
        keep.append((core_pdf, ck, pdf, smf, k))
    index = prov["index"]
    cat = ROOT.RooCategory(index, index)
    write_bkg(tag, x, cat, store, rec, wsdir, wsfile, rec["members"],
              f"   (core-PDF: cores shared as {prov['core_tag']}, index "
              f"{index}, SMF order {prov['smf_order']})")


def pin_all(pars, fitted, source, what):
    """Every floating parameter at its fitted value (still floating)."""
    for p in pars:
        if p.GetName() not in fitted:
            raise SystemExit(f"{source}: no fitted value for "
                             f"{p.GetName()} ({what})")
        pin(p, fitted[p.GetName()]["value"], const=False)


def read_data_hist(path, tag):
    """The TH1D data_<tag> bkgFit.py wrote to `path`, detached."""
    fin = ROOT.TFile.Open(path)
    if not fin or fin.IsZombie():
        raise SystemExit(f"cannot open {path}")
    h = fin.Get(f"data_{tag}")
    if not h:
        raise SystemExit(f"{path} has no data_{tag}")
    h.SetDirectory(0)
    fin.Close()
    return h


def write_bkg(tag, x, cat, store, rec, wsdir, wsfile, names, note):
    """multipdf_<tag>_bkg over `store`, its floating norm and the data."""
    prov = rec["provenance"]
    multi = ROOT.RooMultiPdf(f"multipdf_{tag}_bkg", "multipdf", cat, store)

    nrm_cfg = rec["normalization"]
    norm_val = nrm_cfg["value"]
    lo, hi = nrm_cfg["norm_range"]
    nrm = ROOT.RooRealVar(f"multipdf_{tag}_bkg_norm",
                          f"multipdf_{tag}_bkg_norm", norm_val,
                          lo * norm_val, hi * norm_val)
    nrm.setConstant(False)              # Combine profiles it

    h = read_data_hist(os.path.join(wsdir, prov["data_file"]), tag)
    data = ROOT.RooDataHist(f"datahist_{tag}", "data", ROOT.RooArgList(x), h)

    w = ROOT.RooWorkspace("w", "w")
    for obj in (cat, multi, nrm, data):  # data is FULL range, for data_obs
        getattr(w, "import")(obj, ROOT.RooFit.Silence())
    w.writeToFile(wsfile)
    print(f"  multipdf_{tag}_bkg        {', '.join(names)}{note}")
    print(f"  multipdf_{tag}_bkg_norm   = {norm_val:.1f}, floating")
    print(f"  datahist_{tag}            {data.sumEntries():.0f} events")
    print(f"wrote {wsfile}")


# ---------------------------------------------------------------------------
# the datacard
# ---------------------------------------------------------------------------
# the processes of each category, the background last
PROCESSES = {
    "ggHcat":  ["ggH", "qqH", "VH", "ttH", "bkgGF"],
    "VBFcat":  ["ggH", "qqH", "VH", "ttH", "bkgVBF"],
    "Zinvcat": ["qqH", "VH", "ttH", "bkgV"],
    "VLcat":   ["VH", "ttH", "bkgV"],
    "VHcat":   ["VH", "ttH", "bkgV"],
    "TTLcat":  ["VH", "ttH", "bkgtth"],
    "TTHcat":  ["ttH", "bkgtth"],
}
# Combine process ids: 0 and below for the signals, 1 for the background
PROCESS_ID = {"ggH": 0, "qqH": -1, "VH": -2, "ttH": -3}
# lnN uncertainties on every signal
SIGNAL_LNN = (("lumi_13p6TeV \tlnN ", 1.016), ("BR_mm   \tlnN ", 1.012))
CARD_RULE = "-------------------------------------\n"


def open_workspace(path):
    """(file, its workspace "w"); keep the file while the workspace is used"""
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        raise SystemExit(f"cannot open {path}")
    return f, f.Get("w")


def write_datacard(category, tag, sigfile, bkgfile, wsfile, cardfile, index):
    """The bin's card, and the workspace `wsfile` its shapes lines point to:
    the signal and background models and the data, copied from the files
    build_signal and build_bkg / build_core_bkg wrote.

    wsfile goes into the card as given, and combine resolves it from where
    it runs: pass it relative to parametricfit/. index: the discrete index
    the card declares."""
    if category not in PROCESSES:
        raise SystemExit(f"unknown category {category}")
    procs = PROCESSES[category]
    is_bkg = {p: p.startswith("bkg") for p in procs}
    pdf_name = {p: f"multipdf_{tag}_bkg" if is_bkg[p] else
                f"crystal_ball_{tag}_{p}" for p in procs}
    fsig, wsig = open_workspace(sigfile)
    fbkg, wbkg = open_workspace(bkgfile)

    w = ROOT.RooWorkspace("w", "w")
    w.factory(f"mh{category}[{config.XLOW:g},{config.XHIGH:g}]")
    obs = ROOT.RooArgSet(w.var(f"mh{category}"))
    out = [CARD_RULE, "imax 1 number of channels\n",
           f"jmax {len(procs) - 1} number of background minus 1\n",
           "kmax * number of nuisance parameters\n", CARD_RULE]

    # Parameters left floating in the signal workspace are its shape
    # nuisances (CMS_scale_m, CMS_res_m), unit Gaussians: Combine would
    # float any the card does not declare, so they get a "param 0 1" line.
    nuisances = []
    for p in procs:
        pdf = (wbkg if is_bkg[p] else wsig).pdf(pdf_name[p])
        if not pdf:
            raise SystemExit(f"{bkgfile if is_bkg[p] else sigfile} has no "
                             f"{pdf_name[p]}")
        getattr(w, "import")(pdf)
        if not is_bkg[p]:
            for par in pdf.getParameters(obs):
                if not par.isConstant() and par.GetName() not in nuisances:
                    nuisances.append(par.GetName())
        out.append(f"shapes\t{p}\t{tag}\t{wsfile}\tw:{pdf_name[p]}\n")
    data = wbkg.data(f"datahist_{tag}")
    data.SetName(f"observed_data_{tag}")
    getattr(w, "import")(data)
    out.append(f"shapes\tdata_obs\t{tag}\t{wsfile}\t"
               f"w:observed_data_{tag}\n")

    out += [CARD_RULE, f"bin\t{tag}\n", "observation\t-1\n", CARD_RULE]

    def row(head, cell):
        out.append(head + "".join("\t" + cell(p) for p in procs) + "\n")

    row("bin\t\t", lambda p: tag)
    row("process\t\t", lambda p: p)
    row("process\t\t", lambda p: "1" if is_bkg[p] else str(PROCESS_ID[p]))
    # the background's yield is the rateParam below
    row("rate\t\t", lambda p: "1" if is_bkg[p] else
        "%6f" % wsig.obj(pdf_name[p] + "_norm").getVal())
    out.append(CARD_RULE)
    for p in procs:
        if is_bkg[p]:
            norm = pdf_name[p] + "_norm"
            out.append(f"{norm}\trateParam\t{tag}\t{p}\t"
                       f"\t{wbkg.var(norm).getVal():.6f}")
    out.append("\n")
    for name, val in SIGNAL_LNN:
        row(name, lambda p: "-" if is_bkg[p] else "%.3f" % val)
    out += [f"{n} \tparam \t0 \t1\n" for n in nuisances]
    out += [CARD_RULE, "\n", f"{index} discrete\n"]

    w.writeToFile(wsfile)
    with open(cardfile, "w") as fh:
        fh.writelines(out)
    fsig.Close()
    fbkg.Close()
    print(f"wrote {wsfile}\nwrote {cardfile}")


def parse_orders(items):
    """["fewzbern=3"] -> {"fewzbern": 3}, for --order here and in
    buildWorkspace.py. ValueError unless FAMILY has several orders and
    order N is one of them."""
    orderable = [f for f, ms in pdefs.BKG_FAMILIES.items() if len(ms) > 1]
    out = {}
    for it in items:
        fam, _, n = it.partition("=")
        if fam not in orderable or not n.isdigit():
            raise ValueError(f"--order {it}: want FAMILY=N, FAMILY one of "
                             f"{', '.join(orderable)}")
        try:
            pdefs.family_member(fam, int(n))
        except ValueError as exc:
            raise ValueError(f"--order {it}: {exc}")
        out[fam] = int(n)
    return out


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--category", default="ggHcat")
    ap.add_argument("-b", "--bin", default="incl",
                    help="BDT bin label, as given to sigFit/bkgFit")
    ap.add_argument("-y", "--year", default="Run3")
    ap.add_argument("--wsdir", default=None,
                    help="where the JSONs are, and the workspaces go "
                         "(default WS_<year>)")
    ap.add_argument("--only", choices=("signal", "bkg", "card"), default=None,
                    help="one step: a model without the card, or the card "
                         "from the models already written")
    ap.add_argument("--members", choices=tuple(MEMBERS_SUFFIX),
                    default="envelope",
                    help="multipdf members: the envelope (default), every "
                         "family's F-test pick (families: "
                         "Bkg_<tag>_families_workspace.root, for "
                         "biasStudy.py --mode single), or the core-PDF of "
                         "corePdfFit.py (core: Bkg_<tag>_core_workspace.root)")
    ap.add_argument("--order", nargs="+", default=[], metavar="FAMILY=N",
                    help="with --members families: this order of the "
                         "family instead of its F-test pick, e.g. "
                         "fewzbern=3")
    args = ap.parse_args()
    args.wsdir = args.wsdir or config.default_wsdir(args.year)
    try:
        orders = parse_orders(args.order)
    except ValueError as exc:
        ap.error(str(exc))
    if orders and args.members != "families":
        ap.error("--order needs --members families")

    # before writing anything: the workspaces must be built with Combine's classes
    if not pdefs.load_combine(quiet=True):
        raise SystemExit("needs libHiggsAnalysisCombinedLimit: run inside "
                         "the Combine container")

    tag = f"{args.category}_{args.bin}_{args.year}"
    print(f"tag      : {tag}\nROOT     : {ROOT.gROOT.GetVersion()}")

    sfx = MEMBERS_SUFFIX[args.members]
    sigfile = os.path.join(args.wsdir, f"Signal_{tag}_workspace.root")
    wsfile = os.path.join(args.wsdir, f"Bkg_{tag}{sfx}_workspace.root")
    if args.only in (None, "signal"):
        print("\n--- signal ---")
        build_signal(args.category, tag,
                     os.path.join(args.wsdir, f"Signal_{tag}_params.json"),
                     sigfile)
    if args.only in (None, "bkg"):
        print("\n--- background ---")
        bkgjson = os.path.join(args.wsdir, f"Bkg_{tag}_core_params.json"
                               if args.members == "core" else
                               f"Bkg_{tag}_params.json")
        if args.members == "core":
            build_core_bkg(args.category, tag, bkgjson, args.wsdir, wsfile)
        else:
            build_bkg(args.category, tag, bkgjson, args.wsdir, wsfile,
                      args.members, orders)
    if args.only in (None, "card"):
        print("\n--- datacard ---")
        write_datacard(
            args.category, tag, sigfile, wsfile,
            os.path.join(os.path.relpath(args.wsdir),
                         f"workspace_{tag}{sfx}_workspace.root"),
            os.path.join(args.wsdir, f"datacard_{tag}{sfx}.txt"),
            corePdf.index_name(args.category, args.year)
            if args.members == "core" else f"pdfindex_{tag}")


if __name__ == "__main__":
    main()
