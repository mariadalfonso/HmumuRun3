"""The Run 2 note's Table 6.13 from bkgFit.py's output, redrawn after each bin.

Per BDT bin and family: the free shape parameters of the F-test pick and its
sideband chi2/ndf, or "fails GOF" with the best p-value reached. Blue: the
default member (pdfindex 0). Output: <plotdir>/<cat>/bkg_table_<cat>_<year>.png
"""

import os

import ROOT

from . import bdtBins, config, style
from . import pdfDefinitions as pdefs

ROW_PX, HEAD_PX, LABEL_PX, CELL_PX = 30, 34, 120, 196
TOP_PX, BOTTOM_PX, SIDE_PX = 40, 58, 16
TEXT_PX, SMALL_PX = 15, 13
GRID_RGB = (190, 190, 190)
BEST_RGB = (232, 240, 252)  # the default member
FAIL_RGB = (120, 120, 120)  # no order passes the GOF


def bin_number(b):
    digits = b[len(b.rstrip("0123456789")):]
    return int(digits) if digits else -1


def read_bins(wsdir, category, year):
    """{bin: bkgFit.py record}, only fits made with today's BDT cuts"""
    recs = {}
    cuts = bdtBins.SELMVA.get(category, {})
    for b in sorted((b for b in cuts if b not in bdtBins.INCLUSIVE),
                    key=bin_number):
        path = os.path.join(wsdir, f"Bkg_{category}_{b}_{year}_params.json")
        if not os.path.isfile(path):
            continue
        rec = config.read_json(path)
        if rec["provenance"].get("selection") == cuts[b]:
            recs[b] = rec
    return recs


def families(recs):
    seen = {pdefs.FAMILY_OF[n] for r in recs.values() for n in
            list(r["candidates"]) + list(r.get("failed_fits", {}))
            if n in pdefs.FAMILY_OF}
    order = pdefs.DEFAULT_FAMILIES + [f for f in pdefs.BKG_FAMILIES
                                      if f not in pdefs.DEFAULT_FAMILIES]
    return [f for f in order if f in seen]


def cell(rec, fam):
    """(kind, text, plain text); kind: ok, best, fail or none"""
    pick = rec["family_choice"].get(fam)
    if pick:
        c = rec["candidates"][pick]
        kind = "best" if rec.get("best") == pick else "ok"
        return (kind, "%d-dof, #chi^{2}/ndf = %.2f" % (c["npar"], c["chi2_ndf"]),
                "%d-dof, chi2/ndf=%.2f" % (c["npar"], c["chi2_ndf"]))
    tried = {n: c for n, c in rec["candidates"].items()
             if n in pdefs.BKG_FAMILIES[fam]}
    if tried:
        p = max(c["pvalue"] for c in tried.values())
        return ("fail", "fails GOF (best p = %.0e)" % p if p > 0 else
                "fails GOF (p = 0)", "fails GOF (best p=%.1e)" % p)
    return ("none", "-", "-")


def header(fam):
    return pdefs.FAMILY_LABEL.get(fam, fam).format(n="")


def draw(recs, fams, category, year, outbase, pdf):
    bins = list(recs)
    w = 2 * SIDE_PX + LABEL_PX + CELL_PX * len(fams)
    h = TOP_PX + HEAD_PX + ROW_PX * len(bins) + BOTTOM_PX
    style.setup_style()
    c = ROOT.TCanvas("c_table", "", w, h)
    c.SetMargin(0, 0, 0, 0)
    keep = []

    def X(px):
        return px / float(w)

    def Y(px):                       # pixels from the top
        return 1 - px / float(h)

    lat = style.latex(14, font=43, align=33)
    keep.append(lat)
    # title
    lat.DrawLatex(X(w - SIDE_PX), Y(12), "%s %s (%.1f TeV)" % (
        category, year, style.SQRT_S_TEV))
    lat.SetTextAlign(13)
    lat.SetTextSize(TEXT_PX)
    lat.DrawLatex(X(SIDE_PX), Y(12), "Shape degrees of freedom selected by "
                  "the F-test, and #chi^{2}/ndf of the background-only fit "
                  "to the data sideband")

    top = TOP_PX
    x0 = SIDE_PX
    # header
    grid = ROOT.TColor.GetColor(*GRID_RGB)
    lat.SetTextAlign(22)
    lat.SetTextSize(TEXT_PX)
    lat.DrawLatex(X(x0 + LABEL_PX / 2.0), Y(top + HEAD_PX / 2.0),
                  "#bf{Category}")
    for k, fam in enumerate(fams):
        lat.DrawLatex(X(x0 + LABEL_PX + CELL_PX * (k + 0.5)),
                      Y(top + HEAD_PX / 2.0), f"#bf{{{header(fam)}}}")
    best_col = ROOT.TColor.GetColor(*BEST_RGB)
    fail_col = ROOT.TColor.GetColor(*FAIL_RGB)
    for i, b in enumerate(bins):
        ytop = top + HEAD_PX + ROW_PX * i
        yc = Y(ytop + ROW_PX / 2.0)
        lat.SetTextColor(ROOT.kBlack)
        lat.SetTextSize(TEXT_PX)
        lat.DrawLatex(X(x0 + LABEL_PX / 2.0), yc, style.BIN_LABEL.get(b, b))
        for k, fam in enumerate(fams):
            kind, text, _ = cell(recs[b], fam)
            xl = x0 + LABEL_PX + CELL_PX * k
            if kind == "best":
                box = ROOT.TBox(X(xl + 1), Y(ytop + ROW_PX - 1),
                                X(xl + CELL_PX - 1), Y(ytop + 1))
                box.SetFillColor(best_col)
                box.Draw()
                keep.append(box)
            lat.SetTextColor(fail_col if kind in ("fail", "none")
                             else ROOT.kBlack)
            lat.SetTextSize(SMALL_PX if kind == "fail" else TEXT_PX)
            lat.DrawLatex(X(xl + CELL_PX / 2.0), yc, text)
    lat.SetTextColor(ROOT.kBlack)
    ybot = top + HEAD_PX + ROW_PX * len(bins)
    xr = x0 + LABEL_PX + CELL_PX * len(fams)
    for y_px, width in ((top, 2), (top + HEAD_PX, 1), (ybot, 2)):
        ln = ROOT.TLine(X(x0), Y(y_px), X(xr), Y(y_px))
        ln.SetNDC()
        ln.SetLineWidth(width)
        ln.Draw()
        keep.append(ln)
    ln = ROOT.TLine(X(x0 + LABEL_PX), Y(top), X(x0 + LABEL_PX), Y(ybot))
    ln.SetNDC()
    ln.SetLineColor(grid)
    ln.Draw()
    keep.append(ln)
    for i in range(1, len(bins)):
        y_px = top + HEAD_PX + ROW_PX * i
        ln = ROOT.TLine(X(x0), Y(y_px), X(xr), Y(y_px))
        ln.SetNDC()
        ln.SetLineColor(grid)
        ln.SetLineStyle(3)
        ln.Draw()
        keep.append(ln)
    rec = next(iter(recs.values()))
    prov = rec["provenance"]
    lat.SetTextAlign(13)
    lat.SetTextSize(SMALL_PX)
    lat.SetTextColor(ROOT.kGray + 2)
    lat.DrawLatex(X(SIDE_PX), Y(ybot + 10),
                  "dof: free shape parameters of the pick (normalisation "
                  "aside); #chi^{2} over the sideband %g-%g and %g-%g GeV, "
                  "low-count bins merged." % (
                      prov["window"][0], prov["blind_region"][0],
                      prov["blind_region"][1], prov["window"][1]))
    lat.DrawLatex(X(SIDE_PX), Y(ybot + 30),
                  "F-test at p < %g over the orders with GOF p > %g; "
                  "blue: the default member (lowest penalised NLL)." % (
                      prov["f_threshold"], prov["gof_threshold"]))
    keep.append(c)
    style.save(c, outbase, pdf)


def write_table(wsdir, category, year, plotdir, pdf=False):
    """Print and draw the table. Returns the PNG path, None without a fit."""
    recs = read_bins(wsdir, category, year)
    if not recs:
        return None
    fams = families(recs)
    wid = 29
    print("\n" + "category".ljust(12) + "".join(
        header(f).replace("#times", "x").ljust(wid) for f in fams))
    for b, rec in recs.items():
        print(b.ljust(12) + "".join(
            (cell(rec, f)[2] + (" *" if cell(rec, f)[0] == "best" else ""))
            .ljust(wid) for f in fams))
    print("* the default member (pdfindex 0)")
    outbase = os.path.join(plotdir, category, f"bkg_table_{category}_{year}")
    draw(recs, fams, category, year, outbase, pdf)
    return f"{outbase}.png"
