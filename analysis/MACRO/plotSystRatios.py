import ROOT
import sys
import os

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

import array

def rebinVariable(h, bins):
    binArray = array.array('d', bins)
    return h.Rebin(len(bins)-1, h.GetName()+"_rb", binArray)


def plotSystRatios(fileName, histName="HiggsCandCorrMass", outDir="~/public_html/HMUMU_NOV/SystPlots"):

    outDir = os.path.expanduser(outDir)
    os.makedirs(outDir, exist_ok=True)

    f = ROOT.TFile.Open(fileName)
    if not f or f.IsZombie():
        print(f"Cannot open {fileName}")
        return

    # find the year suffix from the nominal histogram
    hNom = None
    for k in f.GetListOfKeys():
        name = k.GetName()
        if name.startswith(histName) and ":" not in name:
            hNom = f.Get(name)
            break

    if not hNom:
        print(f"Nominal histogram {histName}* not found")
        return

    # variable binning: wider in tails, finer near signal region
    varBins = [50, 60, 70, 80, 90, 100, 105, 110, 115, 118, 120, 122, 124, 126, 128, 130, 132, 135, 140, 145, 150, 160, 170, 180, 200, 220, 250, 300]
    hNom = rebinVariable(hNom, varBins)

    systSources = ["JES", "JER", "MuonID", "MuonISO", "MuonTrig", "PU", "MuScale", "MuResol"]
    colors = {"JES": ROOT.kRed, "JER": ROOT.kBlue, "MuonID": ROOT.kGreen+2, "MuonISO": ROOT.kMagenta, "MuonTrig": ROOT.kTeal+3, "PU": ROOT.kOrange+1, "MuScale": ROOT.kCyan+2, "MuResol": ROOT.kViolet+1}

    # --- individual ratio plots per source ---
    for syst in systSources:
        hUp = f.Get(f"{histName}:{syst}:up")
        hDn = f.Get(f"{histName}:{syst}:dn")
        if not hUp or not hDn:
            print(f"  Missing {syst} histograms, skipping")
            continue
        hUp = rebinVariable(hUp, varBins)
        hDn = rebinVariable(hDn, varBins)

        canv = ROOT.TCanvas(f"c_{syst}", syst, 800, 600)
        canv.SetGridy()

        rUp = hUp.Clone(f"rUp_{syst}")
        rDn = hDn.Clone(f"rDn_{syst}")
        rUp.Divide(hNom)
        rDn.Divide(hNom)

        rUp.SetLineColor(ROOT.kRed)
        rUp.SetLineWidth(2)
        rDn.SetLineColor(ROOT.kBlue)
        rDn.SetLineWidth(2)

        rUp.SetTitle(f"{syst} variation / nominal;{hNom.GetXaxis().GetTitle()};Variation / Nominal")
        rUp.SetMinimum(0.9)
        rUp.SetMaximum(1.1)
        rUp.Draw("hist")
        rDn.Draw("hist same")

        line = ROOT.TLine(rUp.GetXaxis().GetXmin(), 1., rUp.GetXaxis().GetXmax(), 1.)
        line.SetLineStyle(2)
        line.Draw()

        leg = ROOT.TLegend(0.65, 0.75, 0.88, 0.88)
        leg.SetBorderSize(0)
        leg.AddEntry(rUp, f"{syst} up", "l")
        leg.AddEntry(rDn, f"{syst} down", "l")
        leg.Draw()

        canv.SaveAs(f"{outDir}/ratio_{syst}.png")
        canv.SaveAs(f"{outDir}/ratio_{syst}.pdf")

    # --- summary: all sources on one plot ---
    canv2 = ROOT.TCanvas("c_summary", "All systematics", 900, 600)
    canv2.SetGridy()

    leg2 = ROOT.TLegend(0.62, 0.65, 0.88, 0.88)
    leg2.SetBorderSize(0)

    first = True
    ratios = []
    for syst in systSources:
        hUp = f.Get(f"{histName}:{syst}:up")
        hDn = f.Get(f"{histName}:{syst}:dn")
        if not hUp or not hDn:
            continue
        hUp = rebinVariable(hUp, varBins)
        hDn = rebinVariable(hDn, varBins)

        rUp = hUp.Clone(f"rUp_all_{syst}")
        rDn = hDn.Clone(f"rDn_all_{syst}")
        rUp.Divide(hNom)
        rDn.Divide(hNom)

        col = colors.get(syst, ROOT.kBlack)
        rUp.SetLineColor(col)
        rUp.SetLineWidth(2)
        rUp.SetLineStyle(1)
        rDn.SetLineColor(col)
        rDn.SetLineWidth(2)
        rDn.SetLineStyle(2)

        if first:
            rUp.SetTitle(f"All systematic ratios;{hNom.GetXaxis().GetTitle()};Variation / Nominal")
            rUp.SetMinimum(0.9)
            rUp.SetMaximum(1.1)
            rUp.Draw("hist")
            first = False
        else:
            rUp.Draw("hist same")
        rDn.Draw("hist same")

        leg2.AddEntry(rUp, f"{syst} up", "l")
        leg2.AddEntry(rDn, f"{syst} dn", "l")
        ratios.extend([rUp, rDn])

    line2 = ROOT.TLine(hNom.GetXaxis().GetXmin(), 1., hNom.GetXaxis().GetXmax(), 1.)
    line2.SetLineStyle(2)
    line2.SetLineColor(ROOT.kGray+1)
    line2.Draw()
    leg2.Draw()

    canv2.SaveAs(f"{outDir}/ratio_summary.png")
    canv2.SaveAs(f"{outDir}/ratio_summary.pdf")

    # --- print integral ratios (logNormal values) ---
    print("\n=== Integral ratios (for logNormal assessment) ===")
    print(f"{'Source':<12} {'up/nom':>10} {'dn/nom':>10} {'avg |shift|':>12}  {'shape?'}")
    print("-" * 60)

    nomInt = hNom.Integral()
    for syst in systSources:
        hUp = f.Get(f"{histName}:{syst}:up")
        hDn = f.Get(f"{histName}:{syst}:dn")
        if not hUp or not hDn or nomInt == 0:
            continue
        hUp = rebinVariable(hUp, varBins)
        hDn = rebinVariable(hDn, varBins)
        upRatio = hUp.Integral() / nomInt
        dnRatio = hDn.Integral() / nomInt
        avgShift = (abs(upRatio - 1.) + abs(dnRatio - 1.)) / 2.

        # check if shape matters: compare bin-by-bin ratio spread vs flat
        maxDev = 0.
        for b in range(1, hNom.GetNbinsX() + 1):
            if hNom.GetBinContent(b) > 0:
                rU = hUp.GetBinContent(b) / hNom.GetBinContent(b) if hNom.GetBinContent(b) > 0 else 1.
                rD = hDn.GetBinContent(b) / hNom.GetBinContent(b) if hNom.GetBinContent(b) > 0 else 1.
                maxDev = max(maxDev, abs(rU - upRatio), abs(rD - dnRatio))

        isShape = "SHAPE" if maxDev > 0.02 else "logN"
        print(f"{syst:<12} {upRatio:10.4f} {dnRatio:10.4f} {avgShift:12.4f}  {isShape}")

    f.Close()


if __name__ == "__main__":
    fname = sys.argv[1] if len(sys.argv) > 1 else "/work/submit/mariadlf/HmumuRun3/ROOTFILES/TEST/histoOUTname_10_2024_VBFcat.root"
    hname = sys.argv[2] if len(sys.argv) > 2 else "HiggsCandCorrMass"
    outdir = sys.argv[3] if len(sys.argv) > 3 else "~/public_html/HMUMU_NOV/SystPlots"
    plotSystRatios(fname, hname, outdir)
