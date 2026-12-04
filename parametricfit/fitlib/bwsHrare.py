#!env python
# Copy of analysis/FITS/bwsHrare.py for the parametricfit/ chain; run from
# parametricfit/ as python -m fitlib.bwsHrare (buildWorkspace.py does).
# --output goes into the card's shapes lines as given and combine resolves
# it from where it runs, so keep it relative to here.
import sys
from optparse import OptionParser

parser= OptionParser()

parser.add_option("","--inputFileSig",type='string',help="Input ROOT file. [%default]", default="WS/Signal_ggHcat_2024_workspace.root")
parser.add_option("","--inputFileBKG",type='string',help="Input ROOT file bkg model. [%default]", default="WS/Bkg_ggHcat_2024_workspace.root")

parser.add_option("-c","--whichCat",type='string',help="Which category (Wcat, Zcat Zinvcatm, VBFcat)", default="Wcat")
parser.add_option("-b","--whichBIN",type='string',help="Which bin of BDT (_bin1 or empty)", default="")
parser.add_option("-y","--whichYear",type='string',help="Which year", default="2024")
parser.add_option("-o","--output",type='string',help="Output ROOT file. [%default]", default="workspace_STAT_Rho_2018.root")
parser.add_option("-d","--datCardName",type='string',help="Output txt file. [%default]", default="datacard_STAT_2024.txt")
parser.add_option("","--pdfIndex",type='string',help="name of the discrete index the card declares (default pdfindex_<tag>; the core-PDF shares one across bins)", default="")

opts, args = parser.parse_args()

sys.argv=[]
import ROOT
ROOT.gROOT.SetBatch()

ROOT.gSystem.Load("/code/HiggsAnalysis/CombinedLimit/build/lib/libHiggsAnalysisCombinedLimit.so")

# the names makeWorkspaces.py gives the models: <SIG_PDF>_<tag>_<mode>,
# <BKG_PDF>_<tag>_bkg (the RooMultiPdf)
SIG_PDF = 'crystal_ball'
BKG_PDF = 'multipdf'

def pdf_name(proc, tag):
    """the model of process `proc` in its input workspace"""
    if proc.startswith('bkg'):
        return BKG_PDF+"_"+tag+"_"+'bkg'
    return SIG_PDF+"_"+tag+"_"+proc

# Combine process ids: 0 and below for the signals, 1 for the background
ENUM={
    'ggH': 0,
    'qqH': -1,
    'VH': -2,
    'ttH': -3,
}

# the processes of each category, the background last
PROCESSES = {
    'ggHcat':  ['ggH','qqH','VH','ttH','bkgGF'],
    'VBFcat':  ['ggH','qqH','VH','ttH','bkgVBF'],
    'Zinvcat': ['qqH','VH','ttH','bkgV'],
    'VLcat':   ['VH','ttH','bkgV'],
    'VHcat':   ['VH','ttH','bkgV'],
    'TTLcat':  ['VH','ttH','bkgtth'],
    'TTHcat':  ['ttH','bkgtth'],
}
if opts.whichCat not in PROCESSES:
    raise SystemExit(f"unknown --whichCat {opts.whichCat}")
mcAll = PROCESSES[opts.whichCat]
cat = opts.whichCat                 # one category, one channel per card
tag = cat+"_"+opts.whichBIN+"_"+opts.whichYear

w = ROOT.RooWorkspace("w","w")
w.Print()

############ DATACARD ###########
datName = opts.datCardName
print("-> Opening datacard",datName)
datacard=open(datName,"w")
datacard.write("-------------------------------------\n")
datacard.write("imax 1 number of channels\n")
datacard.write("jmax "+ str(len(mcAll)-1)+" number of background minus 1\n")
datacard.write("kmax * number of nuisance parameters\n")
datacard.write("-------------------------------------\n")

w.factory(f"mh{opts.whichCat}[110,150]") # RooRealVar
mh=w.var(f"mh{opts.whichCat}")
argset_obs = ROOT.RooArgSet(mh)

################# Import SIGNAL/BKG CONTRIBUTIONS ##############
fSigIn = ROOT.TFile.Open(opts.inputFileSig,"READ")
if fSigIn == None:
    print("ERROR: file",opts.inputFileSig,"doesn't exist")
    exit(1)
fBkgIn = ROOT.TFile.Open(opts.inputFileBKG,"READ")
if fBkgIn == None:
    print("ERROR: file",opts.inputFileBKG,"doesn't exist")
    exit(1)

# Parameters left floating in the signal workspace are its shape
# nuisances (CMS_scale_m, CMS_res_m), unit Gaussians: Combine would float
# any the card does not declare, so they are written as "param 0 1" below.
sigNuisances = []

for proc in mcAll:
    print('doing', proc)
    wInput = (fBkgIn if proc.startswith('bkg') else fSigIn).Get("w")
    name = pdf_name(proc, tag)
    print("proc=",proc," cat=",cat," name=",name)
    func = wInput.pdf(name)
    if func == None: raise IOError("Unable to get func" + name)
    getattr(w,'import')(func)
    if SIG_PDF in name:
        for par in func.getParameters(argset_obs):
            if not par.isConstant() and par.GetName() not in sigNuisances:
                sigNuisances.append(par.GetName())
    datacard.write("\t".join(["shapes", proc, tag, opts.output, "w:"+name])
                   + "\n")

wInput=fBkgIn.Get("w")
wInput.Print()
hist_data = wInput.data("datahist_"+tag)
hist_data.SetName("observed_data_"+tag)
getattr(w,'import')(hist_data)
datacard.write("\t".join(["shapes", "data_obs", tag, opts.output,
                          "w:observed_data_"+tag]) + "\n")

#### OBSERVATION
datacard.write("-------------------------------------\n")
datacard.write("bin\t"+tag+"\n")
datacard.write("observation\t-1\n")

#### RATE
datacard.write("-------------------------------------\n")
datacard.write("bin\t\t" + "".join("\t"+tag for proc in mcAll) + "\n")
datacard.write("process\t\t" + "".join("\t"+proc for proc in mcAll) + "\n")
datacard.write("process\t\t")
for idx,proc in enumerate(mcAll):
    print(idx,proc,(-1)*idx)
    datacard.write("\t1" if proc.startswith('bkg') else "\t%d"%ENUM[proc])
datacard.write("\n")

datacard.write("rate\t\t")
for proc in mcAll:
    if proc.startswith('bkg'):
        datacard.write("\t1") # the norm is the rateParam below
    else:
        var = fSigIn.Get("w").obj(pdf_name(proc, tag)+"_norm")
        datacard.write("\t%6f"%var.getVal())
datacard.write("\n")

############ SYST ########
datacard.write("-------------------------------------\n")

## rateParam: take the norm from the workspace
for proc in mcAll:
    if proc.startswith('bkg'):
        nameNorm = pdf_name(proc, tag)+"_norm"
        var = fBkgIn.Get("w").var(nameNorm)
        datacard.write(nameNorm+"\trateParam\t"+tag+"\t"+proc+"\t"
                       +"\t%.6f" % var.getVal())
datacard.write("\n")

for nuis, val in (("lumi_13p6TeV \tlnN ", 1.016), ("BR_mm   \tlnN ", 1.012)):
    datacard.write(nuis + "".join("\t-" if proc.startswith('bkg')
                                  else "\t%.3f" % val for proc in mcAll)
                   + "\n")

for nuis in sigNuisances:
    datacard.write("%s \tparam \t0 \t1\n"%nuis)

datacard.write("-------------------------------------\n")

pdfindexSTR=opts.pdfIndex or 'pdfindex_'+tag
datacard.write("\n")
datacard.write("%s discrete\n"%pdfindexSTR)

############ DONE ########
w.writeToFile(opts.output)
print("->Done")
