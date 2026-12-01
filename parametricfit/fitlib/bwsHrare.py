#!env python
# Copy of analysis/FITS/bwsHrare.py, for the parametricfit/ chain: run from
# parametricfit/ as python -m fitlib.bwsHrare (buildWorkspace.py does). --output is written into the card's shapes lines as given,
# and combine resolves it from where it runs, so keep it relative to here.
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

############ CONFIGURABLES ###########

# the names makeWorkspaces.py gives the models: <SIG_PDF>_<tag>_<mode>,
# <BKG_PDF>_<tag>_bkg (the RooMultiPdf)
SIG_PDF = 'crystal_ball'
BKG_PDF = 'multipdf'

def pdf_name(proc, tag):
    """the model of process `proc` in its input workspace"""
    if proc.startswith('bkg'):
        return BKG_PDF+"_"+tag+"_"+'bkg'
    return SIG_PDF+"_"+tag+"_"+proc

# these are the various signal datasets: TO UPDATES
ENUM={
    'ggH': 0,
    'qqH': -1,
    'VH': -2,
    'ttH': -3,
}

############ cat and processes ###########

# Define defaults so they always exist
mcAll  = []
category = []

if opts.whichCat=='ggHcat':
    mcAll = ['ggH','qqH','VH','ttH','bkgGF']
    category = ['ggHcat']

if opts.whichCat=='VBFcat':
    mcAll = ['ggH','qqH','VH','ttH','bkgVBF']
    category = ['VBFcat']

if opts.whichCat=='Zinvcat':
    mcAll = ['qqH','VH','ttH','bkgV']
    category = ['Zinvcat']

if opts.whichCat=='VLcat':
    mcAll = ['VH','ttH','bkgV']
    category = ['VLcat']

if opts.whichCat=='VHcat':
    mcAll = ['VH','ttH','bkgV']
    category = ['VHcat']

if opts.whichCat=='TTLcat':
    mcAll = ['VH','ttH','bkgtth']
    category = ['TTLcat']

if opts.whichCat=='TTHcat':
    mcAll = ['ttH','bkgtth']
    category = ['TTHcat']

if not mcAll:
    raise SystemExit(f"unknown --whichCat {opts.whichCat}")

################### OPEN OUTPUT ############
w = ROOT.RooWorkspace("w","w")
w.Print()

############ DATACARD ###########
datName = opts.datCardName

numChannel = len(mcAll)-1
print("-> Opening datacard",datName)
datacard=open(datName,"w")
datacard.write("-------------------------------------\n")
datacard.write("imax "+str(len(category))+" number of channels\n")
datacard.write("jmax "+ str(numChannel)+" number of background minus 1\n")
datacard.write("kmax * number of nuisance parameters\n")
datacard.write("-------------------------------------\n")

########################## IMPORT DATA #############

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

#Backgrounds are given a positive number, while 0 and negative numbers are used for signal processes. Different process identifiers must be used for different processes.

# Parameters left floating in the signal workspace are shape nuisances
# (sigFit.py: CMS_scale_m, CMS_res_m), unit Gaussians. Combine treats any
# floating parameter the datacard does not declare as free, so they are
# collected here and written as "param 0 1" below.
sigNuisances = []

for cat in category:
    tag = cat+"_"+opts.whichBIN+"_"+opts.whichYear
    for proc in mcAll:
        print('doing', proc)
        if proc.startswith('bkg'):
            wInput=fBkgIn.Get("w")
        else:
            wInput=fSigIn.Get("w")
        name = pdf_name(proc, tag)

        print("proc=",proc," cat=",cat," name=",name)
        func = wInput.pdf(name)
        if func == None: raise IOError("Unable to get func" + name)
        getattr(w,'import')(func)
        if SIG_PDF in name:
            for par in func.getParameters(argset_obs):
                if not par.isConstant() and par.GetName() not in sigNuisances:
                    sigNuisances.append(par.GetName())

        datacard.write("shapes")
        datacard.write("\t"+proc )
        datacard.write("\t"+tag)
        datacard.write("\t"+opts.output )
        datacard.write("\tw:"+name )
        datacard.write("\n")

    wInput=fBkgIn.Get("w")
    wInput.Print()
    hist_data = wInput.data("datahist_"+tag)
    hist_data.SetName("observed_data_"+tag)
    getattr(w,'import')(hist_data)
    datacard.write("shapes")
    datacard.write("\tdata_obs" )
    datacard.write("\t"+tag )
    datacard.write("\t"+opts.output )
    datacard.write("\tw:"+"observed_data_"+tag)
    datacard.write("\n")

#### OBSERVATION
datacard.write("-------------------------------------\n")
datacard.write("bin")
for cat in category:
    datacard.write("\t"+tag)
datacard.write("\n")
datacard.write("observation")
for cat in category:
    datacard.write("\t-1")
datacard.write("\n")

#### RATE
datacard.write("-------------------------------------\n")
datacard.write("bin\t\t")
for cat in category:    
    for proc in mcAll:
        datacard.write("\t"+tag)
datacard.write("\n")
datacard.write("process\t\t")
for cat in category:    
    for proc in mcAll:
        datacard.write("\t"+proc)
datacard.write("\n")
datacard.write("process\t\t")
for cat in category:
    for idx,proc in enumerate(mcAll): ## TRICK, put the only signal first
        print(idx,proc,(-1)*idx)
        if proc.startswith('bkg'): datacard.write("\t1")
        else:
            newIDX=ENUM[proc]
            datacard.write("\t%d"%newIDX)
datacard.write("\n")

############ UL_r ########

datacard.write("rate\t\t")
for cat in category:
    tag = cat+"_"+opts.whichBIN+"_"+opts.whichYear
    for proc in mcAll:
        if proc.startswith('bkg'):
            datacard.write("\t1") # I handle this via rateParma
        else:
            wInput=fSigIn.Get("w")
            name = pdf_name(proc, tag)
            var = wInput.obj(name+"_norm")
            datacard.write("\t%6f"%var.getVal())
datacard.write("\n")

############ SYST ########
datacard.write("-------------------------------------\n")


## rateParam: take the norm from the workspace
for cat in category:
    tag = cat+"_"+opts.whichBIN+"_"+opts.whichYear
    for proc in mcAll:
        if proc.startswith('bkg'):
            wInput=fBkgIn.Get("w")
            name = pdf_name(proc, tag)
            nameNorm = name+"_norm"

            datacard.write(nameNorm)
            datacard.write("\trateParam")
            datacard.write("\t")
            datacard.write(tag)
            datacard.write("\t")
            datacard.write(proc)
            datacard.write("\t")
            var = wInput.var(nameNorm)
            datacard.write("\t%.6f" % var.getVal())
datacard.write("\n")

####

datacard.write("lumi_13p6TeV \tlnN ")

for cat in category:
    for proc in mcAll:
        if proc.startswith('bkg'): datacard.write("\t-")
        else:
            datacard.write("\t%.3f"%(1.016) )
    datacard.write("\n")


    datacard.write("BR_mm   \tlnN ")
    for cat in category:
        for proc in mcAll:
            if proc.startswith('bkg'): datacard.write("\t-")
            else:
                datacard.write("\t%.3f"%(1.012) )
    datacard.write("\n")

for nuis in sigNuisances:
    datacard.write("%s \tparam \t0 \t1\n"%nuis)

datacard.write("-------------------------------------\n")

tag = cat+"_"+opts.whichBIN+"_"+opts.whichYear
pdfindexSTR=opts.pdfIndex or 'pdfindex_'+tag
datacard.write("\n")
datacard.write("%s discrete\n"%pdfindexSTR)

############ DONE ########
w.writeToFile(opts.output)
print("->Done")
