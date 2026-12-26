import ROOT
import json
import sys
import os
import argparse
import getpass

from tools.utilsAna import loadUserCode
from tools.utilsAna import SwitchSample
from tools.datasets import (BuildDict, resolve_ids, read_list, limit_files,
                            list_path, MODE_MAP, VALID_YEARS, VALID_MODES)
from tools.branches import branch_list, check_branches
from tools.utilsAna import readDataQuality
from tools.utilsAna import computeWeigths
from tools.utilsAna import totalLumis,btagPNetBM,btagPNetBL,btagParTL,btagParTM
from tools.utilsAna import loadCorrectionSet
from datetime import datetime
from tools.utilsAna import loadtmvahelper

loadUserCode()
loadtmvahelper()
import tools.helper_tmva as helper_tmva # need various definitions

ROOT.gROOT.SetBatch()

# --- setup run commands ---

DEFAULT_OUTDIR = f"/work/submit/{getpass.getuser()}/HmumuRun3/ROOTFILES/"

def parse_args():
    parser = argparse.ArgumentParser(
        description="H->mumu Run3 analysis: produce per-category snapshot ROOT files."
    )
    parser.add_argument("year", choices=VALID_YEARS,
                        help="data-taking year")
    parser.add_argument("mode", choices=VALID_MODES,
                        help="analysis channel")
    parser.add_argument("samplelist", nargs="?", default=None,
                        help="sample list to process (default: the committed "
                             "datasets/<category>_<year>.txt for this mode)")
    parser.add_argument("-o", "--outdir", default=DEFAULT_OUTDIR,
                        help="output directory for snapshot files (default: %(default)s)")
    parser.add_argument("-s", "--samples", default=None,
                        help="override the sample list with an explicit selection: ids "
                             "(11, -41), group names (signal_hmm, vv), 'mc', 'data', globs "
                             "('DYto2Mu*'), or @file. Comma-separated.")
    parser.add_argument("--maxfiles", type=int, default=0, metavar="N",
                        help="process only the first N files of each sample. The "
                             "normalisation is computed from the same subset, so the "
                             "output is correct but with reduced statistics.")
    parser.add_argument("-j", "--ncores", type=int, default=0,
                        help="ROOT implicit-MT threads; 0 means all available cores. "
                             "Set this when running several processes at once.")
    return parser.parse_args()

args = parse_args()
ROOT.ROOT.EnableImplicitMT(args.ncores)
print(f"implicit MT threads: {ROOT.GetThreadPoolSize()}")
year  = args.year
mode  = args.mode
myDir = args.outdir
if not myDir.endswith("/"):
    myDir += "/"   # keep trailing slash so existing f-string paths stay valid

# --- setup selections ---

with open("./config/selection.json") as jsonFile:
    jsonObject = json.load(jsonFile)
    jsonFile.close()

selections = {key: jsonObject[key] for key in ["GOODMUON", "GOODMUONTTH24","GOODMUONTTHloose","GOODJETStrk","GOODJETSJME", "GOODJETSJME2024", "GOODelectronsTTH24", "GOODelectronsTTHloose", "GOODelectrons", "LOOSEelectrons", "LOOSEmuons", "VETOmuons", "VETOelectrons", "GOODMUONhighPt", "BJETS", "METFilters", "TRIGGER", "TRIGGERhighPt", "GOODboson", "GOODtop", "GOODWfatjet" ]}

JSON = "isGoodRunLS(isData, run, luminosityBlock)"

mode_config = {
    "isGGH":   {"muonSel": "GOODMUON",       "eleSel": "GOODelectrons",      "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "veto"},
    "isVBF":   {"muonSel": "GOODMUON",       "eleSel": "GOODelectrons",      "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "veto"},
    "isZinv":  {"muonSel": "GOODMUONhighPt", "eleSel": "GOODelectrons",      "trigBits": 8|1024,   "trigger": "TRIGGERhighPt",  "looseSel": "tth"},
    "isVhad":  {"muonSel": "GOODMUONhighPt", "eleSel": "GOODelectrons",      "trigBits": 8|1024,   "trigger": "TRIGGERhighPt",  "looseSel": "tth"},
    "isVhadR": {"muonSel": "GOODMUON",       "eleSel": "GOODelectrons",      "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "tth"},
    "isVlep":  {"muonSel": "GOODMUONTTH24",  "eleSel": "GOODelectronsTTH24", "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "tth"},
    "isTTlep": {"muonSel": "GOODMUONTTH24",  "eleSel": "GOODelectronsTTH24", "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "tth"},
    "isTThad": {"muonSel": "GOODMUON",       "eleSel": "GOODelectrons",      "trigBits": 8,        "trigger": "TRIGGER",        "looseSel": "tth"},
}

# --- Histogram output suffixes per mode (from tools/datasets.py) ---
mode_map = MODE_MAP

doSyst = False

MVA_map = {
    "isGGH":   "MVA/output/classification_model_ggHcat_nov.root",
    "isVBF":   "MVA/output/classification_model_VBFcat_nov.root",
    #
    "isVlep":  "MVA/output/classification_model_VLcat_sept.root",
    "isTTlep": "MVA/output/classification_model_TTLcat_sept.root",
    #
    "isVhad":  "MVA/output/classification_model_VHcat_dec.root",
    "isVhadR": "MVA/output/classification_model_VHRcat_dec.root",    
    "isZinv":  "MVA/output/classification_model_Zinvcat_dec.root",
    "isTThad": "MVA/output/classification_model_TTHcat_dec.root",
}

def callMVAclassification(df):

    modelname = f"bdt_model_{mode_map[mode]}"
    if mode == "isVhadR": modelname = "bdt_model_VHcat"    # temporary
    fileName = MVA_map[mode]
    tmva_helper = helper_tmva.TMVAHelperXGB(fileName, modelname)
    print(tmva_helper.variables)
    dfWithMVA = tmva_helper.run_inference(df,"discrMVA")

    return dfWithMVA

MVA_map_had = {
    "isVhadR": ("MVA/output/resolvedW_matching_model_dec.root", "bdt_resolvedW", "discrWThad"),    
    "isTThad": ("MVA/output/resolvedTop_matching_model_dec.root", "bdt_resolvedTop", "discrTopThad"),
}


def callMVAhad(df, mvaKey=None):
    key = mvaKey if mvaKey else mode
    fileName, modelname, colname = MVA_map_had[key]
    tmva_helper = helper_tmva.TMVAHelperXGB(fileName, modelname)
    print(tmva_helper.variables)
    dfWithMVA = tmva_helper.run_inference(df, colname)
    return dfWithMVA

def defineGoodJets(df, JETStrk):
    return (df.Define("goodJetsAll","{}".format(JETStrk))
              .Define("nGoodJetsAll","Sum(goodJetsAll)*1.0f"))

def defineFatJetMasks(df, year, fatjet_tagger):
    return (df.Define("fatjet_muon_clean","fatJetMask(FatJet_muonIdx3SJ, index_Mu[0], index_Mu[1])")
              .Define("fatJetVeto_mask",'cleaningJetVetoMapMask(FatJet_eta,FatJet_phi,"{0}")'.format(year))
              .Define("dRfatjetH_mask","deltaRMask((Muon1Vec+Muon2Vec).Eta(),(Muon1Vec+Muon2Vec).Phi(),FatJet_eta,FatJet_phi)")
              .Define("dRfatjetMu1_mask","deltaRMask(Muon1Vec.Eta(),Muon1Vec.Phi(),FatJet_eta,FatJet_phi)")
              .Define("dRfatjetMu2_mask","deltaRMask(Muon2Vec.Eta(),Muon2Vec.Phi(),FatJet_eta,FatJet_phi)")
              .Define("FatJet_corrMass", fatjet_tagger["corrMass"])
              .Define("FatJet_corrMassTop", fatjet_tagger["corrMassTop"]))

def defineBoostedW(df, year, fatjet_tagger, goodboson_sel):
    """FatJet masks + boosted W candidate for isVhad/isVhadR."""
    df = defineFatJetMasks(df, year, fatjet_tagger)
    df = (df.Define("goodWjj","{}".format(goodboson_sel))
          .Define("hasFatJetW","(bool)(Sum(goodWjj)>0)")
          .Define("goodWjj_idx", "hasFatJetW ? (int)Nonzero(goodWjj)[0] : -1")
          )
    return df

def callMVAlep(df, lep, weightfile, outputname):

    MVAweights = weightfile
    tmva_helper = helper_tmva.TMVAHelperXML(MVAweights,lep)

#    print(tmva_helper.variables)
#    for c in tmva_helper.variables:
#        print(c, df.GetColumnType(c))

    df = tmva_helper.run_inferenceVec(df, outputname)

    return df

def dfwithSYST(df,year,mc):

    strWPID="M"
    strWPISO="T"

    df = (df.Define("SFmuon1_ID_Nom",'corr_sf.eval_muonIDSF("{0}", "nominal", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPID))
          .Define("SFmuon1_ID_Up",'corr_sf.eval_muonIDSF("{0}", "systup", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPID))
          .Define("SFmuon1_ID_Dn",'corr_sf.eval_muonIDSF("{0}", "systdown", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPID))
          .Define("SFmuon2_ID_Nom",'corr_sf.eval_muonIDSF("{0}", "nominal", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPID))
          .Define("SFmuon2_ID_Up",'corr_sf.eval_muonIDSF("{0}", "systup", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPID))
          .Define("SFmuon2_ID_Dn",'corr_sf.eval_muonIDSF("{0}", "systdown", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPID))
          #
          .Define("SFmuon1_ISO_Nom",'corr_sf.eval_muonISOSF("{0}", "nominal", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPISO))
          .Define("SFmuon1_ISO_Up",'corr_sf.eval_muonISOSF("{0}", "systup", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPISO))
          .Define("SFmuon1_ISO_Dn",'corr_sf.eval_muonISOSF("{0}", "systdown", Muon1_eta, Muon1_rawpt, "{1}")'.format(year,strWPISO))
          .Define("SFmuon2_ISO_Nom",'corr_sf.eval_muonISOSF("{0}", "nominal", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPISO))
          .Define("SFmuon2_ISO_Up",'corr_sf.eval_muonISOSF("{0}", "systup", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPISO))
          .Define("SFmuon2_ISO_Dn",'corr_sf.eval_muonISOSF("{0}", "systdown", Muon2_eta, Muon2_rawpt, "{1}")'.format(year,strWPISO))
        )

    df = (df.Define("SFmuon_Trig_Nom",'Muon1_trigMatch ? corr_sf.eval_muonTrigSF("nominal", Muon1_eta, Muon1_rawpt) : corr_sf.eval_muonTrigSF("nominal", Muon2_eta, Muon2_rawpt)')
          .Define("SFmuon_Trig_Up", 'Muon1_trigMatch ? corr_sf.eval_muonTrigSF("systup",  Muon1_eta, Muon1_rawpt) : corr_sf.eval_muonTrigSF("systup",  Muon2_eta, Muon2_rawpt)')
          .Define("SFmuon_Trig_Dn", 'Muon1_trigMatch ? corr_sf.eval_muonTrigSF("systdown",Muon1_eta, Muon1_rawpt) : corr_sf.eval_muonTrigSF("systdown",Muon2_eta, Muon2_rawpt)')
          )

    df = (df.Define("SFpu_Nom",'corr_sf.eval_puSF(Pileup_nTrueInt,"nominal")')
          .Define("SFpu_Up",'corr_sf.eval_puSF(Pileup_nTrueInt,"up")')
          .Define("SFpu_Dn",'corr_sf.eval_puSF(Pileup_nTrueInt,"down")')
          )

    # group per source — Vary propagates through to w_allSF
    df = (df.Define("w_muID",  "SFmuon1_ID_Nom  * SFmuon2_ID_Nom")
          .Define("w_muISO", "SFmuon1_ISO_Nom * SFmuon2_ISO_Nom")
          .Define("w_muTrig","SFmuon_Trig_Nom")
          )

    if (doSyst and mc>=0 and mc<20):
        df = (df.Vary("w_muID",  "ROOT::RVecD{SFmuon1_ID_Dn *SFmuon2_ID_Dn,  SFmuon1_ID_Up *SFmuon2_ID_Up}",  variationTags=["dn","up"], variationName="MuonID")
              .Vary("w_muISO", "ROOT::RVecD{SFmuon1_ISO_Dn*SFmuon2_ISO_Dn, SFmuon1_ISO_Up*SFmuon2_ISO_Up}", variationTags=["dn","up"], variationName="MuonISO")
              .Vary("w_muTrig","ROOT::RVecD{SFmuon_Trig_Dn, SFmuon_Trig_Up}", variationTags=["dn","up"], variationName="MuonTrig")
              .Vary("SFpu_Nom","ROOT::RVecD{SFpu_Dn, SFpu_Up}", variationTags=["dn","up"], variationName="PU")
              )

    df = df.Define("w_allSF", "w * SFpu_Nom * w_muID * w_muISO * w_muTrig")

    return df

def doCategories(df,mc,year):

    #mode = sys.argv[2]  # expected: isVBF, isGGH, isW, isZinv

    # ------------------------------
    # --- Common jet definitions ---
    # ------------------------------

    # --- Common jet selections ---
    if year == '2024' or year == '2025' or year == '2026':
        BJETSmedium = selections["BJETS"].format("UParTAK4B>"+str(btagParTM[year]))
        BJETSloose  = selections["BJETS"].format("UParTAK4B>"+str(btagParTL[year]))
    else:
        BJETSmedium = selections["BJETS"].format("PNetB>"+str(btagPNetBM[year]))
        BJETSloose  = selections["BJETS"].format("PNetB>"+str(btagPNetBL[year]))

    if year=='2024' or year=='2025' or year=='2026':
        JETS = selections["GOODJETSJME2024"].format("")
    else:
        JETS = selections["GOODJETSJME"].format("")

    JETStrk = selections["GOODJETStrk"].format("")

    # --- FatJet tagger (particleNet for v12, globalParT3 for v15) ---
    if year == '2024' or year == '2025' or year == '2026':
        fatjet_tagger = {
            "WvsQCD":      "FatJet_globalParT3_withMassWvsQCD",
            "ZvsQCD":      "FatJet_globalParT3_withMassZvsQCD",
            "TvsQCD":      "FatJet_globalParT3_withMassTopvsQCD",
            "corrMass":    "FatJet_globalParT3_massCorrX2p*FatJet_mass*(1-FatJet_rawFactor)",
            "corrMassTop": "FatJet_globalParT3_massCorrGeneric*FatJet_mass*(1-FatJet_rawFactor)",
        }
    else:
        fatjet_tagger = {
            "WvsQCD":      "FatJet_particleNetWithMass_WvsQCD",
            "ZvsQCD":      "FatJet_particleNetWithMass_ZvsQCD",
            "TvsQCD":      "FatJet_particleNetWithMass_TvsQCD",
            "corrMass":    "FatJet_particleNet_massCorr*FatJet_mass",
            "corrMassTop": "FatJet_particleNet_massCorr*FatJet_mass",
        }
    GOODboson   = selections["GOODboson"].format(**fatjet_tagger)
    GOODtop     = selections["GOODtop"].format(**fatjet_tagger)
    GOODWfatjet = selections["GOODWfatjet"].format(**fatjet_tagger)

    # ---------------------------------
    # --- Common lepton definitions ---
    # ---------------------------------

    cfg = mode_config[mode]

    muonSel = selections[cfg["muonSel"]]
    trigBitMask = cfg["trigBits"]

    eleSel = selections[cfg["eleSel"]]

    print("GOODMUON = ",muonSel)

    pairingModeVL = "MuonPairMode::Chi2"
    if doSynch: pairingModeVL = "MuonPairMode::LeadingPt"

    filterBits_type = df.GetColumnType("TrigObj_filterBits")
    #print(f"TrigObj_filterBits type: {filterBits_type}")
    if "ULong64_t" not in filterBits_type and "unsigned long long" not in filterBits_type:
        df = df.Redefine("TrigObj_filterBits","ROOT::VecOps::RVec<ULong64_t>(TrigObj_filterBits.begin(), TrigObj_filterBits.end())")

    #fix the muonPT it's 25 GeV for the one triggered
    df = (df.Define("fsrIdx_mu","pickFsrForMuons(Muon_fsrPhotonIdx, Muon_pt, FsrPhoton_pt, FsrPhoton_dROverEt2, FsrPhoton_relIso03)")
          .Redefine("Muon_pfRelIso04_all","isoCorrFSR(Muon_pfRelIso04_all, Muon_pt, fsrIdx_mu, FsrPhoton_pt)")
          .Redefine("Muon_miniPFRelIso_all","isoCorrFSRmini(Muon_miniPFRelIso_all, Muon_pt, fsrIdx_mu, FsrPhoton_pt)")
          .Define("goodMuons","{}".format(muonSel))
          .Define("nGoodMuons","(int) Sum(goodMuons)")
          .Filter("Sum(goodMuons)>=1","at least two good muons")
          .Define("goodMu_mt","mtVec(Muon_bsConstrainedPt[goodMuons], Muon_phi[goodMuons], PuppiMET_pt, PuppiMET_phi)")
          .Define("index_Mu",'getMuonIndices(Muon_bsConstrainedPt[goodMuons], Muon_eta[goodMuons], Muon_phi[goodMuons], Muon_charge[goodMuons], Muon_bsConstrainedPtErr[goodMuons], "{0}", goodMu_mt, {1})'.format(mode,pairingModeVL))
          .Filter("index_Mu[0]!= -1 and index_Mu[1]!= -1", "OS pair")
          .Define("idx_mu1","Nonzero(goodMuons)[index_Mu[0]]")   # index into the FULL Muon collection
          .Define("idx_mu2","Nonzero(goodMuons)[index_Mu[1]]")
          .Define("Muon1_rawpt","Muon_pt[idx_mu1]")
          .Define("Muon2_rawpt","Muon_pt[idx_mu2]")
          .Filter("(Muon1_rawpt > 26 || Muon2_rawpt > 26)","at least one >26 GeV to satisfy the trigger")
          .Define("Muon1_bsConstrainedChi2","Muon_bsConstrainedChi2[idx_mu1]")
          .Define("Muon2_bsConstrainedChi2","Muon_bsConstrainedChi2[idx_mu2]")
          .Define("Muon1_eta","Muon_eta[idx_mu1]") # those for SF can stay before fsr
          .Define("Muon2_eta","Muon_eta[idx_mu2]")
          .Define("Muon1_phi","Muon_phi[idx_mu1]")
          .Define("Muon2_phi","Muon_phi[idx_mu2]")
          .Define("trigMu_mask","ROOT::RVec<bool> m(TrigObj_id.size()); for(unsigned i=0;i<m.size();i++) m[i]=(TrigObj_id[i]==13 && (TrigObj_filterBits[i]&(unsigned long long){0})!=0); return m;".format(trigBitMask))
          .Define("Muon1_trigMatch","float dR1=999; for(unsigned i=0;i<TrigObj_eta.size();i++){if(!trigMu_mask[i]) continue; float dR=ROOT::VecOps::DeltaR(Muon1_eta,TrigObj_eta[i],Muon1_phi,TrigObj_phi[i]); if(dR<dR1) dR1=dR;} return dR1<0.1f;")
          .Define("Muon2_trigMatch","float dR2=999; for(unsigned i=0;i<TrigObj_eta.size();i++){if(!trigMu_mask[i]) continue; float dR=ROOT::VecOps::DeltaR(Muon2_eta,TrigObj_eta[i],Muon2_phi,TrigObj_phi[i]); if(dR<dR2) dR2=dR;} return dR2<0.1f;")
          .Filter("Muon1_trigMatch || Muon2_trigMatch", "at least one muon matched to trigger")
          .Define("Muon1_charge","Muon_charge[idx_mu1]")
          .Define("Muon2_charge","Muon_charge[idx_mu2]")
          .Define("Muon1_sip3d","Muon_sip3d[idx_mu1]")
          .Define("Muon2_sip3d","Muon_sip3d[idx_mu2]")
          .Define("Muon1_jetPtRel","Muon_jetPtRelv2[idx_mu1]")
          .Define("Muon2_jetPtRel","Muon_jetPtRelv2[idx_mu2]")
          .Define("Muon1_jetRelIso","Muon_jetRelIso[idx_mu1]")
          .Define("Muon2_jetRelIso","Muon_jetRelIso[idx_mu2]")
          .Define("Muon1Vec_", "MakeTLV(Muon_bsConstrainedPt[idx_mu1], Muon_eta[idx_mu1], Muon_phi[idx_mu1], muon_mass_)") # beam spotted corrected
          .Define("Muon2Vec_", "MakeTLV(Muon_bsConstrainedPt[idx_mu2], Muon_eta[idx_mu2], Muon_phi[idx_mu2], muon_mass_)")
          .Define("fsrIdx_mu1","fsrIdx_mu[idx_mu1]")
          .Define("fsrIdx_mu2","fsrIdx_mu[idx_mu2]")
#          .Define("FsrPH1_eta","fsrIdx_mu1>=0 ? FsrPhoton_eta[fsrIdx_mu1] : -1.f")
#          .Define("FsrPH2_eta","fsrIdx_mu2>=0 ? FsrPhoton_eta[fsrIdx_mu2] : -1.f")
#          .Define("FsrPH1_relIso03","fsrIdx_mu1>=0 ? FsrPhoton_relIso03[fsrIdx_mu1] : -1.f")
#          .Define("FsrPH2_relIso03","fsrIdx_mu2>=0 ? FsrPhoton_relIso03[fsrIdx_mu2] : -1.f")
#          .Define("FsrPH1_dROverEt2","fsrIdx_mu1>=0 ? FsrPhoton_dROverEt2[fsrIdx_mu1] : -1.f")
#          .Define("FsrPH2_dROverEt2","fsrIdx_mu2>=0 ? FsrPhoton_dROverEt2[fsrIdx_mu2] : -1.f")
#          .Define("FsrPH_pt_ratio0","fsrIdx_mu1>=0 ? FsrPhoton_pt[fsrIdx_mu1]/Muon1_rawpt : -1.f")
#          .Define("FsrPH_pt_ratio1","fsrIdx_mu2>=0 ? FsrPhoton_pt[fsrIdx_mu2]/Muon2_rawpt : -1.f")
          .Define("Muon1Vec", "MakeTLVSum(Muon1Vec_ ,fsrIdx_mu1, FsrPhoton_pt, FsrPhoton_eta, FsrPhoton_phi)") # beam spotted & FSR corrected
          .Define("Muon2Vec", "MakeTLVSum(Muon2Vec_ ,fsrIdx_mu2, FsrPhoton_pt, FsrPhoton_eta, FsrPhoton_phi)")
          .Define("Muon1_pt","Muon1Vec.Pt()")
          .Define("Muon2_pt","Muon2Vec.Pt()")
          .Define("classify","topology(Muon1_eta, Muon2_eta)")
          ###
          # Jet_puIdDisc only for nanov15
          .Define("jetVeto_mask",'cleaningJetVetoMapMask(Jet_eta,Jet_phi,"{0}")'.format(year))
          #
#          .Define("jetMuon_mask", "cleaningMask(Muon_jetIdx[goodMuons],nJet)")
          .Define("dRjetMu1_mask","deltaRMask((Muon1Vec).Eta(),(Muon1Vec).Phi(),Jet_eta,Jet_phi,0.4)")
          .Define("dRjetMu2_mask","deltaRMask((Muon2Vec).Eta(),(Muon2Vec).Phi(),Jet_eta,Jet_phi,0.4)")
          .Define("dRjetVlep1_mask","Jet_eta")
          .Define("dRjetVlep2_mask","Jet_eta")
          #
          .Define("goodElectrons","{}".format(eleSel))
#          .Define("jetEle_mask", "cleaningMask(Electron_jetIdx[goodElectrons],nJet)")
          #
          .Define("BJETS", f"{BJETSmedium}")
          .Define("BJETSloose", f"{BJETSloose}")
          )

    if mc>0:
        df = (df.Define("Muon1_genPartFlav","Muon_genPartFlav[idx_mu1]")
              .Define("Muon2_genPartFlav","Muon_genPartFlav[idx_mu2]")
              .Define("Muon1_genOrigin","genOriginPdg(Muon_genPartIdx[idx_mu1], GenPart_pdgId, GenPart_genPartIdxMother)")
              .Define("Muon2_genOrigin","genOriginPdg(Muon_genPartIdx[idx_mu2], GenPart_pdgId, GenPart_genPartIdxMother)")
              .Define("pairFromHiggs","Muon1_genOrigin==25 && Muon2_genOrigin==25")
              .Define("boson_genMassZ","getGenPart_boson(GenPart_mass, GenPart_status, GenPart_pdgId, GenPart_genPartIdxMother, 23)")
              .Define("boson_genPtZ","getGenPart_boson(GenPart_pt, GenPart_status, GenPart_pdgId, GenPart_genPartIdxMother, 23)")
              .Redefine("boson_ptWeight","(float)computeDYturbo(boson_genPtZ, boson_genMassZ)")
#              .Define("higgs_genPtLHE","getLHEPart_boson(LHEPart_pt, LHEPart_status, LHEPart_pdgId, 25)")
#              .Define("boson_genPtLHE","getLHEPart_boson(LHEPart_pt, LHEPart_status, LHEPart_pdgId, 23)")
              )

    # --- Reusable blocks ---

    if cfg["looseSel"] == "tth":
        n_looseEle = f"Sum({selections['GOODelectronsTTHloose']})"
        q_looseEle  = "Sum(Electron_charge[{}])".format(selections['GOODelectronsTTHloose'])
        n_looseMu  = f"Sum({selections['GOODMUONTTHloose']})"
        q_looseMu  = "Sum(Muon_charge[{}])".format(selections['GOODMUONTTHloose'])
    else:
        n_looseEle = f"Sum({selections['VETOelectrons']})"
        q_looseEle  = "Sum(Electron_charge[VETOelectrons])"
        n_looseMu  = f"Sum({selections['VETOmuons']})"
        q_looseMu   = "Sum(Muon_charge[VETOmuons])"

    n_goodEle  = "Sum(goodElectrons)"
    q_goodEle  = "Sum(Electron_charge[goodElectrons])"
    n_goodMu   = "Sum(goodMuons)"
    q_goodMu   = "Sum(Muon_charge[goodMuons])"

    freeOfZ    = "freeOfZ(Muon_bsConstrainedPt[goodMuons], Muon_eta[goodMuons], Muon_phi[goodMuons], Muon_charge[goodMuons], muon_mass_)"
    freeOfZee  = "freeOfZ(Electron_pt[goodElectrons], Electron_eta[goodElectrons], Electron_phi[goodElectrons], Electron_charge[goodElectrons], ele_mass_)"
    n_allJets  = "Sum(goodJetsAll)*1.0f"

    mu_veto = [
        ("FILTER", f"({n_looseMu}==2 && {n_goodMu}==2 && {q_goodMu}==0)", "no extra muons, only 2 OS charge"),
        ]

    ele_veto = [
        ("FILTER", f"({n_looseEle}==0)", "no extra electrons"),
    ]

    bjet_veto = [
        ("FILTER", "Sum(BJETS)==0 && Sum(BJETSloose)<2", "events vetoed if at least 1bM and 2bL"),
    ]

    bjet = [
        ("FILTER", "Sum(BJETS)>0 or Sum(BJETSloose)>1", "events with at least 1bM or 2bL"),
    ]

    met_filters = [
        ("FILTER", "PuppiMET_pt>150", "MET > 150"),
        ("FILTER", selections["METFilters"], "apply MET filters"),
    ]

    met_veto = [
        ("FILTER", "PuppiMET_pt<150", "MET < 150"),
        ("FILTER", selections["METFilters"], "apply MET filters"),
    ]

    met_quality = [
        ("FILTER", selections["METFilters"], "apply MET filters"),
    ]

    jet_veto = [
        ("FILTER", "Sum(goodJetsAll)<2 || !( Mjj>400 && dEtaJJ>2.5 && (jetVBF1_Pt > 35 || jetVBF2_Pt > 35))", "M_{jj} < 400 GeV or abs(dEtaJJ)<2.5 or both jets below 35GeV"),
    ]

    # --- VBF-specific filters (add the ones you use in doCategories/isVBF) ---
    vbf_filters = [
        ("FILTER", "Sum(goodJetsAll)>1", "at least 2 jets"),
        ("FILTER", "index_VBFJets[0]!= -1 and index_VBFJets[1]!= -1", "both VBF jets"),
        ("FILTER", "dEtaJJ>2.5", "|dEta_{jj}| > 2.5"),
#        ("FILTER", "(jetVBF1_Eta*jetVBF2_Eta) < 0 ", "opposite hemisphere"), # SYNCH COMMENT
        ("FILTER", "(jetVBF1_Pt > 35 || jetVBF2_Pt > 35) && jetVBF1_Pt > 25 && jetVBF2_Pt > 25","at least one > 35 GeV and both above 25"),
        ("FILTER", "Mjj>400", "M_{jj} > 400 GeV")
    ]

    # --- Category recipes ---
    # PUT first the things that cut most of the events i.e. met in Zinv
    categories = {
        "isGGH":       mu_veto + ele_veto + bjet_veto + jet_veto + met_quality, # + met_veto, # TO add the Vhad veto (fatJet & ptHmm>100)  # SYNCH COMMENT
        "isVBF":       mu_veto + ele_veto + bjet_veto + vbf_filters + met_quality, # + met_veto, # TO add the Vhad veto (fatJet & ptHmm>100)  # SYNCH COMMENT
        # apply met_filters for VH or ttH
        "isZinv":      mu_veto + ele_veto + bjet_veto + met_filters,
        "isVlep":      bjet_veto,
        "isVhad":      mu_veto + ele_veto + bjet_veto + met_veto,
        "isTTlep":     bjet,
        "isTThad":     mu_veto + ele_veto + bjet,
    }

    # ---------
    # ---  SPECIFIC THINGS for each MODE
    # ---------

    if mode == "isZinv":

        df= (df.Define("METFilters","{}".format(selections["METFilters"]))
             .Filter("METFilters>0","Pass MET filters")
             .Define("dPhiMETH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),PuppiMET_phi)")
             .Define("RPt","getRpt(Muon1Vec, Muon2Vec, MakeTLV(PuppiMET_pt,0,PuppiMET_phi,0), TLorentzVector())")
             )
        df = defineGoodJets(df, JETStrk)

    elif mode == "isVhad":

        df = defineGoodJets(df, JETStrk)
        df = defineBoostedW(df, year, fatjet_tagger, GOODboson)

        # boosted-only W variables
        df= (df.Filter("hasFatJetW","at least one W (boosted)")
             .Define("goodWjj_mass", "FatJet_corrMass[goodWjj_idx]")
             .Define("goodWjj_discr", f"{fatjet_tagger['WvsQCD']}[goodWjj_idx]")
             .Define("goodWjj_pt",  "FatJet_pt[goodWjj_idx]")
             .Define("goodWjj_eta", "FatJet_eta[goodWjj_idx]")
             .Define("goodWjj_phi", "FatJet_phi[goodWjj_idx]")
             .Define("dEtaWjjH","abs((Muon1Vec+Muon2Vec).Eta()-goodWjj_eta)")
             .Define("dPhiWjjH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),goodWjj_phi)")
             .Define("RPt","getRpt(Muon1Vec, Muon2Vec, MakeTLV(goodWjj_pt,goodWjj_eta,goodWjj_phi,goodWjj_mass), TLorentzVector())")
              )

    elif mode == "isVhadR":

        df = defineGoodJets(df, JETStrk)
        df = defineBoostedW(df, year, fatjet_tagger, GOODboson)

        # resolved W->jj: best AK4 pair matching m_W (must come before goodWjj_mass etc. which use it as fallback)
        df= (df.Define("resolvedWjj_result","getResolvedWjj(Jet_pt, Jet_eta, Jet_phi, Jet_mass, goodJetsAll)")
             .Define("resolvedWjj_idx0","resolvedWjj_result[0]")
             .Define("resolvedWjj_idx1","resolvedWjj_result[1]")
             .Define("resolvedWjj_chi2","resolvedWjj_result[2]>=0 ? (float)resolvedWjj_result[2]/100.f : 999.f")
             .Define("resolvedWVec", "resolvedWjj_idx0>=0 ? "
                     "MakeTLV(Jet_pt[resolvedWjj_idx0], Jet_eta[resolvedWjj_idx0], Jet_phi[resolvedWjj_idx0], Jet_mass[resolvedWjj_idx0]) + "
                     "MakeTLV(Jet_pt[resolvedWjj_idx1], Jet_eta[resolvedWjj_idx1], Jet_phi[resolvedWjj_idx1], Jet_mass[resolvedWjj_idx1]) : TLorentzVector()")
             .Define("resolvedWjj_mass","(float)resolvedWVec.M()")
             .Define("resolvedWjj_dR","resolvedWjj_idx0>=0 ? (float)ROOT::VecOps::DeltaR("
                     "Jet_eta[resolvedWjj_idx0], Jet_eta[resolvedWjj_idx1],"
                     "Jet_phi[resolvedWjj_idx0], Jet_phi[resolvedWjj_idx1]) : -1.f")
             .Define("resolvedWjj_dEta","resolvedWjj_idx0>=0 ? "
                     "(float)abs(Jet_eta[resolvedWjj_idx0]-Jet_eta[resolvedWjj_idx1]) : -1.f")
             .Define("resolvedWjj_dPhi","resolvedWjj_idx0>=0 ? "
                     "(float)deltaPhi(Jet_phi[resolvedWjj_idx0],Jet_phi[resolvedWjj_idx1]) : -99")
             .Define("resolvedWjj_pt0","resolvedWjj_idx0>=0 ? (float)Jet_pt[resolvedWjj_idx0] : -1.f")
             .Define("resolvedWjj_pt1","resolvedWjj_idx1>=0 ? (float)Jet_pt[resolvedWjj_idx1] : -1.f")
             .Define("hasResolvedW","!hasFatJetW && resolvedWjj_idx0>=0")
             )

        # boosted/resolved unified variables (resolved columns now available as fallback)
        df= (df.Define("goodWjj_mass", "hasFatJetW ? FatJet_corrMass[goodWjj_idx] : resolvedWjj_mass")
             .Define("goodWjj_pt",  "hasFatJetW ? FatJet_pt[goodWjj_idx]  : (float)resolvedWVec.Pt()")
             .Define("goodWjj_eta", "hasFatJetW ? FatJet_eta[goodWjj_idx] : (float)resolvedWVec.Eta()")
             .Define("goodWjj_phi", "hasFatJetW ? FatJet_phi[goodWjj_idx] : (float)resolvedWVec.Phi()")
             .Define("dEtaWjjH","abs((Muon1Vec+Muon2Vec).Eta()-goodWjj_eta)")
             .Define("dPhiWjjH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),goodWjj_phi)")
             .Define("RPt","getRpt(Muon1Vec, Muon2Vec, MakeTLV(goodWjj_pt,goodWjj_eta,goodWjj_phi,goodWjj_mass), TLorentzVector())")
             )

        df = callMVAhad(df)
        df = df.Define("goodWjj_discr", f"hasFatJetW ? {fatjet_tagger['WvsQCD']}[goodWjj_idx] : discrWThad")
        df = df.Filter("hasResolvedW and abs(goodWjj_mass-80)>40 ","at least one W (resolved)")

        if mc>0:
            df = (df.Define("resolvedW_jet1_genJetIdx",
                            "resolvedWjj_idx0>=0 ? (int)Jet_genJetIdx[resolvedWjj_idx0] : -1")
                  .Define("resolvedW_jet2_genJetIdx",
                          "resolvedWjj_idx1>=0 ? (int)Jet_genJetIdx[resolvedWjj_idx1] : -1")
                  .Define("resolvedW_jet1_partonFlavour",
                          "resolvedWjj_idx0>=0 ? (int)Jet_partonFlavour[resolvedWjj_idx0] : 0")
                  .Define("resolvedW_jet2_partonFlavour",
                          "resolvedWjj_idx1>=0 ? (int)Jet_partonFlavour[resolvedWjj_idx1] : 0")
                  .Define("resolvedW_jet1_genVmom",
                          "resolvedWjj_idx0>=0 ? jetGenOriginV(resolvedWjj_idx0, Jet_genJetIdx,"
                          " GenJet_eta, GenJet_phi,"
                          " GenPart_eta, GenPart_phi, GenPart_pdgId, GenPart_genPartIdxMother, GenPart_status) : 0")
                  .Define("resolvedW_jet2_genVmom",
                          "resolvedWjj_idx1>=0 ? jetGenOriginV(resolvedWjj_idx1, Jet_genJetIdx,"
                          " GenJet_eta, GenJet_phi,"
                          " GenPart_eta, GenPart_phi, GenPart_pdgId, GenPart_genPartIdxMother, GenPart_status) : 0")
                  .Define("resolvedW_genMatched",
                          "(abs(resolvedW_jet1_genVmom)==24 || abs(resolvedW_jet1_genVmom)==23)"
                          " && resolvedW_jet1_genVmom==resolvedW_jet2_genVmom")
                  )

    elif mode == "isVlep":

	# Define leptonic category conditions
        category_map = {
            1: f"({n_looseEle}==1 && {n_goodEle}==1 && {n_goodMu}==2 && {q_goodMu}==0 && {n_looseMu}==2)",  # W→e  (WH)
            2: f"({n_goodEle}>0 && {q_looseEle}==0 && {n_looseEle}==2 && {q_goodMu}==0 && {n_looseMu}==2)", # Z→ee (ZH)
            3: f"({n_looseEle}==0 && {n_goodMu}==3 && {n_looseMu}==3 && abs({q_goodMu})==1 && {freeOfZ})",  # W→μ  (WH)
            4: f"({n_looseEle}==0 && {n_goodMu}>=2 && {n_looseMu}==4 && {q_looseMu}==0)",                   # Z→μμ (ZH)
        }

        # Build a single expression with nested ternaries
        expr = " : ".join([f"({cond})?{cat}" for cat, cond in category_map.items()]) + " : 0"

        # 3 muons The charge of the three leptons must add up to ±1
        # At least one μ+μ− pair must have an invariant mass between 110 and 150 GeV
        # In 3μ events, the non-Higgs-candidate μ+μ− pair (μμOS) must not have an invariant mass between 81 and 101 GeV, to suppress WZ and Z+jets backgrounds
        # in 4μ events, if 2 inZ are found then discard

        df= (df.Define("idx_goodEls", "Nonzero(goodElectrons)")
             .Define("category", f"(int)({expr})")
             .Filter("category > 0", "Has valid category") # “discard events with no category”
             .Define("idxExtraMu", "pickExtraMu(Muon_bsConstrainedPt[goodMuons], index_Mu[0],index_Mu[1])")
             .Define("isEle", "(category==1 || category==2) && idx_goodEls.size() > 0")
             .Define("isMu",  "(category==3 || category==4) && idxExtraMu[0]!= -1")
             .Define("isEleZ", "(category==2) && idx_goodEls.size() > 1")
             .Define("isMuZ",  "(category==4) && idxExtraMu.size()>1 && idxExtraMu[1]!= -1")
             .Define("Muon1_promptMVA","Muon_promptMVA[idx_mu1]")
             .Define("Muon2_promptMVA","Muon_promptMVA[idx_mu2]")
             #
             #
             .Define("Lepton_Pt","isEle ? Electron_pt[idx_goodEls[0]]: isMu ? Muon_bsConstrainedPt[goodMuons][idxExtraMu[0]]: -1 ")
             .Define("Lepton_Eta","isEle ? Electron_eta[idx_goodEls[0]]: isMu ? Muon_eta[goodMuons][idxExtraMu[0]]: -1 ")
             .Define("Lepton_Phi","isEle ? Electron_phi[idx_goodEls[0]]: isMu ? Muon_phi[goodMuons][idxExtraMu[0]]: -1 ")
             .Define("Lepton_charge","isEle ? Electron_charge[idx_goodEls[0]]: isMu ? Muon_charge[goodMuons][idxExtraMu[0]]: -1 ")
             .Define("Lep1Vec", "Lepton_Pt>0 ? MakeTLV(Lepton_Pt, Lepton_Eta, Lepton_Phi, (isEle ? ele_mass_: muon_mass_)): TLorentzVector()")
             .Define("Lepton_sip3d","isEle ? Electron_sip3d[idx_goodEls[0]]: isMu ? Muon_sip3d[goodMuons][idxExtraMu[0]]: -1 ")
             .Define("Lepton_promptMVA","isEle ? Electron_promptMVA[idx_goodEls[0]]: isMu ? Muon_promptMVA[goodMuons][idxExtraMu[0]]: -1 ")
             #
             .Define("Lepton2_Pt","isEleZ ? Electron_pt[idx_goodEls[1]]: isMuZ ? Muon_bsConstrainedPt[goodMuons][idxExtraMu[1]]: -1 ")
             .Define("Lepton2_Eta","isEleZ ? Electron_eta[idx_goodEls[1]]: isMuZ ? Muon_eta[goodMuons][idxExtraMu[1]]: -1 ")
             .Define("Lepton2_Phi","isEleZ ? Electron_phi[idx_goodEls[1]]: isMuZ ? Muon_phi[goodMuons][idxExtraMu[1]]: -1 ")
             .Define("Lepton2_charge","isEleZ ? Electron_charge[idx_goodEls[1]]: isMuZ ? Muon_charge[goodMuons][idxExtraMu[1]]: -1 ")
             .Define("Lep2Vec", "Lepton2_Pt>0 ? MakeTLV(Lepton2_Pt, Lepton2_Eta, Lepton2_Phi, (isEle ? ele_mass_:  muon_mass_)): TLorentzVector()")
             .Define("Lepton2_sip3d","isEleZ ? Electron_sip3d[idx_goodEls[1]]: isMuZ ? Muon_sip3d[goodMuons][idxExtraMu[1]]: -1 ")
             .Define("Lepton2_promptMVA","isEleZ ? Electron_promptMVA[idx_goodEls[1]]: isMuZ ? Muon_promptMVA[goodMuons][idxExtraMu[1]]: -1 ")
             #
             .Define("MetVec", "MakeTLV(PuppiMET_pt,0,PuppiMET_phi,0)")
             .Define("VBoson","(isEleZ or isMuZ) ? Lep1Vec+Lep2Vec : (isEle or isMu) ? Lep1Vec+MetVec: TLorentzVector()")
             .Define("VMass","(isEleZ or isMuZ) ? VBoson.M() : (isEle or isMu) ? mt(Lepton_Pt, Lepton_Phi, PuppiMET_pt, PuppiMET_phi): -1 ")
             .Define("dEtaVH","(isEleZ or isMuZ) ? abs((Muon1Vec+Muon2Vec).Eta()-VBoson.Eta()): (isEle or isMu) ? abs((Muon1Vec+Muon2Vec).Eta()-Lepton_Eta) : -1")
             .Define("dPhiVH","(isEleZ or isMuZ) ? deltaPhi((Muon1Vec+Muon2Vec).Phi(),VBoson.Phi()): (isEle or isMu) ? deltaPhi((Muon1Vec+Muon2Vec).Phi(),VBoson.Phi()) : -999")
             .Define("RPt","getRpt(Muon1Vec, Muon2Vec, VBoson, TLorentzVector())")
             #
             .Redefine("dRjetVlep1_mask","Lepton_Pt>0 ? deltaRMask(Lepton_Eta,Lepton_Phi,Jet_eta,Jet_phi,0.4): deltaRMask(Jet_eta)")
             .Redefine("dRjetVlep2_mask","Lepton2_Pt>0 ? deltaRMask(Lepton2_Eta,Lepton2_Phi,Jet_eta,Jet_phi,0.4): deltaRMask(Jet_eta)")
             .Redefine("BJETS",      f"{BJETSmedium}")
             .Redefine("BJETSloose", f"{BJETSloose}")
             .Define("goodJetsAll","{}".format(JETStrk))
             .Define("nGoodJetsAll","Sum(goodJetsAll)*1.0f")
#             .Define("m_wrongOSSF","wrongOSSFmass(Muon_bsConstrainedPt[goodMuons], Muon_eta[goodMuons], Muon_phi[goodMuons], Muon_charge[goodMuons], index_Mu[0],index_Mu[1])")
#             .Define("dPhiLepH","abs(deltaPhi((Muon1Vec+Muon2Vec).Phi(),Lepton_Phi))")
             )

        if mc>0:
            df = df.Define("Lepton_genPartFlav","isEle ? Electron_genPartFlav[idx_goodEls[0]]: isMu ? Muon_genPartFlav[goodMuons][idxExtraMu[0]]: -1 ")

    elif mode == "isTTlep":

        # Define leptonic category conditions
        # for the dilepton e-mu can add the OS charge constraint from the 2W
        category_map = {
            1: f"({n_looseEle}==1 && {n_goodEle}==1 && {n_goodMu}==2 && {q_goodMu}==0 && {n_looseMu}==2)",                                  # W→e  (TTH semilep)
            2: f"({n_goodEle}>0 && {n_looseEle}==2 && {q_looseEle}==0 && {n_goodMu}==2 && {q_goodMu}==0 && {n_looseMu}==2) && {freeOfZee}", # 2W→e  (TTH dilep)
            3: f"({n_looseEle}==0 && {n_goodMu}==3 && abs({q_goodMu})==1 && {n_looseMu}==3 && {freeOfZ})",                                  # W→μ  (TTH semilep)
            4: f"({n_looseEle}==0 && {n_goodMu}>=3 && {n_looseMu}==4 && {q_looseMu}==0 && {freeOfZ})",                                      # 2W→μ (TTH dilep)
            5: f"({n_looseEle}==1 && {n_goodEle}==1 && {n_goodMu}>=2 && {n_looseMu}==3 && abs({q_looseMu})==1 && {freeOfZ})",               # W→eW→μ (TTH dilep)
        }

        # Build a single expression with nested ternaries
        expr = " : ".join([f"({cond})?{cat}" for cat, cond in category_map.items()]) + " : 0"

        # 3 muons The charge of the three leptons must add up to ±1
        # At least one μ+μ− pair must have an invariant mass between 110 and 150 GeV
        # In 3μ events, the non-Higgs-candidate μ+μ− pair (μμOS) must not have an invariant mass between 81 and 101 GeV, to suppress WZ and Z+jets backgrounds

        df= (df.Define("idx_goodEls", "Nonzero(goodElectrons)")
             #
             .Define("category", f"(int)({expr})")
             .Filter("category > 0", "Has valid category")
             .Define("idxExtraMu", "pickExtraMu(Muon_bsConstrainedPt[goodMuons], index_Mu[0],index_Mu[1])")
             .Define("isEle", "(category==1 || category==2) && idx_goodEls.size() > 0")
             .Define("isMu",  "(category==3 || category==4) && idxExtraMu.size()>0 && idxExtraMu[0]!= -1")
             .Define("is2Ele", "(category==2) && idx_goodEls.size() > 1")
             .Define("is2Mu",  "(category==4) && idxExtraMu.size()>1 && idxExtraMu[1]!= -1")
             .Define("is1Ele1Mu",  "(category==5) && idxExtraMu.size()>0 && idxExtraMu[0]!= -1 && idx_goodEls.size() > 0")
             .Define("isEleLead","is1Ele1Mu && Electron_pt[idx_goodEls[0]] > Muon_bsConstrainedPt[goodMuons][idxExtraMu[0]]")
             .Define("Muon1_promptMVA","Muon_promptMVA[idx_mu1]")
             .Define("Muon2_promptMVA","Muon_promptMVA[idx_mu2]")
             #
             .Define("Lepton_Pt","isEle ? Electron_pt[idx_goodEls[0]]: isMu ? Muon_bsConstrainedPt[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_pt[idx_goodEls[0]]: Muon_bsConstrainedPt[goodMuons][idxExtraMu[0]]) : -1 ")
             .Define("Lepton_Eta","isEle ? Electron_eta[idx_goodEls[0]]: isMu ? Muon_eta[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_eta[idx_goodEls[0]]: Muon_eta[goodMuons][idxExtraMu[0]]) : -10 ")
             .Define("Lepton_Phi","isEle ? Electron_phi[idx_goodEls[0]]: isMu ? Muon_phi[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_phi[idx_goodEls[0]]: Muon_phi[goodMuons][idxExtraMu[0]]) : -99 ")
             .Define("Lepton_charge","isEle ? Electron_charge[idx_goodEls[0]]: isMu ? Muon_charge[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_charge[idx_goodEls[0]]: Muon_charge[goodMuons][idxExtraMu[0]]) : -99 ")
             .Define("Lepton_promptMVA","isEle ? Electron_promptMVA[idx_goodEls[0]]: isMu ? Muon_promptMVA[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_promptMVA[idx_goodEls[0]]: Muon_promptMVA[goodMuons][idxExtraMu[0]]) : -1 ")
             .Define("Lepton_sip3d","isEle ? Electron_sip3d[idx_goodEls[0]]: isMu ? Muon_sip3d[goodMuons][idxExtraMu[0]]: is1Ele1Mu ? (isEleLead ? Electron_sip3d[idx_goodEls[0]]: Muon_sip3d[goodMuons][idxExtraMu[0]]) :  -1 ")
             .Define("mt","(isEle or isMu or is1Ele1Mu) ? mt(Lepton_Pt, Lepton_Phi, PuppiMET_pt, PuppiMET_phi): -1 ")
             #
             .Define("Lepton2_Pt","is2Ele ? Electron_pt[idx_goodEls[1]]: is2Mu ? Muon_bsConstrainedPt[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_bsConstrainedPt[goodMuons][idxExtraMu[0]]: Electron_pt[idx_goodEls[0]]) :  -1 ")
             .Define("Lepton2_Eta","is2Ele ? Electron_eta[idx_goodEls[1]]: is2Mu ? Muon_eta[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_eta[goodMuons][idxExtraMu[0]]: Electron_eta[idx_goodEls[0]]) : -10 ")
             .Define("Lepton2_Phi","is2Ele ? Electron_phi[idx_goodEls[1]]: is2Mu ? Muon_phi[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_phi[goodMuons][idxExtraMu[0]]: Electron_phi[idx_goodEls[0]]) : -99 ")
             .Define("Lepton2_charge","is2Ele ? Electron_charge[idx_goodEls[1]]: is2Mu ? Muon_charge[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_charge[goodMuons][idxExtraMu[0]]: Electron_charge[idx_goodEls[0]]) : -99 ")
             .Define("Lepton2_sip3d","is2Ele ? Electron_sip3d[idx_goodEls[1]]: is2Mu ? Muon_sip3d[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_sip3d[goodMuons][idxExtraMu[0]]: Electron_sip3d[idx_goodEls[0]]) : -1 ")
             .Define("Lepton2_promptMVA","is2Ele ? Electron_promptMVA[idx_goodEls[1]]: is2Mu ? Muon_promptMVA[goodMuons][idxExtraMu[1]]: is1Ele1Mu ? (isEleLead ? Muon_promptMVA[goodMuons][idxExtraMu[0]]: Electron_promptMVA[idx_goodEls[0]]) : -1 ")
             #
             .Redefine("dRjetVlep1_mask","Lepton_Pt>0 ? deltaRMask(Lepton_Eta,Lepton_Phi,Jet_eta,Jet_phi,0.4): deltaRMask(Jet_eta)")
             .Redefine("dRjetVlep2_mask","Lepton2_Pt>0 ? deltaRMask(Lepton2_Eta,Lepton2_Phi,Jet_eta,Jet_phi,0.4): deltaRMask(Jet_eta)")
             .Redefine("BJETS",      f"{BJETSmedium}")
             .Redefine("BJETSloose", f"{BJETSloose}")
             .Define("goodJetsAll","{}".format(JETStrk))
             .Define("nGoodJetsAll","Sum(goodJetsAll)*1.0f")
             .Filter("(nGoodJetsAll>0 && (category==2 || category==4 || category==5)) || (nGoodJetsAll>2 && (category==1 || category==3))","Njet >0 for dileptons or > 2 for single lepton")
             .Define("bJet_pt",  "Jet_pt[BJETS]")
             .Define("bJet_eta", "Jet_eta[BJETS]")
             .Define("bJet_phi", "Jet_phi[BJETS]")
             .Define("mindR_H_BJet","MinDeltaRToJets((Muon1Vec+Muon2Vec),bJet_pt,bJet_eta,bJet_phi)")
             .Define("LeadBJetVec","bJet_pt.size()>0 ? MakeTLV(bJet_pt[0], bJet_eta[0], bJet_phi[0], 0) : TLorentzVector()")
             .Define("LeadBMJetPt","bJet_pt[0]")
             .Define("dR_H_LeadB","bJet_pt.size()>0 ? (Muon1Vec+Muon2Vec).DeltaR(LeadBJetVec) : -1")
             .Define("mbb","bJet_pt.size()>1 ? ( MakeTLV(bJet_pt[0],bJet_eta[0],bJet_phi[0],0)+MakeTLV(bJet_pt[1],bJet_eta[1],bJet_phi[1],0) ).M(): -1")
             #
             .Define("MetVec", "MakeTLV(PuppiMET_pt,0,PuppiMET_phi,0)")
             .Define("dEtaLepH","abs((Muon1Vec+Muon2Vec).Eta()-Lepton_Eta)")
             .Define("dPhiLepH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),Lepton_Phi)")
             .Define("dPhiMETH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),PuppiMET_phi)")
             .Define("MetBisectorProj","metBisectorProjection(Muon1Vec, Muon2Vec, MetVec)")
             #
             .Define("hardestGoodJet_idx","hardest_pt_idx(Jet_pt[goodJetsAll])")
             .Define("Jet1_Pt","Jet_pt[goodJetsAll][hardestGoodJet_idx]")
#             .Filter("Jet1_Pt>35")
             .Define("Jet1_Eta","Jet_eta[goodJetsAll][hardestGoodJet_idx]")
             .Define("JetAll_Eta","Jet_eta[goodJetsAll]")
             .Define("HT", "ROOT::VecOps::Sum(Jet_pt[goodJetsAll])")
             .Define("Centrality","(HT>0) ? HT / Sum(sqrt(Jet_pt[goodJetsAll]*Jet_pt[goodJetsAll]*cosh(Jet_eta[goodJetsAll])*cosh(Jet_eta[goodJetsAll]))) : -1")
             .Define("Sphericity","transverseSphericity(Jet_pt[goodJetsAll], Jet_phi[goodJetsAll])")
             .Define("dEta_j1j2","category==3 ? abs(Jet_eta[goodJetsAll][0]-Jet_eta[goodJetsAll][1]): -1 ")
             .Define("ST", "(is2Ele || is2Mu || is1Ele1Mu) ? (HT + PuppiMET_pt + Lepton_Pt + Lepton2_Pt): (HT + PuppiMET_pt + Lepton_Pt)")
             )

        if mc>0:
            df = df.Define("Lepton_genPartFlav","isEle ? Electron_genPartFlav[idx_goodEls[0]]: isMu ? Muon_genPartFlav[goodMuons][idxExtraMu[0]]: -1 ")


    elif mode == "isTThad":

        myTOP = GOODtop
        myW = GOODWfatjet
        n_top = f"Sum({myTOP})"
        n_W = f"Sum({myW})"

        category_map = {
            1: f"({n_top}>=1)",     # with  TOP pt > 400 GeV
            2: f"({n_W}>=1 && {n_top}==0)",    # with W pt > 200 GeV
            3: f"({n_top}==0 && {n_W}==0)",    # fully resolved   at least three jets
        }

        # Build a single expression with nested ternaries
        expr = f"({category_map[1]}) ? 1 : (({category_map[2]}) ? 2 : (({category_map[3]}) ? 3 : 0))"

        df = defineGoodJets(df, JETStrk)
        df = defineFatJetMasks(df, year, fatjet_tagger)

        df= (df.Define("goodW","{}".format(myW)).Define("goodW_idx", "Nonzero(goodW)[0]")
             .Define("goodTOP","{}".format(myTOP)).Define("goodTOP_idx", "Nonzero(goodTOP)[0]")
             .Define("category", f"(int)({expr})")
             .Filter("category > 0", "Has valid category")
             ####
             .Filter("category==1 || category==2 || (category==3 && Sum(goodJetsAll)>2)")
             ##### for category 1 and 2
             .Define("WTopJetMass","(category==1) ? FatJet_corrMassTop[goodTOP_idx]: (category==2) ? FatJet_corrMass[goodW_idx]: 0.f")
             .Define("WTopJetDiscr",f"(category==1) ? ({fatjet_tagger['TvsQCD']}[goodTOP_idx]): (category==2) ? ({fatjet_tagger['WvsQCD']}[goodW_idx]): 0.f")
             .Define("WTopJetPt","(category==1) ? (float)FatJet_pt[goodTOP_idx]: (category==2) ? (float)FatJet_pt[goodW_idx]: 0.f")
             .Define("WTopJetEta","(category==1) ? (float)FatJet_eta[goodTOP_idx]: (category==2) ? (float)FatJet_eta[goodW_idx]: 0.f")
             .Define("WTopJetPhi","(category==1) ? (float)FatJet_phi[goodTOP_idx]: (category==2) ? (float)FatJet_phi[goodW_idx]: 0.f")
             ##### for category 2: semi-resolved top = FatJet W + best b-jet
             .Define("semiResTop_result", f"category==2 ? getSemiResolvedTop("
                     f"FatJet_pt[goodW_idx], FatJet_eta[goodW_idx], FatJet_phi[goodW_idx],"
                     f"FatJet_corrMass[goodW_idx],"
                     f"Jet_pt, Jet_eta, Jet_phi, Jet_mass, goodJetsAll,"
                     f"Jet_btagPNetB, {btagPNetBM[year]}f) : std::vector<int>{{-1,-1,-1}}")
             .Define("semiResTop_bIdx","semiResTop_result[0]")
             .Define("semiResTop_mass","semiResTop_result[1]>=0 ? (float)semiResTop_result[1]/100.f : -1.f")
             .Define("semiResTop_chi2","semiResTop_result[2]>=0 ? (float)semiResTop_result[2]/100.f : 999.f")
             .Define("semiResTopVec","category==2 && semiResTop_bIdx>=0 ? "
                     "MakeTLV(FatJet_pt[goodW_idx], FatJet_eta[goodW_idx], FatJet_phi[goodW_idx],"
                     "FatJet_corrMass[goodW_idx]) + "
                     "MakeTLV(Jet_pt[semiResTop_bIdx], Jet_eta[semiResTop_bIdx],"
                     "Jet_phi[semiResTop_bIdx], Jet_mass[semiResTop_bIdx]) : TLorentzVector()")
             ##### for category 3
             .Define("TopMassReco","category==3 ? bestTopMass(Jet_pt[goodJetsAll],Jet_eta[goodJetsAll],Jet_phi[goodJetsAll]): -1.")
             .Define("TopPairChi2","category==3 ? topPairChi2(Jet_pt[goodJetsAll], Jet_eta[goodJetsAll], Jet_phi[goodJetsAll]): -1.")
             # combined W+top reconstruction: simultaneous chi2 for category 3
             .Define("resolvedComb_result",f"category==3 ? getResolvedTopCombined(Jet_pt, Jet_eta, Jet_phi, Jet_mass, goodJetsAll,"
                     f"Jet_btagPNetB, {btagPNetBM[year]}f) : ROOT::VecOps::RVec<int>{{-1,-1,-1,-1,-1,-1}}")
             .Define("resolvedWjj_idx0","resolvedComb_result[0]")
             .Define("resolvedWjj_idx1","resolvedComb_result[1]")
             .Define("resolvedTop_bIdx","resolvedComb_result[2]")
             .Define("resolvedWjj_chi2","resolvedComb_result[4]>=0 ? (float)resolvedComb_result[4]/100.f : 999.f")
             .Define("resolvedTop_chi2","resolvedComb_result[3]>=0 ? (float)resolvedComb_result[3]/100.f : 999.f")
             .Define("resolvedTop_mass","resolvedComb_result[5]>=0 ? (float)resolvedComb_result[5]/100.f : -1.f")
             .Define("resolvedWVec", "resolvedWjj_idx0>=0 ? "
                     "MakeTLV(Jet_pt[resolvedWjj_idx0], Jet_eta[resolvedWjj_idx0], Jet_phi[resolvedWjj_idx0], Jet_mass[resolvedWjj_idx0]) + "
                     "MakeTLV(Jet_pt[resolvedWjj_idx1], Jet_eta[resolvedWjj_idx1], Jet_phi[resolvedWjj_idx1], Jet_mass[resolvedWjj_idx1]) : TLorentzVector()")
             .Define("resolvedWjj_mass","(float)resolvedWVec.M()")
             .Define("resolvedWjj_pt",  "(float)resolvedWVec.Pt()")
             .Define("resolvedWjj_dR","resolvedWjj_idx0>=0 ? (float)ROOT::VecOps::DeltaR("
                     "Jet_eta[resolvedWjj_idx0], Jet_eta[resolvedWjj_idx1],"
                     "Jet_phi[resolvedWjj_idx0], Jet_phi[resolvedWjj_idx1]) : -1.f")
             .Define("resolvedWjj_dEta","resolvedWjj_idx0>=0 ? "
                     "(float)abs(Jet_eta[resolvedWjj_idx0]-Jet_eta[resolvedWjj_idx1]) : -1.f")
             .Define("resolvedWjj_dPhi","resolvedWjj_idx0>=0 ? "
                     "(float)deltaPhi(Jet_phi[resolvedWjj_idx0],Jet_phi[resolvedWjj_idx1]) : -99")
             .Define("resolvedWjj_pt0","resolvedWjj_idx0>=0 ? (float)Jet_pt[resolvedWjj_idx0] : -1.f")
             .Define("resolvedWjj_pt1","resolvedWjj_idx1>=0 ? (float)Jet_pt[resolvedWjj_idx1] : -1.f")
             .Define("resolvedWjj_btag0","resolvedWjj_idx0>=0 ? (float)Jet_btagPNetB[resolvedWjj_idx0] : -1.f")
             .Define("resolvedWjj_btag1","resolvedWjj_idx1>=0 ? (float)Jet_btagPNetB[resolvedWjj_idx1] : -1.f")
             .Define("resolvedTop_bPt","resolvedTop_bIdx>=0 ? (float)Jet_pt[resolvedTop_bIdx] : -1.f")
             .Define("resolvedTop_bEta","resolvedTop_bIdx>=0 ? (float)Jet_eta[resolvedTop_bIdx] : -99.f")
             .Define("resolvedTop_bBtag","resolvedTop_bIdx>=0 ? (float)Jet_btagPNetB[resolvedTop_bIdx] : -1.f")
             .Define("resolvedTop_dRWb","resolvedTop_bIdx>=0 ? (float)ROOT::VecOps::DeltaR("
                     "(float)resolvedWVec.Eta(), Jet_eta[resolvedTop_bIdx],"
                     "(float)resolvedWVec.Phi(), Jet_phi[resolvedTop_bIdx]) : -1.f")
             .Define("resolvedTop_dEtaWb","resolvedTop_bIdx>=0 ? "
                     "(float)abs(resolvedWVec.Eta() - Jet_eta[resolvedTop_bIdx]) : -1.f")
             .Define("resolvedTop_dPhiWb","resolvedTop_bIdx>=0 ? "
                     "(float)deltaPhi((float)resolvedWVec.Phi(), Jet_phi[resolvedTop_bIdx]) : -99.f")
             .Define("resolvedTopVec","resolvedTop_bIdx>=0 ? "
                     "resolvedWVec + MakeTLV(Jet_pt[resolvedTop_bIdx], Jet_eta[resolvedTop_bIdx],"
                     "Jet_phi[resolvedTop_bIdx], Jet_mass[resolvedTop_bIdx]) : TLorentzVector()")
             .Define("resolvedTop_pt","(float)resolvedTopVec.Pt()")
             .Define("hasResolvedTop","category==3 && resolvedWjj_idx0>=0 && resolvedTop_bIdx>=0")
             .Define("nBMJets","Sum(BJETS)*1.0f")
             )

        df = callMVAhad(df)
        df = df.Redefine("discrTopThad","hasResolvedTop ? discrTopThad : -1.f")

        # GENERIC variebles to add later in the MVA
        df = (df.Define("MetVec", "MakeTLV(PuppiMET_pt,0,PuppiMET_phi,0)")
             .Define("MetBisectorProj","metBisectorProjection(Muon1Vec, Muon2Vec, MetVec)")
             .Define("dPhiMETH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),PuppiMET_phi)")
             #
             .Define("goodTopjj_mass", "category==1 ? WTopJetMass : category==2 ? semiResTop_mass : resolvedTop_mass")
             .Define("goodTopjj_discr", "category==1 ? WTopJetDiscr : category==2 ? WTopJetDiscr : hasResolvedTop ? discrTopThad : -1.f")
             .Define("goodTopjj_pt",  "category==1 ? WTopJetPt : category==2 ? (float)semiResTopVec.Pt() : hasResolvedTop ? (float)resolvedTopVec.Pt() : -1.f")
             .Define("goodTopjj_eta", "category==1 ? WTopJetEta : category==2 ? (float)semiResTopVec.Eta() : hasResolvedTop ? (float)resolvedTopVec.Eta() : -99.f")
             .Define("goodTopjj_phi", "category==1 ? WTopJetPhi : category==2 ? (float)semiResTopVec.Phi() : hasResolvedTop ? (float)resolvedTopVec.Phi() : -99.f")
             .Define("dEtaTopjjH","abs((Muon1Vec+Muon2Vec).Eta()-goodTopjj_eta)")
             .Define("dPhiTopjjH","deltaPhi((Muon1Vec+Muon2Vec).Phi(),goodTopjj_phi)")
             .Define("RPt","getRpt(Muon1Vec, Muon2Vec, MakeTLV(goodTopjj_pt,goodTopjj_eta,goodTopjj_phi,goodTopjj_mass), TLorentzVector())")
              #
             .Define("dEta_j1j2","abs(Jet_eta[goodJetsAll][0]-Jet_eta[goodJetsAll][1])")
             .Define("hardestGoodJet_idx","hardest_pt_idx(Jet_pt[goodJetsAll])")
             .Define("Jet1_Pt","hardestGoodJet_idx>=0 ? Jet_pt[goodJetsAll][hardestGoodJet_idx] : -999.f")
             .Define("Jet1_Eta","hardestGoodJet_idx>=0 ? Jet_eta[goodJetsAll][hardestGoodJet_idx] : -999.f")
             .Define("JetAll_Eta","Jet_eta[goodJetsAll]")
             .Define("HT", "ROOT::VecOps::Sum(Jet_pt[goodJetsAll])")
             .Define("Centrality","(HT>0) ? HT / Sum(sqrt(Jet_pt[goodJetsAll]*Jet_pt[goodJetsAll]*cosh(Jet_eta[goodJetsAll])*cosh(Jet_eta[goodJetsAll]))) : -1")
             .Define("Sphericity","transverseSphericity(Jet_pt[goodJetsAll], Jet_phi[goodJetsAll])")
             #
             .Define("mindR_H_AnyJet","MinDeltaRToJets((Muon1Vec+Muon2Vec),Jet_pt[goodJetsAll],Jet_eta[goodJetsAll],Jet_phi[goodJetsAll])")
             .Define("bJet_pt",  "Jet_pt[BJETS]")
             .Define("bJet_eta", "Jet_eta[BJETS]")
             .Define("bJet_phi", "Jet_phi[BJETS]")
             .Define("mindR_H_BJet","MinDeltaRToJets((Muon1Vec+Muon2Vec),bJet_pt,bJet_eta,bJet_phi)")
             .Define("LeadBJetVec","bJet_pt.size()>0 ? MakeTLV(bJet_pt[0], bJet_eta[0], bJet_phi[0], 0) : TLorentzVector()")
             .Define("LeadBMJetPt","bJet_pt[0]")
             .Define("dR_H_LeadB","bJet_pt.size()>0 ? (Muon1Vec+Muon2Vec).DeltaR(LeadBJetVec) : -1")
             .Define("mbb","bJet_pt.size()>1 ? ( MakeTLV(bJet_pt[0],bJet_eta[0],bJet_phi[0],0)+MakeTLV(bJet_pt[1],bJet_eta[1],bJet_phi[1],0) ).M(): -1")
             )

        if mc>0:
            df = (df
                  # gen-match W jets (from W decay)
                  .Define("resolvedW_jet1_genVmom",
                          "resolvedWjj_idx0>=0 ? jetGenOriginV(resolvedWjj_idx0, Jet_genJetIdx, GenJet_eta, GenJet_phi,"
                          "GenPart_eta, GenPart_phi, GenPart_pdgId, GenPart_genPartIdxMother, GenPart_status) : 0")
                  .Define("resolvedW_jet2_genVmom",
                          "resolvedWjj_idx1>=0 ? jetGenOriginV(resolvedWjj_idx1, Jet_genJetIdx, GenJet_eta, GenJet_phi,"
                          "GenPart_eta, GenPart_phi, GenPart_pdgId, GenPart_genPartIdxMother, GenPart_status) : 0")
                  .Define("resolvedW_genMatched","abs(resolvedW_jet1_genVmom)==24 && abs(resolvedW_jet2_genVmom)==24"
                          " && resolvedW_jet1_genVmom == resolvedW_jet2_genVmom")
                  # gen-match b-jet (from top decay) — signed: 6=top, -6=antitop
                  .Define("resolvedTop_b_genMom",
                          "resolvedTop_bIdx>=0 ? jetGenOriginTop(resolvedTop_bIdx, Jet_genJetIdx, GenJet_eta, GenJet_phi,"
                          "GenPart_eta, GenPart_phi, GenPart_pdgId, GenPart_genPartIdxMother, GenPart_status) : 0")
                  # W+(24)->top(6), W-(-24)->antitop(-6): require same top
                  .Define("resolvedTop_genMatched","resolvedW_genMatched && abs(resolvedTop_b_genMom)==6"
                          " && resolvedTop_b_genMom == resolvedW_jet1_genVmom/4")
                  )

    elif mode == "isVBF" or mode == "isGGH":
        df= (df.Define("goodJetsAll","{}".format(JETS))
             .Define("nGoodJetsAll","Sum(goodJetsAll)*1.0f")
             .Define("jetAll_Pt","Jet_pt[goodJetsAll]")
             .Define("jetAll_Eta","Jet_eta[goodJetsAll]")
             .Define("jetAll_Phi","Jet_phi[goodJetsAll]")
             .Define("jetAll_Mass","Jet_mass[goodJetsAll]")
             #
             .Define("index_VBFJets","getVBFIndicies(jetAll_Pt, jetAll_Eta, jetAll_Phi, jetAll_Mass, JetPairMode::LeadingPt)")
             .Define("VBFjetCond","index_VBFJets[0]!= -1 and index_VBFJets[1]!= -1")
             .Define("jetVBF1_Pt","VBFjetCond ? Jet_pt[goodJetsAll][index_VBFJets[0]] : -1")
             .Define("jetVBF1_Eta","VBFjetCond ? Jet_eta[goodJetsAll][index_VBFJets[0]] : -999")
             .Define("jetVBF1_Phi","VBFjetCond ? Jet_phi[goodJetsAll][index_VBFJets[0]] : -999")
             .Define("jetVBF1_Mass","VBFjetCond ? Jet_mass[goodJetsAll][index_VBFJets[0]] : -1")
             .Define("jetVBF2_Pt","VBFjetCond ? Jet_pt[goodJetsAll][index_VBFJets[1]] : -1")
             .Define("jetVBF2_Eta","VBFjetCond ? Jet_eta[goodJetsAll][index_VBFJets[1]] : -999")
             .Define("jetVBF2_Phi","VBFjetCond ? Jet_phi[goodJetsAll][index_VBFJets[1]] : -999")
             .Define("jetVBF2_Mass","VBFjetCond ? Jet_mass[goodJetsAll][index_VBFJets[1]] : -1")
             #
             .Define("Mjj","VBFjetCond ?  Pair12Minv(jetVBF1_Pt, jetVBF1_Eta, jetVBF1_Phi, jetVBF1_Mass, jetVBF2_Pt, jetVBF2_Eta, jetVBF2_Phi, jetVBF2_Mass) : -1")
             .Define("dEtaJJ","VBFjetCond ? abs(jetVBF1_Eta-jetVBF2_Eta) : -999")
             .Define("dPhiJJ","VBFjetCond ? deltaPhi(jetVBF1_Phi,jetVBF2_Phi) : -999")
             #
             .Define("isGGH","Sum(goodJetsAll)<2 ? true : (Mjj <= 400 || dEtaJJ <= 2.5 || (jetVBF1_Pt <= 35 && jetVBF2_Pt <= 35))") # added for SYNCH
             .Define("isVBF","VBFjetCond ? (Mjj>400 && dEtaJJ>2.5 && (jetVBF1_Pt > 35 || jetVBF2_Pt > 35)): false ") # added for SYNCH
             .Define("METFilters","{}".format(selections["METFilters"]))
             )
        if mode == "isGGH":
            df= (df.Define("hardestGoodJet_idx","hardest_pt_idx(Jet_pt[goodJetsAll])")
                 .Define("Jet1_Pt","hardestGoodJet_idx>=0 ? Jet_pt[goodJetsAll][hardestGoodJet_idx] : -999.f")
                 .Define("Jet1_Eta","hardestGoodJet_idx>=0 ? Jet_eta[goodJetsAll][hardestGoodJet_idx] : -999.f")
                 .Define("deltaRJet1H","hardestGoodJet_idx>=0 ? deltaR(Jet_eta[goodJetsAll][hardestGoodJet_idx],Jet_phi[goodJetsAll][hardestGoodJet_idx],(Muon1Vec+Muon2Vec).Eta(),(Muon1Vec+Muon2Vec).Phi()): -1.f")
                 .Define("goodJetsAllTrk","{}".format(JETStrk))
                 .Define("nGoodJetsTrk","Sum(goodJetsAllTrk)*1.0f")
                 )
        if mode == "isVBF":
            df= (df.Define("VBF1Vec", "MakeTLV(Jet_pt[goodJetsAll][index_VBFJets[0]],Jet_eta[goodJetsAll][index_VBFJets[0]], Jet_phi[goodJetsAll][index_VBFJets[0]],Jet_mass[goodJetsAll][index_VBFJets[0]])")
                 .Define("VBF2Vec", "MakeTLV(Jet_pt[goodJetsAll][index_VBFJets[1]],Jet_eta[goodJetsAll][index_VBFJets[1]], Jet_phi[goodJetsAll][index_VBFJets[1]],Jet_mass[goodJetsAll][index_VBFJets[1]])")
                 .Define("minDR_jetVBF1_Mu","minDRmusJ(VBF1Vec, Muon1Vec, Muon2Vec)")
                 .Define("minDR_jetVBF2_Mu","minDRmusJ(VBF2Vec, Muon1Vec, Muon2Vec)")
                 .Define("RPt","getRpt(Muon1Vec, Muon2Vec, VBF1Vec, VBF2Vec)")
                 .Define("CenPt","getPtCen(Muon1Vec, Muon2Vec, VBF1Vec, VBF2Vec)")
                 #
                 .Define("jetVBF1_hfcentralEtaStripSize","Jet_hfcentralEtaStripSize[goodJetsAll][index_VBFJets[0]]")
                 .Define("jetVBF1_hfadjacentEtaStripsSize","Jet_hfadjacentEtaStripsSize[goodJetsAll][index_VBFJets[0]]")
                 .Define("jetVBF2_hfcentralEtaStripSize","Jet_hfcentralEtaStripSize[goodJetsAll][index_VBFJets[1]]")
                 .Define("jetVBF2_hfadjacentEtaStripsSize","Jet_hfadjacentEtaStripsSize[goodJetsAll][index_VBFJets[1]]")
                 .Define("jetVBF1_hfsigmaPhiPhi","Jet_hfsigmaPhiPhi[goodJetsAll][index_VBFJets[0]]")
                 .Define("jetVBF2_hfsigmaPhiPhi","Jet_hfsigmaPhiPhi[goodJetsAll][index_VBFJets[1]]")
                 .Define("jetVBF1_hfsigmaEtaEta","Jet_hfsigmaEtaEta[goodJetsAll][index_VBFJets[0]]")
                 .Define("jetVBF2_hfsigmaEtaEta","Jet_hfsigmaEtaEta[goodJetsAll][index_VBFJets[1]]")
                 .Define("jetVBF1_dPhiMET","deltaPhi(jetVBF1_Phi,PuppiMET_phi)")
                 .Define("jetVBF2_dPhiMET","deltaPhi(jetVBF2_Phi,PuppiMET_phi)")
                 )

            if mc>0:
                df= (df.Define("jetVBF1_partonFlavour","Jet_partonFlavour[goodJetsAll][index_VBFJets[0]]")
                     .Define("jetVBF2_partonFlavour","Jet_partonFlavour[goodJetsAll][index_VBFJets[1]]")
                     .Define("jetAll_LHE","getLHEPart_match(jetAll_Eta, jetAll_Phi, LHEPart_eta, LHEPart_phi, LHEPart_status, LHEPart_pdgId, isData)")
                     .Define("jetVBF1_LHE","jetAll_LHE[index_VBFJets[0]]") # LHE not ideal
                     .Define("jetVBF2_LHE","jetAll_LHE[index_VBFJets[1]]")
                     .Define("jetVBF1_genJetIdx","VBFjetCond ? Jet_genJetIdx[goodJetsAll][index_VBFJets[0]] : -1")
                     .Define("jetVBF2_genJetIdx","VBFjetCond ? Jet_genJetIdx[goodJetsAll][index_VBFJets[1]] : -1")
                 )

   # --- Apply category ---
    if mode not in categories:
        raise ValueError(f"Unknown category mode: {mode}")

    for action, expr, *desc in categories[mode]:
        if action == "DEFINE":
            df = df.Define(expr, desc[0])   # expr = variable, desc[0] = RHS expression
        elif action == "FILTER":
            label = desc[0] if desc else ""
            df = df.Filter(expr, label)

    return df

def prepareJMEobj(df, year, mc):

    # Jet_muonSubtrDeltaPhi exists from NanoAODv15 (2024+) only; for v12 (2022/2023)
    # take the muon-subtracted jet direction to be the jet direction
    if "Jet_muonSubtrDeltaPhi" not in {str(c) for c in df.GetColumnNames()}:
        df = df.Define("Jet_muonSubtrDeltaPhi", "ROOT::RVecF(Jet_pt.size(), 0.f)")

    # recompute MET after JEC corrections, need to run before the Jet_pt redefine so that it picks what stored in nano
    df = df.Define("METvars",'computeMETforJECcorrection(corr_sf, RawPuppiMET_pt, RawPuppiMET_phi, Jet_chEmEF, Jet_neEmEF, Jet_muonSubtrFactor, Jet_muonSubtrDeltaPhi, Jet_pt, Jet_rawFactor, Jet_eta, Jet_phi, Jet_area, rho, run, isData, "{0}","{1}")'.format(year,mc))
    df = df.Redefine("PuppiMET_pt","METvars.first")
    df = df.Redefine("PuppiMET_phi","METvars.second")
#        df = df.Define("PuppiMET_pt_new","METvars.first")
#        df = df.Define("PuppiMET_phi_new","METvars.second")

    # store rawJet for the plots
    df = df.Define("Jet_rawpt","Jet_pt*(1.0f - Jet_rawFactor)")

    # apply JEC AK4 and AK8
    df = df.Redefine("Jet_pt",'computeJECcorrection(corr_sf, Jet_pt, Jet_rawFactor, Jet_eta, Jet_phi, Jet_area, rho, run, isData, "{0}","{1}",1)'.format(year,mc))
    df = df.Redefine("FatJet_pt",'computeJECcorrection(corr_sf, FatJet_pt, FatJet_rawFactor, FatJet_eta, FatJet_phi, FatJet_area, rho, run, isData, "{0}","{1}",0)'.format(year,mc))

    # compute JES delta on JEC-corrected pT (before JER)
    if (doSyst and mc>=0 and mc <20):
        df = df.Define("Jet_jes_delta",    'computeJECuncertainties(corr_sf, Jet_pt, Jet_eta, 1)')
        df = df.Define("FatJet_jes_delta", 'computeJECuncertainties(corr_sf, FatJet_pt, FatJet_eta, 0)')

    # apply JER to AK4
    if mc>=0:
        df = df.Define("Jet_pt_preJER", "Jet_pt")
        df = df.Redefine("Jet_pt",'computeJERcorrections(corr_sf, Jet_pt, Jet_eta, Jet_genJetIdx, GenJet_pt, rho, isData, run, luminosityBlock, event)')

    # all Vary calls after all Redefines
    if (doSyst and mc>=0 and mc <20):
        df = df.Vary("Jet_pt",    "ROOT::RVec<ROOT::RVecF>{Jet_pt*(1.f-Jet_jes_delta), Jet_pt*(1.f+Jet_jes_delta)}", variationTags=["dn","up"], variationName="JES")
        df = df.Vary("FatJet_pt", "ROOT::RVec<ROOT::RVecF>{FatJet_pt*(1.f-FatJet_jes_delta), FatJet_pt*(1.f+FatJet_jes_delta)}", variationTags=["dn","up"], variationName="JES")
        df = df.Vary(["PuppiMET_pt", "PuppiMET_phi"],'computeMETJESvar(PuppiMET_pt, PuppiMET_phi, Jet_pt, Jet_jes_delta, Jet_phi, Jet_chEmEF, Jet_neEmEF)', variationTags=["dn","up"], variationName="JES")
        df = df.Vary("Jet_pt",
                     'ROOT::RVec<ROOT::RVecF>{'
                     'computeJERcorrections(corr_sf, Jet_pt_preJER, Jet_eta, Jet_genJetIdx, GenJet_pt, rho, isData, run, luminosityBlock, event, -1),'
                     'computeJERcorrections(corr_sf, Jet_pt_preJER, Jet_eta, Jet_genJetIdx, GenJet_pt, rho, isData, run, luminosityBlock, event,  1)'
                     '}', variationTags=["dn","up"], variationName="JER")

    return df


def objScaleSmear(df, year, mc):

    df = df.Redefine("Electron_eta","Electron_eta + Electron_deltaEtaSC")

    if mode == "isVlep" or mode == "isTTlep":

        if year in ["12022", "22022", "12023", "22023"]:
            df = df.Define("Electron_miniRelIsoNeutral","Electron_miniPFRelIso_all - Electron_miniPFRelIso_chg")
            df = df.Define("Electron_jetBTagDeepFlavB","getLeptonJetBTag(Jet_btagDeepFlavB,Electron_jetIdx)")
            df = df.Define("Electron_log_dxy","log(abs(Electron_dxy))")
            df = df.Define("Electron_log_dz","log(abs(Electron_dz))")
            df = df.Define("Electron_jetPtRatio","computeLeptonJetPtRatio(Electron_jetRelIso)")
            df = df.Redefine("Electron_jetNDauCharged","ROOT::VecOps::RVec<float>(Electron_jetNDauCharged.begin(), Electron_jetNDauCharged.end())")

            df = callMVAlep(df,"Electron",
                            "config/mva/Electron-mvaTTH.2022EE.weights_mvaISO.xml",
                            "Electron_promptMVA"
                            )

            df = df.Define("Electron_jetDF","Electron_jetBTagDeepFlavB")
            df = df.Define("Electron_isEB", "abs(Electron_eta) < 1.4")

            df = df.Define("Muon_miniRelIsoNeutral","Muon_miniPFRelIso_all - Muon_miniPFRelIso_chg")
            df = df.Define("Muon_jetBTagDeepFlavB","getLeptonJetBTag(Jet_btagDeepFlavB,Muon_jetIdx)")
            df = df.Define("Muon_log_dxy","log(abs(Muon_dxy))")
            df = df.Define("Muon_log_dz","log(abs(Muon_dz))")
            df = df.Define("Muon_jetPtRatio","computeLeptonJetPtRatio(Muon_jetRelIso)")
            df = df.Redefine("Muon_jetNDauCharged","ROOT::VecOps::RVec<float>(Muon_jetNDauCharged.begin(), Muon_jetNDauCharged.end())")

            df = df.Define("Muon_jetDF","Muon_jetBTagDeepFlavB")

            df = callMVAlep(df,"Muon",
                            "config/mva/Muon-mvaTTH.2022EE.weights.xml",
                            "Muon_promptMVA"
                            )

    if year in ["12022", "22022", "12023", "22023", "2024", "2025", "2026"]:

        df = prepareJMEobj(df, year, mc)

        # get the EGM scale
        df = df.Redefine("Electron_pt",'computeEleSSCorrection(corr_sf, Electron_pt, Electron_eta, Electron_r9, Electron_seedGain, event, run, isData, "{0}")'.format(year))

        # save scale-only pT for resolution variation
        df = df.Define("Muon_pt_scaleOnly", 'computeMUscaleOnly(Muon_bsConstrainedPt, Muon_eta, Muon_phi, Muon_charge, isData)')
        # apply full correction (scale + resolution)
        df = df.Redefine("Muon_bsConstrainedPt", 'computeMUcorrection(Muon_bsConstrainedPt, Muon_eta, Muon_phi, Muon_charge, Muon_nTrackerLayers, isData, event, luminosityBlock)')

        if (doSyst and mc>=0 and mc <20):
            # scale variation
            df = df.Vary("Muon_bsConstrainedPt",
                         'ROOT::RVec<ROOT::RVecF>{'
                         'computeMUscaleVar(Muon_bsConstrainedPt, Muon_eta, Muon_phi, Muon_charge, -1),'
                         'computeMUscaleVar(Muon_bsConstrainedPt, Muon_eta, Muon_phi, Muon_charge,  1)'
                         '}', variationTags=["dn","up"], variationName="MuScale")
            # resolution variation
            df = df.Vary("Muon_bsConstrainedPt",
                         'ROOT::RVec<ROOT::RVecF>{'
                         'computeMUresolVar(Muon_pt_scaleOnly, Muon_bsConstrainedPt, Muon_eta, -1),'
                         'computeMUresolVar(Muon_pt_scaleOnly, Muon_bsConstrainedPt, Muon_eta,  1)'
                         '}', variationTags=["dn","up"], variationName="MuResol")

#    if year in ["12022", "22022","12023", "22023"]:
#        df = df.Redefine("Jet_btagRobustParTAK4B","reshapeBTVdiscr(corr_sf, Jet_btagRobustParTAK4B, Jet_partonFlavour, Jet_eta, Jet_pt, isData)")

    return df

def analysis(files,year,mc,sumW):
    dfINI = ROOT.RDataFrame("Events", files)

    isData = "false"
    if mc<0: isData = "true"

    lumiIntegrated=0.
    if (isData == "false"):
        lumiIntegrated = totalLumis[year]
        print('lumiIntegrated = ',lumiIntegrated)

    weight = "{0}".format(1.)
    if mc>=0: weight = "{0}*genWeight*{1}".format(lumiIntegrated,sumW)

    rho = 'Rho_fixedGridRhoFastjetAll'
    if year=='12016' or year=='22016' or year=='2017' or  year=='2018':
        rho = 'fixedGridRhoFastjetAll'

    dfComm = (dfINI
              .Define("mc","{}".format(mc))
              .Define("isData","{}".format(isData))
              .Define("applyJson","{}".format(JSON)).Filter("applyJson","pass JSON")
              .Define("w","{}".format(weight))
              .Define("wraw","{}".format(weight))
              .Define("rho","{}".format(rho))
              .Define("lumiIntegrated","{}".format(lumiIntegrated))
              .Define("boson_ptWeight","1.0f")
              .Filter("PV_npvsGood>0","one good PV")
              )

    cfg = mode_config[mode]
    dfComm = dfComm.Filter("{}".format(selections[cfg["trigger"]]),f"passing trigger ({cfg['trigger']})")

    dfComm = objScaleSmear(dfComm, year, mc)

    # compute JetID (note v15 vs v12)
    if year=="2024" or year=="2025" or year=="2026":
        dfComm = dfComm.Define("jetID_mask", 'cleaningJetIDMask(Jet_eta, Jet_chHEF, Jet_neHEF, Jet_chEmEF, Jet_neEmEF, Jet_muEF, Jet_chMultiplicity, Jet_neMultiplicity, "{0}")'.format(year)) #  for nanov15 use the JetID
    else:
        dfComm = dfComm.Define("jetID_mask", "cleaningJetSelMask(0, Jet_eta, Jet_neHEF, Jet_chEmEF, Jet_muEF, Jet_neEmEF, Jet_jetId)") # redo JetID for nanoV12, pick TightJetID

    df = doCategories(dfComm,mc,year)

    # Zgamma has these: |dz| < 1.0 cm, |dxy| < 0.5 cm, SIP3D < 4
    df = (df.Define("HiggsCandMass","Minv(Muon1Vec_,Muon2Vec_)") # BScorrected only
          .Define("HiggsCandMassErr","MinvErr(Muon1Vec_.Pt(), Muon_bsConstrainedPtErr[idx_mu1], Muon2Vec_.Pt(), Muon_bsConstrainedPtErr[idx_mu2])")
          .Define("HiggsCandCorr","Pair12(Muon1Vec,Muon2Vec)")
          .Define("HiggsCandCorrMass","HiggsCandCorr.M()")
          .Define("HiggsCandCorrMassErr","MinvErr(Muon1Vec.Pt(), Muon_bsConstrainedPtErr[idx_mu1], Muon2Vec.Pt(), Muon_bsConstrainedPtErr[idx_mu2])") # relative, BS + FSR corrected
          .Define("HiggsCandCorrPt","HiggsCandCorr.Pt()")
          .Define("HiggsCandCorrEta","HiggsCandCorr.Eta()")
          .Define("HiggsCandCorrPhi","HiggsCandCorr.Phi()")
          .Define("HiggsCandCorrRapidity","HiggsCandCorr.Rapidity()")
          #
          .Define("CSvars","CollinSopperAngles(Muon1Vec,Muon2Vec,Muon_charge[idx_mu1],Muon_charge[idx_mu2])")
          .Define("cosThetaCS","CSvars.first")
          .Define("phiStarCS","CSvars.second")
          #
          .Define("isZ","abs(HiggsCandCorrMass-91)<15")
          .Define("isH","abs(HiggsCandCorrMass-125)<10")
          .Define("isHfit","abs(HiggsCandCorrMass-125)<5")
          .Define("isHSB","(HiggsCandCorrMass > 110 and HiggsCandCorrMass < 150 and abs(HiggsCandCorrMass - 125) >= 10)")
          .Define("isZandHSB","(HiggsCandCorrMass > 76 and HiggsCandCorrMass < 115) or (HiggsCandCorrMass > 130 and HiggsCandCorrMass < 150)")
          )

    if doSynch:
        df = df.Filter("(HiggsCandCorrMass>50 and HiggsCandCorrMass<200)","HiggsMass within reasonable range 50-200")
        if mc < 0 and ( mode == "isGGH" or mode == "isVBF"):
            df = df.Filter("(HiggsCandCorrMass<115 or HiggsCandCorrMass>135)","HiggsMass blind 115-135 GeV")
    else:
        df = df.Filter("(HiggsCandCorrMass>70 and HiggsCandCorrMass<200)","HiggsMass within reasonable range 70-200")

    if mode == "isZinv" or mode == "isVhad":
        df = df.Filter("HiggsCandCorrPt>100","filter of high PT")

    if mode == "isVBF":
        df = (df.Define("minDetaDiMuVBF","minDeta(HiggsCandCorrRapidity, jetVBF1_Eta, jetVBF2_Eta)")
              .Define("minDphiDiMuVBF","minDphi(HiggsCandCorrPhi, jetVBF1_Phi, jetVBF2_Phi)")
              .Define("ZepVar","getZep(HiggsCandCorrRapidity, jetVBF1_Eta, jetVBF2_Eta)") # should I pass the Jet.rapidity() and has very large values
              .Define("CenEta","getEtaCen(HiggsCandCorrRapidity, jetVBF1_Eta, jetVBF2_Eta)")
              )

    if mode == "isTTlep":
        df = df.Define("Muon1_norm_pt", "HiggsCandCorrPt>0 ? Muon1_pt/HiggsCandCorrPt: 0.f")
        df = df.Define("Muon2_norm_pt", "HiggsCandCorrPt>0 ? Muon2_pt/HiggsCandCorrPt: 0.f")
    else:
        df = df.Define("Muon1_norm_pt", "HiggsCandCorrMass>0 ? Muon1_pt/HiggsCandCorrMass: 0.f")
        df = df.Define("Muon2_norm_pt", "HiggsCandCorrMass>0 ? Muon2_pt/HiggsCandCorrMass: 0.f")

    if mode == "isVBF":
        df = df.Define("log_Mjj", "log(1.+Mjj)")
        df = df.Define("ptAsyJet", "(jetVBF1_Pt-jetVBF2_Pt)/(jetVBF1_Pt+jetVBF2_Pt)")

    if mode == "isGGH":
        df = df.Define("log_MET", "log(1.+PuppiMET_pt)")
        df = df.Define("ptAsyMu", "(Muon1_pt-Muon2_pt)/(Muon1_pt+Muon2_pt)")

    ## call MVA classification
    df = callMVAclassification(df)

    ## FSR and muonBeamSpot also for Z ?
    ## check the FSR for electrons

    if mc>=0 and mc<20: # do only for signal
        df = dfwithSYST(df,year)
    else:
        df = df.Define("w_allSF", "w")

    if False:
        print("---------------- SUMMARY -------------")
        ## this doens't work with the negative weights
        report = df.Report()
        report.Print()

    if doSyst and mc>=0 and mc<20: # do only for signal
        print("writing histograms")
        hists = {
            "HiggsCandCorrMass": {"name":"HiggsCandCorrMass","title":"M(mu1,mu2,fsr); M(mu1,mu2,fsr) (GeV);N_{Events}","bin":130,"xmin":70.,"xmax":200.},
        }

        histos = []
        for h in hists:
            model1d = (hists[h]["name"]+"_"+str(year), hists[h]["title"], hists[h]["bin"], hists[h]["xmin"], hists[h]["xmax"])
#            h1d = df.Histo1D(model1d, hists[h]["name"],"w")
            h1d = df.Histo1D(model1d, hists[h]["name"],"w_allSF")
            histos.append(h1d)

            hx = ROOT.RDF.Experimental.VariationsFor(h1d)
            for key in hx.GetKeys():
                if key == "nominal": continue
                hx[key].SetName(hists[h]["name"] + ":" + key)
                histos.append(hx[key])

            '''
            for h in histos:
                canv = ROOT.TCanvas("stackcanvas","Stack canvas",800,800)
                canv.SetLogy()
                h.Draw("hist")
                canv.Draw()
                dirPlots="~/public_html/HMUMU_July/SignalPlots"
                if mc==10: canv.SaveAs(dirPlots+h.GetName()+"_VBF.png")
                if mc==11: canv.SaveAs(dirPlots+h.GetName()+"_ggH.png")
                if mc==12: canv.SaveAs(dirPlots+h.GetName()+"_Wm.png")
                if mc==13: canv.SaveAs(dirPlots+h.GetName()+"_Wp.png")
                if mc==14: canv.SaveAs(dirPlots+h.GetName()+"_ZH.png")
                if mc==15: canv.SaveAs(dirPlots+h.GetName()+"_TTH.png")
                if mc==100: canv.SaveAs(dirPlots+h.GetName()+"_DY.png")
                if mc==20: canv.SaveAs(dirPlots+h.GetName()+"_Zg_VBF.png")
                if mc==21: canv.SaveAs(dirPlots+h.GetName()+"_Zg_ggH.png")
            '''

        if mode not in mode_map:
            raise ValueError(f"Unknown mode: {mode}")

        outputFileHisto = f"{myDir}histoOUTname_{mc}_{year}_{mode_map[mode]}.root"
        print(outputFileHisto )

        myfile = ROOT.TFile(outputFileHisto,"RECREATE")

        myfile.ls()
        for h in histos:
            print(h.GetName())
            h.Write()

        myfile.Close()
        myfile.Write()

    if True:
        print("writing snapshot")


        # output branches: config/branches.yaml (see tools.datasets.branch_list)
        branches = check_branches(df, branch_list(mode, is_mc=(mc > 0)), mode)

        branchList = ROOT.vector('string')()
        for b in branches:
            branchList.push_back(b)

        if mode not in mode_map:
            raise ValueError(f"Unknown mode: {mode}")

        outputFile = f"{myDir}{mode_map[mode]}/snapshot_mc_{mc}_{year}_{mode_map[mode]}.root"
        os.makedirs(os.path.dirname(outputFile), exist_ok=True)

        snapshotOptions = ROOT.RDF.RSnapshotOptions()
        if mode == "isGGH":
#            snapshotOptions.fCompressionAlgorithm = ROOT.kZLIB
            snapshotOptions.fCompressionAlgorithm = ROOT.kLZMA # strongest compression (slower to read)
            snapshotOptions.fCompressionLevel = 9
        else:
            snapshotOptions.fCompressionAlgorithm = ROOT.kLZ4
            snapshotOptions.fCompressionLevel = 9
        snapshot_tdf = df.Snapshot("events", outputFile, branchList, snapshotOptions)
        print("snapshot_rdf DONE")
        print(outputFile)

        now = datetime.now()
        print('==> ends: ',now)


def loopOnDataset(year):

    thisdict = BuildDict(year)

    ## both data and MC
    loadCorrectionSet(int(year))

    if args.samples:
        # explicit selection wins, even for samples outside this mode's list
        ids = resolve_ids(year, mode, args.samples)
        source = f"-s {args.samples}"
    else:
        path = args.samplelist or list_path(year, mode)
        ids = read_list(path, year, mode)
        source = path

    mc   = [i for i in ids if i > 0]
    data = [i for i in ids if i < 0]
    print(f"sample list: {source}  ->  {len(mc)} MC + {len(data)} data")

    for sampleNOW in mc:
        files, xsec = SwitchSample(thisdict, sampleNOW)
        if len(files) == 0:
            print(f"WARNING: no files found for MC sample {sampleNOW}, skipping")
            continue
        files = limit_files(files, args.maxfiles)
        print(f"mc={sampleNOW}, outside the function: {len(files)}")

        # sumW over exactly the files being processed, so a --maxfiles subset
        # is normalised for itself rather than for the whole sample
        rdf = ROOT.RDataFrame("Runs", files) # make sure this is not the distributed
        sumW = computeWeigths(rdf,xsec)
        analysis(files,year,sampleNOW,sumW)

    if data:
        readDataQuality(year)

    for sampleNOW in data:
        files = SwitchSample(thisdict,sampleNOW)[0]
        if len(files) == 0:
            print(f"WARNING: no files found for data sample {sampleNOW}, skipping")
            continue
        files = limit_files(files)
        print(f"data={sampleNOW}, outside the function: {len(files)}")
        analysis(files,year,sampleNOW,1.)

if __name__ == "__main__":

    now = datetime.now()
    print('==> very beginning: ',now)
    print('myDir=',myDir)
    print('year=',year)

    loopOnDataset(year)

