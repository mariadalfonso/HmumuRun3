import ROOT

def DefineBranchList(mode,mc,doSynch):

    branchList = ROOT.vector('string')()
    branchListSynch = ROOT.vector('string')()        

    branches_synch = [
        "mc",
        "w",
        "w_allSF",
        "lumiIntegrated",
        #
        "run",
        "event",
        "luminosityBlock",
        #            
        "HiggsCandCorrMass",
        "HiggsCandCorrMassErr",
        "HiggsCandCorrPt",
        "isZ",
        "isH",
        "isHSB",
        "isZandHSB",
        "Muon1_pt",
        "Muon2_pt",
        "Muon1_eta",
        "Muon2_eta",
        "Muon1_phi",
        "Muon2_phi",
        "Muon1_charge",
        "Muon2_charge",
        "Muon1_rawpt",
        "Muon2_rawpt",
        #
        "PuppiMET_pt",
        "PuppiMET_phi",
        #
        "nGoodJetsAll",

    ]            

    mode_branches_synch = {
        "isGGH": [
            "jetVBF2_Pt",
            "jetVBF1_Pt",
            "jetVBF2_Eta",
            "jetVBF1_Eta",
            "jetVBF2_Phi",
            "jetVBF1_Phi",
            "Mjj",
            #
            "nBMJets",
            "bMJet_pt",
            "bMJet_eta",
            "bMJet_phi",
            "bVeto",
            #
            "Jet1_Pt",
            "Jet1_Eta",
            #
            "METFilters",
        ],
	"isVlep": [
            "category",
            "Lepton_Eta",
            "Lepton2_Eta",
            "Lepton_Pt",
            "Lepton2_Pt",
            "Lepton_Phi",
            "Lepton2_Phi",
            "Lepton_charge",
            "Lepton2_charge",
        ],
	"isTTlep": [
            "category",
            "Lepton_Pt",
            "Lepton2_Pt",
            "Lepton_Eta",
            "Lepton2_Eta",
            "Lepton_charge",
            "Lepton2_charge",
            "Lepton_promptMVA",
            "Lepton2_promptMVA",
            "Jet1_Pt",
            "Jet1_Eta",
            "LeadBMJetPt"
        ]
    }

    # Add base branches
    for b in branches_synch:
        branchListSynch.push_back(b)

    # Add extra depending on mode
    for b in mode_branches_synch.get(mode, []):
        branchListSynch.push_back(b)

    ### below standard selection

    base_branches = [
        "mc",
        "w",
        "w_allSF",
        "lumiIntegrated",
        "PV_npvsGood",
        "run",
        "event",
        "luminosityBlock",
        "boson_ptWeight", #DYturbo weights
        #
        "HiggsCandCorrMass",
        "HiggsCandCorrPt",
        "HiggsCandCorrRapidity",
        "HiggsCandCorrMassErr",
        "cosThetaCS",
        "phiStarCS",
        "classify",
        "isZ",
        "isH",
        "isHSB",
        "isZandHSB",
        #
        "Muon1_pt",
        "Muon2_pt",
        "Muon1_eta",
        "Muon2_eta",
#                "Muon1_bsConstrainedChi2",
#                "Muon2_bsConstrainedChi2",
#                "Muon1_jetPtRel",
#                "Muon2_jetPtRel",
#                "Muon1_jetRelIso",
#                "Muon2_jetRelIso",
#                "FsrPH1_eta",
#                "FsrPH2_eta",
#                "FsrPH1_relIso03",
#                "FsrPH2_relIso03",
#                "FsrPH1_dROverEt2",
#                "FsrPH2_dROverEt2",
#                "FsrPH_pt_ratio0",
#                "FsrPH_pt_ratio1",
        "PuppiMET_pt",
        "PuppiMET_phi",
        "nGoodJetsAll",
        "discrMVA"
    ]

    # Mode-specific branches
    mode_branches = {
        "isVBF": [
            "jetVBF2_Pt",
            "jetVBF1_Pt",
            "jetVBF2_Eta",
            "jetVBF1_Eta",
            "jetVBF2_Phi",
            "jetVBF1_Phi",
            "minDR_jetVBF1_Mu",
            "minDR_jetVBF2_Mu",
            #
            "METFilters",
            #
            "Mjj",
            "dEtaJJ",
            "dPhiJJ",
            "ZepVar",
            "CenEta",
            "minDetaDiMuVBF",
            "minDphiDiMuVBF",
            "RPt",
            "CenPt",
            #
            "jetVBF2_hfcentralEtaStripSize",
            "jetVBF1_hfcentralEtaStripSize",
            "jetVBF2_hfadjacentEtaStripsSize",
            "jetVBF1_hfadjacentEtaStripsSize",
#                "jetVBF1_hfsigmaPhiPhi",
#                "jetVBF2_hfsigmaPhiPhi",
#                "jetVBF1_hfsigmaEtaEta",
#                "jetVBF2_hfsigmaEtaEta",
#                "jetVBF1_dPhiMET",
#                "jetVBF2_dPhiMET",
	],
        "isGGH": [
	    "Jet1_Pt",
            "Jet1_Eta",
            "nGoodJetsTrk",
            "deltaRJet1H",
            "Muon1_charge",
            "Muon2_charge",
            "METFilters",
        ],
        "isZinv": [
            "Muon1_phi",
            "Muon2_phi",
            "Muon1_sip3d",
            "Muon2_sip3d",
            "dPhiMETH",
            "RPt",
        ],
	"isVlep": [
            "Muon1_promptMVA",
            "Muon2_promptMVA",
            #
            "category",
            "Muon1_sip3d",
            "Muon2_sip3d",
            "Lepton_promptMVA",
            "Lepton2_promptMVA",
            "Lepton_Eta",
            "Lepton2_Eta",
            "Lepton_Pt",
            "Lepton2_Pt",
            "Lepton_charge",
            "Lepton2_charge",
            "dEtaVH",
            "dPhiVH",
            "VMass",
#                "ZMassPull",
#                "WMassPull",
                "RPt",
        ],
        "isTTlep": [
            "Muon1_promptMVA",
            "Muon2_promptMVA",
            #
            "Lepton_promptMVA",
            "Lepton2_promptMVA",
            "Lepton_Pt",
            "Lepton2_Pt",
            "Lepton_Eta",
            "Lepton2_Eta",
            "Lepton_charge",
            "Lepton2_charge",
            #
            "dEtaLepH",
            "dPhiLepH",
            "dPhiMETH",
            "MetBisectorProj",
            "mbb",
            #
            "category",
            "Jet1_Pt",
            "Jet1_Eta",
            "HT",
            "ST",
            "dEta_j1j2",
            "Centrality",
            "mt"
        ],
        "isTThad": [
            "category",
            "Muon1_sip3d",
            "Muon2_sip3d",
            "WTopJetMass",
            "WTopJetDiscr",
            ## resolved W+top training variables
            "TopMassReco", # crude version
            "TopPairChi2",
            "resolvedWjj_chi2",
            "resolvedWjj_dR",
            "resolvedWjj_dEta",
            "resolvedWjj_dPhi",
            "resolvedWjj_pt0",
            "resolvedWjj_pt1",
            "resolvedWjj_btag0",
            "resolvedWjj_btag1",
            "resolvedWjj_mass",
            "resolvedWjj_pt",
            "hasResolvedTop",
            "resolvedTop_mass",
            "resolvedTop_chi2",
            "resolvedTop_bPt",
            "resolvedTop_bEta",
            "resolvedTop_bBtag",
            "resolvedTop_dRWb",
            "resolvedTop_dEtaWb",
            "resolvedTop_dPhiWb",
            "resolvedTop_pt",
            "discrTopThad",
            ## unified top variables (boosted or resolved)
            "goodTopjj_mass",
            "goodTopjj_discr",
            "goodTopjj_pt",
            "goodTopjj_eta",
            "goodTopjj_phi",
            "dEtaTopjjH",
            "dPhiTopjjH",
            "RPt",
            ## extra jet/b-jet variables
            "Centrality",
            "MetBisectorProj",
            "dPhiMETH",
            "dEta_j1j2",
            "mindR_H_BJet",
            "nBMJets",
            "Jet1_Pt",
            "Jet1_Eta",
            "JetAll_Eta",
            "HT",
            "mindR_H_AnyJet",
            "LeadBMJetPt",
            "dR_H_LeadB",
            "mbb",
        ],
        "isVhad": [
            "goodWjj_mass",
            "goodWjj_discr",
#                "goodWjj_discr2",
            "goodWjj_pt",
            "goodWjj_eta",
            "goodWjj_phi",
            "dEtaWjjH",
            "dPhiWjjH",
            "RPt",
            "hasFatJetW",
            "hasResolvedW",
            "category",
            ## training variables below
            "resolvedWjj_chi2",
            "resolvedWjj_dR",
            "resolvedWjj_dEta",
            "resolvedWjj_dPhi",
            "resolvedWjj_pt0",
            "resolvedWjj_pt1",
        ],
    }

    mode_MConly_branches = {
        "isGGH": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
#                "HTXS_Higgs_pt_new",
#                "HTXS_Higgs_pt",
#                "HTXS_njets30"
#                "boson_genMass",
#                "LHE_Vpt"
            "boson_genMassZ",
            "boson_genPtZ",
        ],
        "isVBF": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
            "jetVBF1_partonFlavour",
            "jetVBF2_partonFlavour",
            "jetVBF1_LHE",
            "jetVBF2_LHE",
            "jetAll_LHE",
            "boson_genMassZ",
            "boson_genPtZ",
            "jetVBF1_genJetIdx",
            "jetVBF2_genJetIdx",
        ],
        "isTTlep": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
            "Lepton_genPartFlav",
        ],
        "isTThad": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
            "resolvedW_genMatched",
            "resolvedTop_genMatched",
        ],
        "isVlep": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
            "Lepton_genPartFlav",
#                "boson_genPtLHE",
#                "higgs_genPtLHE",
            "boson_genMassZ",
            "boson_genPtZ",
        ],
        "isZinv": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
#                "boson_genPtLHE",
#                "higgs_genPtLHE",
            "boson_genMassZ",
            "boson_genPtZ",
        ],
        "isVhad": [
            "Muon1_genPartFlav",
            "Muon2_genPartFlav",
#                "boson_genPtLHE",
#                "higgs_genPtLHE"
            "boson_genMassZ",
            "boson_genPtZ",
            "resolvedW_jet1_genJetIdx",
            "resolvedW_jet2_genJetIdx",
            "resolvedW_jet1_partonFlavour",
            "resolvedW_jet2_partonFlavour",
            "resolvedW_jet1_genVmom",
            "resolvedW_jet2_genVmom",
            "resolvedW_genMatched",
        ],
    }

    # Add base branches
    for b in base_branches:
        branchList.push_back(b)

    # Add extra depending on mode
    for b in mode_branches.get(mode, []):
        branchList.push_back(b)

    # Add extra depending on mode
    if mc > 0:
        for b in mode_MConly_branches.get(mode, []):
            branchList.push_back(b)

    if doSynch: return branchListSynch
    return branchList
