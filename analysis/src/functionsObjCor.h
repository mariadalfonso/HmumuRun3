#ifndef MYFUN                                                                                                                                                                       
#define MYFUN                                                                                                                                                                       

using Vec_b = ROOT::VecOps::RVec<bool>;
using Vec_f = ROOT::VecOps::RVec<float>;
using Vec_i = ROOT::VecOps::RVec<int>;
using Vec_ui = ROOT::VecOps::RVec<unsigned int>;
using Vec_s = ROOT::VecOps::RVec<short>;

/*
Vec_f computeMUcorrection(Vec_f mu_pt, Vec_f mu_eta, Vec_f mu_phi, Vec_i mu_charge, Vec_ui mu_nTrackerLayers, bool isData, float event, float luminosityBlock ){

  Vec_f new_mu(mu_pt.size());

  for (unsigned int idx = 0; idx < mu_pt.size(); ++idx) {

    // Data apply scale correction
    // MC apply scale shift and resolution smearing

    if (isData) new_mu[idx] = pt_scale(isData, mu_pt[idx], mu_eta[idx], mu_phi[idx], mu_charge[idx]);
    else {
      auto pt_scale_corr = pt_scale(isData, mu_pt[idx], mu_eta[idx], mu_phi[idx], mu_charge[idx]);
      new_mu[idx] = pt_resol(pt_scale_corr, mu_eta[idx], mu_phi[idx], float(mu_nTrackerLayers[idx]), event, luminosityBlock);
    }

  }

  return new_mu;

}
*/

/*
float computeHiggsPtCorrection(float HTXS_Higgs_pt, unsigned char HTXS_njets30){

  float myCorr = csetH->at("nnlops_powheg_ratio_run3")->evaluate({HTXS_Higgs_pt,HTXS_njets30});
  float new_pt = HTXS_Higgs_pt * myCorr;

  return new_pt;

}
*/

//on the Z
float computeDYturbo(float boson_genPt, float boson_genMass){

  float weight = 1.;

  float pt_eval = std::min(boson_genPt, 50.f);

  if ( boson_genMass > 70 && boson_genMass<=106 ) weight = (csetZ1->at("qt_norm_reweight")->evaluate({pt_eval}));
  else if ( boson_genMass > 106 && boson_genMass<160 ) weight = csetZ2->at("qt_norm_reweight")->evaluate({pt_eval});

  // protect against bad values
  if (weight > 1.5 || weight < 0.01 || weight < -998.)
    weight = 1.;

  return weight;

}

Vec_f getLeptonJetBTag(const Vec_f &Jet_btagDeepFlavB,
		       const Vec_s &Lepton_jetIdx)
{
    Vec_f out(Lepton_jetIdx.size(), 0.f);

    for (size_t i = 0; i < Lepton_jetIdx.size(); ++i) {
        if (Lepton_jetIdx[i] >= 0)
            out[i] = Jet_btagDeepFlavB[Lepton_jetIdx[i]];
    }

    return out;
}

Vec_f computeLeptonJetPtRatio(
    const Vec_f& relIso)
{
    Vec_f out(relIso.size());

    for (size_t i = 0; i < relIso.size(); ++i) {
        out[i] = std::min(1.f/(1.f + relIso[i]), 1.5f);
    }

    return out;
}

/*
Vec_f reshapeBTVdiscr(MyCorrections corrSFs, Vec_f Jet_btagRobustParTAK4B, Vec_f Jet_partonFlavour, Vec_f Jet_eta, Vec_f Jet_pt, bool isData) {

  if (isData) return Jet_btagRobustParTAK4B; // do nothing

  Vec_f new_discr(Jet_btagRobustParTAK4B.size());

  for (unsigned int idx = 0; idx < Jet_btagRobustParTAK4B.size(); ++idx) {
    new_discr[idx] = Jet_btagRobustParTAK4B[idx] * corrSFs.eval_btv("central",abs(Jet_partonFlavour[idx])==5?5:abs(Jet_partonFlavour[idx])==4?4:0, Jet_eta[idx], Jet_pt[idx], Jet_btagRobustParTAK4B[idx], "L");
    std::cout << " new_discr[idx] = " << new_discr[idx] << " org Jet_btagRobustParTAK4B[idx] = " << Jet_btagRobustParTAK4B[idx] << std::endl;
  }

  return new_discr;

}
*/

Vec_f computeEleSSCorrection(MyCorrections& corrSFs, const Vec_f& ele_pt, const Vec_f& ele_eta, const Vec_f& ele_r9, const Vec_f& ele_gain, const ULong64_t event, const UInt_t run, bool isData, const std::string& year){

  std::vector<double> random_numbers(ele_pt.size(), 0.0);

  // this is what's implemented: each event get the same reproducible random_numbers; each electron in the list get a different value
  // to recheck what should be
  if (!isData) {
    unsigned int seed = static_cast<unsigned int>(event + 0.5);
    std::mt19937 gen(seed);
    std::normal_distribution<> dist(0.0, 1.0);
    for (auto &x : random_numbers) x = dist(gen);
  }

  Vec_f new_ele; new_ele.resize(ele_pt.size());
  for (unsigned int idx = 0; idx < ele_pt.size(); ++idx) {
    if (isData) new_ele[idx] = ele_pt[idx] * corrSFs.eval_electronScaleData(year, "scale", run, ele_eta[idx], ele_r9[idx], ele_pt[idx], ele_gain[idx]);
    else new_ele[idx] = ele_pt[idx] * (1 + random_numbers[idx] * corrSFs.eval_electronSmearingSystMC("smear", ele_pt[idx], ele_eta[idx], ele_r9[idx]));
  }
  return new_ele;

}

// Returns {MET_pt, MET_phi} after applying the JEC to the jets, starting from RAW MET.
//// need to to this before the JEC redefinition
std::pair<float, float> computeMETforJECcorrection(MyCorrections& corrSFs,
						   float RAWMET_pt, float RAWMET_phi,
						   const Vec_f& Jet_chEmEF, const Vec_f& Jet_neEmEF,
						   const Vec_f& Jet_muonSubtrFactor, const Vec_f& Jet_muonSubtrDeltaPhi,
						   const Vec_f& Jet_pt_nano, const Vec_f& Jet_rawFactor,
						   const Vec_f& Jet_eta, const Vec_f& Jet_phi, const Vec_f& Jet_area,
						   float rho, UInt_t run, bool isData,
						   const std::string& year, const std::string& mc)
{

  // Start from RAW MET
  double metX = RAWMET_pt * std::cos(RAWMET_phi);
  double metY = RAWMET_pt * std::sin(RAWMET_phi);

  for (unsigned int idx = 0; idx < Jet_pt_nano.size(); ++idx) {
    if (Jet_chEmEF[idx] + Jet_neEmEF[idx] >= 0.9f) continue;

    const float rawPt = Jet_pt_nano[idx] * (1.0f - Jet_rawFactor[idx]);
    const float corr  = corrSFs.eval_jetCORR(Jet_area[idx], Jet_eta[idx], Jet_phi[idx],
                                             rawPt, rho, isData,
					     run, year, mc);
    // jets are clamp if negative
    // https://gitlab.cern.ch/cms-analysis/general/CMSJMECalculators/-/blob/main/src/Type1METVariationsCalculator.cc?ref_type=heads
    //if (corr <= 0.0f) corr = 1.0f;
    const float newPt = rawPt * corr;

    const float muFrac = 1.0f - Jet_muonSubtrFactor[idx];
    if (newPt * muFrac < 15.0f) continue;
    // Jets that fall out of the standard Jet collection at low pT are stored in NanoAOD's CorrT1METJet collection
    // ?? check in general jets near the threshould likely need to recove them with CorrT1METJet

    // MET_new = MET_raw - (new - raw) * muFrac, projected onto x and y
    const float delta = (rawPt - newPt) * muFrac;
    const float phi   = Jet_phi[idx] + Jet_muonSubtrDeltaPhi[idx];
    metX += delta * std::cos(phi);
    metY += delta * std::sin(phi);
  }

  return {static_cast<float>(std::hypot(metX, metY)),
        static_cast<float>(std::atan2(metY, metX))};

}

Vec_f computeJECcorrection(MyCorrections& corrSFs, const Vec_f& jet_pt, const Vec_f& jet_rawFactor, const Vec_f& jet_eta, const Vec_f& jet_phi, const Vec_f& jet_area, float rho, UInt_t run, bool isData, const std::string& year, string mc, int doAk4){

  Vec_f new_jet; new_jet.resize(jet_pt.size());
  Vec_f raw_jet; raw_jet.resize(jet_pt.size());
  for (unsigned int idx = 0; idx < jet_pt.size(); ++idx) {                                                                                                                            
    raw_jet[idx] = jet_pt[idx] * (1.0f - jet_rawFactor[idx]);
    if (doAk4) new_jet[idx] = raw_jet[idx] * corrSFs.eval_jetCORR(jet_area[idx], jet_eta[idx], jet_phi[idx], raw_jet[idx], rho, isData, run, year, mc );
    else new_jet[idx] = raw_jet[idx] * corrSFs.eval_fatJetCORR(jet_area[idx], jet_eta[idx], jet_phi[idx], raw_jet[idx], rho, isData, run, year, mc );
  }                                                                                                                                                                                   
  return new_jet;                                                                                                                                                                     
}                                                                                                                                                                                   

Vec_f computeJECuncertainties(MyCorrections& corrSFs, const Vec_f& jet_pt, const Vec_f& jet_eta, int doAk4 = 1){
  Vec_f new_jet_delta; new_jet_delta.resize(jet_pt.size());
  for (unsigned int idx = 0; idx < jet_pt.size(); ++idx) {
    if (doAk4) new_jet_delta[idx] = corrSFs.eval_jesUnc(jet_eta[idx], jet_pt[idx], 0);
    else new_jet_delta[idx] = corrSFs.eval_fatJesUnc(jet_eta[idx], jet_pt[idx]);
  }
  return new_jet_delta;
}

// MET JES variation: returns {{MET_pt_dn, MET_phi_dn}, {MET_pt_up, MET_phi_up}} for Vary(["PuppiMET_pt","PuppiMET_phi"], ...)
ROOT::VecOps::RVec<Vec_f> computeMETJESvar(float met_pt, float met_phi,
                                           const Vec_f& jet_pt, const Vec_f& jet_jes_delta,
                                           const Vec_f& jet_phi,
                                           const Vec_f& jet_chEmEF, const Vec_f& jet_neEmEF)
{
  double metX = met_pt * std::cos(met_phi);
  double metY = met_pt * std::sin(met_phi);

  double dX = 0., dY = 0.;
  for (unsigned int i = 0; i < jet_pt.size(); ++i) {
    if (jet_chEmEF[i] + jet_neEmEF[i] >= 0.9f) continue;
    double dpt = jet_pt[i] * jet_jes_delta[i];
    dX += dpt * std::cos(jet_phi[i]);
    dY += dpt * std::sin(jet_phi[i]);
  }

  double metX_up = metX - dX, metY_up = metY - dY;
  double metX_dn = metX + dX, metY_dn = metY + dY;

  return {
    {static_cast<float>(std::hypot(metX_dn, metY_dn)), static_cast<float>(std::atan2(metY_dn, metX_dn))},
    {static_cast<float>(std::hypot(metX_up, metY_up)), static_cast<float>(std::atan2(metY_up, metX_up))}
  };
}

// central code in https://gitlab.cern.ch/cms-analysis/general/CMSJMECalculators/-/blob/main/src/JetVariationsCalculator.cc?ref_type=heads#L145
//// need to to this after the JEC redefinition
Vec_f computeJERcorrections(MyCorrections& corrSFs, const Vec_f& jet_pt, const Vec_f& jet_eta, const Vec_i& jet_genJetIdx, const Vec_f& GenJet_pt, const double rho, bool isData, UInt_t run, UInt_t lumi, ULong64_t event, int variation = 0){

  if(isData) return jet_pt;

  // event level seed
  const ULong64_t seed64 = (ULong64_t(run) << 20) + (ULong64_t(lumi) << 10) + event + 1
    + (jet_eta.size() ? static_cast<int>(jet_eta[0] / 0.01) : 0);
  const int seed = static_cast<int>(static_cast<UInt_t>(seed64));

  Vec_f new_jet_pt; new_jet_pt.resize(jet_pt.size());

  for (unsigned int idx = 0; idx < jet_pt.size(); ++idx) {
    double s_jer = corrSFs.eval_jerSF(jet_eta[idx], jet_pt[idx]);
    if (variation != 0) s_jer += variation * corrSFs.eval_jerUnc(jet_eta[idx], jet_pt[idx]);
    double pt_res_gen = corrSFs.eval_jerPtRes(jet_eta[idx], jet_pt[idx], rho);
    double sf = 1.0;

    bool isMatchedJet = false;
    if(jet_genJetIdx[idx] >= 0 && GenJet_pt.size() > (unsigned)jet_genJetIdx[idx]) {
      double pt_diff = jet_pt[idx]-GenJet_pt[jet_genJetIdx[idx]];
      double maxSigmaPtRel = 3;
      if(std::abs(pt_diff) < maxSigmaPtRel*jet_pt[idx]*pt_res_gen){ // check uses |dpt|
          isMatchedJet = true;
	  sf = std::max(1.0 + (s_jer - 1.0) * pt_diff / jet_pt[idx], 0.0);
      }
    } // gen matched jets
    if(isMatchedJet == false && (std::abs(jet_eta[idx]) < 2.5 || std::abs(jet_eta[idx]) > 3.0)) {
      sf = std::max( 0.0, corrSFs.eval_jerSmear(jet_pt[idx], jet_eta[idx], -1.0, rho, seed, pt_res_gen, s_jer));
    }
    // new jet pt
    new_jet_pt[idx] = jet_pt[idx] * sf;

  }

  return new_jet_pt;

  //should apply the same factor to the jet mass, not just pT

}

Vec_b cleaningJetVetoMapMask(const Vec_f& jet_eta, const Vec_f& jet_phi, const std::string& year) {
  Vec_b jet_vetoMap_mask(jet_eta.size(), true);                                                                                                                                       
  for (unsigned int idx = 0; idx < jet_eta.size(); ++idx) {                                                                                                                           
    double jetVetoMap = corr_sf.eval_jetVeto(jet_eta[idx], jet_phi[idx]);                                                                                                               
    if(jetVetoMap > 0) jet_vetoMap_mask[idx] = false;                                                                                                                                   
  }                                                                                                                                                                                   
  return jet_vetoMap_mask;                                                                                                                                                            
}                                                                                                                                                                                   

Vec_b cleaningJetIDMask(const Vec_f& jet_eta, const Vec_f& jet_chHEF, const Vec_f& jet_neHEF, const Vec_f& jet_chEmEF, const Vec_f& jet_neEmEF, const Vec_f& jet_muEF, const Vec_f& jet_chMultiplicity, const Vec_f& jet_neMultiplicity, const std::string& year) {
  Vec_b jetID_mask(jet_eta.size(), true);                                                                                                                                             
  for (unsigned int idx = 0; idx < jet_eta.size(); ++idx) {                                                                                                                           
    int jetID = corr_sf.eval_jetID(jet_eta[idx], jet_chHEF[idx], jet_neHEF[idx], jet_chEmEF[idx], jet_neEmEF[idx], jet_muEF[idx], jet_chMultiplicity[idx], jet_neMultiplicity[idx]); 
    if (jetID == 0 ) jetID_mask[idx] = false;
  }                                                                                                                                                                                   
  return jetID_mask;                                                                                                                                                                  
}

Vec_b cleaningJetSelMask(const int sel, const Vec_f& jet_eta, const Vec_f& jet_neHEF, const Vec_f& jet_chEmEF, const Vec_f& jet_muEF, const Vec_f& jet_neEmEF, const Vec_ui& jet_jetId){

  Vec_b jet_Sel_mask(jet_eta.size(), true);
  bool debug = false;
  float result = 0.0;

  for(unsigned int i=0;i<jet_eta.size();i++) {

    result = 0.0;
    if(sel >= 0){
      bool jet_passJetIdTight = false;
      if      (abs(jet_eta[i]) <= 2.7) jet_passJetIdTight = jet_jetId[i] & (1 << 1);
      else if (abs(jet_eta[i]) > 2.7 && abs(jet_eta[i]) <= 3.0) jet_passJetIdTight = (jet_jetId[i] & (1 << 1)) && (jet_neHEF[i] < 0.99);
      else if (abs(jet_eta[i]) > 3.0) jet_passJetIdTight = (jet_jetId[i] & (1 << 1)) && (jet_neEmEF[i] < 0.4);

      if(sel == 0 && jet_passJetIdTight == true) result = 1.0;

      if(sel == 1) {
        bool jet_passJetIdTightLepVeto = false;
        if (abs(jet_eta[i]) <= 2.7) jet_passJetIdTightLepVeto = jet_passJetIdTight && (jet_muEF[i] < 0.8) && (jet_chEmEF[i] < 0.8);
        else jet_passJetIdTightLepVeto = jet_passJetIdTight;

        if(jet_passJetIdTightLepVeto == true) result = 1.0;
      } // sel == 1
    } // sel == 0 / 1

    if(result == 0) jet_Sel_mask[i] = false;
  }

  return jet_Sel_mask;
}


#endif                 
