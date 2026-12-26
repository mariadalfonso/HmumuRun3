#ifndef FUNCTIONS_H
#define FUNCTIONS_H

using Vec_b = ROOT::VecOps::RVec<bool>;
using Vec_d = ROOT::VecOps::RVec<double>;
using Vec_f = ROOT::VecOps::RVec<float>;
using Vec_i = ROOT::VecOps::RVec<int>;
using Vec_ui = ROOT::VecOps::RVec<unsigned int>;
using Vec_s = ROOT::VecOps::RVec<short>;

using stdVec_i = std::vector<int>;
using stdVec_b = std::vector<bool>;
using stdVec_f = std::vector<float>;

const float ele_mass_ = 0.000511;
const float muon_mass_ = 0.10566;
const float Z_mass_ = 91.1880; // GeV
const float H_mass_ = 125.0; // GeV

// TO DO: implement the correction
// https://twiki.cern.ch/twiki/bin/viewauth/CMS/TopPtReweighting

typedef ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<float> > PtEtaPhiMVector;

std::unordered_map< UInt_t, std::vector< std::pair<UInt_t,UInt_t> > > jsonMap;

bool isGoodRunLS(const bool isData, const UInt_t run, const UInt_t lumi) {

  if(not isData) return true;
  if(jsonMap.find(run) == jsonMap.end()) return false; // run not found

  auto& validlumis = jsonMap.at(run);
  auto match = std::lower_bound(std::begin(validlumis), std::end(validlumis), lumi,
                                [](std::pair<unsigned int, unsigned int>& range, unsigned int val) { return range.second < val; });
  return match->first <= lumi && match->second >= lumi;
}

Vec_i indices(const int size, const int start = 0) {
    Vec_i res(size, 0);
    std::iota(std::begin(res), std::end(res), start);
    return res;
}

Vec_f NomUpDownVar(const float nom, const float up, const float down, float weight) {

  Vec_f res(3, 1);
  res[0] = weight;  // nom - already mutliplied for the Nom
  res[1] = (nom!=0) ? weight*up/nom : weight;  // up
  res[2] = (nom!=0) ? weight*down/nom : weight;  // down

  return res;
}

Vec_b cleaningMask(const Vec_i& idxs, int size) {

  Vec_b mask(size, true);
  for (int idx : idxs) {
    if(idx < 0) continue;
    mask[idx] = false;
  }
  return mask;
}

/*
int pickFsrForMuon(int muIdx,
                   const ROOT::VecOps::RVec<int>& mu_fsrIdx,
                   const ROOT::VecOps::RVec<float>& fsr_pt,
                   const ROOT::VecOps::RVec<float>& fsr_dROverEt2,
                   const ROOT::VecOps::RVec<float>& fsr_iso,
                   float mu_pt)
{
    // invalid muon
    if (muIdx < 0 || muIdx >= (int)mu_fsrIdx.size())
        return -1;

    int fsr_idx = mu_fsrIdx[muIdx];

    // no associated FSR
    if (fsr_idx < 0 ||
        fsr_idx >= (int)fsr_pt.size() ||
        fsr_idx >= (int)fsr_dROverEt2.size() ||
        fsr_idx >= (int)fsr_iso.size())
        return -1;

    // Apply selection
    if ( (fsr_pt[fsr_idx] / mu_pt) < 0.4 &&
         fsr_dROverEt2[fsr_idx] < 0.012 &&
         fsr_iso[fsr_idx] < 1.8 )
    {
        return fsr_idx;
    }

    return -1;
}

int pickFsrForMuon(int muIdx,
                   const ROOT::VecOps::RVec<int>& mu_fsrIdx)
{
    if (muIdx < 0) return -1;
    int idx = mu_fsrIdx[muIdx];
    return (idx >= 0) ? idx : -1;
}

Vec_b fsrMask(Vec_i indices, int size) {

  Vec_b mask(size, false);
  for (int idx : indices) {
    if(idx < 0) continue;
    mask[idx] = true;
  }
  return mask;
}


*/

ROOT::VecOps::RVec<int> pickFsrForMuons(
    const ROOT::VecOps::RVec<int>& mu_fsrIdx,
    const ROOT::VecOps::RVec<float>& mu_pt,
    const ROOT::VecOps::RVec<float>& fsr_pt,
    const ROOT::VecOps::RVec<float>& fsr_dROverEt2,
    const ROOT::VecOps::RVec<float>& fsr_iso)
{
    ROOT::VecOps::RVec<int> result(mu_fsrIdx.size(), -1);

    for (size_t i = 0; i < mu_fsrIdx.size(); ++i) {

        // Invalid muon / missing pT
        if (i >= mu_pt.size() || mu_pt[i] <= 0)
            continue;

        int fsr_idx = mu_fsrIdx[i];

        // No associated FSR or invalid index
        if (fsr_idx < 0 ||
            fsr_idx >= (int)fsr_pt.size() ||
            fsr_idx >= (int)fsr_dROverEt2.size() ||
            fsr_idx >= (int)fsr_iso.size())
            continue;

        // FSR selection
        if ((fsr_pt[fsr_idx] / mu_pt[i]) < 0.4 &&
            fsr_dROverEt2[fsr_idx] < 0.012 &&
            fsr_iso[fsr_idx] < 1.8)
        {
            result[i] = fsr_idx;
        }
    }

    return result;
}

const Vec_f isoCorrFSR(const Vec_f& mu_reliso, const Vec_f& mu_pt, const Vec_i& fsrIdx, const Vec_f& fsr_pt)
{
    Vec_f result = mu_reliso;

    for (size_t i = 0; i < mu_reliso.size(); ++i) {

        if (i >= mu_pt.size() || mu_pt[i] <= 0)
            continue;

        if (i >= fsrIdx.size())
            continue;

        int idx = fsrIdx[i];

        if (idx >= 0 && idx < (int)fsr_pt.size()) {
            result[i] = (mu_reliso[i] * mu_pt[i] - fsr_pt[idx]) / mu_pt[i];
        }
    }

    return result;
}

const Vec_f isoCorrFSRmini(const Vec_f& mu_miniIso, const Vec_f& mu_pt, const Vec_i& fsrIdx, const Vec_f& fsr_pt)
{
  Vec_f out = mu_miniIso;

  for (size_t i = 0; i < mu_miniIso.size(); ++i) {

    if (i >= fsrIdx.size() || i >= mu_pt.size() || mu_pt[i] <= 0) continue;
    const int idx = fsrIdx[i];
    if (idx < 0 || idx >= (int)fsr_pt.size()) continue;

    out[i] = std::max(0.f, (mu_miniIso[i] * mu_pt[i] - fsr_pt[idx]) / mu_pt[i]);
  }
  return out;
}


Vec_b fatJetMask(const Vec_i& FatJet_muonIdx3SJ, int muon1_idx, int muon2_idx) {

  Vec_b mask(FatJet_muonIdx3SJ.size(), true);

  for (size_t i = 0; i < FatJet_muonIdx3SJ.size(); ++i) {
    int idx = FatJet_muonIdx3SJ[i];
    if (idx >= 0 && (idx == muon1_idx || idx == muon2_idx)) mask[i] = false;
  }

  return mask;
}

TLorentzVector MakeTLV(const float pt, const float eta, const float phi, const float mass) {
    TLorentzVector v;
    v.SetPtEtaPhiM(pt, eta, phi, mass);
    return v;
}

TLorentzVector MakeTLVSum(const TLorentzVector& p1,
                       int fsr_idx,
		       const Vec_f& fsr_pt,
                       const Vec_f& fsr_eta,
                       const Vec_f& fsr_phi
		       ) {

  TLorentzVector ph;

  // no associated FSR or invalid index
  if (fsr_idx < 0 ||
      fsr_idx >= (int)fsr_pt.size() ||
      fsr_idx >= (int)fsr_eta.size() ||
      fsr_idx >= (int)fsr_phi.size()) {
    return p1;
  }

  ph.SetPtEtaPhiM(fsr_pt[fsr_idx],
                  fsr_eta[fsr_idx],
                  fsr_phi[fsr_idx], 0);

  return p1 + ph;
}

float deltaPhi(float phi1, float phi2) {
  float result = phi1 - phi2;
  while (result > float(M_PI)) result -= float(2*M_PI);
  while (result <= -float(M_PI)) result += float(2*M_PI);
  return result;
}

float deltaR2(float eta1, float phi1, float eta2, float phi2) {
  float deta = eta1-eta2;
  float dphi = deltaPhi(phi1,phi2);
  return deta*deta + dphi*dphi;
}

float deltaR(float eta1, float phi1, float eta2, float phi2) {
  return std::sqrt(deltaR2(eta1,phi1,eta2,phi2));
}

Vec_b deltaRMask(const Vec_f & eta) {
  Vec_b mask(eta.size(), true);
  return mask;
}

Vec_b deltaRMask(float eta1, float phi1,
		 const Vec_f & eta2,
		 const Vec_f & phi2,
		 float minDR = 0.8)
{
    Vec_b mask(eta2.size(), true);

    for (size_t i = 0; i < eta2.size(); i++) {
        float dr = deltaR(eta1, phi1, eta2[i], phi2[i]);
        mask[i] = (dr < minDR) ? false : true;
    }
    return mask;
}


float minDRmusJ(const TLorentzVector& VBFCand, const TLorentzVector& mu1, const TLorentzVector& mu2 ){

  float dr1 = deltaR2(VBFCand.Eta(), VBFCand.Phi(), mu1.Eta(), mu1.Phi());
  float dr2 = deltaR2(VBFCand.Eta(), VBFCand.Phi(), mu2.Eta(), mu2.Phi());

  return std::min(sqrt(dr1),sqrt(dr2));
}

// B-tagging strength
float getB_TaggingStrength(float bjet_discr1, float bjet_discr2) {
    // Combined b-jet discriminator strength
    return std::max(bjet_discr1, bjet_discr2);
}

// $$$$$$$$$$
// here the angles i.e. Collin Sopper will move these to another file

std::pair<float, float> CollinSopperAngles(const TLorentzVector& mu1, const TLorentzVector& mu2, float mu1_charge, float mu2_charge) {

 // Set references correctly at initialization
  const TLorentzVector& pMinus = (mu1_charge < 0 ? mu1 : mu2);
  const TLorentzVector& pPlus  = (mu1_charge < 0 ? mu2 : mu1);

  // Dilepton 4-vector and boost vector to go to its rest frame
  TLorentzVector Higgs = pPlus + pMinus;
  TVector3 beta = Higgs.BoostVector(); // boost to lab->dilepton rest: Boost(-beta)

  // Copy the mu- and boost into the dilepton rest frame
  TLorentzVector pMinus_rf = pMinus;
  pMinus_rf.Boost(-beta);

  // Construct (approximate) beam four-vectors in lab frame.
  // Only directions matter; energies can be arbitrary positive numbers.
  // We use unit z directions for the two beams.
  TLorentzVector beam1_lab; // +z
  TLorentzVector beam2_lab; // -z
  beam1_lab.SetPxPyPzE(0.0, 0.0, 1.0, 1.0);
  beam2_lab.SetPxPyPzE(0.0, 0.0,-1.0, 1.0);

  // Boost beams into dilepton rest frame
  TLorentzVector beam1_rf = beam1_lab;
  TLorentzVector beam2_rf = beam2_lab;
  beam1_rf.Boost(-beta);
  beam2_rf.Boost(-beta);

  // Use spatial parts to make unit vectors
  TVector3 b1 = beam1_rf.Vect();
  TVector3 b2 = beam2_rf.Vect();
  // Protect against degenerate cases
  if (b1.Mag() == 0 || b2.Mag() == 0) {
    return std::make_pair(std::nanf(""), std::nanf(""));
  }
  TVector3 b1u = b1.Unit();
  TVector3 b2u = b2.Unit();

  // Collins-Soper axes:
  TVector3 zCS = (b1u - b2u).Unit(); // z axis (bisector)
  TVector3 xCS = (b1u + b2u).Unit(); // x axis (sum)
  TVector3 yCS = zCS.Cross(xCS).Unit();

  // Momentum of the selected lepton (mu-) in CS frame
  TVector3 p = pMinus_rf.Vect();
  double pMag = p.Mag();
  if (pMag == 0) {
    return std::make_pair(std::nanf(""), std::nanf(""));
  }

  // cos(theta_CS)
  double cosTheta = p.Dot(zCS) / pMag;
  // phi_CS from x,y projections
  double projX = p.Dot(xCS);
  double projY = p.Dot(yCS);
  double phi = std::atan2(projY, projX); // range (-pi, pi)

  return std::make_pair(static_cast<float>(cosTheta),
			static_cast<float>(phi));

}

// $$$$$$$$$$
// above generic RDF analysis functinos
// below analysis oriented functions


// pdgId of the first non-muon ancestor of gen particle gi (Muon_genPartIdx), skipping
// FSR muon copies: 25 H, 23 Z, 24 W, 15 tau, 4/5 c/b hadron, 0 if unmatched.
int genOriginPdg(int gi, const Vec_i& pdg, const Vec_s& mom) {

  if (gi < 0 || gi >= (int)pdg.size()) return 0;

  int i = gi;
  for (int n = 0; n < 50; ++n) {          // guard against a malformed chain
    int m = mom[i];
    if (m < 0 || m >= (int)pdg.size()) return 0;
    if (std::abs(pdg[m]) != 13) return pdg[m];
    i = m;
  }
  return 0;
}

float getGenPart_boson(const Vec_f & GenPart_xyz, const Vec_i & GenPart_status, const Vec_i & GenPart_pdgId, const Vec_s &  GenPart_genPartIdxMother, int typeBos=23) {

  // this only works for Z

  const size_t n = GenPart_pdgId.size();

  for (size_t i = 0; i < n; ++i) {

    if (std::abs(GenPart_pdgId[i]) != 13)
      continue;

    int mother1 = GenPart_genPartIdxMother[i];
    if (mother1 < 0 || mother1 >= (int)n)
      continue;

    if (GenPart_pdgId[mother1] != typeBos)
      continue;

    for (size_t j = i + 1; j < n; ++j) {

      if (GenPart_pdgId[i] + GenPart_pdgId[j] != 0)
	continue;

      int mother2 = GenPart_genPartIdxMother[j];

      if (mother1 != mother2)
	continue;

      return GenPart_xyz[mother1];
    }
  }

  return -999.f;

}

float getLHEPart_boson(const Vec_f & LHEPart_xyz, const Vec_i & LHEPart_status, const Vec_i & LHEPart_pdgId, int typeBos=24) {

  float var = -999.;
  for (unsigned int j = 0; j < LHEPart_xyz.size(); ++j) {

    if(typeBos == 25 && abs(LHEPart_pdgId[j])==25 ) var = LHEPart_xyz[j];
    else if ( typeBos == 23 && abs(LHEPart_pdgId[j])==23 ) var = LHEPart_xyz[j];
    else if ( typeBos == 24 && abs(LHEPart_pdgId[j])==24 ) var = LHEPart_xyz[j];

  }
  return var;
}

Vec_i getLHEPart_match(const Vec_f & Jeta, const Vec_f & Jphi, const Vec_f & LHEPart_eta, const Vec_f & LHEPart_phi, const Vec_i & LHEPart_status, const Vec_i & LHEPart_pdgId, bool isData) {

  Vec_i idxMatch_(Jeta.size(), -1);
  if(isData) return idxMatch_;

  for (unsigned int idx = 0; idx < Jeta.size(); ++idx) {
    for (unsigned int j = 0; j < LHEPart_eta.size(); ++j) {
      if(LHEPart_status[j]!=1) continue; // outgoing
      float dr2 = deltaR2(Jeta[idx], Jphi[idx], LHEPart_eta[j], LHEPart_phi[j]);
      if(dr2>0.5*0.5) continue;
      idxMatch_[idx] = j;
    }
  }
  return idxMatch_;
}

float mt(float pt1, float phi1, float pt2, float phi2) {
  return std::sqrt(2*pt1*pt2*(1-std::cos(phi1-phi2)));
}

// Resolution on mT, from the PuppiMET covariance and the muon pT error.
float mtErr(const float pt, const float ptErr, const float phi,
            const float met_pt, const float met_phi,
            const float covXX, const float covXY, const float covYY) {

  const float m = mt(pt, phi, met_pt, met_phi);
  if (m <= 0.f) return 0.f;

  const float gx = (pt/m) * (std::cos(met_phi) - std::cos(phi));
  const float gy = (pt/m) * (std::sin(met_phi) - std::sin(phi));

  float var = gx*gx*covXX + 2.f*gx*gy*covXY + gy*gy*covYY;

  const float dpt = m / (2.f*pt) * ptErr;
  var += dpt*dpt;

  return std::sqrt(std::max(0.f, var));
}

// mT of each muon with MET.
Vec_f mtVec(const Vec_f& pt, const Vec_f& phi, float met_pt, float met_phi) {

  Vec_f out;
  out.reserve(pt.size());
  for (size_t k = 0; k < pt.size(); ++k)
    out.push_back(mt(pt[k], phi[k], met_pt, met_phi));
  return out;
}

// mtErr for each muon.
Vec_f mtErrVec(const Vec_f& pt, const Vec_f& ptErr, const Vec_f& phi,
               float met_pt, float met_phi,
               float covXX, float covXY, float covYY) {

  Vec_f out;
  out.reserve(pt.size());
  for (size_t k = 0; k < pt.size(); ++k)
    out.push_back(mtErr(pt[k], ptErr[k], phi[k],
                        met_pt, met_phi, covXX, covXY, covYY));
  return out;
}

int topology(float eta1, float eta2) {

  int topology = 0;
  if (abs(eta1)<1.4 and abs(eta2)<1.4) topology = 1; // this is BB
  if (abs(eta1)<1.4 and abs(eta2)>1.4) topology = 2; // this is BE
  if (abs(eta1)>1.4 and abs(eta2)<1.4) topology = 3; // this is EB
  if (abs(eta1)>1.4 and abs(eta2)>1.4) topology = 4; // this is EE

  return topology;
}

// pass by const reference! your version copies the whole RVec on every event
inline int hardest_pt_idx(const Vec_f& pts) {
  if (pts.empty()) return -1;
  return (int)ROOT::VecOps::ArgMax(pts);
}

/*
// https://twiki.cern.ch/twiki/bin/view/CMS/JetID13p6TeV
// bug fix for v12 nano
// going to use the json for v15

Vec_b cleaningJetSelMask(int sel, Vec_f jet_eta, Vec_f jet_neHEF, Vec_f jet_chEmEF, Vec_f jet_muEF, Vec_f jet_neEmEF, Vec_ui jet_jetId){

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
*/

float Minv(const TLorentzVector& p1, const TLorentzVector& p2) {
  return (p1 + p2).M();
}

float MinvErr(const float pt1, const float err1, const float pt2, const float err2) {
  return 0.5f * sqrt((err1*err1)/(pt1*pt1) + (err2*err2)/(pt2*pt2));
}

float minDeta(const float etaDiMu, const float jetEta1, const float jetEta2) {
  return   std::min(abs(etaDiMu-jetEta1),abs(etaDiMu-jetEta2));
}

float minDphi(const float DiMu, const float jet1, const float jet2) {
  return   std::min(deltaPhi(DiMu,jet1),deltaPhi(DiMu,jet2));
}

//https://github.com/cms-sw/cmssw/blob/master/CommonTools/RecoUtils/plugins/LeptonFSRProducer.cc#L59

float MinvCorr(const TLorentzVector& p1,
               const TLorentzVector& p2,
               int fsr1_idx, int fsr2_idx,
               const Vec_f& fsr_pt,
               const Vec_f& fsr_eta,
               const Vec_f& fsr_phi,
	       //	       const Vec_f& FsrPhoton_dROverEt2,
	       //	       const Vec_f& isolation,
               int typeVar)
{
    TLorentzVector p4 = p1 + p2;

    if (fsr1_idx >= 0 && fsr1_idx < fsr_pt.size()) {
      //      if (fsr_pt[fsr1_idx] / p1.Pt() < 0.4 and FsrPhoton_dROverEt2[fsr1_idx]<0.012 and isolation[fsr1_idx]>1.8) {
      TLorentzVector ph;
      ph.SetPtEtaPhiM(fsr_pt[fsr1_idx],
		      fsr_eta[fsr1_idx],
		      fsr_phi[fsr1_idx], 0);
      p4 += ph;
      //        }
    }

    if (fsr2_idx >= 0 && fsr2_idx < fsr_pt.size()) {
      //        if (fsr_pt[fsr2_idx] / p2.Pt() < 0.4 and FsrPhoton_dROverEt2[fsr2_idx]<0.012) {
      TLorentzVector ph;
      ph.SetPtEtaPhiM(fsr_pt[fsr2_idx],
		      fsr_eta[fsr2_idx],
		      fsr_phi[fsr2_idx], 0);
      p4 += ph;
      //    }
    }

    if (typeVar == 0) return p4.M();
    if (typeVar == 1) return p4.Pt();
    if (typeVar == 2) return p4.Rapidity();
    if (typeVar == 3) return p4.Eta();
    if (typeVar == 4) return p4.Phi();
    return 0.f;
}

bool freeOfZ(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_i& charges, const float mass_){
// useful for the Wmunu + Hmm 3mu final state

  bool freeOfZ=true;

  int n = etas.size();

  for (int i = 0; i < n; i++){

    for (int j = i+1; j < n; j++){

      if (charges[i]*charges[j]>0) continue; // looking for OS

      PtEtaPhiMVector pi(pts[i], etas[i], phis[i], mass_);
      PtEtaPhiMVector pj(pts[j], etas[j], phis[j], mass_);

      float delta = abs((pi + pj).M() - Z_mass_);

      if ( delta <10 ) freeOfZ=false;

    }
  }

  return freeOfZ;

}

stdVec_i pickExtraMu(const Vec_f& pts,
		   int mu1_idx, int mu2_idx)
{

  stdVec_i idx_(2, -1);
  int n = pts.size();
  int counter=0;

  // Loop over all other muons
  for (int k = 0; k < n; k++) {
    if (k == mu1_idx || k == mu2_idx) continue;

    idx_[counter]=k;
    counter++;

    if(counter>1) break; // this count up to 2 extra mu
  }

  return idx_;
}

float wrongOSSFmass(const Vec_f& pts,
		    const Vec_f& etas,
		    const Vec_f& phis,
		    const Vec_f& charges,
		    int mu1_idx, int mu2_idx)
{
    const float Z_MASS = 91.1876;

    float bestMass = -1.f;
    float bestScore = 1e9;  // distance from Z or low-mass threshold

    int n = pts.size();

    // Loop over all other muons
    for (int k = 0; k < n; k++) {
        if (k == mu1_idx || k == mu2_idx) continue;

        // Check pair (mu1, k)
        if (charges[mu1_idx] * charges[k] < 0) {
            TLorentzVector a, b;
            a.SetPtEtaPhiM(pts[mu1_idx], etas[mu1_idx], phis[mu1_idx], muon_mass_);
            b.SetPtEtaPhiM(pts[k],       etas[k],       phis[k],       muon_mass_);
            float M = (a + b).M();

            bool nearZ   = fabs(M - Z_MASS) < 15.;
            bool lowMass = M < 12.;

            if (nearZ || lowMass) {
                float score = nearZ ? fabs(M - Z_MASS) : (12. - M);
                if (score < bestScore) {
                    bestScore = score;
                    bestMass = M;
                }
            }
        }

        // Check pair (mu2, k)
        if (charges[mu2_idx] * charges[k] < 0) {
            TLorentzVector a, b;
            a.SetPtEtaPhiM(pts[mu2_idx], etas[mu2_idx], phis[mu2_idx], muon_mass_);
            b.SetPtEtaPhiM(pts[k],       etas[k],       phis[k],       muon_mass_);
            float M = (a + b).M();

            bool nearZ   = fabs(M - Z_MASS) < 15.;
            bool lowMass = M < 12.;

            if (nearZ || lowMass) {
                float score = nearZ ? fabs(M - Z_MASS) : (12. - M);
                if (score < bestScore) {
                    bestScore = score;
                    bestMass = M;
                }
            }
        }
    }

    return bestMass;   // -1 if no alternative OS pair found in signal regions
}

struct Pair {
    int i, j;
    float mass;
};

struct PairingResult {
    Pair Zpair;
    Pair Hpair;
    float score; // -2lnL: sum of (dm/sigma)^2 + 2ln(sigma) over both bosons
    bool valid;
};


struct WHPairingResult {
    Pair  Hpair;
    int   Wmu;     // index of the muon assigned to the W
    float mtW;     // its transverse mass with MET
    float score;   // -2lnL, see findBestWHCombo
    bool  valid;
};

// Z natural width, added in quadrature to the Z-hypothesis mass resolution.
const float Gamma_Z_ = 2.4952; // GeV
// W mT mean and RMS
const float RMS_mT_ = 32.9; // GeV
const float mean_mT_ = 60.7; // GeV

// WH, 3 muons: the OS pair minimising -2lnL = sum (dm/sigma)^2 + 2ln(sigma) over
// m_H and the mT of the leftover muon.
WHPairingResult findBestWHCombo(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& charges, const Vec_f& ptErrs, const Vec_f& mts) {

  WHPairingResult best;
  best.valid = false;
  best.score = std::numeric_limits<float>::max();
  best.Wmu = -1;
  best.mtW = -1.f;

  const int n = etas.size();
  if (n != 3) return best;

  for (int i = 0; i < n; i++) {

    for (int j = i+1; j < n; j++) {

      if (charges[i]*charges[j] > 0) continue; // Higgs candidate must be OS

      const int k = 3 - i - j;                 // the leftover muon, 0+1+2 = 3

      PtEtaPhiMVector pi(pts[i], etas[i], phis[i], muon_mass_);
      PtEtaPhiMVector pj(pts[j], etas[j], phis[j], muon_mass_);

      const float mH  = (pi + pj).M();
      const float mtW = mts[k];

      const float sH = mH * MinvErr(pts[i], ptErrs[i], pts[j], ptErrs[j]);

      const float dH = (mH  - H_mass_) / sH;
      const float dW = (mtW - mean_mT_) / RMS_mT_;

      const float score = dH*dH + 2.f*std::log(sH) + dW*dW;

      if (score < best.score) {
        best.valid = true;
        best.score = score;
        best.Hpair = Pair{i, j, mH};
        best.Wmu   = k;
        best.mtW   = mtW;
      }
    }
  }

  return best;

}

PairingResult findBestZHCombo(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& charges, const Vec_f& ptErrs) {
// useful for the Zmumu + Hmm 4mu final state

  auto makePair = [&](int i, int j) {
    PtEtaPhiMVector pi(pts[i], etas[i], phis[i], muon_mass_);
    PtEtaPhiMVector pj(pts[j], etas[j], phis[j], muon_mass_);
    return Pair{i, j, (pi+pj).M()};
  };

  // possible disjoint pairings
  std::vector<std::pair<std::pair<int,int>, std::pair<int,int>>> partitions = {
    {{0,1},{2,3}}, {{0,2},{1,3}}, {{0,3},{1,2}}
  };

  PairingResult best;
  best.valid = false;
  best.score = std::numeric_limits<float>::max();

  for (auto &p : partitions) {
    int i1 = p.first.first, j1 = p.first.second;
    int i2 = p.second.first, j2 = p.second.second;

    // enforce OS requirement
    if (charges[i1] * charges[j1] != -1) continue;
    if (charges[i2] * charges[j2] != -1) continue;

    Pair p1 = makePair(i1, j1);
    Pair p2 = makePair(i2, j2);

    // per-pair resolutions, Gamma_Z in quadrature for the Z hypothesis
    const float s1 = p1.mass * MinvErr(pts[i1], ptErrs[i1], pts[j1], ptErrs[j1]);
    const float s2 = p2.mass * MinvErr(pts[i2], ptErrs[i2], pts[j2], ptErrs[j2]);

    const float s1Z = std::sqrt(s1*s1 + Gamma_Z_*Gamma_Z_);
    const float s2Z = std::sqrt(s2*s2 + Gamma_Z_*Gamma_Z_);
    const float s1H = s1;
    const float s2H = s2;

    const float d1Z = (p1.mass - Z_mass_) / s1Z;
    const float d1H = (p1.mass - H_mass_) / s1H;
    const float d2Z = (p2.mass - Z_mass_) / s2Z;
    const float d2H = (p2.mass - H_mass_) / s2H;

    const float chi2_p1Z = d1Z*d1Z + 2.f*std::log(s1Z)
                         + d2H*d2H + 2.f*std::log(s2H);
    const float chi2_p2Z = d2Z*d2Z + 2.f*std::log(s2Z)
                         + d1H*d1H + 2.f*std::log(s1H);

    PairingResult candidate;
    candidate.valid = true;

    if (chi2_p1Z < chi2_p2Z) {
      candidate.Zpair = p1;
      candidate.Hpair = p2;
      candidate.score = chi2_p1Z;
    } else {
      candidate.Zpair = p2;
      candidate.Hpair = p1;
      candidate.score = chi2_p2Z;
    }

    if (candidate.score < best.score) {
      best = candidate;
    }
  }

  return best;

}

enum class MuonPairMode {
  Chi2,
  LeadingPt
};

stdVec_i getMuonIndices(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& charges, const Vec_f& ptErrs, const std::string & mode, const Vec_f& mts, MuonPairMode modePair){

  stdVec_i idx_(2, -1);

  int n = etas.size();

  if (n <2 )  { return idx_; }
  else if (n == 2)  {
    // target hadronic final state

    if (charges[0]*charges[1] > 0) {
        return idx_;
    }
    idx_[0]=0;
    idx_[1]=1;

  } else if (n == 3 and (mode=="isVlep" or mode=="isTTlep") and modePair == MuonPairMode::Chi2) {
    // target W-->munu and H-->mumu

    auto result = findBestWHCombo(pts, etas, phis, charges, ptErrs, mts);

    if (result.valid) {
      idx_[0] = result.Hpair.i;
      idx_[1] = result.Hpair.j;
    }

  } else if (n == 4 and mode=="isVlep" and modePair == MuonPairMode::Chi2) {
    // target Z-->mumu and H--> mumu

    auto result = findBestZHCombo(pts, etas, phis, charges, ptErrs);

    if (result.valid) {
      idx_[0] = result.Hpair.i;
      idx_[1] = result.Hpair.j;
    } // check if not valid if can reuse those with high HPT

  } else {

    // highest-pT OS pair, preferring 110 < m < 150 (Run 2, arXiv:2009.04363)
    float max = 0, maxWin = 0;

    int n = etas.size(), index0 = -1, index1 = -1, iWin = -1, jWin = -1;

    for (int i = 0; i < n; i++){

      for (int j = i+1; j < n; j++){

	if (charges[i]*charges[j]>0) continue; // looking for OS

	PtEtaPhiMVector pi(pts[i], etas[i], phis[i], muon_mass_);
	PtEtaPhiMVector pj(pts[j], etas[j], phis[j], muon_mass_);

	float PT = (pi+pj).Pt();
	if (max < PT ) {
	  max = PT;
	  index0 = i;
	  index1 = j;
	}
	float M = (pi+pj).M();
	if (M > 110. && M < 150. && maxWin < PT) {
	  maxWin = PT;
	  iWin = i;
	  jWin = j;
	}
      }
    }

    idx_[0] = (iWin >= 0) ? iWin : index0;
    idx_[1] = (iWin >= 0) ? jWin : index1;

  }

  return idx_;

}

enum class JetPairMode {
  MaxMjj,
  MaxDeltaEta,
  LeadingPt
};

stdVec_i getVBFIndicies(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& masses, JetPairMode mode){

  stdVec_i idx_(2, -1);

  int n = etas.size(), index0 = -1, index1 = -1;
  float pt_limit = 20;

  // --------------------------------------------------
  // Case 3: simply take the two leading-pT jets
  // --------------------------------------------------
  if (mode == JetPairMode::LeadingPt) {
    int lead = -1, sub = -1;

    for (int i = 0; i < n; ++i) {
      if (pts[i] < pt_limit) continue;

      if (lead < 0 || pts[i] > pts[lead]) {
        sub  = lead;
        lead = i;
      } else if (sub < 0 || pts[i] > pts[sub]) {
        sub = i;
      }
    }

    if (lead >= 0 && sub >= 0) {
      idx_[0] = lead;
      idx_[1] = sub;
    }
    return idx_;
  }

  // --------------------------------------------------
  // Case 1 & 2: pairwise scan
  // --------------------------------------------------

  float max = -1.;

  for (int i = 0; i < n; i++){
    if (pts[i] < pt_limit) continue;

    for (int j = i+1; j < n; j++){
      if (pts[j] < pt_limit) continue;

      if(std::max(pts[i],pts[j]) < 35 ) continue;
      if(etas[i]*etas[j] > 0) continue;

      PtEtaPhiMVector pi(pts[i], etas[i], phis[i], masses[i]);
      PtEtaPhiMVector pj(pts[j], etas[j], phis[j], masses[j]);
      float MJJ = (pi+pj).M();
      float DetaJJ = abs(etas[i] - etas[j]);

      float metric = -1.0;
      if (mode == JetPairMode::MaxMjj)       metric = MJJ;
      if (mode == JetPairMode::MaxDeltaEta)  metric = DetaJJ;

      if (metric > max) {
        max   = metric;
        index0 = i;
        index1 = j;
      }
    }
  }

  // If a valid pair was found, reorder as leading/subleading pT
  if (index0 >= 0 && index1 >= 0){
    int leading  = (pts[index0] >= pts[index1]) ? index0 : index1;
    int sublead  = (pts[index0] >= pts[index1]) ? index1 : index0;

    idx_[0] = leading;
    idx_[1] = sublead;
  }

  //  idx_[0] = index0;
  //  idx_[1] = index1;

  return idx_;

}

float getZep(const float etaDiMu,
	     const float VBF1_eta, const float VBF2_eta
             ){

  float ZepVar = ( etaDiMu - (VBF1_eta+VBF2_eta)/2.0)/abs(VBF1_eta - VBF2_eta);

  return ZepVar;

}

float getEtaCen(const float etaDiMu, const float jetEta1, const float jetEta2) {

  float detaJJ = jetEta1 - jetEta2;
  float num = etaDiMu - (jetEta1+jetEta2)*0.5;
  return  abs(num/detaJJ);

}

float getRpt(const TLorentzVector& mu1, const TLorentzVector& mu2,
	     const TLorentzVector& VBF1Cand, const TLorentzVector& VBF2Cand ){

  TLorentzVector HiggsCand = mu1 + mu2;
  TLorentzVector All_Vec = VBF1Cand + VBF2Cand + HiggsCand;

  float Rpt = abs(All_Vec.Pt())/( abs(VBF1Cand.Pt()) + abs(VBF2Cand.Pt()) + abs(HiggsCand.Pt()) );
  return Rpt;

}

// Check whether a reco jet (by its index in the Jet collection) is
// gen-matched to a quark originating from a W(24) or Z(23).
// Returns the mother pdgId (±24 or ±23) if matched, 0 otherwise.
int jetGenOriginV(int jetIdx,
                  const Vec_s& Jet_genJetIdx,
                  const Vec_f& GenJet_eta, const Vec_f& GenJet_phi,
                  const Vec_f& GenPart_eta, const Vec_f& GenPart_phi,
                  const Vec_i& GenPart_pdgId, const Vec_s& GenPart_genPartIdxMother,
                  const Vec_i& GenPart_status) {

    if (jetIdx < 0 || jetIdx >= (int)Jet_genJetIdx.size()) return 0;
    int gji = Jet_genJetIdx[jetIdx];
    if (gji < 0 || gji >= (int)GenJet_eta.size()) return 0;

    float gjEta = GenJet_eta[gji];
    float gjPhi = GenJet_phi[gji];

    float bestDR2 = 0.16f; // dR < 0.4
    int   bestMom = 0;

    for (int ip = 0; ip < (int)GenPart_pdgId.size(); ip++) {
        int apdg = std::abs(GenPart_pdgId[ip]);
        if (apdg < 1 || apdg > 5) continue;  // light quarks only
        if (GenPart_status[ip] != 23 && GenPart_status[ip] != 71) continue;

        int mi = GenPart_genPartIdxMother[ip];
        if (mi < 0 || mi >= (int)GenPart_pdgId.size()) continue;
        int amom = std::abs(GenPart_pdgId[mi]);
        if (amom != 24 && amom != 23) continue;

        float deta = gjEta - GenPart_eta[ip];
        float dphi = gjPhi - GenPart_phi[ip];
        while (dphi >  M_PI) dphi -= 2*M_PI;
        while (dphi < -M_PI) dphi += 2*M_PI;
        float dr2 = deta*deta + dphi*dphi;

        if (dr2 < bestDR2) {
            bestDR2 = dr2;
            bestMom = GenPart_pdgId[mi];
        }
    }
    return bestMom;
}

// Find the best resolved W->jj candidate: the AK4 jet pair whose dijet
// mass best matches m_W = 80.4 GeV.  chi2 = ((m_jj - 80.4)/10)^2.
// Returns {idx1, idx2, chi2*100}, or {-1, -1, -1} if < 2 good jets.
stdVec_i getResolvedWjj(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& masses,
                        const Vec_b& goodMask) {

    stdVec_i result = {-1, -1, -1};

    const float mW = 80.4f, sigW = 10.0f;

    std::vector<int> goodIdx;
    for (int i = 0; i < (int)pts.size(); i++) {
        if (goodMask[i]) goodIdx.push_back(i);
    }

    float bestChi2 = 1e9f;
    for (int ii = 0; ii < (int)goodIdx.size(); ii++) {
        for (int jj = ii + 1; jj < (int)goodIdx.size(); jj++) {
            int i = goodIdx[ii];
            int j = goodIdx[jj];

            PtEtaPhiMVector pi(pts[i], etas[i], phis[i], masses[i]);
            PtEtaPhiMVector pj(pts[j], etas[j], phis[j], masses[j]);
            float mjj = (pi + pj).M();

            float chi2 = pow((mjj - mW) / sigW, 2);
            if (chi2 < bestChi2) {
                bestChi2 = chi2;
                result[0] = i; result[1] = j;
                result[2] = (int)(chi2 * 100);
            }
        }
    }

    return result;
}

// Top -> W(->jj) + b reconstruction: given the W candidate, find the best b-jet
// Returns {b_idx, top_chi2*100, top_mass*100}
stdVec_i getResolvedTop(int wIdx0, int wIdx1,
                         const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& masses,
                         const Vec_b& goodMask, const Vec_f& btagScores, float btagWP) {

    stdVec_i result = {-1, -1, -1};
    if (wIdx0 < 0 || wIdx1 < 0) return result;

    const float mTop = 172.5f, sigTop = 20.0f;

    PtEtaPhiMVector pW0(pts[wIdx0], etas[wIdx0], phis[wIdx0], masses[wIdx0]);
    PtEtaPhiMVector pW1(pts[wIdx1], etas[wIdx1], phis[wIdx1], masses[wIdx1]);
    auto pW = pW0 + pW1;

    float bestChi2 = 1e9f;
    for (int i = 0; i < (int)pts.size(); i++) {
        if (!goodMask[i]) continue;
        if (i == wIdx0 || i == wIdx1) continue;
        if (btagScores[i] < btagWP) continue;

        PtEtaPhiMVector pb(pts[i], etas[i], phis[i], masses[i]);
        float mTop_cand = (pW + pb).M();
        float chi2 = pow((mTop_cand - mTop) / sigTop, 2);
        if (chi2 < bestChi2) {
            bestChi2 = chi2;
            result[0] = i;
            result[1] = (int)(chi2 * 100);
            result[2] = (int)(mTop_cand * 100);
        }
    }
    return result;
}

// Gen-match a jet to a b-quark from top decay
// Returns abs(mother pdgId) if matched (6 for top), 0 otherwise
int jetGenOriginTop(int jetIdx,
                    const Vec_s& Jet_genJetIdx,
                    const Vec_f& GenJet_eta, const Vec_f& GenJet_phi,
                    const Vec_f& GenPart_eta, const Vec_f& GenPart_phi,
                    const Vec_i& GenPart_pdgId, const Vec_s& GenPart_genPartIdxMother,
                    const Vec_i& GenPart_status) {

    if (jetIdx < 0 || jetIdx >= (int)Jet_genJetIdx.size()) return 0;
    int gji = Jet_genJetIdx[jetIdx];
    if (gji < 0 || gji >= (int)GenJet_eta.size()) return 0;

    float gjEta = GenJet_eta[gji];
    float gjPhi = GenJet_phi[gji];

    float bestDR2 = 0.16f; // dR < 0.4
    int   bestMom = 0;

    for (int ip = 0; ip < (int)GenPart_pdgId.size(); ip++) {
        int apdg = std::abs(GenPart_pdgId[ip]);
        if (apdg != 5) continue;  // b-quarks only
        if (GenPart_status[ip] != 23 && GenPart_status[ip] != 71) continue;

        int mi = GenPart_genPartIdxMother[ip];
        if (mi < 0 || mi >= (int)GenPart_pdgId.size()) continue;
        int amom = std::abs(GenPart_pdgId[mi]);
        if (amom != 6) continue; // mother must be top

        float deta = gjEta - GenPart_eta[ip];
        float dphi = gjPhi - GenPart_phi[ip];
        while (dphi >  M_PI) dphi -= 2*M_PI;
        while (dphi < -M_PI) dphi += 2*M_PI;
        float dr2 = deta*deta + dphi*dphi;

        if (dr2 < bestDR2) {
            bestDR2 = dr2;
            bestMom = GenPart_pdgId[mi]; // signed: 6 (top) or -6 (antitop)
        }
    }
    return bestMom;
}

float getPtCen(const TLorentzVector& mu1, const TLorentzVector& mu2,
	       const TLorentzVector& VBF1Cand, const TLorentzVector& VBF2Cand ){

  TLorentzVector HiggsCand = mu1 + mu2;
  TLorentzVector diJets = VBF1Cand + VBF2Cand;
  TLorentzVector num = (HiggsCand-0.5*(diJets));

  return num.Pt()/diJets.Pt();

}

TLorentzVector Pair12(const TLorentzVector& mu1, const TLorentzVector& mu2) {

  TLorentzVector HiggsCand = mu1 + mu2;
  return mu1 + mu2;

}

float Pair12Minv(const float v1_Pt, const float v1_Eta, const float v1_Phi, const float v1_Mass,
                 const float v2_Pt, const float v2_Eta, const float v2_Phi, const float v2_Mass) {
  PtEtaPhiMVector p1(v1_Pt, v1_Eta, v1_Phi, v1_Mass);
  PtEtaPhiMVector p2(v2_Pt, v2_Eta, v2_Phi, v2_Mass);
  return (p1 + p2).M();

}

//VH / VBF discrimination
//DY rejection

float metBisectorProjection(const TLorentzVector& mu1,
                            const TLorentzVector& mu2,
                            const TLorentzVector& met)
{
    //This implementation uses the geometric bisector:
    float pt1 = mu1.Pt();
    float pt2 = mu2.Pt();

    if (pt1 < 1e-8 || pt2 < 1e-8)
        return -999.f;

    float u1x = mu1.Px()/pt1;
    float u1y = mu1.Py()/pt1;

    float u2x = mu2.Px()/pt2;
    float u2y = mu2.Py()/pt2;

    float bx = u1x + u2x;
    float by = u1y + u2y;

    float norm = std::sqrt(bx*bx + by*by);
    if (norm < 1e-8)
        return -999.f;

    bx /= norm;
    by /= norm;

    // projection
    return met.Px()*bx + met.Py()*by;

    //Optional: normalized projection
    //    if (dimu.Mod()==0)
    //      return -999.f;

    //    return (metvec * bis)/dimu.Mod();

    // projection perpendicular to bisector
    //    TVector2 perp(-bis.Y(), bis.X());
    //    return metvec * perp;

}

Vec_f DeltaRToJets(const TLorentzVector& obj,
		   const Vec_f& pt,
		   const Vec_f& eta,
		   const Vec_f& phi)
{
    Vec_f out;
    out.reserve(pt.size());

    for (size_t i=0; i<pt.size(); ++i){
        TLorentzVector j;
        j.SetPtEtaPhiM(pt[i], eta[i], phi[i], 0.);
        out.push_back(obj.DeltaR(j));
    }

    return out;
}

float MinDeltaRToJets(const TLorentzVector& obj,
                      const Vec_f& pt,
                      const Vec_f& eta,
                      const Vec_f& phi)
{
    float mindr = 999.;

    for (size_t i=0; i<pt.size(); ++i){
        TLorentzVector j;
        j.SetPtEtaPhiM(pt[i], eta[i], phi[i], 0.);
        float dr = obj.DeltaR(j);
        if (dr < mindr) mindr = dr;
    }

    return (pt.size()>0 ? mindr : -1.f);
}

float bestTopMass(const Vec_f& pt,
                  const Vec_f& eta,
                  const Vec_f& phi)
{

  float best=999.;
  float target=172.5;

  for(size_t i=0;i<pt.size();++i)
   for(size_t j=i+1;j<pt.size();++j)
    for(size_t k=j+1;k<pt.size();++k){

      TLorentzVector a,b,c;
      a.SetPtEtaPhiM(pt[i],eta[i],phi[i],0);
      b.SetPtEtaPhiM(pt[j],eta[j],phi[j],0);
      c.SetPtEtaPhiM(pt[k],eta[k],phi[k],0);

      float m=(a+b+c).M();
      if (fabs(m-target)<fabs(best-target))
          best=m;
   }

  return best<999 ? best : -1;
}

float topPairChi2(const Vec_f& pt,
                  const Vec_f& eta,
                  const Vec_f& phi)
{

    const float mt0  = 172.5;
    const float mW0  = 80.4;
    const float sigT = 20.;
    const float sigW = 10.;

    int N = pt.size();
    if (N < 5) return -1.;

    auto J = [&](int i){
        TLorentzVector v;
        v.SetPtEtaPhiM(pt[i], eta[i], phi[i], 0.);
        return v;
    };

    float best = 1e9;

    //
    // -------- case N >= 6 : two tops
    //
    if (N >= 6){

        for (int a=0;a<N;a++)
        for (int b=a+1;b<N;b++)
        for (int c=b+1;c<N;c++)
        {
            std::vector<int> rem;
            for (int x=0;x<N;x++)
                if (x!=a && x!=b && x!=c) rem.push_back(x);

            for (int d0=0; d0<(int)rem.size(); d0++)
            for (int d1=d0+1; d1<(int)rem.size(); d1++)
            for (int d2=d1+1; d2<(int)rem.size(); d2++)
            {
                int d=rem[d0], e=rem[d1], f=rem[d2];

                auto ja=J(a), jb=J(b), jc=J(c);
                auto jd=J(d), je=J(e), jf=J(f);

                float mt1=(ja+jb+jc).M();
                float mt2=(jd+je+jf).M();

                float dW1 = std::min({
                    fabs((ja+jb).M()-mW0),
                    fabs((ja+jc).M()-mW0),
                    fabs((jb+jc).M()-mW0)
                });

                float dW2 = std::min({
                    fabs((jd+je).M()-mW0),
                    fabs((jd+jf).M()-mW0),
                    fabs((je+jf).M()-mW0)
                });

                float chi2 =
                    pow((mt1-mt0)/sigT,2) +
                    pow((mt2-mt0)/sigT,2) +
                    pow(dW1/sigW,2) +
                    pow(dW2/sigW,2);

                if (chi2 < best) best = chi2;
            }
        }
    }

    //
    // -------- case N == 5 : one top + one W
    //
    if (N == 5){

        for (int a=0;a<N;a++)
        for (int b=a+1;b<N;b++)
        for (int c=b+1;c<N;c++)
        {
            std::vector<int> rem;
            for (int x=0;x<N;x++)
                if (x!=a && x!=b && x!=c) rem.push_back(x);

            int d = rem[0];
            int e = rem[1];

            auto ja=J(a), jb=J(b), jc=J(c);
            auto jd=J(d), je=J(e);

            float mt = (ja+jb+jc).M();

            float dWtop = std::min({
                fabs((ja+jb).M()-mW0),
                fabs((ja+jc).M()-mW0),
                fabs((jb+jc).M()-mW0)
            });

            float dWrem = fabs((jd+je).M()-mW0);

            float chi2 =
                pow((mt-mt0)/sigT,2) +
                pow(dWtop/sigW,2) +
                pow(dWrem/sigW,2);

            if (chi2 < best) best = chi2;
        }
    }

    return best;

}

// Combined W+top reconstruction: simultaneous chi2 = (m_jj-mW)^2/sigW^2 + (m_jjb-mt)^2/sigT^2
// Returns {wIdx0, wIdx1, bIdx, combinedChi2*100, wChi2*100, topMass*100}
stdVec_i getResolvedTopCombined(const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& masses,
                                 const Vec_b& goodMask, const Vec_f& btagScores, float btagWP) {

    stdVec_i result = {-1, -1, -1, -1, -1, -1};

    const float mW = 80.4f, sigW = 10.0f;
    const float mTop = 172.5f, sigTop = 20.0f;

    std::vector<int> goodIdx;
    for (int i = 0; i < (int)pts.size(); i++) {
        if (goodMask[i]) goodIdx.push_back(i);
    }
    if ((int)goodIdx.size() < 3) return result;

    float bestChi2 = 1e9f;

    for (int ii = 0; ii < (int)goodIdx.size(); ii++) {
        for (int jj = ii + 1; jj < (int)goodIdx.size(); jj++) {
            int i = goodIdx[ii];
            int j = goodIdx[jj];

            PtEtaPhiMVector pi(pts[i], etas[i], phis[i], masses[i]);
            PtEtaPhiMVector pj(pts[j], etas[j], phis[j], masses[j]);
            float mjj = (pi + pj).M();
            float wChi2 = pow((mjj - mW) / sigW, 2);

            for (int kk = 0; kk < (int)goodIdx.size(); kk++) {
                if (kk == ii || kk == jj) continue;
                int k = goodIdx[kk];
                if (btagScores[k] < btagWP) continue;

                PtEtaPhiMVector pk(pts[k], etas[k], phis[k], masses[k]);
                float mTop_cand = (pi + pj + pk).M();
                float topChi2 = pow((mTop_cand - mTop) / sigTop, 2);
                float combinedChi2 = wChi2 + topChi2;

                if (combinedChi2 < bestChi2) {
                    bestChi2 = combinedChi2;
                    result[0] = i;
                    result[1] = j;
                    result[2] = k;
                    result[3] = (int)(combinedChi2 * 100);
                    result[4] = (int)(wChi2 * 100);
                    result[5] = (int)(mTop_cand * 100);
                }
            }
        }
    }
    return result;
}

// Semi-resolved top: FatJet W + best b-tagged AK4 jet (dR > 0.8 from FatJet)
// Returns {bIdx, topMass*100, topChi2*100}
stdVec_i getSemiResolvedTop(float fatW_pt, float fatW_eta, float fatW_phi, float fatW_mass,
                             const Vec_f& pts, const Vec_f& etas, const Vec_f& phis, const Vec_f& masses,
                             const Vec_b& goodMask, const Vec_f& btagScores, float btagWP) {

    stdVec_i result = {-1, -1, -1};
    const float mTop = 172.5f, sigTop = 20.0f;
    const float dRmin = 0.8f;

    PtEtaPhiMVector pW(fatW_pt, fatW_eta, fatW_phi, fatW_mass);

    float bestChi2 = 1e9f;
    for (int i = 0; i < (int)pts.size(); i++) {
        if (!goodMask[i]) continue;
        if (btagScores[i] < btagWP) continue;
        float dR = ROOT::VecOps::DeltaR(fatW_eta, etas[i], fatW_phi, phis[i]);
        if (dR < dRmin) continue;
        PtEtaPhiMVector pb(pts[i], etas[i], phis[i], masses[i]);
        float mTop_cand = (pW + pb).M();
        float topChi2 = pow((mTop_cand - mTop) / sigTop, 2);
        if (topChi2 < bestChi2) {
            bestChi2 = topChi2;
            result[0] = i;
            result[1] = (int)(mTop_cand * 100);
            result[2] = (int)(topChi2 * 100);
        }
    }
    return result;
}

float transverseSphericity(const Vec_f& pt, const Vec_f& phi) {
    float sum_pt2 = ROOT::VecOps::Sum(pt * pt);
    if (sum_pt2 <= 0) return -1.f;
    Vec_f px = pt * cos(phi);
    Vec_f py = pt * sin(phi);
    float Mxx = ROOT::VecOps::Sum(px * px) / sum_pt2;
    float Myy = ROOT::VecOps::Sum(py * py) / sum_pt2;
    float Mxy = ROOT::VecOps::Sum(px * py) / sum_pt2;
    float det = Mxx * Myy - Mxy * Mxy;
    return 1.f - std::sqrt(std::fmax(1.f - 4.f * det, 0.f));
}

#endif
