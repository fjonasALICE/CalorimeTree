#include "convertGammaJetRun3Tree.h"
#include "TFile.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TKey.h"
#include "TDirectory.h"
#include "TROOT.h"
#include <iostream>
#include <fstream>
#include <unordered_map>
#include <vector>

using namespace std;

// flat trees
// event prpoperties tree
// track tree
// cluster tree

// they all have event index and then group by operations to get events and
// iterate accordingly

void createTree() {
  outputTree = new TTree("eventTree", "eventTree");
  outputTree->Branch("event_multiplicity", &fBuffer_multiplicity,
                     "event_multiplicity/F");
    outputTree->Branch("event_centrality", &fBuffer_centrality,
                     "event_centrality/F");
    outputTree->Branch("event_rho", &fBuffer_rho,
                        "event_rho/F");
    outputTree->Branch("event_eventselection", &fBuffer_eventselection,
                        "event_eventselection/s");
    outputTree->Branch("event_occupancy", &fBuffer_occupancy,
                        "event_occupancy/I");
    outputTree->Branch("event_alias", &fBuffer_alias);
    outputTree->Branch("jet_data_pt", &fBuffer_jet_data_pt);
    outputTree->Branch("jet_data_eta", &fBuffer_jet_data_eta);
    outputTree->Branch("jet_data_phi", &fBuffer_jet_data_phi);
    outputTree->Branch("jet_data_radius", &fBuffer_jet_data_radius);
    outputTree->Branch("jet_data_energy", &fBuffer_jet_data_energy);
    outputTree->Branch("jet_data_mass", &fBuffer_jet_data_mass);
    outputTree->Branch("jet_data_area", &fBuffer_jet_data_area);
    outputTree->Branch("jet_data_leadingtrackpt", &fBuffer_jet_data_leadingtrackpt);
    outputTree->Branch("jet_data_perpconerho", &fBuffer_jet_data_perpconerho);
    outputTree->Branch("jet_data_nconstituents", &fBuffer_jet_data_nconstituents);
    outputTree->Branch("cluster_data_energy", &fBuffer_cluster_data_energy);
    outputTree->Branch("cluster_data_definition", &fBuffer_cluster_data_definition);
    outputTree->Branch("cluster_data_eta", &fBuffer_cluster_data_eta);
    outputTree->Branch("cluster_data_phi", &fBuffer_cluster_data_phi);
    outputTree->Branch("cluster_data_m02", &fBuffer_cluster_data_m02);
    outputTree->Branch("cluster_data_m20", &fBuffer_cluster_data_m20);
    outputTree->Branch("cluster_data_ncells", &fBuffer_cluster_data_ncells);
    outputTree->Branch("cluster_data_time", &fBuffer_cluster_data_time);
    outputTree->Branch("cluster_data_isexotic", &fBuffer_cluster_data_isexotic);
    outputTree->Branch("cluster_data_distancebadchannel", &fBuffer_cluster_data_distancebadchannel);
    outputTree->Branch("cluster_data_nlm", &fBuffer_cluster_data_nlm);
    outputTree->Branch("cluster_data_isoraw", &fBuffer_cluster_data_isoraw);
    outputTree->Branch("cluster_data_perpconerho", &fBuffer_cluster_data_perpconerho);
    outputTree->Branch("cluster_data_match_deta", &fBuffer_cluster_data_match_deta);
    outputTree->Branch("cluster_data_match_dphi", &fBuffer_cluster_data_match_dphi);
    outputTree->Branch("cluster_data_match_p", &fBuffer_cluster_data_match_p);
    outputTree->Branch("jetsubstr_data_nentries",    &fBuffer_jetsubstr_data_nentries);
    outputTree->Branch("jetsubstr_data_energymother", &fBuffer_jetsubstr_data_energymother);
    outputTree->Branch("jetsubstr_data_ptleading",    &fBuffer_jetsubstr_data_ptleading);
    outputTree->Branch("jetsubstr_data_ptsubleading", &fBuffer_jetsubstr_data_ptsubleading);
    outputTree->Branch("jetsubstr_data_theta",        &fBuffer_jetsubstr_data_theta);

    if (isMC) {
      outputTree->Branch("mc_event_weight", &fBuffer_mc_event_weight);
      outputTree->Branch("mc_event_rho", &fBuffer_mc_event_rho);
      outputTree->Branch("mc_event_pthat", &fBuffer_mc_event_pthat);
      outputTree->Branch("mc_event_ismultipleassigned", &fBuffer_mc_event_ismultipleassigned);
      outputTree->Branch("cluster_mc_origin", &fBuffer_cluster_mc_origin);
      // TODO check why leading energy fraction is sometimes above one (is the amplitude the one from MC particle maybe?)
      outputTree->Branch("cluster_mc_leadingenergyfraction", &fBuffer_cluster_mc_leadingenergyfraction);
      outputTree->Branch("cluster_mc_eta", &fBuffer_cluster_mc_eta);
      outputTree->Branch("cluster_mc_phi", &fBuffer_cluster_mc_phi);
      outputTree->Branch("cluster_mc_energy", &fBuffer_cluster_mc_energy);
      outputTree->Branch("cluster_mc_pt", &fBuffer_cluster_mc_pt);
      outputTree->Branch("cluster_mc_iso", &fBuffer_cluster_mc_iso);
      outputTree->Branch("mcparticle_energy", &fBuffer_mcparticle_energy);
      outputTree->Branch("mcparticle_eta", &fBuffer_mcparticle_eta);
      outputTree->Branch("mcparticle_phi", &fBuffer_mcparticle_phi);
      outputTree->Branch("mcparticle_pt", &fBuffer_mcparticle_pt);
      outputTree->Branch("mcparticle_pdgcode", &fBuffer_mcparticle_pdgcode);
      outputTree->Branch("mcparticle_mcisolation", &fBuffer_mcparticle_mcisolation);
      outputTree->Branch("mcparticle_origin", &fBuffer_mcparticle_origin);
      outputTree->Branch("mcjet_pt", &fBuffer_mcjet_pt);
      outputTree->Branch("mcjet_eta", &fBuffer_mcjet_eta);
      outputTree->Branch("mcjet_phi", &fBuffer_mcjet_phi);
      outputTree->Branch("mcjet_radius", &fBuffer_mcjet_radius);
      outputTree->Branch("mcjet_energy", &fBuffer_mcjet_energy);
      outputTree->Branch("mcjet_mass", &fBuffer_mcjet_mass);
      outputTree->Branch("mcjet_area", &fBuffer_mcjet_area);
      outputTree->Branch("mcjet_perpconerho", &fBuffer_mcjet_perpconerho);
      outputTree->Branch("jet_mc_data_matchedjetindexgeo", &fBuffer_jet_mc_data_matchedjetindexgeo);
      outputTree->Branch("jet_mc_data_matchedjetindexpt", &fBuffer_jet_mc_data_matchedjetindexpt);
      outputTree->Branch("mcjetsubstr_nentries",    &fBuffer_mcjetsubstr_nentries);
      outputTree->Branch("mcjetsubstr_energymother", &fBuffer_mcjetsubstr_energymother);
      outputTree->Branch("mcjetsubstr_ptleading",    &fBuffer_mcjetsubstr_ptleading);
      outputTree->Branch("mcjetsubstr_ptsubleading", &fBuffer_mcjetsubstr_ptsubleading);
      outputTree->Branch("mcjetsubstr_theta",        &fBuffer_mcjetsubstr_theta);
    }
}

void clearBuffers(){
    fBuffer_jet_data_pt->clear();
    fBuffer_jet_data_eta->clear();
    fBuffer_jet_data_phi->clear();
    fBuffer_jet_data_radius->clear();
    fBuffer_jet_data_energy->clear();
    fBuffer_jet_data_mass->clear();
    fBuffer_jet_data_area->clear();
    fBuffer_jet_data_leadingtrackpt->clear();
    fBuffer_jet_data_perpconerho->clear();
    fBuffer_jet_data_nconstituents->clear();
    fBuffer_cluster_data_energy->clear();
    fBuffer_cluster_data_definition->clear();
    fBuffer_cluster_data_eta->clear();
    fBuffer_cluster_data_phi->clear();
    fBuffer_cluster_data_m02->clear();
    fBuffer_cluster_data_m20->clear();
    fBuffer_cluster_data_ncells->clear();
    fBuffer_cluster_data_time->clear();
    fBuffer_cluster_data_isexotic->clear();
    fBuffer_cluster_data_distancebadchannel->clear();
    fBuffer_cluster_data_nlm->clear();
    fBuffer_cluster_data_isoraw->clear();
    fBuffer_cluster_data_perpconerho->clear();
    fBuffer_cluster_data_match_deta->clear();
    fBuffer_cluster_data_match_dphi->clear();
    fBuffer_cluster_data_match_p->clear();
    if (isMC) {
      fBuffer_cluster_mc_origin->clear();
      fBuffer_cluster_mc_leadingenergyfraction->clear();
      fBuffer_cluster_mc_eta->clear();
      fBuffer_cluster_mc_phi->clear();
      fBuffer_cluster_mc_energy->clear();
      fBuffer_cluster_mc_pt->clear();
      fBuffer_cluster_mc_iso->clear();
      fBuffer_mcparticle_energy->clear();
      fBuffer_mcparticle_eta->clear();
      fBuffer_mcparticle_phi->clear();
      fBuffer_mcparticle_pt->clear();
      fBuffer_mcparticle_pdgcode->clear();
      fBuffer_mcparticle_mcisolation->clear();
      fBuffer_mcparticle_origin->clear();
      fBuffer_mcjet_pt->clear();
      fBuffer_mcjet_eta->clear();
      fBuffer_mcjet_phi->clear();
      fBuffer_mcjet_radius->clear();
      fBuffer_mcjet_energy->clear();
      fBuffer_mcjet_mass->clear();
      fBuffer_mcjet_area->clear();
      fBuffer_mcjet_perpconerho->clear();
      fBuffer_jet_mc_data_matchedjetindexgeo->clear();
      fBuffer_jet_mc_data_matchedjetindexpt->clear();
      fBuffer_mcjetsubstr_nentries->clear();
      fBuffer_mcjetsubstr_energymother->clear();
      fBuffer_mcjetsubstr_ptleading->clear();
      fBuffer_mcjetsubstr_ptsubleading->clear();
      fBuffer_mcjetsubstr_theta->clear();
    }
    fBuffer_jetsubstr_data_nentries->clear();
    fBuffer_jetsubstr_data_energymother->clear();
    fBuffer_jetsubstr_data_ptleading->clear();
    fBuffer_jetsubstr_data_ptsubleading->clear();
    fBuffer_jetsubstr_data_theta->clear();
  

}

void readAndFillTree(TTree* tEvents, TTree* tClusters, TTree* tJets, TTree* tJetSubstr, TTree* tMCEvent = nullptr, TTree* tMCGamma = nullptr, TTree* tMCParticle = nullptr, TTree* tMCJet = nullptr, TTree* tMCJetMatching = nullptr, TTree* tMCJetSubstr = nullptr){
    std::unordered_map<int, std::vector<int>> jetMap;
    std::unordered_map<int, std::vector<int>> clusterMap;
    std::unordered_map<int, std::vector<int>> clusterMCInfoMap;
    std::unordered_map<int, std::vector<int>> mcParticleMap;
    std::unordered_map<int, std::vector<int>> mcJetMap;
    std::unordered_map<int, std::vector<int>> chJetMCInfoMap;
    std::unordered_map<int, std::vector<int>> jetSubstrMap;
    std::unordered_map<int, std::vector<int>> mcJetSubstrMap;


    if (!tEvents) {
    cout << "-> Collisions is not found. Skipping this file" << endl;
        return;
    }
    if (!tClusters) {
    cout << "-> Clusters is not found. Skipping this file" << endl;
        return;
    }
    if (!tJets) {
    cout << "-> Jets is not found. Skipping this file" << endl;
        return;
    }
    if (!tJetSubstr) {
    cout << "-> Jet substructure is not found. I will not convert this to the output tree" << endl;
        // return;
    }
    if (isMC && !tMCGamma) {
    cout << "-> MC cluster info is not found. I will fill cluster MC info with defaults" << endl;
    }
    if (isMC && !tMCParticle) {
    cout << "-> MC particle tree is not found. I will not fill mcparticle branches" << endl;
    }
    if (isMC && !tMCJet) {
    cout << "-> MC jet tree is not found. I will not fill mcjet branches" << endl;
    }
    if (isMC && !tMCJetMatching) {
    cout << "-> Charged jet MC info tree is not found. I will fill jet MC matching with defaults" << endl;
    }
    if (isMC && !tMCJetSubstr) {
    cout << "-> MC jet substructure tree is not found. I will not fill mcjetsubstr branches" << endl;
    }
    

    // loop over all jets
     for (int j = 0; j < tJets->GetEntries(); j++) {
      tJets->GetEntry(j);
      int collisionID = tJets->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
      jetMap[collisionID].push_back(j);
    }

    // loop over all clusters
    for (int j = 0; j < tClusters->GetEntries(); j++) {
      tClusters->GetEntry(j);
      int collisionID = tClusters->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
      clusterMap[collisionID].push_back(j);
    }

    if (isMC && tMCGamma) {
      for (int j = 0; j < tMCGamma->GetEntries(); j++) {
        tMCGamma->GetEntry(j);
        int collisionID = tMCGamma->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        clusterMCInfoMap[collisionID].push_back(j);
      }
    }

    if (isMC && tMCParticle) {
      for (int j = 0; j < tMCParticle->GetEntries(); j++) {
        tMCParticle->GetEntry(j);
        int collisionID = tMCParticle->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        mcParticleMap[collisionID].push_back(j);
      }
    }
    if (isMC && tMCJet) {
      for (int j = 0; j < tMCJet->GetEntries(); j++) {
        tMCJet->GetEntry(j);
        int collisionID = tMCJet->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        mcJetMap[collisionID].push_back(j);
      }
    }
    if (isMC && tMCJetMatching) {
      for (int j = 0; j < tMCJetMatching->GetEntries(); j++) {
        tMCJetMatching->GetEntry(j);
        int collisionID = tMCJetMatching->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        chJetMCInfoMap[collisionID].push_back(j);
      }
    }

    // Set up branch addresses for jet substructure (vector<vector<float>> per event)
    const Int_t kMaxSplittings = 100;

    Int_t   substr_energyMother_size = 0;
    Float_t substr_energyMother[kMaxSplittings];
    Int_t   substr_ptLeading_size = 0;
    Float_t substr_ptLeading[kMaxSplittings];
    Int_t   substr_ptSubLeading_size = 0;
    Float_t substr_ptSubLeading[kMaxSplittings];
    Int_t   substr_theta_size = 0;
    Float_t substr_theta[kMaxSplittings];

    Int_t   mcsubstr_energyMother_size = 0;
    Float_t mcsubstr_energyMother[kMaxSplittings];
    Int_t   mcsubstr_ptLeading_size = 0;
    Float_t mcsubstr_ptLeading[kMaxSplittings];
    Int_t   mcsubstr_ptSubLeading_size = 0;
    Float_t mcsubstr_ptSubLeading[kMaxSplittings];
    Int_t   mcsubstr_theta_size = 0;
    Float_t mcsubstr_theta[kMaxSplittings];

    if (tJetSubstr) {
      tJetSubstr->SetBranchAddress("fEnergyMother_size", &substr_energyMother_size);
      tJetSubstr->SetBranchAddress("fEnergyMother", substr_energyMother);
      tJetSubstr->SetBranchAddress("fPtLeading_size", &substr_ptLeading_size);
      tJetSubstr->SetBranchAddress("fPtLeading", substr_ptLeading);
      tJetSubstr->SetBranchAddress("fPtSubLeading_size", &substr_ptSubLeading_size);
      tJetSubstr->SetBranchAddress("fPtSubLeading", substr_ptSubLeading);
      tJetSubstr->SetBranchAddress("fTheta_size", &substr_theta_size);
      tJetSubstr->SetBranchAddress("fTheta", substr_theta);

      // Map collision ID to jet substructure entry (one entry per event)
      for (int j = 0; j < tJetSubstr->GetEntries(); j++) {
        tJetSubstr->GetEntry(j);
        int collisionID = tJetSubstr->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        jetSubstrMap[collisionID].push_back(j);
      }
    }

    if (isMC && tMCJetSubstr) {
      tMCJetSubstr->SetBranchAddress("fEnergyMother_size", &mcsubstr_energyMother_size);
      tMCJetSubstr->SetBranchAddress("fEnergyMother", mcsubstr_energyMother);
      tMCJetSubstr->SetBranchAddress("fPtLeading_size", &mcsubstr_ptLeading_size);
      tMCJetSubstr->SetBranchAddress("fPtLeading", mcsubstr_ptLeading);
      tMCJetSubstr->SetBranchAddress("fPtSubLeading_size", &mcsubstr_ptSubLeading_size);
      tMCJetSubstr->SetBranchAddress("fPtSubLeading", mcsubstr_ptSubLeading);
      tMCJetSubstr->SetBranchAddress("fTheta_size", &mcsubstr_theta_size);
      tMCJetSubstr->SetBranchAddress("fTheta", mcsubstr_theta);

      for (int j = 0; j < tMCJetSubstr->GetEntries(); j++) {
        tMCJetSubstr->GetEntry(j);
        int collisionID = tMCJetSubstr->GetBranch("fIndexGjEvents")->GetLeaf("fIndexGjEvents")->GetValue();
        mcJetSubstrMap[collisionID].push_back(j);
      }
    }

    // loop over all events
    for (int j = 0; j < tEvents->GetEntries(); j++) {
      tEvents->GetEntry(j);
      int collisionID = j;
      
      fBuffer_multiplicity = tEvents->GetBranch("fMultiplicity")->GetLeaf("fMultiplicity")->GetValue();
      fBuffer_centrality = tEvents->GetBranch("fCentrality")->GetLeaf("fCentrality")->GetValue();
      fBuffer_rho = tEvents->GetBranch("fRho")->GetLeaf("fRho")->GetValue();
      fBuffer_eventselection = tEvents->GetBranch("fEventSel")->GetLeaf("fEventSel")->GetValue();
      fBuffer_alias = tEvents->GetBranch("fAlias")->GetLeaf("fAlias")->GetValue();
      fBuffer_occupancy = tEvents->GetBranch("fOccupancy")->GetLeaf("fOccupancy")->GetValue();
      
      if (isMC) {
        tMCEvent->GetEntry(j);
        fBuffer_mc_event_weight = tMCEvent->GetBranch("fWeight")->GetLeaf("fWeight")->GetValue();
        fBuffer_mc_event_rho = tMCEvent->GetBranch("fRho")->GetLeaf("fRho")->GetValue();
        fBuffer_mc_event_pthat = -1.f;
        if (auto pthardBranch = tMCEvent->GetBranch("fPtHard")) {
          if (auto pthardLeaf = pthardBranch->GetLeaf("fPtHard")) {
            fBuffer_mc_event_pthat = pthardLeaf->GetValue();
          }
        }
        fBuffer_mc_event_ismultipleassigned = tMCEvent->GetBranch("fIsMultipleAssigned")->GetLeaf("fIsMultipleAssigned")->GetValue();
      }

      // loop over jets for this event
        for (int k = 0; k < jetMap[collisionID].size(); k++) {
            tJets->GetEntry(jetMap[collisionID].at(k));
            fBuffer_jet_data_pt->push_back((Float_t) tJets->GetBranch("fPt")->GetLeaf("fPt")->GetValue());
            fBuffer_jet_data_eta->push_back((Float_t) tJets->GetBranch("fEta")->GetLeaf("fEta")->GetValue());
            fBuffer_jet_data_phi->push_back((Float_t)tJets->GetBranch("fPhi")->GetLeaf("fPhi")->GetValue());
            fBuffer_jet_data_radius->push_back((Float_t)tJets->GetBranch("fRadius")->GetLeaf("fRadius")->GetValue() / 100.);
            fBuffer_jet_data_energy->push_back((Float_t)tJets->GetBranch("fEnergy")->GetLeaf("fEnergy")->GetValue());
            fBuffer_jet_data_mass->push_back((Float_t)tJets->GetBranch("fMass")->GetLeaf("fMass")->GetValue());
            fBuffer_jet_data_area->push_back((Float_t)tJets->GetBranch("fArea")->GetLeaf("fArea")->GetValue());
            fBuffer_jet_data_leadingtrackpt->push_back((Float_t)tJets->GetBranch("fLeadingTrackPt")->GetLeaf("fLeadingTrackPt")->GetValue());
            fBuffer_jet_data_perpconerho->push_back((Float_t)tJets->GetBranch("fPerpConeRho")->GetLeaf("fPerpConeRho")->GetValue());
            fBuffer_jet_data_nconstituents->push_back((UShort_t)tJets->GetBranch("fNConstituents")->GetLeaf("fNConstituents")->GetValue());
            if (isMC) {
              Int_t matchedJetIndexGeo = -1;
              Int_t matchedJetIndexPt = -1;
              if (tMCJetMatching && k < (int)chJetMCInfoMap[collisionID].size()) {
                tMCJetMatching->GetEntry(chJetMCInfoMap[collisionID].at(k));
                matchedJetIndexGeo = (Int_t)tMCJetMatching->GetBranch("fMatchedJetIndexGeo")->GetLeaf("fMatchedJetIndexGeo")->GetValue();
                matchedJetIndexPt = (Int_t)tMCJetMatching->GetBranch("fMatchedJetIndexPt")->GetLeaf("fMatchedJetIndexPt")->GetValue();
              }
              fBuffer_jet_mc_data_matchedjetindexgeo->push_back(matchedJetIndexGeo);
              fBuffer_jet_mc_data_matchedjetindexpt->push_back(matchedJetIndexPt);
            }
        }


        // loop over clusters for this event
        for (int k = 0; k < clusterMap[collisionID].size(); k++) {
            tClusters->GetEntry(clusterMap[collisionID].at(k));
            fBuffer_cluster_data_energy->push_back(tClusters->GetBranch("fEnergy")->GetLeaf("fEnergy")->GetValue());
            fBuffer_cluster_data_definition->push_back(tClusters->GetBranch("fDefinition")->GetLeaf("fDefinition")->GetValue());
            fBuffer_cluster_data_eta->push_back(tClusters->GetBranch("fEta")->GetLeaf("fEta")->GetValue());
            fBuffer_cluster_data_phi->push_back(tClusters->GetBranch("fPhi")->GetLeaf("fPhi")->GetValue());
            fBuffer_cluster_data_m02->push_back(tClusters->GetBranch("fM02")->GetLeaf("fM02")->GetValue());
            fBuffer_cluster_data_m20->push_back(tClusters->GetBranch("fM20")->GetLeaf("fM20")->GetValue());
            fBuffer_cluster_data_ncells->push_back(tClusters->GetBranch("fNCells")->GetLeaf("fNCells")->GetValue());
            fBuffer_cluster_data_time->push_back(tClusters->GetBranch("fTime")->GetLeaf("fTime")->GetValue());
            fBuffer_cluster_data_isexotic->push_back(tClusters->GetBranch("fIsExotic")->GetLeaf("fIsExotic")->GetValue());
            fBuffer_cluster_data_distancebadchannel->push_back(tClusters->GetBranch("fDistanceToBadChannel")->GetLeaf("fDistanceToBadChannel")->GetValue());
            fBuffer_cluster_data_nlm->push_back(tClusters->GetBranch("fNLM")->GetLeaf("fNLM")->GetValue());
            fBuffer_cluster_data_isoraw->push_back(tClusters->GetBranch("fIsoRaw")->GetLeaf("fIsoRaw")->GetValue());
            fBuffer_cluster_data_perpconerho->push_back(tClusters->GetBranch("fPerpConeRho")->GetLeaf("fPerpConeRho")->GetValue());
            fBuffer_cluster_data_match_deta->push_back(tClusters->GetBranch("fTMdeltaEta")->GetLeaf("fTMdeltaEta")->GetValue());
            fBuffer_cluster_data_match_dphi->push_back(tClusters->GetBranch("fTMdeltaPhi")->GetLeaf("fTMdeltaPhi")->GetValue());
            fBuffer_cluster_data_match_p->push_back(tClusters->GetBranch("fTMtrackP")->GetLeaf("fTMtrackP")->GetValue());

            if (isMC) {
              UShort_t origin = 0;
              Float_t leadingEnergyFraction = -1.f;
              Float_t mcEta = -1.f;
              Float_t mcPhi = -1.f;
              Float_t mcEnergy = -1.f;
              Float_t mcPt = -1.f;
              Float_t mcIso = -1.f;
              if (tMCGamma && k < (int)clusterMCInfoMap[collisionID].size()) {
                tMCGamma->GetEntry(clusterMCInfoMap[collisionID].at(k));
                origin = (UShort_t)tMCGamma->GetBranch("fOrigin")->GetLeaf("fOrigin")->GetValue();
                leadingEnergyFraction = (Float_t)tMCGamma->GetBranch("fLeadingEnergyFraction")->GetLeaf("fLeadingEnergyFraction")->GetValue();
                mcEta = (Float_t)tMCGamma->GetBranch("fEta")->GetLeaf("fEta")->GetValue();
                mcPhi = (Float_t)tMCGamma->GetBranch("fPhi")->GetLeaf("fPhi")->GetValue();
                mcEnergy = (Float_t)tMCGamma->GetBranch("fEnergy")->GetLeaf("fEnergy")->GetValue();
                mcPt = (Float_t)tMCGamma->GetBranch("fPt")->GetLeaf("fPt")->GetValue();
                mcIso = (Float_t)tMCGamma->GetBranch("fMCIso")->GetLeaf("fMCIso")->GetValue();
              }
              fBuffer_cluster_mc_origin->push_back(origin);
              fBuffer_cluster_mc_leadingenergyfraction->push_back(leadingEnergyFraction);
              fBuffer_cluster_mc_eta->push_back(mcEta);
              fBuffer_cluster_mc_phi->push_back(mcPhi);
              fBuffer_cluster_mc_energy->push_back(mcEnergy);
              fBuffer_cluster_mc_pt->push_back(mcPt);
              fBuffer_cluster_mc_iso->push_back(mcIso);
            }
        }

        if (isMC && tMCParticle) {
            for (int k = 0; k < (int)mcParticleMap[collisionID].size(); k++) {
                tMCParticle->GetEntry(mcParticleMap[collisionID].at(k));
                fBuffer_mcparticle_energy->push_back((Float_t)tMCParticle->GetBranch("fEnergy")->GetLeaf("fEnergy")->GetValue());
                fBuffer_mcparticle_eta->push_back((Float_t)tMCParticle->GetBranch("fEta")->GetLeaf("fEta")->GetValue());
                fBuffer_mcparticle_phi->push_back((Float_t)tMCParticle->GetBranch("fPhi")->GetLeaf("fPhi")->GetValue());
                fBuffer_mcparticle_pt->push_back((Float_t)tMCParticle->GetBranch("fPt")->GetLeaf("fPt")->GetValue());
                fBuffer_mcparticle_pdgcode->push_back((UShort_t)tMCParticle->GetBranch("fPdgCode")->GetLeaf("fPdgCode")->GetValue());
                fBuffer_mcparticle_mcisolation->push_back((Float_t)tMCParticle->GetBranch("fMCIsolation")->GetLeaf("fMCIsolation")->GetValue());
                fBuffer_mcparticle_origin->push_back((UShort_t)tMCParticle->GetBranch("fOrigin")->GetLeaf("fOrigin")->GetValue());
            }
        }
        if (isMC && tMCJet) {
            for (int k = 0; k < (int)mcJetMap[collisionID].size(); k++) {
                tMCJet->GetEntry(mcJetMap[collisionID].at(k));
                fBuffer_mcjet_pt->push_back((Float_t)tMCJet->GetBranch("fPt")->GetLeaf("fPt")->GetValue());
                fBuffer_mcjet_eta->push_back((Float_t)tMCJet->GetBranch("fEta")->GetLeaf("fEta")->GetValue());
                fBuffer_mcjet_phi->push_back((Float_t)tMCJet->GetBranch("fPhi")->GetLeaf("fPhi")->GetValue());
                fBuffer_mcjet_radius->push_back((Float_t)tMCJet->GetBranch("fRadius")->GetLeaf("fRadius")->GetValue() / 100.);
                fBuffer_mcjet_energy->push_back((Float_t)tMCJet->GetBranch("fEnergy")->GetLeaf("fEnergy")->GetValue());
                fBuffer_mcjet_mass->push_back((Float_t)tMCJet->GetBranch("fMass")->GetLeaf("fMass")->GetValue());
                fBuffer_mcjet_area->push_back((Float_t)tMCJet->GetBranch("fArea")->GetLeaf("fArea")->GetValue());
                fBuffer_mcjet_perpconerho->push_back((Float_t)tMCJet->GetBranch("fPerpConeRho")->GetLeaf("fPerpConeRho")->GetValue());
            }
        }
        if (isMC && tMCJetSubstr) {
            for (int k = 0; k < (int)mcJetSubstrMap[collisionID].size(); k++) {
                tMCJetSubstr->GetEntry(mcJetSubstrMap[collisionID].at(k));

                fBuffer_mcjetsubstr_nentries->push_back(mcsubstr_energyMother_size);
                for (int s = 0; s < mcsubstr_energyMother_size; s++) {
                    fBuffer_mcjetsubstr_energymother->push_back(mcsubstr_energyMother[s]);
                    fBuffer_mcjetsubstr_ptleading->push_back(mcsubstr_ptLeading[s]);
                    fBuffer_mcjetsubstr_ptsubleading->push_back(mcsubstr_ptSubLeading[s]);
                    fBuffer_mcjetsubstr_theta->push_back(mcsubstr_theta[s]);
                }
            }
        }

        // Read jet substructure for this event (if exists).
        // One substructure entry per jet (same ordering as jetMap).
        // We use the flat array + count pattern:
        //   nentries[k]  = number of splittings for jet k
        //   flat arrays  = all splittings for all jets concatenated in jet order
        // To recover splittings for jet k: offset = sum(nentries[0..k-1])
        if (tJetSubstr) {
            for (int k = 0; k < (int)jetSubstrMap[collisionID].size(); k++) {
                tJetSubstr->GetEntry(jetSubstrMap[collisionID].at(k));

                fBuffer_jetsubstr_data_nentries->push_back(substr_energyMother_size);
                for (int s = 0; s < substr_energyMother_size; s++) {
                    fBuffer_jetsubstr_data_energymother->push_back(substr_energyMother[s]);
                    fBuffer_jetsubstr_data_ptleading->push_back(substr_ptLeading[s]);
                    fBuffer_jetsubstr_data_ptsubleading->push_back(substr_ptSubLeading[s]);
                    fBuffer_jetsubstr_data_theta->push_back(substr_theta[s]);
                }
            }
        }

        outputTree->Fill();
        clearBuffers();

    }

    
}


void processFile(TFile *inputFile) {
  // set all to nullptr
  TTree * O2gjevent = nullptr;
  TTree * O2gjgamma = nullptr;
  TTree * O2gjjet = nullptr;
  TTree * O2gjjetsubstr = nullptr;

  // initialize trees that will only be needed for MC
  TTree* O2gjmcevent = nullptr;
  TTree* O2gjgammamcinfo = nullptr;
  TTree* O2gjmcparticle = nullptr;
  TTree* gjchjetmcinfo = nullptr;
  TTree* gjmcjet = nullptr;
  TTree* O2gjmcjetsubstr = nullptr;

  // loop over all directories and print name
  TIter next(inputFile->GetListOfKeys());
  TKey *key;
  while ((key = (TKey *)next())) {
    TClass *cl = gROOT->GetClass(key->GetClassName());
    if (!cl->InheritsFrom("TDirectory"))
      continue;
    TDirectory *dir = (TDirectory *)key->ReadObj();
    TIter next2(dir->GetListOfKeys());
    TKey *key2;
    while ((key2 = (TKey *)next2())) {
      TClass *cl2 = gROOT->GetClass(key2->GetClassName());
      if (!cl2->InheritsFrom("TTree"))
        continue;
      TTree *tree = (TTree *)key2->ReadObj();
      if (strcmp(tree->GetName(), "O2gjevent") == 0) {
        O2gjevent = tree;
      } else if (strcmp(tree->GetName(), "O2gjgamma") == 0) {
        O2gjgamma = tree;
      } else if (strcmp(tree->GetName(), "O2gjchjet") == 0) {
        O2gjjet = tree;
      } else if (strcmp(tree->GetName(), "O2gjjetsubstr") == 0) {
        O2gjjetsubstr = tree;
      }

      if (isMC) {
        if (strcmp(tree->GetName(), "O2gjmcevent") == 0) {
          O2gjmcevent = tree;

        } else if (strcmp(tree->GetName(), "O2gjgammamcinfo") == 0) {
          O2gjgammamcinfo = tree;
        } else if (strcmp(tree->GetName(), "O2gjmcparticle") == 0) {
          O2gjmcparticle = tree;
        }
        if (strcmp(tree->GetName(), "O2gjchjetmcinfo") == 0) {
          gjchjetmcinfo = tree;
        } else if (strcmp(tree->GetName(), "O2gjmcjet") == 0) {
          gjmcjet = tree;
        } else if (strcmp(tree->GetName(), "O2gjmcjetsubstr") == 0) {
          O2gjmcjetsubstr = tree;
        }
      }
    }

    // now do the MC part

    cout << "Processing directory " << dir->GetName() << endl;
    // build event
    if (isMC) {
      readAndFillTree(O2gjevent, O2gjgamma, O2gjjet, O2gjjetsubstr, O2gjmcevent, O2gjgammamcinfo, O2gjmcparticle, gjmcjet, gjchjetmcinfo, O2gjmcjetsubstr);
    } else {
      readAndFillTree(O2gjevent, O2gjgamma, O2gjjet, O2gjjetsubstr);
    }

    // delete all TTrees
    if (isMC) {
      delete O2gjmcevent;
      delete O2gjgammamcinfo;
      delete O2gjmcparticle;
      delete gjchjetmcinfo;
      delete gjmcjet;
      delete O2gjmcjetsubstr;
    } else {
      delete O2gjevent;
      delete O2gjgamma;
      delete O2gjjet;
      delete O2gjjetsubstr;
  }
}
}
void convertGammaJetRun3Tree(TString inputFileList = "",
                       TString outputFileName = "output/test.root",
                      Bool_t kIsMC = kFALSE) {

  TFile *outFile = new TFile(outputFileName.Data(), "RECREATE");
  isMC = kIsMC;

  createTree();

  // loop over all files in txt file fileList
  std::vector<TString> fileList;
  std::ifstream file(inputFileList.Data());
  std::string str;
  while (std::getline(file, str)) {
    fileList.push_back(str);
  }

  for (Int_t i = 0; i < fileList.size(); i++) {
    TString filePath = fileList.at(i);
    cout << "-> Processing file " << filePath << endl;
    TFile *in = new TFile(filePath.Data());
    processFile(in);
    in->Close();
  }

  outFile->cd();
  // LOOP OVER OUTput hists and write to file
  outputTree->Write();

  return;
}