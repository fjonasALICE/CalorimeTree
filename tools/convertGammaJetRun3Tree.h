#ifndef _convertgammajetrun3tree_h_included
#define _convertgammajetrun3tree_h_included

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"

bool isMC = false;

// Tree definitions
Float_t fBuffer_multiplicity;
Float_t fBuffer_centrality;
Float_t fBuffer_rho;
uint8_t fBuffer_eventselection;
uint32_t fBuffer_alias;
Int_t fBuffer_occupancy;

// MC event properties
Float_t fBuffer_mc_event_weight;
Float_t fBuffer_mc_event_rho;
Float_t fBuffer_mc_event_pthat;
Bool_t fBuffer_mc_event_ismultipleassigned;

// jet
std::vector<Float_t> *fBuffer_jet_data_pt;
std::vector<Float_t> *fBuffer_jet_data_eta;
std::vector<Float_t> *fBuffer_jet_data_phi;
std::vector<Float_t> *fBuffer_jet_data_radius;
std::vector<Float_t> *fBuffer_jet_data_energy;
std::vector<Float_t> *fBuffer_jet_data_mass;
std::vector<Float_t> *fBuffer_jet_data_area;
std::vector<Float_t> *fBuffer_jet_data_leadingtrackpt;
std::vector<Float_t> *fBuffer_jet_data_perpconerho;
std::vector<UShort_t> *fBuffer_jet_data_nconstituents;


// cluster
std::vector<Float_t> *fBuffer_cluster_data_energy;
std::vector<Int_t> *fBuffer_cluster_data_definition;
std::vector<Float_t> *fBuffer_cluster_data_eta;
std::vector<Float_t> *fBuffer_cluster_data_phi;
std::vector<Float_t> *fBuffer_cluster_data_m02;
std::vector<Float_t> *fBuffer_cluster_data_m20;
std::vector<UShort_t> *fBuffer_cluster_data_ncells;
std::vector<Float_t> *fBuffer_cluster_data_time;
std::vector<Bool_t> *fBuffer_cluster_data_isexotic;
std::vector<Float_t> *fBuffer_cluster_data_distancebadchannel;
std::vector<UShort_t> *fBuffer_cluster_data_nlm;
std::vector<Float_t> *fBuffer_cluster_data_isoraw; 
std::vector<Float_t> *fBuffer_cluster_data_perpconerho;
std::vector<Float_t> *fBuffer_cluster_data_match_deta;
std::vector<Float_t> *fBuffer_cluster_data_match_dphi;
std::vector<Float_t> *fBuffer_cluster_data_match_p;
std::vector<UShort_t> *fBuffer_cluster_mc_origin;
std::vector<Float_t> *fBuffer_cluster_mc_leadingenergyfraction;
std::vector<Float_t> *fBuffer_cluster_mc_eta;
std::vector<Float_t> *fBuffer_cluster_mc_phi;
std::vector<Float_t> *fBuffer_cluster_mc_energy;
std::vector<Float_t> *fBuffer_cluster_mc_pt;
std::vector<Float_t> *fBuffer_cluster_mc_iso;

// mc particles (gen level)
std::vector<Float_t> *fBuffer_mcparticle_energy;
std::vector<Float_t> *fBuffer_mcparticle_eta;
std::vector<Float_t> *fBuffer_mcparticle_phi;
std::vector<Float_t> *fBuffer_mcparticle_pt;
std::vector<UShort_t> *fBuffer_mcparticle_pdgcode;
std::vector<Float_t> *fBuffer_mcparticle_mcisolation;
std::vector<UShort_t> *fBuffer_mcparticle_origin;

// mc jets (gen level)
std::vector<Float_t> *fBuffer_mcjet_pt;
std::vector<Float_t> *fBuffer_mcjet_eta;
std::vector<Float_t> *fBuffer_mcjet_phi;
std::vector<Float_t> *fBuffer_mcjet_radius;
std::vector<Float_t> *fBuffer_mcjet_energy;
std::vector<Float_t> *fBuffer_mcjet_mass;
std::vector<Float_t> *fBuffer_mcjet_area;
std::vector<Float_t> *fBuffer_mcjet_perpconerho;

// MC info for reconstructed charged jets
std::vector<Int_t> *fBuffer_jet_mc_data_matchedjetindexgeo;
std::vector<Int_t> *fBuffer_jet_mc_data_matchedjetindexpt;

// jet substructure - flat array + count pattern
// fBuffer_jetsubstr_data_nentries[k] = number of splittings for jet k in this event
// the flat arrays contain all splittings for all jets concatenated in jet order;
// splittings for jet k start at offset = sum(nentries[0..k-1])
std::vector<Int_t>   *fBuffer_jetsubstr_data_nentries;
std::vector<Float_t> *fBuffer_jetsubstr_data_energymother;
std::vector<Float_t> *fBuffer_jetsubstr_data_ptleading;
std::vector<Float_t> *fBuffer_jetsubstr_data_ptsubleading;
std::vector<Float_t> *fBuffer_jetsubstr_data_theta;

std::vector<Int_t>   *fBuffer_mcjetsubstr_nentries;
std::vector<Float_t> *fBuffer_mcjetsubstr_energymother;
std::vector<Float_t> *fBuffer_mcjetsubstr_ptleading;
std::vector<Float_t> *fBuffer_mcjetsubstr_ptsubleading;
std::vector<Float_t> *fBuffer_mcjetsubstr_theta;

// define global switches
Bool_t fIsPbPb = kFALSE;


//----
// define output tree
//----
TTree *outputTree;

// TODO: MC truth information


#endif