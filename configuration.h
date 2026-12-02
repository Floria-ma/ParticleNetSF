#ifndef CONFIGURATION_INCLUDE
#define CONFIGURATION_INCLUDE

#include <vector>
#include <string>
#include <unistd.h>
#include <iostream>
#include <bits/stdc++.h>
#include <unistd.h>
#include "TString.h"

namespace conf {

  TString brX; int binsX; float minX, maxX;
  TString brY; int binsY; float minY, maxY;
  TString score_def;
  TString score_category; 
  
  std::vector<TString> ptnames; 
  std::vector<double>  ptmin; 
  std::vector<double>  ptmax;
  std::vector<TString> processes;
  std::vector<TString> process_names;
  std::vector<TString> processes_splitting;
  std::map<TString, std::vector<TString>> processes_grouping;
  std::vector<TString> syst;
  std::vector<TString> processes_in;

  std::map<TString, TString> legend_labels;
  std::map<TString, int> colors;

  TString path_2016preVFP;
  TString path_2016postVFP;
  TString path_2017;
  TString path_2018;
  TString path_2022preEE;
  TString path_2022postEE;
  TString path_2023preBPix;
  TString path_2023postBPix;
  TString path_2024;
  TString template_dir;

  TString jet_radius;

  void configuration(TString sample) {
    // Helper function to define configuration parameters for a given sample.
    // Note: this is probably a relic from earlier development (?),
    //       and in practice only the sample name 'tt1l' is used, for all samples.

    if (sample == "tt1l"){
    // note: see above, this if-statement is probably a relic from earlier development,
    // and in practice it is true for every sample.

    // set path to input files
    path_2016preVFP = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2016preVFP/";
    path_2016postVFP = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2016postVFP/";
    path_2017 = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2017/";
    path_2018 = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2018/";
    path_2022preEE = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2022preEE/";
    path_2022postEE = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2022postEE/";
    path_2023preBPix = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2023preBPix/";
    path_2023postBPix = "/eos/user/b/bribeiro/HadronicVH/20250321_ULNanoV9_MassRegression_ak15_muon_2023postBPix/";
    //path_2024 = "/eos/user/z/zima/HadronicVH/MC1_loose_ULNanoV9_MassRegression_ak8_muon_2024/";
    //path_2024 = "/eos/user/z/zima/HadronicVH/MC_ULNanoV9_MassRegression_ak8_muon_2024/";
    path_2024 = "/eos/user/z/zima/HadronicVH/closeAk8_MC1_ak8_muon_2024";
    // input templates for the datacards (see makeDatacards.C)
    template_dir = "/eos/user/z/zima/bbbb/scouting/templates/17Nov2026_2024_pT170_HT400_X2p40to200_v15_scouting_zbb/stream/TXbb0p75_0p93_1p0_failNoMin_pT200_225_250_300_350_450_550_1800";
    // set jet radius
    // note: this is only used to make the split into top-merged, W-merged and non-merged at gen-level;
    //       the radius of the reco-level jets is already set in the input files.
    jet_radius = "0.8";
    
    // set input variables
    TString jet_prefix = "fj_1_";
    brX = jet_prefix + "ParT_resonanceMass"; 
    //brX = jet_prefix + "sdmass"; 
    brY = jet_prefix + "pt";

    // clear any previously stored variables    
    processes.clear();
    process_names.clear();
    processes_in.clear();
    syst.clear();
    
    // define which processes to use for the 2D templates
    // note: processes should contain the file name
    //       (e.g. "ttbar-powheg" -> will look for ttbar-powheg.root).
    // note: process_names should contain the given name of the process,
    //       that will be used in all further steps.
    // note: with the current set of input files, the "qcd-mg" samples
    //       are missing from all years but 2016 (preVFP and postVFP),
    //       and the "ttv" samples are missing in 2016 and 2017,
    //       so disable them for now (for all years, for consistency). 
    processes.push_back("ttbar"); process_names.push_back("ttbar"); 
    processes.push_back("Zto2Q");    process_names.push_back("z2qq");
    //processes.push_back("ttv");          process_names.push_back("ttv");
    
    // don't have "w" for now
    // note: "w" and "w2qq" must have distinct process_names -- create2Dhisto()/makeMCHistosTop()
    //       Write() the histogram under process_names[i], and two processes sharing a name
    //       silently collide as separate ROOT cycles under the same key (the earlier one becomes
    //       invisible to a plain Get()), rather than being summed.
    processes.push_back("Wto2Q");            process_names.push_back("w2qq");
    //processes.push_back("");            process_names.push_back("");
    
    //processes.push_back("diboson");      process_names.push_back("vv");
    processes.push_back("qcd");       process_names.push_back("qcd");
    //processes.push_back("z2qq");       process_names.push_back("z2qq");
    
    // define which processes to split into p3, p2 and p1
    // note: must be subset of the process names defined above.
    processes_splitting.push_back("z2qq");
    //processes_splitting.push_back("st");
    //processes_splitting.push_back("ttv");
    
    // define which processes to use for the 1D templates
    // note: the input process names must correspond to (a subset of)
    //       the process_names from the previous step,
    //       but with the signal processes (usually tt, st, ttv) split in categories.
    processes_grouping["zbb"] = {"z2bb"}; // also ttv_p3 if the sample is used.
    processes_grouping["others"] = {"ttbar", "z2cc","z2q","w2qq"}; // also ttv_p2 if the sample is used.
    //processes_grouping["tp1"] = {"tt_p1", "st_p1"}; // also ttv_p1 if the sample is used.
    //processes_grouping["other"] = {"wll", "w2qq", "vv", "z2qq"}; // also qcd if the sample is used.
    processes_grouping["qcd"] = {"qcd"};
    //processes_grouping["other"] = {"vv"};

    // list of systematic uncertainties
    syst.push_back("_"); // this is for nominal
    syst.push_back("pu"); 
    syst.push_back("jes"); 
    syst.push_back("jer");
    syst.push_back("met"); 
    syst.push_back("jms");
    syst.push_back("jmr");
    syst.push_back("lhescalemuf");
    syst.push_back("lhescalemur");
    syst.push_back("lhepdf");
    
    } // end of if sample == 'tt1l'
    
    // score settings
    // note: score_def should be the branch name of the score to use
    // note: score_category should be "top" (tp3 is the main process of interest in the fit)
    //       or "w" (tp2 is the main process of interest in the fit)
    // note: historically, ParticleNet was used for the score,
    //       in particular the branch fj_1_ParticleNetMD_XccVsQCD;
    //       now switching to ParticleTransformer.
    score_def = "ak8_scoutGloParT_HbbVsQCD";
    //score_def = "fj_1_scoutGloParT_HbbVsQCD";
    score_category = "zbb"; 

    // binning
    // note: make sure the bin parameters are defined in a way
    //       to make convenient bin edges, e.g. multiples of 5 GeV,
    //       so convenient categories (e.g. pt 300 - 400) can be correctly defined.
    // note: x-axis is for the mass, y-axis is for the pt.
    binsX = 30; minX = 50;  maxX = 200.;
    binsY = 40; minY = 200; maxY = 800.; 
 
    // settings for pt bins
    ptnames.push_back("pT200to225"); ptmin.push_back(200.); ptmax.push_back(225.);
    ptnames.push_back("pT225to250"); ptmin.push_back(225.); ptmax.push_back(250.);
    ptnames.push_back("pT250to300"); ptmin.push_back(250.); ptmax.push_back(300.);
    ptnames.push_back("pT300to350"); ptmin.push_back(300.); ptmax.push_back(350.);
    ptnames.push_back("pT350to450"); ptmin.push_back(350.); ptmax.push_back(450.);
    ptnames.push_back("pT450to550"); ptmin.push_back(450.); ptmax.push_back(550.);
    ptnames.push_back("pT550to1800"); ptmin.push_back(550.); ptmax.push_back(1800.);
    
    legend_labels["zbb"] = "Z#rightarrowbb";
    legend_labels["others"] = "Others";
    legend_labels["qcd"] = "QCD";

    colors["zbb"] = 4;
    colors["others"] = 6;
    colors["qcd"] = 800;
  }   

  TString convertFloatToTString(float input) {
    ostringstream tmpInputStr;
    tmpInputStr << input;
    TString inputStr = tmpInputStr.str();
    return inputStr;
  }

  std::string convertTStringToString(TString input) {
    std::string output;
    output = (string)input;
    return output;
  }

} 

#endif
