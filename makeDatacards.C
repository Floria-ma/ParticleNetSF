// Make datacards


// imports
#include <string>
#include "configuration.h"


// declare helper functions
void makeOneDatacard(TString workdir, TString wpmin, TString wpmax, TString name, TString sample, TString era);

// main function
void makeDatacards(TString era, TString sample, TString ptname, TString wpmin, TString wpmax, TString outputDir){

  // make the configuration for this sample
  conf::configuration(sample);
  std::vector<TString> ptnames  = conf::ptnames;

  // limit vector of ptnames to the requested ptname
  if( ptname != "all" ){
    auto it = std::find(ptnames.begin(), ptnames.end(), ptname);
    if( it==ptnames.end() ){
      TString msg = "Reqested pt name '" + ptname + "' not found in config.";
      throw std::runtime_error(msg);
    }
    ptnames = {ptname};
  }

  // define what to do based on sample
  // note: this is a relic from earlier development (?),
  //       in practice the sample is always 'tt1l'.
  if(sample=="tt1l"){
      TString outputSubDir = outputDir + "/templates1D";
      for(TString ptname: ptnames){
          std::cout << "Running makeDatacards on pt bin " << ptname << std::endl;
	      makeOneDatacard(outputSubDir, wpmin, wpmax, ptname, sample, era);
	  }
  }
  else{
      TString msg = "Sample " + sample + " not recognized.";
      throw std::runtime_error(msg);
  }
}


void makeOneDatacard(TString workdir, TString wpmin, TString wpmax, TString name, TString sample, TString era) {
  // Make a single datacard
  
  // make the configuration for this sample
  conf::configuration(sample);

  // get the shape systematics to include from the configuration
  // note: normalization systematics are not included in this list;
  //       to modify them, just edit the code below (for now).
  // note: this is not yet used in practice (for now),
  //       as it would be not super trivial to define which systematics
  //       to include for which process.
  //       so for now just edit the code below to make changes.
  std::vector<TString> systematics = conf::syst;

  // set name and label
  TString algolabel = "part";
  
  // make output directory
  const int dir_err = system("mkdir -p " + workdir + "/fitdir/");
  if (-1 == dir_err) { printf("Error creating directory!n"); exit(1); }

  // convert the input templates (from conf::template_dir) into the pass and fail template files,
  // with the naming expected by combine: <process> and <process>_<systematic>Up/Down.
  // note: the region in the input histogram names is e.g. "pass_TXbb0p75to0p93_pT300to350" or "fail".
  TString templateFile = conf::template_dir+"/templates_"+era+"_"+name+".root";
  TFile *f_in = TFile::Open(templateFile, "READONLY");
  for(TString region: {"pass_TXbb"+wpmin+"to"+wpmax+"_"+name, TString("fail")}){
    TString pf = (region=="fail") ? "f" : "p";
    TFile *f_out = TFile::Open(workdir+"/"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_"+name+"_templates_"+pf+".root", "RECREATE");
    f_in->Get("data_"+region)->Write("data_obs");
    f_in->Get("Zto2Q_BB_"+region)->Write("zbb");
    // others: sum of the remaining processes
    // note: Zto2Q (inclusive) is not used, as it is the sum of Zto2Q_BB, Zto2Q_CC and Zto2Q_QQ.
    TH1D *h_others = (TH1D*)f_in->Get("ttbar_"+region)->Clone();
    h_others->Add((TH1D*)f_in->Get("Wto2Q_"+region));
    h_others->Add((TH1D*)f_in->Get("Zto2Q_CC_"+region));
    h_others->Add((TH1D*)f_in->Get("Zto2Q_QQ_"+region));
    h_others->Write("others");
    // QCD: estimated QCD in pass, data - (zbb + others) MC in fail
    // note: the fail QCD is taken from data so that the QCD MC mismodelling in fail does not pull the SF.
    if( region=="fail" ){
      TH1D *h_qcd_fail = (TH1D*)f_in->Get("data_fail")->Clone();
      h_qcd_fail->Add((TH1D*)f_in->Get("Zto2Q_BB_fail"), -1);
      h_qcd_fail->Add(h_others, -1);
      h_qcd_fail->Write("qcd");
    }
    else f_in->Get("qcd_"+region)->Write("qcd");
    // shape systematics for zbb
    for(TString dir: {"up", "down"}){
      TString suffix = (dir=="up") ? "Up" : "Down";
      f_in->Get("Zto2Q_BB_"+region+"_JMS_"+dir)->Write("zbb_zbbjms"+suffix);
      f_in->Get("Zto2Q_BB_"+region+"_JMR_"+dir)->Write("zbb_zbbjmr"+suffix);
      f_in->Get("Zto2Q_BB_pileup_"+dir+"_"+region)->Write("zbb_pu"+suffix);
      f_in->Get("Zto2Q_BB_ISRPartonShower_"+dir+"_"+region)->Write("zbb_isr"+suffix);
      f_in->Get("Zto2Q_BB_FSRPartonShower_"+dir+"_"+region)->Write("zbb_fsr"+suffix);
      // QCD TF variations (only exist for the estimated QCD in pass)
      if( region!="fail" ){
        f_in->Get("qcd_"+region+"_eig0"+suffix)->Write("qcd_qcdeig0"+suffix);
        f_in->Get("qcd_"+region+"_eig1"+suffix)->Write("qcd_qcdeig1"+suffix);
        f_in->Get("qcd_"+region+"_eig2"+suffix)->Write("qcd_qcdeig2"+suffix);
      }
    }
    f_out->Close();
  }
  f_in->Close();

  // initialize the datacard
  std::ofstream out(workdir + "/fitdir/datacard_"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_"+name+".txt");
  std::streambuf *coutbuf = std::cout.rdbuf();
  std::cout.rdbuf(out.rdbuf());

  // get the histograms for pass
  TString inputFile = workdir+"/"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_"+name+"_templates_p.root";
  TFile *f_p = TFile::Open(inputFile, "READONLY");
  TH1D  *h_obs_p    = (TH1D*)f_p->Get("data_obs");
  TH1D  *h_zbb_p    = (TH1D*)f_p->Get("zbb");
  TH1D  *h_others_p = (TH1D*)f_p->Get("others");
  TH1D  *h_qcd_p    = (TH1D*)f_p->Get("qcd");

  // get the histograms for fail
  inputFile = workdir+"/"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_"+name+"_templates_f.root";
  TFile *f_f = TFile::Open(inputFile, "READONLY");
  TH1D  *h_obs_f    = (TH1D*)f_f->Get("data_obs");
  TH1D  *h_zbb_f    = (TH1D*)f_f->Get("zbb");
  TH1D  *h_others_f = (TH1D*)f_f->Get("others");
  TH1D  *h_qcd_f    = (TH1D*)f_f->Get("qcd");

  std::cout << "imax 2  number of channels\n";
  std::cout << "jmax 2  number of processes -1\n";
  std::cout << "kmax *  number of nuisance parameters (sources of systematical uncertainties)\n";
  std::cout << "------------\n";

  std::cout << "shapes  *  pass  " << workdir << "/"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_" << name << "_templates_p.root  $PROCESS $PROCESS_$SYSTEMATIC\n";
  std::cout << "shapes  *  fail  " << workdir << "/"+algolabel+"_zbb_"+wpmin+"to"+wpmax+"_"+era+"_" << name << "_templates_f.root  $PROCESS $PROCESS_$SYSTEMATIC\n";
  std::cout << "------------\n";


  std::cout << "bin             pass fail    \n";
  std::cout << "observation      " << h_obs_p->Integral(1,h_obs_p->GetNbinsX()) << " " << h_obs_f->Integral(1,h_obs_f->GetNbinsX()) << "\n";
  std::cout << "------------\n";
  std::cout << "# now we list the expected events for signal and all backgrounds in that bin\n";
  std::cout << "# the second 'process' line must have a positive number for backgrounds, and 0 for signal\n";
  std::cout << "# then we list the independent sources of uncertainties, and give their effect (syst. error)\n";
  std::cout << "# on each process and bin\n";
  std::cout << "bin             pass pass pass       fail fail fail    \n";
  std::cout << "process         zbb  others qcd      zbb  others qcd   \n";
  std::cout << "process          0   2      3         0   2      3     \n";
  std::cout << "rate            -1   -1     -1       -1   -1     -1    \n";
  std::cout << "------------\n";

  // todo: find out why these exact numbers (4, 3, 6, -7) were chosen for the process list.
  //       presumably the numbers don't matter as the scaling for each category is defined
  //       in the custom physics model (TagAndProbeExtended.py), but to double check.


  std::cout << "lumi         lnN      1.025 1.025 1.025     1.025 1.025 1.025  \n";
  std::cout << "\n";

  std::cout << "zbb_xsec     lnN      1.05 - -    1.05 - - \n";
  std::cout << "others_xsec  lnN      - 1.30 -     - 1.30 - \n";
  //std::cout << "qcd_xsec     lnN      - - 1.30     - - 1.30 \n";

  std::cout << "\n";

  std::cout << "zbbjms       shapeU    1 - -    1 - - \n";
  //std::cout << "othersjms    shapeU    - 1 -    - 1 - \n";

  std::cout << "zbbjmr       shapeU    1 - -    1 - - \n";
  //std::cout << "othersjmr    shapeU    - 1 -    - 1 - \n";

  std::cout << "pu          shape    1 - -    1 - - \n";
  std::cout << "qcdeig0     shape    - - 1    - - - \n";
  std::cout << "qcdeig1     shape    - - 1    - - - \n";
  std::cout << "qcdeig2     shape    - - 1    - - - \n";
  //std::cout << "jes         shape    1 - -    1 - - \n";
  //std::cout << "jer         shape    1 - -    1 - - \n";
  //std::cout << "met         shape    1 - -    1 - - \n";
  std::cout << "isr         shape    1 - -    1 - - \n";
  std::cout << "fsr         shape    1 - -    1 - - \n";
  //std::cout << "lhepdf      shape    1 1 1    1 1 1 \n";
 
  //qcd normalization parameters
  std::cout << "norm_qcd_pass    rateParam    pass    qcd      1   [0.,20.]\n";
  std::cout << "norm_qcd_fail    rateParam    fail    qcd      1   [0.,20.]\n";
  std::cout << "\n";

  std::cout << "*  autoMCStats  0\n";

  // restore std::cout before the ofstream goes out of scope
  // note: without this, std::cout is left pointing at the destroyed stream buffer of 'out',
  //       which makes ROOT exit with code 11 after all the datacards have been written.
  std::cout.rdbuf(coutbuf);
}
