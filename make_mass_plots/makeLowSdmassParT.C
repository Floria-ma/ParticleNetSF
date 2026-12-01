
#include "setTDRStyle.h"
#include <sstream>
#include <fstream>
#include "TTree.h"
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPave.h"
#include <vector>
#include <map>
#include "Rtypes.h"
#include "TColor.h"
#include <cstdlib>
#include "configuration.h"
#include "massConsistencyCut.h"


// definition of a cut under study: the selections of the removed and kept events,
// the labels used on the plots, and the names of the stored histograms and output files
struct CutDef {
  TString c_removed, c_kept;
  TString labelRemoved, labelKept, title;
  TString fileTag, histNameRemoved, histNameKept, fileBase;
};


// declare helper functions
void setTDRStyle();
CutDef getCutDef(TString mode, double sdmassSplit, TString br_part);
void drawHeaderLowSD(TString era, TString catLabel);
void plotRemoved(TH1D* hremoved, TH1D* hkept, TString catLabel, TString era,
        TString labelRemoved, TString labelKept, TString outputDir, TString fileName);
void plotBothCuts(TH1D* hremoved1, TH1D* hkept1, TString title1,
        TH1D* hremoved2, TH1D* hkept2, TString title2,
        TString catLabel, TString era, TString outputDir, TString fileName);


// main function
void makeLowSdmassParT(TString era="2024", TString sample="tt1l",
        TString ptmin="200", TString ptmax="1200",
        double sdmassSplit=50.,
        TString outputDir="plotting/mass_comparison/low_sdmass",
        bool fromFile=false,
        TString mode="sdmass"){
  // note: mode is the cut under study: "sdmass" (split at sdmassSplit), "masscons"
  //       (mass-consistency cut), or "both", which overlays the removed and kept events
  //       of the two cuts in one plot per category.
  // note: sdmassSplit is the soft-drop mass value that separates the two samples in the
  //       "sdmass" mode; it should match the cut used in make2DTemplates.C.
  //       it is not used in the "masscons" mode.
  // note: with fromFile=true the histograms are read back from the output file
  //       of a previous run instead of being re-made from the trees.
  //       in the "both" mode, the output files of both cuts must be in outputDir.

  // standard ROOT settings
  TH1::SetDefaultSumw2(kTRUE);
  setTDRStyle();
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // make the configuration for this sample
  conf::configuration(sample);
  TString jetRadius = conf::jet_radius;

  // get path to files and luminosity (depending on the year)
  TString path;
  float intLumi = 0.;
  if (era == "2016preVFP")   { path = conf::path_2016preVFP;   intLumi = 19.52; }
  if (era == "2016postVFP")  { path = conf::path_2016postVFP;  intLumi = 16.81; }
  if (era == "2017")         { path = conf::path_2017;         intLumi = 41.53; }
  if (era == "2018")         { path = conf::path_2018;         intLumi = 59.74; }
  if (era == "2022preEE")    { path = conf::path_2022preEE;    intLumi = 7.98;  }
  if (era == "2022postEE")   { path = conf::path_2022postEE;   intLumi = 26.67; }
  if (era == "2023preBPix")  { path = conf::path_2023preBPix;  intLumi = 18.08; }
  if (era == "2023postBPix") { path = conf::path_2023postBPix; intLumi = 9.69;  }
  if (era == "2024")         { path = conf::path_2024;         intLumi = 108.3; }
  if (intLumi <= 0.) { throw std::runtime_error("Era " + conf::convertTStringToString(era) + " not recognized."); }
  ostringstream tmpLumi; tmpLumi << intLumi; TString lumi = tmpLumi.str();
  std::cout << "Found following sample path: " << path << std::endl;
  std::cout << "Found following luminosity: " << intLumi << std::endl;

  TString br_part = "fj_1_ParT_resonanceMass";

  // binning for the ParT mass
  // note: the range starts at 0 rather than at 50, since the whole point of this plot
  //       is to show how much of the low-m_SD population sits below the fit window.
  int   binsParT = 40; float minParT = 0.; float maxParT = 200.;

  // event selection, as in make2DTemplates.C but without any cut on the soft-drop mass
  TString c_base = TString("(passmetfilters && passMuTrig")
                   + " && fj_1_pt>=" + ptmin + " && fj_1_pt<" + ptmax
                   + " && abs(fj_1_eta)<2.4"
                   + " && met >50"
                   + " && muon_trackIso/muon_pt<0.0005)";

  // the removed and kept events of the cut(s) under study
  std::vector<TString> modes;
  if (mode == "both") { modes = {"sdmass", "masscons"}; }
  else                { modes = {mode}; }
  std::map<TString, CutDef> cutDefs;
  for (TString m : modes){
      cutDefs[m] = getCutDef(m, sdmassSplit, br_part);
      std::cout << "Cut " << m << std::endl;
      std::cout << "  removed events: " << cutDefs[m].c_removed << std::endl;
      std::cout << "  kept events:    " << cutDefs[m].c_kept << std::endl;
  }

  // gen-level categories, exactly as in make2DTemplates.C
  TString c_p3 = TString("( (fj_1_dr_T_Wq_max<") + jetRadius + ")"
                 + " && (fj_1_dr_T_b<" + jetRadius + ") )";
  TString c_p2 = TString("((fj_1_T_Wq_max_pdgId==0") + " && fj_1_dr_W_daus<" + jetRadius + ")"
                 + " || (fj_1_T_Wq_max_pdgId!=0 && fj_1_dr_T_b>=" + jetRadius + " && fj_1_dr_T_Wq_max<" + jetRadius + "))";
  TString c_p1 = "(!("+c_p3+" || "+c_p2+"))";

  // define the categories to plot (same as in makeMassComparison.C)
  std::vector<TString> cats = {"tp3", "tp2", "tp1", "other", "qcd"};
  std::map<TString, TString> catCuts;
  catCuts["tp3"]   = c_base + " && " + c_p3;
  catCuts["tp2"]   = c_base + " && " + c_p2;
  catCuts["tp1"]   = c_base + " && " + c_p1;
  catCuts["other"] = c_base;
  catCuts["qcd"]   = c_base;

  // make output directory
  const int dir_err = system("mkdir -p " + outputDir);
  if (-1 == dir_err) { printf("Error creating directory!\n"); exit(1); }

  // file tag and histogram file of each cut
  TString tagBase = era + "_pt" + ptmin + "to" + ptmax;
  std::map<TString, TString> histfiles;
  for (TString m : modes){
      histfiles[m] = outputDir + "/" + cutDefs[m].fileBase + tagBase + cutDefs[m].fileTag + ".root";
  }

  // histograms, indexed by cut and category
  std::map<TString, std::map<TString, TH1D*>> h_removed;
  std::map<TString, std::map<TString, TH1D*>> h_kept;

  if( !fromFile ){

  for (TString m : modes){
      for (TString cat : cats){
          h_removed[m][cat] = new TH1D("h_removed_"+m+"_"+cat, "h_removed_"+m+"_"+cat, binsParT, minParT, maxParT);
          h_kept[m][cat]    = new TH1D("h_kept_"+m+"_"+cat,    "h_kept_"+m+"_"+cat,    binsParT, minParT, maxParT);
      }
  }

  // loop over the processes
  std::vector<TString> processes = conf::processes;
  std::vector<TString> process_names = conf::process_names;
  std::vector<TString> processes_splitting = conf::processes_splitting;
  for (unsigned int i0=0; i0<processes.size(); ++i0){

      TString infile = path + "/mc/" + processes[i0] + "_tree.root";
      std::cout << "Reading " << infile << std::endl;
      TFile *f = TFile::Open(infile, "READONLY");
      if (f==nullptr || f->IsZombie()) { throw std::runtime_error("Could not open " + conf::convertTStringToString(infile)); }
      TTree *t = (TTree*)f->Get("Events");

      TString wgt = "(" + lumi + "*puWeight*xsecWeight*genWeight*topptWeight)";

      // decide in which categories this process contributes,
      // following conf::processes_grouping for the non-split processes
      bool doSplit = (std::find(processes_splitting.begin(), processes_splitting.end(), process_names[i0])
                      != processes_splitting.end());
      std::vector<TString> thisCats;
      if (doSplit) { thisCats = {"tp3", "tp2", "tp1"}; }
      else {
          for (auto const& group : conf::processes_grouping){
              if (std::find(group.second.begin(), group.second.end(), process_names[i0]) != group.second.end()){
                  thisCats = {group.first};
              }
          }
          if (thisCats.empty()){
              throw std::runtime_error("Process " + conf::convertTStringToString(process_names[i0])
                                       + " is in no group of conf::processes_grouping.");
          }
      }

      for (TString cat : thisCats){
          std::cout << "  - Category " << cat << std::endl;

          for (TString m : modes){
              TH1D *hr = new TH1D("hr", "hr", binsParT, minParT, maxParT);
              t->Project("hr", br_part, wgt + "*(" + catCuts[cat] + " && " + cutDefs[m].c_removed + ")");
              h_removed[m][cat]->Add(hr);
              delete hr;

              TH1D *hk = new TH1D("hk", "hk", binsParT, minParT, maxParT);
              t->Project("hk", br_part, wgt + "*(" + catCuts[cat] + " && " + cutDefs[m].c_kept + ")");
              h_kept[m][cat]->Add(hk);
              delete hk;
          }
      }
      f->Close();
  }

  for (TString m : modes){
      TFile *fout = new TFile(histfiles[m], "RECREATE");
      for (TString cat : cats){
          h_removed[m][cat]->Write("h_ParTmass_" + cutDefs[m].histNameRemoved + "_" + cat);
          h_kept[m][cat]->Write("h_ParTmass_" + cutDefs[m].histNameKept + "_" + cat);
      }
      fout->Close();
      std::cout << "Wrote histograms to " << histfiles[m] << std::endl;
  }

  }
  else{
      for (TString m : modes){
          std::cout << "Reading histograms from " << histfiles[m] << std::endl;
          TFile *fin = TFile::Open(histfiles[m], "READONLY");
          if (fin==nullptr || fin->IsZombie()) { throw std::runtime_error("Could not open " + conf::convertTStringToString(histfiles[m])); }
          for (TString cat : cats){
              h_removed[m][cat] = (TH1D*)fin->Get("h_ParTmass_" + cutDefs[m].histNameRemoved + "_" + cat);
              h_kept[m][cat]    = (TH1D*)fin->Get("h_ParTmass_" + cutDefs[m].histNameKept + "_" + cat);
              if (h_removed[m][cat]==nullptr || h_kept[m][cat]==nullptr){
                  throw std::runtime_error("Missing histograms for category " + conf::convertTStringToString(cat));
              }
              h_removed[m][cat]->SetDirectory(0); h_kept[m][cat]->SetDirectory(0);
          }
          fin->Close();
      }
  }

  // print the yield, mean and RMS of both the removed and the kept events
  for (TString m : modes){
      printf("\nCut %s: yield, mean and RMS of m_ParT in [%.0f, %.0f] GeV\n", m.Data(), minParT, maxParT);
      printf("%-8s %10s %10s %10s %10s %10s %10s\n", "category",
             "N(rem.)", "mean(rem.)", "RMS(rem.)", "N(kept)", "mean(kept)", "RMS(kept)");
      for (TString cat : cats){
          TH1D *hr = h_removed[m][cat];
          TH1D *hk = h_kept[m][cat];
          printf("%-8s %10.1f %10.1f %10.1f %10.1f %10.1f %10.1f\n", cat.Data(),
                 hr->Integral(0, hr->GetNbinsX()+1), hr->GetMean(), hr->GetRMS(),
                 hk->Integral(0, hk->GetNbinsX()+1), hk->GetMean(), hk->GetRMS());
      }
  }

  // make the plots
  for (TString cat : cats){
      if (mode == "both"){
          plotBothCuts(h_removed["sdmass"][cat], h_kept["sdmass"][cat], cutDefs["sdmass"].title,
                       h_removed["masscons"][cat], h_kept["masscons"][cat], cutDefs["masscons"].title,
                       conf::legend_labels[cat], era, outputDir,
                       "ParTmass_bothcuts_" + cat + "_" + tagBase + cutDefs["sdmass"].fileTag);
      } else {
          plotRemoved(h_removed[mode][cat], h_kept[mode][cat], conf::legend_labels[cat], era,
                      cutDefs[mode].labelRemoved, cutDefs[mode].labelKept, outputDir,
                      cutDefs[mode].fileBase + cat + "_" + tagBase + cutDefs[mode].fileTag);
      }
  }
}


CutDef getCutDef(TString mode, double sdmassSplit, TString br_part){
  // Get the removed and kept events, and the labels and names, of the cut under study.
  // note: the names used for the stored histograms and output files in the "sdmass" mode
  //       are the ones this macro used before the "masscons" mode was added, so that
  //       earlier output can still be read back with fromFile=true.

  CutDef cut;
  if (mode == "sdmass"){
      TString sdSplitStr = conf::convertFloatToTString(sdmassSplit);
      cut.c_removed = "(fj_1_sdmass<"  + sdSplitStr + ")";
      cut.c_kept    = "(fj_1_sdmass>=" + sdSplitStr + ")";
      cut.labelRemoved = "m_{SD} < " + sdSplitStr + " GeV";
      cut.labelKept    = "m_{SD} #geq " + sdSplitStr + " GeV (shape)";
      cut.title        = "m_{SD} #geq " + sdSplitStr + " GeV";
      cut.fileTag = "_sdbelow" + sdSplitStr;
      cut.histNameRemoved = "lowsd"; cut.histNameKept = "highsd";
      cut.fileBase = "ParTmass_lowsdmass_";
  } else if (mode == "masscons"){
      TString c_masscons = massConsistencyCutString("fj_1_sdmass", br_part);
      cut.c_removed = "(!" + c_masscons + ")";
      cut.c_kept    = c_masscons;
      cut.labelRemoved = "fail sdmass cut";
      cut.labelKept    = "pass sdmass cut (shape)";
      cut.title        = massConsistencyCutLabel();
      cut.fileTag = "";
      cut.histNameRemoved = "massconsfail"; cut.histNameKept = "massconspass";
      cut.fileBase = "ParTmass_massconsfail_";
  } else {
      throw std::runtime_error("Mode " + conf::convertTStringToString(mode) + " not recognized.");
  }
  return cut;
}


void drawHeaderLowSD(TString era, TString catLabel){
  // Draw the lumi header above the frame, and the labels inside the frame.

  std::string lumiHeaderText = "";
  if (era=="2016preVFP")   { lumiHeaderText = "2016-preVFP, 19.52 fb^{-1}, 13 TeV"; }
  if (era=="2016postVFP")  { lumiHeaderText = "2016-postVFP, 16.81 fb^{-1}, 13 TeV"; }
  if (era=="2017")         { lumiHeaderText = "2017, 41.53 fb^{-1}, 13 TeV"; }
  if (era=="2018")         { lumiHeaderText = "2018, 59.74 fb^{-1}, 13 TeV"; }
  if (era=="2022preEE")    { lumiHeaderText = "2022-preEE, 7.98 fb^{-1}, 13.6 TeV"; }
  if (era=="2022postEE")   { lumiHeaderText = "2022-postEE, 26.67 fb^{-1}, 13.6 TeV"; }
  if (era=="2023preBPix")  { lumiHeaderText = "2023-preBPix, 18.08 fb^{-1}, 13.6 TeV"; }
  if (era=="2023postBPix") { lumiHeaderText = "2023-postBPix, 9.69 fb^{-1}, 13.6 TeV"; }
  if (era=="2024")         { lumiHeaderText = "2024, 108.3 fb^{-1}, 13.6 TeV"; }
  TLatex lumiHeader;
  lumiHeader.SetTextFont(42); lumiHeader.SetTextSize(0.042); lumiHeader.SetTextAlign(31);
  lumiHeader.DrawLatexNDC(1.-gPad->GetRightMargin(), 0.935, lumiHeaderText.c_str());

  double xtext = gPad->GetLeftMargin() + 0.04;
  TLatex simLabel;
  simLabel.SetTextFont(52); simLabel.SetTextSize(0.040); simLabel.SetTextAlign(13);
  simLabel.DrawLatexNDC(xtext, 0.87, "Simulation");
  TLatex catLatex;
  catLatex.SetTextFont(42); catLatex.SetTextSize(0.040); catLatex.SetTextAlign(13);
  catLatex.DrawLatexNDC(xtext, 0.81, catLabel);
}



void plotRemoved(TH1D* hremoved, TH1D* hkept, TString catLabel, TString era,
        TString labelRemoved, TString labelKept, TString outputDir, TString fileName){
  // Draw the ParT mass of the removed events, with the shape of the kept events for reference.

  TCanvas *c = new TCanvas("c_"+fileName, "c_"+fileName, 800, 700);
  c->SetLeftMargin(0.185);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.09);
  c->SetBottomMargin(0.13);

  // reference shape, normalised to the same integral as the removed events
  TH1D *hkeptScaled = (TH1D*)hkept->Clone("hkept_scaled_"+fileName);
  double nremoved = hremoved->Integral(0, hremoved->GetNbinsX()+1);
  double nkept    = hkeptScaled->Integral(0, hkeptScaled->GetNbinsX()+1);
  if (nkept > 0.) { hkeptScaled->Scale(nremoved/nkept); }

  hremoved->SetLineColor(kAzure+2); hremoved->SetLineWidth(2); hremoved->SetMarkerSize(0);
  hremoved->SetFillColorAlpha(kAzure+2, 0.25);
  hkeptScaled->SetLineColor(kGray+2); hkeptScaled->SetLineWidth(2);
  hkeptScaled->SetLineStyle(2); hkeptScaled->SetMarkerSize(0);

  hremoved->GetXaxis()->SetTitle("m_{ParT} [GeV]");
  hremoved->GetYaxis()->SetTitle("Events / " + conf::convertFloatToTString(hremoved->GetBinWidth(1)) + " GeV");
  hremoved->GetXaxis()->SetTitleOffset(1.1);
  hremoved->GetYaxis()->SetTitleOffset(1.7);
  hremoved->GetXaxis()->SetNdivisions(510);
  hremoved->SetMinimum(0.);
  // note: the headroom leaves space for the legend and the summary text below it,
  //       which otherwise can overlap the peak of the reference shape.
  hremoved->SetMaximum(1.8*std::max(hremoved->GetMaximum(), hkeptScaled->GetMaximum()));
  hremoved->Draw("hist");
  hkeptScaled->Draw("hist same");

  TLegend *leg = new TLegend(0.45, 0.70, 0.93, 0.86);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.035);
  leg->AddEntry(hremoved, labelRemoved, "f");
  leg->AddEntry(hkeptScaled, labelKept, "l");
  leg->Draw();

  // yield of the removed events, and how much of it is above 50 GeV in ParT mass
  double above = hremoved->Integral(hremoved->FindBin(50.), hremoved->GetNbinsX()+1);
  TLatex info;
  info.SetTextFont(42); info.SetTextSize(0.033); info.SetTextAlign(13);
  info.SetTextColor(hremoved->GetLineColor());
  info.DrawLatexNDC(0.45, 0.675, Form("N = %.0f,  #LTm_{ParT}#GT = %.1f GeV", nremoved, hremoved->GetMean()));
  if (nremoved > 0.){
      info.DrawLatexNDC(0.45, 0.620, Form("%.1f%% have m_{ParT} > 50 GeV", 100.*above/nremoved));
  }

  drawHeaderLowSD(era, catLabel);
  c->RedrawAxis();

  c->SaveAs(outputDir + "/" + fileName + ".png");
  c->SaveAs(outputDir + "/" + fileName + ".pdf");
  delete c;
}



void plotBothCuts(TH1D* hremoved1, TH1D* hkept1, TString title1,
        TH1D* hremoved2, TH1D* hkept2, TString title2,
        TString catLabel, TString era, TString outputDir, TString fileName){
  // Draw the ParT mass of the removed and kept events of two cuts in one plot,
  // with a statistics box giving the yield, mean and RMS of each of them.

  TCanvas *c = new TCanvas("c_"+fileName, "c_"+fileName, 800, 700);
  c->SetLeftMargin(0.185);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.09);
  c->SetBottomMargin(0.13);

  // one colour per cut, with the removed events filled and the kept events dashed
  std::vector<TH1D*> hists     = {hremoved1, hkept1, hremoved2, hkept2};
  std::vector<int>   colors    = {kAzure+2, kAzure+2, kOrange+7, kOrange+7};
  std::vector<bool>  isRemoved = {true, false, true, false};
  std::vector<TString> titles  = {title1, title2};

  // all four distributions are drawn as shapes, normalised to the same integral, that of the
  // events removed by the second cut (the mass-consistency cut at the call site), so that the
  // removed and the kept events of the two cuts can be compared with each other directly.
  // note: unlike in plotRemoved(), the removed events are therefore not at their actual yield;
  //       that is still given in the statistics box.
  // note: as in plotRemoved(), the normalisation includes the overflow.
  double norm = hremoved2->Integral(0, hremoved2->GetNbinsX()+1);
  std::vector<TH1D*> hplot;
  double ymax = 0.;
  for (unsigned int i=0; i<hists.size(); ++i){
      TH1D *h = (TH1D*)hists[i]->Clone(TString(hists[i]->GetName()) + "_plot_" + fileName);
      double nh = h->Integral(0, h->GetNbinsX()+1);
      if (nh > 0.) { h->Scale(norm/nh); }
      h->SetLineColor(colors[i]); h->SetLineWidth(2); h->SetMarkerSize(0);
      if (isRemoved[i]) { h->SetFillStyle(1001); h->SetFillColorAlpha(colors[i], 0.25); }
      else              { h->SetFillStyle(0); h->SetLineStyle(2); }
      ymax = std::max(ymax, h->GetMaximum());
      hplot.push_back(h);
  }

  hplot[0]->GetXaxis()->SetTitle("m_{ParT} [GeV]");
  hplot[0]->GetYaxis()->SetTitle("A.U.");
  hplot[0]->GetXaxis()->SetTitleOffset(1.1);
  hplot[0]->GetYaxis()->SetTitleOffset(1.7);
  hplot[0]->GetXaxis()->SetNdivisions(510);
  hplot[0]->SetMinimum(0.);
  // note: the headroom leaves space for the statistics box
  hplot[0]->SetMaximum(2.0*ymax);
  // note: the filled histograms first, so that none of the lines is hidden behind a fill
  hplot[0]->Draw("hist");
  hplot[2]->Draw("hist same");
  hplot[1]->Draw("hist same");
  hplot[3]->Draw("hist same");

  // statistics box: a header with the column names, then for each cut a title line
  // followed by one line for the removed and one for the kept events
  // note: N is the actual yield, even though all distributions are drawn as shapes.
  // note: as in the default ROOT statistics box, mean and RMS are computed within the
  //       plotted range, so they do not include the events in the overflow bin.
  double bx1 = 0.51, bx2 = 0.93, by2 = 0.87;
  double rowHeight = 0.040;
  double by1 = by2 - 7*rowHeight - 0.02;
  double xsample1 = bx1 + 0.022, xsample2 = bx1 + 0.057, xlabel = bx1 + 0.067;
  std::vector<double> xcols = {bx1 + 0.262, bx1 + 0.340, bx2 - 0.012};  // right edges

  TPave *box = new TPave(bx1, by1, bx2, by2, 1, "NDC");
  box->SetFillColor(kWhite); box->SetFillStyle(1001);
  box->SetLineColor(kBlack); box->SetLineWidth(1);
  box->Draw();

  TLatex text;
  text.SetTextFont(42); text.SetTextSize(0.027);
  double y = by2 - 0.01 - 0.5*rowHeight;
  text.SetTextAlign(32);
  text.DrawLatexNDC(xcols[0], y, "#it{N}");
  text.DrawLatexNDC(xcols[1], y, "Mean");
  text.DrawLatexNDC(xcols[2], y, "RMS");
  TLine sep; sep.SetLineColor(kGray+1); sep.SetLineWidth(1);
  sep.DrawLineNDC(bx1 + 0.010, y - 0.5*rowHeight, bx2 - 0.010, y - 0.5*rowHeight);

  for (unsigned int icut=0; icut<titles.size(); ++icut){
      y -= rowHeight;
      text.SetTextAlign(12); text.SetTextColor(colors[2*icut]);
      text.DrawLatexNDC(bx1 + 0.012, y, titles[icut]);
      text.SetTextColor(kBlack);

      for (unsigned int i=2*icut; i<2*icut+2; ++i){
          y -= rowHeight;

          // sample of the histogram, as in a legend
          if (isRemoved[i]){
              TPave *sample = new TPave(xsample1, y - 0.011, xsample2, y + 0.011, 1, "NDC");
              sample->SetFillColor(hplot[i]->GetFillColor()); sample->SetFillStyle(1001);
              sample->SetLineColor(hplot[i]->GetLineColor()); sample->SetLineWidth(hplot[i]->GetLineWidth());
              sample->Draw();
          } else {
              TLine line;
              line.SetLineColor(hplot[i]->GetLineColor()); line.SetLineStyle(hplot[i]->GetLineStyle());
              line.SetLineWidth(hplot[i]->GetLineWidth());
              line.DrawLineNDC(xsample1, y, xsample2, y);
          }

          TH1D *h = hists[i];
          text.SetTextAlign(12);
          text.DrawLatexNDC(xlabel, y, isRemoved[i] ? "removed" : "kept");
          text.SetTextAlign(32);
          text.DrawLatexNDC(xcols[0], y, Form("%.0f", h->Integral(0, h->GetNbinsX()+1)));
          text.DrawLatexNDC(xcols[1], y, Form("%.1f", h->GetMean()));
          text.DrawLatexNDC(xcols[2], y, Form("%.1f", h->GetRMS()));
      }
  }

  drawHeaderLowSD(era, catLabel);
  c->RedrawAxis();

  c->SaveAs(outputDir + "/" + fileName + ".png");
  c->SaveAs(outputDir + "/" + fileName + ".pdf");
  delete c;
}
