// Compare the ParT regressed mass with the soft-drop mass, for MC only.
//
// The events are split in the same gen-level categories as in make2DTemplates.C:
// top-merged (p3), W-merged (p2) and non-merged (p1) for the processes listed in
// conf::processes_splitting (tt, st), and "other" for all remaining processes.
//
// For each category two plots are produced:
//   - a 2D histogram of the ParT mass versus the soft-drop mass,
//   - the soft-drop mass and the ParT mass distributions overlaid in a single plot.


#include "setTDRStyle.h"
#include <sstream>
#include <fstream>
#include "TTree.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPaveText.h"
#include <vector>
#include <map>
#include "Rtypes.h"
#include "TColor.h"
#include <cstdlib>
#include "configuration.h"


// parameters of the optional mass-consistency cut (massCons_offset, massCons_low, massCons_high)
// note: defined in a shared header, so the band drawn on the 2D plots is guaranteed to
//       correspond to the cut that is applied, here and in makeLowSdmassParT.C.
#include "massConsistencyCut.h"

// declare helper functions
void setTDRStyle();
void drawHeader(TString era, TString catLabel);
void plot2D(TH2D* h, TString catLabel, TString era, TString outputDir, TString tag,
        bool showMassConsBand=false);
void plot1DOverlay(TH1D* hsd, TH1D* hpart, TString catLabel, TString era, TString outputDir, TString tag,
        TString extraText="", TString cutText="");
void drawMassConsBand(double x0, double x1, double y0, double y1);
double lastFilledX(TH1* h);


// main function
void makeMassComparison(TString era="2024", TString sample="tt1l",
        TString ptmin="200", TString ptmax="1200",
        double sdmassCut=0.,
        TString outputDir="plotting/mass_comparison",
        bool fromFile=false,
        bool massConsistencyCut=false){
  // note: sdmassCut is an optional additional lower cut on the soft-drop mass (0 = no cut).
  // note: massConsistencyCut applies the cut defined by the massCons_* parameters at the top
  //       of this file, which requires the soft-drop and ParT masses to be consistent.
  // note: with fromFile=true the histograms are read back from the output file
  //       of a previous run instead of being re-made from the trees,
  //       which is convenient to only redo the plotting.

  // standard ROOT settings
  TH1::SetDefaultSumw2(kTRUE);
  setTDRStyle();
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetPalette(kBird);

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

  // the two mass definitions to compare
  TString br_sd   = "fj_1_sdmass";
  TString br_part = "fj_1_ParT_resonanceMass";

  // binning, separately for each mass definition
  // note: the input files are skimmed to 30 < m_SD < 200, so the soft-drop mass range
  //       below covers the full range that is available in the first place.
  // note: the ParT mass is not skimmed and extends to ~570 GeV, but it is cut at 200 here
  //       to match the soft-drop mass range (and the template range in configuration.h);
  //       everything above ends up in the overflow bin and is not shown.
  // note: both use 5 GeV bins, so the two distributions remain directly comparable
  //       in the 1D plot even though their lower edges differ.
  int   binsSD   = 34; float minSD   = 30.; float maxSD   = 200.;
  int   binsParT = 30; float minParT = 50.; float maxParT = 200.;

  // event selection
  // note: this is the same base selection as in make2DTemplates.C, except that the cut
  //       on the soft-drop mass is off by default: it would both sculpt the ParT mass
  //       distribution and empty the lower part of the soft-drop mass range.
  TString c_base = TString("(passmetfilters && passMuTrig")
                   + " && fj_1_pt>=" + ptmin + " && fj_1_pt<" + ptmax
                   + " && abs(fj_1_eta)<2.4"
                   + " && met >50";
  // note: the skim already bounds the soft-drop mass from below at ~30 GeV, so a cut at 30
  //       is a no-op; set it to 50 to reproduce the make2DTemplates.C selection.
  if (sdmassCut > 0.) { c_base += " && fj_1_sdmass>" + conf::convertFloatToTString(sdmassCut); }
  c_base += " && muon_trackIso/muon_pt<0.0005)";

  // mass-consistency cut (only applied if massConsistencyCut is true)
  TString c_masscons = massConsistencyCutString(br_sd, br_part);

  // gen-level categories, exactly as in make2DTemplates.C
  TString c_p3 = TString("( (fj_1_dr_T_Wq_max<") + jetRadius + ")"
                 + " && (fj_1_dr_T_b<" + jetRadius + ") )";
  TString c_p2 = TString("((fj_1_T_Wq_max_pdgId==0") + " && fj_1_dr_W_daus<" + jetRadius + ")"
                 + " || (fj_1_T_Wq_max_pdgId!=0 && fj_1_dr_T_b>=" + jetRadius + " && fj_1_dr_T_Wq_max<" + jetRadius + "))";
  TString c_p1 = "(!("+c_p3+" || "+c_p2+"))";

  // define the categories to plot
  // note: these are the same categories as the ones used in the fit,
  //       i.e. the keys of conf::processes_grouping; listed explicitly here
  //       to fix the order in which the plots are made.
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

  // tag for the output file names
  TString tag = era + "_pt" + ptmin + "to" + ptmax;
  if (sdmassCut > 0.) { tag += "_sdmasscut" + conf::convertFloatToTString(sdmassCut); }
  if (massConsistencyCut) { tag += "_masscons"; }
  TString histfile = outputDir + "/mass_comparison_" + tag + ".root";

  // book the histograms
  std::map<TString, TH2D*> h2d;
  std::map<TString, TH1D*> h1d_sd;
  std::map<TString, TH1D*> h1d_part;
  // total yield per category before the mass-consistency cut, to compute its efficiency
  // note: only filled (and stored) if massConsistencyCut is true.
  std::map<TString, TH1D*> h_yield_all;

  if( !fromFile ){

  for (TString cat : cats){
      h2d[cat]     = new TH2D("h2d_"+cat, "h2d_"+cat, binsSD, minSD, maxSD, binsParT, minParT, maxParT);
      h1d_sd[cat]  = new TH1D("h1d_sd_"+cat, "h1d_sd_"+cat, binsSD, minSD, maxSD);
      h1d_part[cat]= new TH1D("h1d_part_"+cat, "h1d_part_"+cat, binsParT, minParT, maxParT);
      if (massConsistencyCut) { h_yield_all[cat] = new TH1D("h_yield_all_"+cat, "h_yield_all_"+cat, 1, -1e9, 1e9); }
  }

  // loop over the processes
  std::vector<TString> processes = conf::processes;
  std::vector<TString> process_names = conf::process_names;
  std::vector<TString> processes_splitting = conf::processes_splitting;
  for (unsigned int i0=0; i0<processes.size(); ++i0){

      // get the tree
      TString infile = path + "/mc/" + processes[i0] + "_tree.root";
      std::cout << "Reading " << infile << std::endl;
      TFile *f = TFile::Open(infile, "READONLY");
      if (f==nullptr || f->IsZombie()) { throw std::runtime_error("Could not open " + conf::convertTStringToString(infile)); }
      TTree *t = (TTree*)f->Get("Events");

      // event weight, as in create2Dhisto() in make2DTemplates.C
      // note: topptWeight is 1 for all processes except ttbar.
      TString wgt = "(" + lumi + "*puWeight*xsecWeight*genWeight*topptWeight)";

      // decide in which categories this process contributes
      // note: the split processes (tt, st) go into tp3/tp2/tp1; every other process is
      //       assigned to the group it belongs to in conf::processes_grouping, so that
      //       the categories here match the ones used in the fit (in particular, qcd is
      //       its own category rather than being lumped into "other").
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

      // fill the histograms
      for (TString cat : thisCats){
          TString selection = catCuts[cat];
          if (massConsistencyCut) { selection += " && " + c_masscons; }
          TString cut = wgt + "*(" + selection + ")";
          std::cout << "  - Category " << cat << ", cut = " << cut << std::endl;

          if (massConsistencyCut){
              TH1D *hatmp = new TH1D("hatmp", "hatmp", 1, -1e9, 1e9);
              t->Project("hatmp", "0", wgt + "*(" + catCuts[cat] + ")");
              h_yield_all[cat]->Add(hatmp);
              delete hatmp;
          }

          TH2D *h2tmp = new TH2D("h2tmp", "h2tmp", binsSD, minSD, maxSD, binsParT, minParT, maxParT);
          t->Project("h2tmp", br_part+":"+br_sd, cut);
          h2d[cat]->Add(h2tmp);
          delete h2tmp;

          TH1D *hsdtmp = new TH1D("hsdtmp", "hsdtmp", binsSD, minSD, maxSD);
          t->Project("hsdtmp", br_sd, cut);
          h1d_sd[cat]->Add(hsdtmp);
          delete hsdtmp;

          TH1D *hpttmp = new TH1D("hpttmp", "hpttmp", binsParT, minParT, maxParT);
          t->Project("hpttmp", br_part, cut);
          h1d_part[cat]->Add(hpttmp);
          delete hpttmp;
      }
      f->Close();
  } // end of loop over the processes

  // store the histograms, so the plotting can be redone with fromFile=true
  TFile *fout = new TFile(histfile, "RECREATE");
  for (TString cat : cats){
      h2d[cat]->Write("h2d_ParTmass_vs_sdmass_"+cat);
      h1d_sd[cat]->Write("h1d_sdmass_"+cat);
      h1d_part[cat]->Write("h1d_ParTmass_"+cat);
      if (massConsistencyCut) { h_yield_all[cat]->Write("h_yield_all_"+cat); }
  }
  fout->Close();
  std::cout << "Wrote histograms to " << histfile << std::endl;

  } // end of if not fromFile
  else{
      // read the histograms back from the output file of a previous run
      std::cout << "Reading histograms from " << histfile << std::endl;
      TFile *fin = TFile::Open(histfile, "READONLY");
      if (fin==nullptr || fin->IsZombie()) { throw std::runtime_error("Could not open " + conf::convertTStringToString(histfile)); }
      for (TString cat : cats){
          h2d[cat]      = (TH2D*)fin->Get("h2d_ParTmass_vs_sdmass_"+cat);
          h1d_sd[cat]   = (TH1D*)fin->Get("h1d_sdmass_"+cat);
          h1d_part[cat] = (TH1D*)fin->Get("h1d_ParTmass_"+cat);
          if (h2d[cat]==nullptr || h1d_sd[cat]==nullptr || h1d_part[cat]==nullptr){
              throw std::runtime_error("Missing histograms for category " + conf::convertTStringToString(cat));
          }
          h2d[cat]->SetDirectory(0); h1d_sd[cat]->SetDirectory(0); h1d_part[cat]->SetDirectory(0);
          if (massConsistencyCut){
              h_yield_all[cat] = (TH1D*)fin->Get("h_yield_all_"+cat);
              if (h_yield_all[cat]==nullptr){
                  throw std::runtime_error("Missing total yield for category " + conf::convertTStringToString(cat));
              }
              h_yield_all[cat]->SetDirectory(0);
          }
      }
      fin->Close();
  }

  // make the plots
  // note: the passing yield is taken from the soft-drop mass histogram including under-
  //       and overflow; all events are inside its range anyway, given the skim.
  if (massConsistencyCut){
      printf("\nEfficiency of the mass-consistency cut:\n");
      printf("%-8s %12s %12s %10s\n", "category", "all", "pass", "eff");
  }
  for (TString cat : cats){
      TString catLabel = conf::legend_labels[cat];
      TString effText = "";
      if (massConsistencyCut){
          double nall  = h_yield_all[cat]->Integral(0, 2);
          double npass = h1d_sd[cat]->Integral(0, h1d_sd[cat]->GetNbinsX()+1);
          printf("%-8s %12.1f %12.1f %9.1f%%\n", cat.Data(), nall, npass, 100.*npass/nall);
          effText = Form("mass-cons. eff. = %.1f%%", 100.*npass/nall);
      }
      plot2D(h2d[cat], catLabel, era, outputDir, cat+"_"+tag, massConsistencyCut);
      plot1DOverlay(h1d_sd[cat], h1d_part[cat], catLabel, era, outputDir, cat+"_"+tag, effText,
                    massConsistencyCut ? massConsistencyCutLabel() : TString(""));
  }
}


void drawHeader(TString era, TString catLabel){
  // Draw the CMS label and the lumi header above the frame,
  // and the "Simulation" and category labels inside the frame.

  //TLatex cmsLabel;
  //cmsLabel.SetTextFont(61); cmsLabel.SetTextSize(0.055); cmsLabel.SetTextAlign(11);
  //cmsLabel.DrawLatexNDC(gPad->GetLeftMargin(), 0.935, "CMS");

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

  // "Simulation" and the category label, inside the frame
  double xtext = gPad->GetLeftMargin() + 0.04;
  TLatex simLabel;
  simLabel.SetTextFont(52); simLabel.SetTextSize(0.040); simLabel.SetTextAlign(13);
  simLabel.DrawLatexNDC(xtext, 0.87, "Simulation");
  TLatex catLatex;
  catLatex.SetTextFont(42); catLatex.SetTextSize(0.040); catLatex.SetTextAlign(13);
  catLatex.DrawLatexNDC(xtext, 0.81, catLabel);
}


double lastFilledX(TH1* h){
  // Return the upper edge of the highest x bin with entries, rounded up to a multiple of 25 GeV.
  // note: this is used to avoid a large empty region in the plots, since the input files
  //       are skimmed on the soft-drop mass while the ParT mass has no such restriction.

  int lastBin = 1;
  for (int ix=1; ix<=h->GetNbinsX(); ++ix){
      double content = 0.;
      if (h->GetDimension()==2){ content = ((TH2*)h)->Integral(ix, ix, 1, ((TH2*)h)->GetNbinsY()); }
      else                     { content = h->GetBinContent(ix); }
      if (content>0.) { lastBin = ix; }
  }
  double edge = h->GetXaxis()->GetBinUpEdge(lastBin);
  return std::min((double)h->GetXaxis()->GetXmax(), 25.*std::ceil(edge/25.));
}


void plot2D(TH2D* h, TString catLabel, TString era, TString outputDir, TString tag,
        bool showMassConsBand){
  // Make the 2D plot of the ParT mass versus the soft-drop mass.

  TCanvas *c = new TCanvas("c2d_"+tag, "c2d_"+tag, 800, 700);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.22);
  c->SetTopMargin(0.09);
  c->SetBottomMargin(0.13);
  c->SetLogz();

  h->GetXaxis()->SetTitle("m_{SD} [GeV]");
  h->GetYaxis()->SetTitle("m_{ParT} [GeV]");
  h->GetZaxis()->SetTitle("Events");
  h->GetXaxis()->SetTitleOffset(1.1);
  h->GetYaxis()->SetTitleOffset(1.2);
  h->GetZaxis()->SetTitleOffset(1.25);
  h->GetXaxis()->SetNdivisions(505);
  h->GetYaxis()->SetNdivisions(505);
  // restrict the x-axis to the filled region (the input files are skimmed on the soft-drop mass)
  double xmax = lastFilledX(h);
  h->GetXaxis()->SetRangeUser(h->GetXaxis()->GetXmin(), xmax);
  h->Draw("COLZ");

  // diagonal, to guide the eye
  // note: the end points are restricted to the displayed range of both axes,
  //       so the line does not rely on the clipping done by ROOT.
  double diagMin = std::max(h->GetXaxis()->GetXmin(), h->GetYaxis()->GetXmin());
  double diagMax = std::min(xmax, (double)h->GetYaxis()->GetXmax());
  TLine *diag = new TLine(diagMin, diagMin, diagMax, diagMax);
  diag->SetLineColor(kGray+2); diag->SetLineStyle(2); diag->SetLineWidth(2);
  diag->Draw("same");

  // edges of the mass-consistency cut
  if (showMassConsBand){
      drawMassConsBand(h->GetXaxis()->GetXmin(), xmax,
                         h->GetYaxis()->GetXmin(), h->GetYaxis()->GetXmax());
      TLatex bandLabel;
      bandLabel.SetTextFont(42); bandLabel.SetTextSize(0.033); bandLabel.SetTextAlign(13);
      bandLabel.SetTextColor(kRed+1);
      bandLabel.DrawLatexNDC(gPad->GetLeftMargin()+0.04, 0.75, massConsistencyCutLabel());
  }

  drawHeader(era, catLabel);
  c->RedrawAxis();

  c->SaveAs(outputDir + "/ParTmass_vs_sdmass_" + tag + ".png");
  c->SaveAs(outputDir + "/ParTmass_vs_sdmass_" + tag + ".pdf");
  delete c;
}


void plot1DOverlay(TH1D* hsd, TH1D* hpart, TString catLabel, TString era, TString outputDir, TString tag,
        TString extraText, TString cutText){
  // Make the plot with the soft-drop mass and the ParT mass distributions overlaid.

  TCanvas *c = new TCanvas("c1d_"+tag, "c1d_"+tag, 800, 700);
  c->SetLeftMargin(0.185);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.09);
  c->SetBottomMargin(0.13);

  hsd->SetLineColor(kAzure+2);    hsd->SetLineWidth(2);   hsd->SetMarkerSize(0);
  hsd->SetFillColorAlpha(kAzure+2, 0.25);
  hpart->SetLineColor(kOrange+7); hpart->SetLineWidth(2); hpart->SetMarkerSize(0);

  // the two distributions have different ranges, so draw them on a common frame
  // that spans both, rather than letting the first one define the axes.
  double xlo = std::min(hsd->GetXaxis()->GetXmin(), hpart->GetXaxis()->GetXmin());
  double xhi = std::max(lastFilledX(hsd), lastFilledX(hpart));
  // note: a bit more headroom if the cut is written out as well, to keep both text lines above the peaks
  double ymax = (cutText!="" ? 1.65 : 1.5)*std::max(hsd->GetMaximum(), hpart->GetMaximum());
  TH1F *frame = c->DrawFrame(xlo, 0., xhi, ymax);
  frame->GetXaxis()->SetTitle("m [GeV]");
  frame->GetYaxis()->SetTitle("Events / " + conf::convertFloatToTString(hsd->GetBinWidth(1)) + " GeV");
  frame->GetXaxis()->SetTitleOffset(1.1);
  frame->GetYaxis()->SetTitleOffset(1.7);
  frame->GetXaxis()->SetNdivisions(510);

  hsd->Draw("hist same");
  hpart->Draw("hist same");

  TLegend *leg = new TLegend(0.60, 0.72, 0.88, 0.86);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.042);
  leg->AddEntry(hsd, "m_{SD}", "f");
  leg->AddEntry(hpart, "m_{ParT}", "l");
  leg->Draw();

  // mean and RMS of the two distributions, below the legend
  TLatex stats;
  stats.SetTextFont(42); stats.SetTextSize(0.033); stats.SetTextAlign(13);
  stats.SetTextColor(hsd->GetLineColor());
  stats.DrawLatexNDC(0.60, 0.675, Form("#mu = %.1f, RMS = %.1f", hsd->GetMean(), hsd->GetRMS()));
  stats.SetTextColor(hpart->GetLineColor());
  stats.DrawLatexNDC(0.60, 0.620, Form("#mu = %.1f, RMS = %.1f", hpart->GetMean(), hpart->GetRMS()));

  // optional extra lines: the definition of an additional cut, and e.g. its efficiency
  double yextra = 0.75;
  if (cutText != ""){
      TLatex cutLatex;
      cutLatex.SetTextFont(42); cutLatex.SetTextSize(0.033); cutLatex.SetTextAlign(13);
      cutLatex.DrawLatexNDC(gPad->GetLeftMargin()+0.04, yextra, cutText);
      yextra -= 0.05;
  }
  if (extraText != ""){
      TLatex extra;
      extra.SetTextFont(42); extra.SetTextSize(0.033); extra.SetTextAlign(13);
      extra.DrawLatexNDC(gPad->GetLeftMargin()+0.04, yextra, extraText);
  }

  drawHeader(era, catLabel);
  c->RedrawAxis();

  c->SaveAs(outputDir + "/mass_1D_" + tag + ".png");
  c->SaveAs(outputDir + "/mass_1D_" + tag + ".pdf");
  delete c;
}


void drawMassConsBand(double x0, double x1, double y0, double y1){
  // Draw the two edges of the mass-consistency cut in the (m_SD, m_ParT) plane.
  // Each edge is the line m_ParT = (m_SD + offset)/k, for k = massCons_low and massCons_high.
  // note: the end points are clipped to the box [x0,x1] x [y0,y1] explicitly,
  //       rather than relying on the clipping done by ROOT.

  for (double k : {massCons_low, massCons_high}){
      // the line rises with m_SD, so the y-range translates into an m_SD-range: x = k*y - offset
      double xa = std::max(x0, k*y0 - massCons_offset);
      double xb = std::min(x1, k*y1 - massCons_offset);
      if (xb <= xa) continue;
      TLine *edge = new TLine(xa, (xa+massCons_offset)/k, xb, (xb+massCons_offset)/k);
      edge->SetLineColor(kRed+1); edge->SetLineStyle(1); edge->SetLineWidth(2);
      edge->Draw("same");
  }
}
