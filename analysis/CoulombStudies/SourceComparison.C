//R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"
//#include "/home/feriorob/PhD_analysis/analysis/utils_physics.cpp"

#include <iostream>
#include <complex> 
#include "TString.h"
#include "TSystem.h"
#include <fstream>
#include <string>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TF1.h>
#include <TGraph.h>
#include <TChain.h>
#include <TCutG.h>
#include <TPad.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <sstream>
#include <TMinuit.h>
#include <TCanvas.h>
#include "TRandom.h"
#include "TGraphErrors.h"

void SourceComparison()
{
    TFile *InputTerminatorSourceFile = new TFile("/home/feriorob/data/CoulombStudies/Source_terminator.root","read");
    TFile *InputKorviserSourceFile = new TFile("/home/feriorob/data/CoulombStudies/SourceFunction_RSM_totalAmount_0_61_mEff_1_12_cTauEff_1_50_for_pipi.root","read");
    TFile *InputFile5fmcut = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipi_fit_newBIN_TEST5fm.root","read");
    TFile *InputFile25fmcut = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipi_fit_newBIN_TEST25fm.root","read");

    TGraph *gTerminatorSource = (TGraph*)InputTerminatorSourceFile -> Get("graph");
    TH1F *hTerminatorSource = GraphToHist(gTerminatorSource, "hTerminatorSource");
    NormalizeHist(hTerminatorSource, hTerminatorSource->GetXaxis()->GetXmin(), hTerminatorSource->GetXaxis()->GetXmax());
    std::cout<<"Terminator source integral: "<<hTerminatorSource->Integral("width")<<std::endl;

    TGraph *gKorviserSource_5p0 = (TGraph*)InputKorviserSourceFile -> Get("grCATS_WithReso_GaussR_5p0_Bin0");
    TH1F *hKorviserSource_5p0 = GraphToHist(gKorviserSource_5p0, "hKorviserSource_5p0");
    NormalizeHist(hKorviserSource_5p0, hKorviserSource_5p0->GetXaxis()->GetXmin(), hKorviserSource_5p0->GetXaxis()->GetXmax());

    std::cout<<"Korviser source 5p0 integral: "<<hKorviserSource_5p0->Integral("width")<<std::endl;

    TGraph *gKorviserSource_8p5 = (TGraph*)InputKorviserSourceFile -> Get("grCATS_WithReso_GaussR_8p5_Bin1");
    TH1F *hKorviserSource_8p5 = GraphToHist(gKorviserSource_8p5, "hKorviserSource_8p5");
    NormalizeHist(hKorviserSource_8p5, hKorviserSource_8p5->GetXaxis()->GetXmin(), hKorviserSource_8p5->GetXaxis()->GetXmax());

    TCanvas *canvas5fm= (TCanvas*)InputFile5fmcut -> Get("cSourceComparison_0");
    if(!canvas5fm) std::cout<<"Canvas not found in file: "<<InputFile5fmcut->GetName()<<std::endl;
    TF1 *fSource5fm = (TF1*)canvas5fm -> GetPrimitive("Total MC Source");
    if(!fSource5fm) std::cout<<"Function not found in canvas: "<<canvas5fm->GetName()<<std::endl;

    TCanvas *canvas25fm= (TCanvas*)InputFile25fmcut -> Get("cSourceComparison_0");
    if(!canvas25fm) std::cout<<"Canvas not found in file: "<<InputFile25fmcut->GetName()<<std::endl;
    TF1 *fSource25fm = (TF1*)canvas25fm -> GetPrimitive("Total MC Source");
    if(!fSource25fm) std::cout<<"Function not found in canvas: "<<canvas25fm->GetPrimitive("Total MC Source")<<std::endl;

    TFile *OutputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/SourceComparison.root","recreate");

    OutputFile -> cd();
    TCanvas *cSourceComparison = new TCanvas("cSourceComparison", "Source Comparison", 800, 600);
    cSourceComparison -> cd();
    hTerminatorSource -> SetLineColor(kRed);
    hKorviserSource_5p0 -> SetLineColor(kBlue);
    hKorviserSource_8p5 -> SetLineColor(kAzure+2);
    fSource5fm -> SetLineColor(kBlack);
    fSource25fm -> SetLineColor(kOrange);
    hKorviserSource_5p0 -> GetYaxis() -> SetTitle("Source function S(r) [fm^{-3}]");
    hKorviserSource_5p0 -> GetXaxis() -> SetTitle("r [fm]");
    hKorviserSource_5p0 -> Draw("hist");
    hTerminatorSource -> Draw("pl same");
    hKorviserSource_8p5 -> Draw("hist same");
    fSource5fm -> Draw("same l");
    fSource25fm -> Draw("same l");
    TLegend *legend = new TLegend(0.6, 0.6, 0.9, 0.9);
    legend -> AddEntry(hTerminatorSource, "Terminator Source", "l");
    legend -> AddEntry(hKorviserSource_5p0, "Korviser Source r_{0} = 5.0 fm", "l");
    legend -> AddEntry(hKorviserSource_8p5, "Korviser Source r_{0} = 8.5 fm", "l");
    legend -> AddEntry(fSource5fm, "Fit Source 5 fm cut", "l");
    legend -> AddEntry(fSource25fm, "Fit Source 25 fm cut", "l");
    legend -> Draw();
    cSourceComparison -> Write();
    OutputFile -> Close();

}