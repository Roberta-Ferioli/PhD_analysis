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

TH2F* hWF_MC = nullptr;
TH2F* hWF_SC = nullptr;



double GetCorrFunc(double k, TH1F* hSource, TH2F* hWaveFun)
{
    double source_int=0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for(int ir=1; ir<=hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir,ik); // data are in GeV, WF in MeV
        double S = hSource->GetBinContent(hSource->GetXaxis()->FindBin(r));
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if(source_int>1 + 1e-4){
        std::cerr << "Warning: source integral is greater than 1: " << source_int << std::endl;
        sum /= source_int;
    }
    return sum;
}

void CF_pipi_inputSource()
{
    double Purity_fraction_2=0.8;
    double fraction_res_cut=0.042;

    double lParGen=Purity_fraction_2*(1-fraction_res_cut)*(1-fraction_res_cut);
    double lParFlat=1.-lParGen;

     //*************************** Input  / output files ***************************//
    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 

    TFile *InputTerminatorSourceFile = new TFile("/home/feriorob/data/CoulombStudies/Source_terminator.root","read");
    TGraph *gTerminatorSource = (TGraph*)InputTerminatorSourceFile -> Get("graph");
    TH1F *hTerminatorSource = GraphToHist(gTerminatorSource, "hTerminatorSource");
    NormalizeHist(hTerminatorSource, hTerminatorSource->GetXaxis()->GetXmin(), hTerminatorSource->GetXaxis()->GetXmax());

    TFile *InputKorviserSourceFile = new TFile("/home/feriorob/data/CoulombStudies/SourceFunction_RSM_totalAmount_0_61_mEff_1_12_cTauEff_1_50_for_pipi.root","read");
    TGraph *gKorviserSource1= (TGraph*)InputKorviserSourceFile -> Get("grCATS_WithReso_GaussR_5p0_Bin0");
    TH1F *hKorviserSource1 = GraphToHist(gKorviserSource1, "hKorwieserSource_5.0");
    NormalizeHist(hKorviserSource1, hKorviserSource1->GetXaxis()->GetXmin(), hKorviserSource1->GetXaxis()->GetXmax());

    TGraph *gKorviserSource2= (TGraph*)InputKorviserSourceFile -> Get("grCATS_WithReso_GaussR_8p5_Bin1");
    TH1F *hKorviserSource2 = GraphToHist(gKorviserSource2, "hKorwieserSource_8.5");
    NormalizeHist(hKorviserSource2, hKorviserSource2->GetXaxis()->GetXmin(), hKorviserSource2->GetXaxis()->GetXmax());

    TFile *OutputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_inputSource.root","recreate");
    OutputFile->cd();

    //*************************** loop for fit function with different sources ***************************//
    for(int iSource=0; iSource<3; ++iSource)
    {
        TH1F *hSource = nullptr;
        TString sourceName;
        if(iSource==0){
            hSource = hTerminatorSource;
            sourceName = "Terminator";
        }
        else if(iSource==1){
            hSource = hKorviserSource1;
            sourceName = "Korwieser_5.0";
        }

          else if(iSource==2){
            hSource = hKorviserSource2;
            sourceName = "Korwieser_8.5";
        }

        TF1* fit_pipi_SC = new TF1(
            Form("fit_pipi_%s_SC",sourceName.Data()),
            [lParFlat,hSource](double* x, double* par)
            {
                double k = x[0]; 
                double baseline = par[0];
                double lambdaFlat = par[1];
                double CF_SC = GetCorrFunc(k, hSource, hWF_SC);
                return baseline * ((1. - lambdaFlat) * CF_SC + lambdaFlat); 
            },
            0.,
            35.,
            2
        );

        TF1* fit_pipi_MC = new TF1(
            Form("fit_pipi_%s_MC",sourceName.Data()),
            [lParFlat,hSource](double* x, double* par)
            {
                double k = x[0]; 
                double baseline = par[0];
                double lambdaFlat = par[1];
                double CF_MC = GetCorrFunc(k, hSource, hWF_MC);
                return baseline * ((1. - lambdaFlat) * CF_MC + lambdaFlat); 
            },
            0.,
            35.,
            2
        );

        double results[3] = {
            1.0,
            1.0,
            lParFlat
        };
        fit_pipi_SC->SetParameters(results[0], results[2]);
        fit_pipi_MC->SetParameters(results[1], results[2]);
        if(iSource==0){
            fit_pipi_SC->SetLineColor(kGreen);
            fit_pipi_MC->SetLineColor(kGreen);
        }
        if(iSource==1){
            fit_pipi_SC->SetLineColor(kMagenta);
            fit_pipi_MC->SetLineColor(kMagenta);
        }
        if(iSource==2){
            fit_pipi_SC->SetLineColor(kMagenta+3);
            fit_pipi_MC->SetLineColor(kMagenta+3);
        }
        TGraph* gCF_SC = FitToGraph(fit_pipi_SC,0.,35.,1000);
        TGraph* gCF_MC = FitToGraph(fit_pipi_MC,0.,35.,1000);
        gCF_SC->SetName(Form("gCF_%s_SC",sourceName.Data()));
        gCF_MC->SetName(Form("gCF_%s_MC",sourceName.Data()));
        gCF_SC->Write();
        gCF_MC->Write();
    }
    OutputFile->Close();
}