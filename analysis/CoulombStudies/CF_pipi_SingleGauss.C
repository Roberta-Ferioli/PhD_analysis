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

TH2F* hWF_SC = nullptr;
TH2F* hWF_MC = nullptr;


double GaussSource(double r, double r0)
{
    return 4.*TMath::Pi()*r*r*
           pow(4.*TMath::Pi()*r0*r0,-1.5)*
           exp(-(r*r)/(4.*r0*r0));
}

double GetCorrFunc(double k, double r0, TH2F* hWaveFun)
{
    double source_int=0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for(int ir=1; ir<=hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir,ik); // data are in GeV, WF in MeV
        double S = GaussSource(r,r0);
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if(source_int>1 + 1e-4){
        std::cerr << "Warning: source integral is greater than 1: " << source_int << std::endl;
        sum /= source_int;
    }
    return sum;
}

void CF_pipi_SingleGauss() // take a TH2 with WF value, integrate the source with 3 Gauss and fit them
{   
    double LamParGen= 0.8;
 // lambda flat value
    //double lParFlat=1. -LamParGen; // lambda flat value
    double lParFlat_singleGauss = 0.2;

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; // assign to global variable for use in the fit function

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

    TH1F *hData_qinv_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1");  //table 1= same charge
    TH1F *hSystErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e1");

    TH1F *hData_qinv_MC = (TH1F*)InputDataFile -> Get("Table 2/Hist1D_y1");  //table 2= mixed charge
    TH1F *hSystErrData_MC = (TH1F*)InputDataFile -> Get("Table 2/Hist1D_y1_e2");
    TH1F *hStatErrData_MC = (TH1F*)InputDataFile -> Get("Table 2/Hist1D_y1_e1");

        //put errors on bin contents
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){ 
        double systErr = hSystErrData_SC->GetBinContent(idexBin);
        double statErr = hStatErrData_SC->GetBinContent(idexBin);
        double totalErr = sqrt(systErr*systErr + statErr*statErr);
        hData_qinv_SC->SetBinError(idexBin, totalErr);
    }

    for (int idexBin=1; idexBin<=hData_qinv_MC->GetNbinsX(); idexBin++){ 
        double systErr = hSystErrData_MC->GetBinContent(idexBin);
        double statErr = hStatErrData_MC->GetBinContent(idexBin);
        double totalErr = sqrt(systErr*systErr + statErr*statErr);
        hData_qinv_MC->SetBinError(idexBin, totalErr);
    }

    TH1F *hData_SC = new TH1F("hData","hData",hData_qinv_SC->GetNbinsX(),hData_qinv_SC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_SC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){
       hData_SC->SetBinContent(idexBin,hData_qinv_SC->GetBinContent(idexBin));
       hData_SC->SetBinError(idexBin,hData_qinv_SC->GetBinError(idexBin));
    }
    TGraphErrors *gData_SC = new TGraphErrors(hData_SC);

    TH1F *hData_MC = new TH1F("hData","hData",hData_qinv_MC->GetNbinsX(),hData_qinv_MC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_MC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_MC->GetNbinsX(); idexBin++){
       hData_MC->SetBinContent(idexBin,hData_qinv_MC->GetBinContent(idexBin));
       hData_MC->SetBinError(idexBin,hData_qinv_MC->GetBinError(idexBin));
    }
    TGraphErrors *gData_MC = new TGraphErrors(hData_MC);

    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_SingleFit_SingleGauss.root", "RECREATE");

     TF1* fit_pipi_SC = new TF1(
        "fit_pipi_SC",
        [](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double lambdaFlat = par[1];
            double R0 = par[2]; // effective radius for the same charge pairs

            double CF_pipi  = GetCorrFunc(k,R0,hWF_SC);
            return baseline * ((1. - lambdaFlat) * CF_pipi + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        hData_SC->GetXaxis()->GetXmax(),
        3
    );

    fit_pipi_SC->SetParameters(
        1.0,    // Norm
        lParFlat_singleGauss,   // p
        10.    // r_p (fm)
    );

    fit_pipi_SC->SetParLimits(0, 0.99, 1.01);
    //fit_pipi_SC->FixParameter(1, lParFlat_singleGauss); // fix lambda flat to 0.2
    fit_pipi_SC->SetParLimits(1, 0., 1.); // lambda flat limits
    fit_pipi_SC->SetParLimits(2, 1., 20.); // r_p limits

    std::cout << "Fitting same charge pairs..." << std::endl;
    TFitResultPtr fitResult_SC = gData_SC->Fit(fit_pipi_SC, "MRNS", "", 0., hData_SC->GetXaxis()->GetXmax()); 
    std::cout << "Fit status: " << fitResult_SC->Status() << " (0 = OK)" << std::endl;

    double chi2 = fit_pipi_SC->GetChisquare();
    int    ndf  = fit_pipi_SC->GetNDF();
    std::cout << "Chi2 = " << chi2 << std::endl;
    std::cout << "NDF  = " << ndf  << std::endl;
    std::cout << "Chi2/NDF = " << (ndf > 0 ? chi2/ndf : -1.) << std::endl;

    double norm_SC   = fit_pipi_SC->GetParameter(0);
    double lambdaFlatVal     = fit_pipi_SC->GetParameter(1);
    double R0_val     = fit_pipi_SC->GetParameter(2);

    std::cout << "Norm       = " << norm_SC   << " +/- " << fit_pipi_SC->GetParError(0) << std::endl;
    std::cout << "lambdaFlat = " << lambdaFlatVal << " +/- " << fit_pipi_SC->GetParError(1) << std::endl;
    std::cout << "R0         = " << R0_val    << " +/- " << fit_pipi_SC->GetParError(2) << std::endl;


    TF1* fit_pipi_MC = new TF1(
        "fit_pipi_MC",
        [](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double lambdaFlat = par[1];
            double R0 = par[2]; // effective radius for the mixed charge pairs

            double CF_pipi  = GetCorrFunc(k,R0,hWF_MC);
            return baseline * ((1. - lambdaFlat) * CF_pipi + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        hData_MC->GetXaxis()->GetXmax(),
        3
    );

    fit_pipi_MC->SetParameters(
        1.0,    // Norm
        lParFlat_singleGauss,   // p
        10.     // r_p (fm)
    );

    fit_pipi_MC->SetParLimits(0, 0.99, 1.01);
    fit_pipi_MC->SetParLimits(1, 0., 1.); // lambda flat limits
    //fit_pipi_MC->FixParameter(1, lParFlat_singleGauss); // fix lambda flat to 0.2
    fit_pipi_MC->SetParLimits(2, 1., 20.); // r_p limits

    std::cout << "Fitting mixed charge pairs..." << std::endl;
    TFitResultPtr fitResult_MC = gData_MC->Fit(fit_pipi_MC, "MRNS", "", 0., hData_MC->GetXaxis()->GetXmax()); 
    std::cout << "Fit status: " << fitResult_MC->Status() << " (0 = OK)" << std::endl; 

    double chi2_MC = fit_pipi_MC->GetChisquare();
    int    ndf_MC  = fit_pipi_MC->GetNDF();
    std::cout << "Chi2 = " << chi2_MC << std::endl;
    std::cout << "NDF  = " << ndf_MC  << std::endl;
    std::cout << "Chi2/NDF = " << (ndf_MC > 0 ? chi2_MC/ndf_MC : -1.) << std::endl;

    double norm_MC   = fit_pipi_MC->GetParameter(0);
    double lambdaFlatVal_MC     = fit_pipi_MC->GetParameter(1);
    double R0_val_MC     = fit_pipi_MC->GetParameter(2);

    std::cout << "Norm       = " << norm_MC   << " +/- " << fit_pipi_MC->GetParError(0) << std::endl;
    std::cout << "lambdaFlat = " << lambdaFlatVal_MC << " +/- " << fit_pipi_MC->GetParError(1) << std::endl;
    std::cout << "R0         = " << R0_val_MC    << " +/- " << fit_pipi_MC->GetParError(2) << std::endl;

    TCanvas* c1 = new TCanvas("c1", "c1", 800, 600);
    c1->cd();
    hData_SC->SetMarkerStyle(20);
    hData_SC->SetMarkerSize(1);
    hData_SC->SetMarkerColor(kBlack);
    hData_SC->SetLineColor(kBlack);
    hData_SC->Draw("PE");
    fit_pipi_SC->SetLineColor(kRed);
    fit_pipi_SC->Draw("same");

    TCanvas* c2 = new TCanvas("c2", "c2", 800, 600);
    c2->cd();
    hData_MC->SetMarkerStyle(20);
    hData_MC->SetMarkerSize(1);
    hData_MC->SetMarkerColor(kBlack);
    hData_MC->SetLineColor(kBlack);
    hData_MC->Draw("PE");
    fit_pipi_MC->SetLineColor(kOrange);
    fit_pipi_MC->Draw("same");

    outputFile->cd();
    c1->Write("Fit_SC");
    c2->Write("Fit_MC");
    outputFile->Close();
    std::cout << "Done" << std::endl;

}