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

// ***** Obtaine TF1 without, genuine and compare them************

void CF_pipi_ResonanceTest() // take a TH2 with WF value, integrate the source with 3 Gauss and fit them
{
    double p_val =  0.3679; // fraction of primordial
    double FractionOut = 0.0342; // fraction of pions from resonances out of interaction zone from TermalFIST
    double lParGen=0.8; //(Fract_DCA)^2*(purity)^2 from Run1 Analysis note
    double lParGenCorrected = lParGen*(1-FractionOut)*(1-FractionOut); // correct the lambda parameter for the fraction of pions from resonances out of the interaction zone
    double lParFlat = 1-lParGenCorrected;

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 


    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipi_ResonanceCheck25fm.root", "RECREATE");


    outputFile->cd();
     
    std::cout<<"Lambda flat value: "<<lParFlat<<std::endl;

    TF1* function_pipi_SC = new TF1(
        Form("function_pipi_%d_SC", 0),
        [lParFlat](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double p_val    = par[1];
            double r_p      = par[2];
            double r_r      = par[3];
            double lambdaFlat = par[4];
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs

            double CF_p  = GetCorrFunc(k,r_p,hWF_SC);
            double CF_r  = GetCorrFunc(k,r_r,hWF_SC);
            double CF_pr = GetCorrFunc(k,r_pr,hWF_SC);
            //return baseline * ((1. - LFlatVal) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + LFlatVal); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
            return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        35.,
        5
    );

    TF1* function_pipi_MC = new TF1(
        Form("function_pipi_%d_MC",0),
        [lParFlat](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double p_val    = par[1];
            double r_p      = par[2];
            double r_r      = par[3];
            double lambdaFlat = par[4];
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs

            double CF_p  = GetCorrFunc(k,r_p,hWF_MC);
            double CF_r  = GetCorrFunc(k,r_r,hWF_MC);
            double CF_pr = GetCorrFunc(k,r_pr,hWF_MC);
            //return baseline * ((1. - LFlatVal) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + LFlatVal); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
            return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        35.,
        5
    );

    // DEFINE ALL THE FUNCTION USED IN IF ESLE AS NULL PTR
    TF1* fPrim_MC = nullptr;
    TF1* fPrim_MC_noWeight = nullptr;
    TF1* fMix_MC = nullptr;
    TF1* fMix_MC_noWeight = nullptr;
    TF1* fRes_MC = nullptr;
    TF1* fRes_MC_noWeight = nullptr;
    TF1* fFlat_MC = nullptr;

    TF1* fSp_MC = nullptr; // source
    TF1* fSp_MC_noWeight = nullptr;
    TF1* fSpr_MC = nullptr;
    TF1* fSpr_MC_noWeight = nullptr;
    TF1* fSr_MC = nullptr;
    TF1* fSr_MC_noWeight = nullptr;
    TF1* TotalSource_MC = nullptr;

    TF1* fPrim_SC = nullptr;
    TF1* fPrim_SC_noWeight = nullptr;
    TF1* fMix_SC = nullptr;
    TF1* fMix_SC_noWeight = nullptr;
    TF1* fRes_SC = nullptr;
    TF1* fRes_SC_noWeight = nullptr;
    TF1* fFlat_SC = nullptr;
    TF1* fSp_SC = nullptr;
    TF1* fSr_SC = nullptr;
    TF1* fSpr_SC = nullptr;
    TF1* TotalSource_SC = nullptr;
    TF1* TotalSource_SC_noWeight = nullptr;
    // define all parameters as 0.
    double norm_SC = 0., p_SC = 0., rp_SC = 0., rr_SC = 0., rpr_SC = 0.;
    double norm_MC = 0., p_MC = 0., rp_MC = 0., rr_MC = 0., rpr_MC = 0.;
    double lambdaParSC = 0., lambdaParMC = 0.;


    // ******** combined fit for both same charge and mixed charge with shared parameters ********
    
    double results[6] = {
    1.0,        // Norm_MC
    1.0,        // Norm_SC
    p_val,      // p_val = 0.3679
    6.224,      // r_p
    14.53,      // r_r
    lParFlat    // lambda
    };

    std::cout <<"Norm_MC = " << results[0] << std::endl;
    std::cout <<"Norm_SC = " << results[1] << std::endl;
    std::cout <<"p_val = " << results[2] << std::endl;
    std::cout <<"r_p = " << results[3] << std::endl;
    std::cout <<"r_r = " << results[4] << std::endl;
    std::cout << "r_pr = " << sqrt((results[3]*results[3] + results[4]*results[4])/2.) << std::endl;
    std::cout <<"lambda = " << results[5] << std::endl;


    function_pipi_MC->SetParameters(results[0], results[2], results[3], results[4], results[5]);
    function_pipi_SC->SetParameters(results[1], results[2], results[3], results[4], results[5]);

    fPrim_MC = new TF1(
        Form("MC_fPrim_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                results[2]*results[2]*
                GetCorrFunc(k,results[3],hWF_MC);
        },
        0.,
        35.,
        0
    );

    fPrim_MC_noWeight = new TF1(
        Form("MC_fPrim_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                GetCorrFunc(k,results[3],hWF_MC);
        },
        0.,
        35.,
        0
    );
    
    fMix_MC = new TF1(
        Form("MC_fMix_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                2.*results[2]*(1.-results[2])*
                GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_MC);
        },
        0.,
        35.,
        0
    );

    fMix_MC_noWeight = new TF1(
        Form("MC_fMix_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_MC);
        },
        0.,
        35.,
        0
    );

    fRes_MC = new TF1(
        Form("MC_fRes_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                (1.-results[2])*(1.-results[2])*
                GetCorrFunc(k,results[4],hWF_MC);
        },
        0.,
        35.,
        0
    );

    fRes_MC_noWeight = new TF1(
        Form("MC_fRes_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[0]*(1.-results[5])*
                GetCorrFunc(k,results[4],hWF_MC);
        },
        0.,
        35.,
        0
    );

    fFlat_MC = new TF1(
        Form("MC_fFlat_%d",0),
        Form("%f",results[0]*results[5]),
        0.,
        35.
    );

    fPrim_SC = new TF1(
        Form("SC_fPrim_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                results[2]*results[2]*
                GetCorrFunc(k,results[3],hWF_SC);
        },
        0.,
        35.,
        0
    );

    fPrim_SC_noWeight = new TF1(
        Form("SC_fPrim_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                GetCorrFunc(k,results[3],hWF_SC);
        },
        0.,
        35.,
        0
    );

    fMix_SC = new TF1(
        Form("SC_fMix_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                2.*results[2]*(1.-results[2])*
                GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_SC);
        },
        0.,
        35.,
        0
    );

    fMix_SC_noWeight = new TF1(
        Form("SC_fMix_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_SC);
        },
        0.,
        35.,
        0
    );

    fRes_SC = new TF1(
        Form("SC_fRes_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                (1.-results[2])*(1.-results[2])*
                GetCorrFunc(k,results[4],hWF_SC);
        },
        0.,
        35.,
        0
    );

    fRes_SC_noWeight = new TF1(
        Form("SC_fRes_%d",0),
        [=](double* x, double*)
        {
            double k = x[0];
            return results[1]*(1.-results[5])*
                GetCorrFunc(k,results[4],hWF_SC);
        },
        0.,
        35.,
        0
    );

    fFlat_SC = new TF1(
        Form("SC_fFlat_%d",0),
        Form("%f",results[1]*results[5]),
        0.,
        35.
    );

    fSp_MC = new TF1(
        Form("MC_fSp_%d",0),
        [=](double* x, double*)
        {
            return results[2]*results[2]*GaussSource(x[0],results[3]);
        },
        0.,100.,
        0
    );

    fSp_MC_noWeight = new TF1(
        Form("MC_fSp_%d",0),
        [=](double* x, double*)
        {
            return GaussSource(x[0],results[3]);
        },
        0.,100.,
        0
    );

    fSpr_MC = new TF1(
        Form("MC_fSpr_%d",0),
        [=](double* x, double*)
        {
            return 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
        },
        0.,100.,
        0
    );

    fSpr_MC_noWeight = new TF1(
        Form("MC_fSpr_%d",0),
        [=](double* x, double*)
        {
            return GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
        },
        0.,100.,
        0
    );

    fSr_MC = new TF1(
        Form("MC_fSr_%d",0),
        [=](double* x, double*)
        {
            return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]);
        },
        0.,100.,
        0
    );

    fSr_MC_noWeight = new TF1(
        Form("MC_fSr_%d",0),
        [=](double* x, double*)
        {
            return GaussSource(x[0],results[4]);
        },
        0.,100.,
        0
    );


    fSpr_SC = new TF1(
        Form("SC_fSpr_%d",0),
        [=](double* x, double*)
        {
            return 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
        },
        0.,100.,
        0
    );

    fSr_SC = new TF1(
        Form("SC_fSr_%d",0),
        [=](double* x, double*)
        {
            return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]);
        },
        0.,100.,
        0
    );

    TotalSource_MC = new TF1(
        Form("MC_TotalSource_%d",0),
        [=](double* x, double*)
        {
            return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]) + 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.)) + results[2]*results[2]*GaussSource(x[0],results[3]);
        },
        0.,100.,
        0
    );

    
    SetTF1info(function_pipi_SC, kRed, 20, 1.0, "Fit with CF SC", "r (fm)", "S(r)", 1,1000);
    function_pipi_SC->Write();
    
    SetTF1info(function_pipi_MC, kOrange, 20, 1.0, "Fit with CF MC", "r (fm)", "S(r)", 1,1000);
    function_pipi_MC->Write();

    SetTF1info(TotalSource_MC, kOrange +7, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1,1000);
    TotalSource_MC->Write();

    std::cout<<"All repetitions completed. Saving output file..."<<std::endl;
    outputFile->Close();
}