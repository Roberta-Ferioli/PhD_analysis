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




void SixGaussAttempFit() // take a TH2 with WF value, integrate the source with 3 Gauss and fit them
{
    bool CombinedFit = true; // if true use same parameters for both, if false fit with indipendent parameters
    const double purityDCA = 0.84*0.93;   // purity x fracDCA
    const double fracLL   = 0.03047;      // 50 fm cutfracResCut
    const double p_val = 0.363416;
    const double q_val = 0.56071;
    const double t_val = 1 - p_val - q_val; //=0.078063
    double lambdaFlat = 1.- purityDCA*(1-fracLL)*(1-fracLL); // 0.0254

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 



    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

    TFile *InputTerminatorSourceFile = new TFile("/home/feriorob/data/CoulombStudies/Source_terminator.root","read");

    TH1F *hData_qinv_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1");  //table 1= same charge AAAA
    TH1F *hSystErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e1");

    TH1F *hData_qinv_MC = (TH1F*)InputDataFile -> Get("Table 2/Hist1D_y1");  // table 2 = opposite charge AAAA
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

    TGraph *gTerminatorSource = (TGraph*)InputTerminatorSourceFile -> Get("graph");
    TH1F *hTerminatorSource = GraphToHist(gTerminatorSource, "hTerminatorSource");
    NormalizeHist(hTerminatorSource, hTerminatorSource->GetXaxis()->GetXmin(), hTerminatorSource->GetXaxis()->GetXmax());
    std::cout<<"Terminator source integral: "<<hTerminatorSource->Integral("width")<<std::endl;


    // Convert the qinv histograms to k* histograms (k* = qinv/2) and from GeV to MeV for consinstency with the WF histograms
    TH1F *hData_SC = new TH1F("hData","hData",hData_qinv_SC->GetNbinsX(),hData_qinv_SC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_SC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){
       hData_SC->SetBinContent(idexBin,hData_qinv_SC->GetBinContent(idexBin));
       hData_SC->SetBinError(idexBin,hData_qinv_SC->GetBinError(idexBin));
    }
    TGraphErrors *gData_SC = new TGraphErrors(hData_SC);
    std::cout<<"data error poit 0: x, y "<<gData_SC->GetErrorX(0)<<", "<<gData_SC->GetErrorY(0)<<std::endl;

    TH1F *hData_MC = new TH1F("hData","hData",hData_qinv_MC->GetNbinsX(),hData_qinv_MC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_MC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_MC->GetNbinsX(); idexBin++){
       hData_MC->SetBinContent(idexBin,hData_qinv_MC->GetBinContent(idexBin));
       hData_MC->SetBinError(idexBin,hData_qinv_MC->GetBinError(idexBin));
    }
    TGraphErrors *gData_MC = new TGraphErrors(hData_MC);
    std::cout<<"data error poit 0: x, y "<<gData_MC->GetErrorX(0)<<", "<<gData_MC->GetErrorY(0)<<std::endl;
    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/New_CF_pipi_CombinedFit_SixGauss2.root", "RECREATE");



    outputFile->cd();
    



    TF1* fit_pipi_SC = new TF1(
        Form("fit_pipi_%d_SC",1),
        [](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double p_value    = par[1];
            double q_value  = par[2];
            double t_value  = par[3];
            double r_p      = par[4];
            //double delta_r = par[5];
            //double delta_o = par[6];
            double r_r = par[5];
            double r_o = par[6];
            double lambdaFlat = par[7];

            //double r_r = r_p + delta_r;
            //double r_o = r_p + delta_o + delta_r;
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs
            double r_po = sqrt((r_p*r_p + r_o*r_o)/2.); // effective radius for the mixed pairs
            double r_ro = sqrt((r_r*r_r + r_o*r_o)/2.); // effective radius for the mixed pairs

            double CF_p  = GetCorrFunc(k,r_p,hWF_SC);
            double CF_r  = GetCorrFunc(k,r_r,hWF_SC);
            double CF_o  = GetCorrFunc(k,r_o,hWF_SC);
            double CF_pr = GetCorrFunc(k,r_pr,hWF_SC);
            double CF_po = GetCorrFunc(k,r_po,hWF_SC);
            double CF_ro = GetCorrFunc(k,r_ro,hWF_SC);

            double CF_pureTerms = p_value * p_value * CF_p + 
                                    q_value * q_value * CF_r + 
                                    t_value * t_value * CF_o;

            double CF_mixedTerms = 2.*p_value * q_value * CF_pr + 
                                    2.*p_value * t_value * CF_po + 
                                    2.*q_value * t_value * CF_ro;
            
            return baseline * ((1. - lambdaFlat) * ( CF_pureTerms + CF_mixedTerms ) + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        hData_SC->GetXaxis()->GetXmax(),
        8
    );

    TF1* fit_pipi_MC = new TF1(
        Form("fit_pipi_%d_MC",1),
        [](double* x, double* par)
        {
            double k = x[0]; 
            double baseline = par[0];
            double p_value    = par[1];
            double q_value  = par[2];
            double t_value  = par[3];
            double r_p      = par[4];
            //double delta_r = par[5];
            //double delta_o = par[6];
            double r_r = par[5];
            double r_o = par[6];
            double lambdaFlat = par[7];

            //double r_r = r_p + delta_r;
            //double r_o = r_p + delta_o +delta_r;
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs
            double r_po = sqrt((r_p*r_p + r_o*r_o)/2.); // effective radius for the mixed pairs
            double r_ro = sqrt((r_r*r_r + r_o*r_o)/2.); // effective radius for the mixed pairs

            double CF_p  = GetCorrFunc(k,r_p,hWF_MC);
            double CF_r  = GetCorrFunc(k,r_r,hWF_MC);
            double CF_o  = GetCorrFunc(k,r_o,hWF_MC);
            double CF_pr = GetCorrFunc(k,r_pr,hWF_MC);
            double CF_po = GetCorrFunc(k,r_po,hWF_MC);
            double CF_ro = GetCorrFunc(k,r_ro,hWF_MC);

            double CF_pureTerms = p_value * p_value * CF_p + 
                                    q_value * q_value * CF_r + 
                                    t_value * t_value * CF_o;

            double CF_mixedTerms = 2.*p_value * q_value * CF_pr + 
                                    2.*p_value * t_value * CF_po + 
                                    2.*q_value * t_value * CF_ro;
            
            return baseline * ((1. - lambdaFlat) * ( CF_pureTerms + CF_mixedTerms ) + lambdaFlat); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
        },
        0.,
        hData_MC->GetXaxis()->GetXmax(),
        8
    );

    // DEFINE ALL THE FUNCTION USED IN IF ESLE AS NULL PTR
    TF1* fPrim_MC_noWeight = nullptr;
    TF1* fRes_MC_noWeight = nullptr;
    TF1* fOmega_MC_noWeight = nullptr;
    TF1* fPrimRes_MC_noWeight = nullptr;
    TF1* fPrimOmega_MC_noWeight = nullptr;
    TF1* fResOmega_MC_noWeight = nullptr;
    
    TF1* fSp_noWeight = nullptr;
    TF1* fSr_noWeight = nullptr;
    TF1* fSo_noWeight = nullptr;
    TF1* fSpr_noWeight = nullptr;
    TF1* fSpo_noWeight = nullptr;
    TF1* fSro_noWeight = nullptr;
    TF1* fTotalSource_noWeight = nullptr;

    TF1* fPrim_SC_noWeight = nullptr;
    TF1* fRes_SC_noWeight = nullptr;
    TF1* fOmega_SC_noWeight = nullptr;
    TF1* fPrimRes_SC_noWeight = nullptr;
    TF1* fPrimOmega_SC_noWeight = nullptr;
    TF1* fResOmega_SC_noWeight = nullptr;
    


    // ******** combined fit for both same charge and mixed charge with shared parameters ********
    
    struct GlobalChi2 {

        TH1F* hMC;
        TH1F* hSC;
        TF1* fMC;
        TF1* fSC;

        GlobalChi2(
            TH1F* hMC_,
            TH1F* hSC_,
            TF1* fMC_,
            TF1* fSC_)
            :
            hMC(hMC_),
            hSC(hSC_),
            fMC(fMC_),
            fSC(fSC_)
        {}

        double operator()(const double* P)
        {
            double chi2 = 0.;
            /*  baseline = par[0];
            p_value    = par[1];
            q_value  = par[2];
            t_value  = par[3];
            r_p      = par[4];
            delta_r = par[5];
            delta_o = par[6];
            lambdaFlat = par[7];*/

            double parsMC[8] = {
                P[0], // baseline MC
                P[2], // p_val
                P[3], // q_val
                P[4],  // t_val
                P[5],  // r_p
                P[6],  // delta_r
                P[7],  // delta_o
                P[8]   // lambdaFlat
            };

            double parsSC[8] = {
                P[1], // baseline SC
                P[2], // p_val
                P[3], // q_val
                P[4],  // t_val
                P[5],  // r_p
                P[6],  // delta_r
                P[7],  // delta_o
                P[8]   // lambdaFlat
            };

            // individual chi2
            for(int ib=1; ib<=hMC->GetNbinsX(); ib++)
            {
                double err=hMC->GetBinError(ib);
                if(err<=0)
                    continue;
                double x=hMC->GetBinCenter(ib);
                double y=hMC->GetBinContent(ib);
                double model=fMC->EvalPar(&x,parsMC);
                chi2 += pow((y-model)/err,2);
            }

            for(int ib=1; ib<=hSC->GetNbinsX(); ib++)
            {
                double err=hSC->GetBinError(ib);
                if(err<=0)
                    continue;
                double x=hSC->GetBinCenter(ib);
                double y=hSC->GetBinContent(ib);
                double model=fSC->EvalPar(&x,parsSC);
                chi2 += pow((y-model)/err,2);
            }
            return chi2;
        }
    };

    GlobalChi2 combinedChi2(
        hData_MC,
        hData_SC,
        fit_pipi_MC,
        fit_pipi_SC
    );

    ROOT::Math::Functor fcn(combinedChi2,9);

    auto minim =ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad");
    minim->SetFunction(fcn);

    minim->SetVariable(
        0,
        "Norm_MC",
        1.,
        0.001
    );

    minim->SetVariable(
        1,
        "Norm_SC",
        1.,
        0.001
    );

    minim->SetVariable(
        2,
        "p_val",
        p_val,
        0.001
    );

    minim->SetVariable(
        3,
        "q_val",
        q_val,
        0.01
    );

    minim->SetVariable(
        4,
        "t_val",
        t_val,
        0.01
    );

    minim->SetVariable(
        5,
        "r_p",
        6.5,
        0.001
    );

    minim->SetVariable(
        6,
        "delta_r",
        13.0,
        0.01
    );

    minim->SetVariable(
        7,
        "delta_o",
        15.0,
        0.01
    );

        minim->SetVariable(
        8,
        "lambdaFlat",
        lambdaFlat,
        0.01
    );

    minim->SetVariableLimits(0, 0.99, 1.01); // Norm_MC
    minim->SetVariableLimits(1, 0.99, 1.01); // Norm_SC
    minim->FixVariable(2); // Fix p_val
    minim->FixVariable(3); // Fix q_val
    minim->FixVariable(4); // Fix t_val
    minim->SetVariableLimits(5, 0.1, 10.); // r_p
    minim->SetVariableLimits(6, 0.1, 15.); // delta_r
    minim->SetVariableLimits(7, 0.1, 30.); // delta_o
    minim->FixVariable(8); // Fix lambdaFlat

    minim->Minimize();
    // **** checks ******
    double okminim = minim->Minimize();
    std::cout << "Minimization status: " << okminim << ", status code: " << minim->Status() << std::endl;
    const double* results = minim->X();

    const double* errors = minim->Errors();
    for (int i = 0; i < 9; ++i) std::cout << minim->VariableName(i) << " = " << results[i] << " +/- " << errors[i] << std::endl;

    double chi2 = minim->MinValue();
    std::cout << "Chi2 = " << chi2 << std::endl;
    int nFreePars = 4; // number of free parameters in the combined fit
    int ndf = hData_MC->GetNbinsX() + hData_SC->GetNbinsX() -nFreePars; // sum of the degrees of freedom from both histograms
    std::cout << "NDF = " << ndf << std::endl;
    std::cout <<"Norm_MC = " << results[0] << std::endl;
    std::cout <<"Norm_SC = " << results[1] << std::endl;
    std::cout<<"p_val = " << results[2] << std::endl;
    std::cout<<"q_val = " << results[3] << std::endl;
    std::cout<<"t_val = " << results[4] << std::endl;
    std::cout<<"r_p = " << results[5] << std::endl;
    //std::cout<<"delta_r = " << results[6] << std::endl;
    //std::cout<<"Rr = " << results[5] + results[6] << std::endl;
    std::cout<<"Rr = " << results[6] << std::endl;
    //std::cout<<"delta_o = " << results[7] << std::endl;
    //std::cout<<"Ro = " << results[5] + results[7]+ results[6] << std::endl;
    std::cout<<"Ro = " << results[7] << std::endl;
    std::cout<<"lambdaFlat = " << results[8] << std::endl;


    for (int i = 0; i < 9; ++i) { //covariance matrix
        for (int j = i+1; j < 9; ++j) {
        double corr = minim->Correlation(i, j);
        std::cout << minim->VariableName(i) << " vs " << minim->VariableName(j)<< " : " << corr << std::endl;
        }
    }


        fit_pipi_MC->SetParameters(results[0], results[2], results[3], results[4], results[5], results[6], results[7], results[8]);
        fit_pipi_SC->SetParameters(results[1], results[2], results[3], results[4], results[5], results[6], results[7], results[8]);


        fPrim_MC_noWeight = new TF1(
            Form("MC_fPrim_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                return GetCorrFunc(k,results[5],hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );
        

        fRes_MC_noWeight = new TF1(
            Form("MC_fRes_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                return GetCorrFunc(k,results[6]+results[5],hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );
    

        fOmega_MC_noWeight = new TF1(
            Form("MC_fOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,results[7]+results[5]+results[6],hWF_MC);
                return GetCorrFunc(k,results[7],hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );

        fPrimRes_MC_noWeight = new TF1(
            Form("MC_fPrimRes_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[6]+results[5])*(results[6]+results[5]))/2.),hWF_MC);
                return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[6])*(results[6]))/2.),hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );

        fPrimOmega_MC_noWeight = new TF1(
            Form("MC_fPrimOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.),hWF_MC);
                return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[7])*(results[7]))/2.),hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );

        fResOmega_MC_noWeight = new TF1(
            Form("MC_fResOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt(((results[6]+results[5])*(results[6]+results[5]) + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.),hWF_MC);
                return GetCorrFunc(k,sqrt(((results[6])*(results[6]) + (results[7])*(results[7]))/2.),hWF_MC);
            },
            0.,
            hData_MC->GetXaxis()->GetXmax(),
            0
        );


        fPrim_SC_noWeight = new TF1(
            Form("SC_fPrim_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                return GetCorrFunc(k,results[5],hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );

        fRes_SC_noWeight = new TF1(
            Form("SC_fRes_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,results[6]+results[5],hWF_SC);
                return GetCorrFunc(k,results[6],hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );

        fOmega_SC_noWeight = new TF1(
            Form("SC_fOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,results[7]+results[5]+results[6],hWF_SC);
                return GetCorrFunc(k,results[7],hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );

        fPrimRes_SC_noWeight = new TF1(
            Form("SC_fPrimRes_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[6]+results[5])*(results[6]+results[5]))/2.),hWF_SC);
                return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[6])*(results[6]))/2.),hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );

        fPrimOmega_SC_noWeight = new TF1(
            Form("SC_fPrimOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.),hWF_SC);
                return GetCorrFunc(k,sqrt((results[5]*results[5] + (results[7])*(results[7]))/2.),hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );

        fResOmega_SC_noWeight = new TF1(
            Form("SC_fResOmega_%d",1),
            [=](double* x, double*)
            {
                double k = x[0];
                //return GetCorrFunc(k,sqrt(((results[6]+results[5])*(results[6]+results[5]) + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.),hWF_SC);
                return GetCorrFunc(k,sqrt(((results[6])*(results[6]) + (results[7])*(results[7]))/2.),hWF_SC);
            },
            0.,
            hData_SC->GetXaxis()->GetXmax(),
            0
        );


        fSp_noWeight = new TF1(
            Form("fSp_%d",1),
            [=](double* x, double*)
            {
                return GaussSource(x[0],results[5]);
            },
            0.,140.,
            0
        );



        fSpr_noWeight = new TF1(
            Form("fSpr_%d",1),
            [=](double* x, double*)
            {
                //return GaussSource(x[0],sqrt((results[5]*results[5] + (results[6]+results[5])*(results[6]+results[5]))/2.));
                return GaussSource(x[0],sqrt((results[5]*results[5] + (results[6])*(results[6]))/2.));
            },
            0.,140.,
            0
        );


        fSr_noWeight = new TF1(
            Form("fSr_%d",1),
            [=](double* x, double*)
            {
                //return GaussSource(x[0],results[6]+results[5]);
                return GaussSource(x[0],results[6]);
            },
            0.,140.,
            0
        );

        fSpo_noWeight = new TF1(
            Form("fSpo_%d",1),
            [=](double* x, double*)
            {
                //return GaussSource(x[0],sqrt((results[5]*results[5] + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.));
                return GaussSource(x[0],sqrt((results[5]*results[5] + (results[7])*(results[7]))/2.));
            },
            0.,140.,
            0
        );

        fSo_noWeight = new TF1(
            Form("fSo_%d",1),
            [=](double* x, double*)
            {
                //return GaussSource(x[0],results[7]+results[6]+results[5]);
                return GaussSource(x[0],results[7]);
            },
            0.,140.,
            0
        );

        fSro_noWeight = new TF1(
            Form("fSro_%d",1),
            [=](double* x, double*)
            {
                //return GaussSource(x[0],sqrt(((results[6]+results[5])*(results[6]+results[5]) + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.));
                return GaussSource(x[0],sqrt(((results[6])*(results[6]) + (results[7])*(results[7]))/2.));
            },
            0.,140.,
            0
        );




        fTotalSource_noWeight = new TF1(
            Form("fTotalSource_%d",1),
            [=](double* x, double*)
            {
                /*return p_val*p_val*GaussSource(x[0],results[5]) + 
                       q_val*q_val*GaussSource(x[0],results[6]+results[5]) + 
                       t_val*t_val*GaussSource(x[0],results[7]+results[6]+results[5]) + 
                       2.*p_val*q_val*GaussSource(x[0],sqrt((results[5]*results[5] + (results[6]+results[5])*(results[6]+results[5]))/2.)) + 
                       2.*p_val*t_val*GaussSource(x[0],sqrt((results[5]*results[5] + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.)) + 
                       2.*q_val*t_val*GaussSource(x[0],sqrt(((results[6]+results[5])*(results[6]+results[5]) + (results[7]+results[6]+results[5])*(results[7]+results[6]+results[5]))/2.));*/
                       return p_val*p_val*GaussSource(x[0],results[5]) +
                       q_val*q_val*GaussSource(x[0],results[6]) +
                       t_val*t_val*GaussSource(x[0],results[7]) +
                       2.*p_val*q_val*GaussSource(x[0],sqrt((results[5]*results[5] + (results[6])*(results[6]))/2.)) +
                       2.*p_val*t_val*GaussSource(x[0],sqrt((results[5]*results[5] + (results[7])*(results[7]))/2.)) +
                       2.*q_val*t_val*GaussSource(x[0],sqrt(((results[6])*(results[6]) + (results[7])*(results[7]))/2.));
            },
            0.,140.,
            0
        );

    std::vector<int> colors = {kRed, kAzure+1, kOrange, kGreen+2, kMagenta,kBlue+1,kOrange+7};
    TCanvas *cFitData = new TCanvas(Form("cFitData_%d", 1),Form("cFitData_%d", 1),800, 600);
    cFitData->Divide(2,1);
    cFitData->cd(1);
    gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    SetHistInfo(hData_SC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "k* (MeV/c)", "C(k*)", 1);
    hData_SC->Draw("E same");
    
    SetTF1info(fit_pipi_SC, colors[0], 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1);
    fit_pipi_SC->Draw("L same");
    SetTF1info(fPrim_SC_noWeight, colors[1], 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2);
    fPrim_SC_noWeight->Draw("L same");
    SetTF1info(fRes_SC_noWeight, colors[2], 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 2);
    fRes_SC_noWeight->Draw("L same");
    SetTF1info(fOmega_SC_noWeight, colors[3], 20, 1.0, "Omega-Omega", "r (fm)", "S(r)", 2);
    fOmega_SC_noWeight->Draw("L same");
    SetTF1info(fPrimRes_SC_noWeight, colors[4], 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 2);
    fPrimRes_SC_noWeight->Draw("L same");
    SetTF1info(fPrimOmega_SC_noWeight, colors[5], 20, 1.0, "Primary-Omega", "r (fm)", "S(r)", 2);
    fPrimOmega_SC_noWeight->Draw("L same");
    SetTF1info(fResOmega_SC_noWeight, colors[6], 20, 1.0, "Resonance-Omega", "r (fm)", "S(r)", 2);
    fResOmega_SC_noWeight->Draw("L same");

    
    
    double baseline_value = fit_pipi_SC->GetParameter(0);
    TLine *line_SC = new TLine(0., baseline_value, hData_SC->GetXaxis()->GetXmax(), baseline_value);
    line_SC->SetLineColor(kGray);
    line_SC->SetLineStyle(2);
    line_SC->Draw("Same");

    TLegend *legend_SC = new TLegend(0.6, 0.7, 0.9, 0.9); 
    legend_SC->AddEntry(hData_SC, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "lep"); //same charge
    legend_SC->AddEntry(fit_pipi_SC, "Fit with CF", "l");
    legend_SC->AddEntry(fPrim_SC_noWeight, "Primary-Primary", "l");
    legend_SC->AddEntry(fRes_SC_noWeight, "Resonance-Resonance", "l");
    legend_SC->AddEntry(fOmega_SC_noWeight, "Omega-Omega", "l");
    legend_SC->AddEntry(fPrimRes_SC_noWeight, "Primary-Resonance", "l");
    legend_SC->AddEntry(fPrimOmega_SC_noWeight, "Primary-Omega", "l");
    legend_SC->AddEntry(fResOmega_SC_noWeight, "Resonance-Omega", "l");
    legend_SC->AddEntry(line_SC, "Baseline", "l");
    legend_SC->SetBorderSize(0);
    legend_SC->Draw();
    
    cFitData->cd(2);
    gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; k* (MeV/c); C(k*)");
    
    SetHistInfo(hData_MC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "k* (MeV/c)", "C(k*)", 1);
    hData_MC->Draw("E same");
    SetTF1info(fit_pipi_MC, colors[0], 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1);
    fit_pipi_MC->Draw("L same");
    SetTF1info(fPrim_MC_noWeight, colors[1], 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2);
    fPrim_MC_noWeight->Draw("L same");
    SetTF1info(fRes_MC_noWeight, colors[2], 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 2);
    fRes_MC_noWeight->Draw("L same");
    SetTF1info(fOmega_MC_noWeight, colors[3], 20, 1.0, "Omega-Omega", "r (fm)", "S(r)", 2);
    fOmega_MC_noWeight->Draw("L same");
    SetTF1info(fPrimRes_MC_noWeight, colors[4], 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 2);
    fPrimRes_MC_noWeight->Draw("L same");
    SetTF1info(fPrimOmega_MC_noWeight, colors[5], 20, 1.0, "Primary-Omega", "r (fm)", "S(r)", 2);
    fPrimOmega_MC_noWeight->Draw("L same");
    SetTF1info(fResOmega_MC_noWeight, colors[6], 20, 1.0, "Resonance-Omega", "r (fm)", "S(r)", 2);
    fResOmega_MC_noWeight->Draw("L same");

    double baseline_value_MC = fit_pipi_MC->GetParameter(0);
    TLine *line_MC = new TLine(0., baseline_value_MC, hData_MC->GetXaxis()->GetXmax(), baseline_value_MC);
    line_MC->SetLineColor(kGray);
    line_MC->SetLineStyle(2);
    line_MC->Draw("Same");

    TLegend *legend_MC = new TLegend(0.6, 0.7, 0.9, 0.9);
    legend_MC->AddEntry(hData_MC, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "lep"); //different charge
    legend_MC->AddEntry(fit_pipi_MC, "Fit with CF", "l");
    legend_MC->AddEntry(fPrim_MC_noWeight, "Primary-Primary", "l");
    legend_MC->AddEntry(fRes_MC_noWeight, "Resonance-Resonance", "l");
    legend_MC->AddEntry(fOmega_MC_noWeight, "Omega-Omega", "l");
    legend_MC->AddEntry(fPrimRes_MC_noWeight, "Primary-Resonance", "l");
    legend_MC->AddEntry(fPrimOmega_MC_noWeight, "Primary-Omega", "l");
    legend_MC->AddEntry(fResOmega_MC_noWeight, "Resonance-Omega", "l");
    legend_MC->AddEntry(line_MC, "Baseline", "l");
    legend_MC->SetBorderSize(0);
    legend_MC->Draw();

    cFitData->Write();


    TCanvas *cCanvasSource = new TCanvas(Form("cCanvasSource",1 ),Form("cCanvasSource", 1),800, 600);
    cCanvasSource->cd();
    cCanvasSource->DrawFrame(0., 0., 140., 0.25, "Source functions for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; r (fm); S(r)");
    SetTF1info(fTotalSource_noWeight, colors[0], 20, 1.0, "Total Source", "r (fm)", "S(r)", 1);
    fTotalSource_noWeight->Draw("L same");
    SetTF1info(fSp_noWeight, colors[1], 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2);   
    fSp_noWeight->Draw("L same");
    SetTF1info(fSr_noWeight, colors[2], 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 2);
    fSr_noWeight->Draw("L same");
    SetTF1info(fSo_noWeight, colors[3], 20, 1.0, "Omega-Omega", "r (fm)", "S(r)", 2);
    fSo_noWeight->Draw("L same");
    SetTF1info(fSpr_noWeight, colors[4], 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 2);
    fSpr_noWeight->Draw("L same");
    SetTF1info(fSpo_noWeight, colors[5], 20, 1.0, "Primary-Omega", "r (fm)", "S(r)", 2);
    fSpo_noWeight->Draw("L same");
    SetTF1info(fSro_noWeight, colors[6], 20, 1.0, "Resonance-Omega", "r (fm)", "S(r)", 2);
    fSro_noWeight->Draw("L same");

    TLegend *legendSource = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendSource->AddEntry(fTotalSource_noWeight, "Total Source", "l");
    legendSource->AddEntry(fSp_noWeight, "Primary-Primary", "l");
    legendSource->AddEntry(fSr_noWeight, "Resonance-Resonance", "l");
    legendSource->AddEntry(fSo_noWeight, "Omega-Omega", "l");
    legendSource->AddEntry(fSpr_noWeight, "Primary-Resonance", "l");
    legendSource->AddEntry(fSpo_noWeight, "Primary-Omega", "l");
    legendSource->AddEntry(fSro_noWeight, "Resonance-Omega", "l");
    legendSource->SetBorderSize(0);
    legendSource->Draw();
    cCanvasSource->Write();

    TCanvas *cSourceComaprison = new TCanvas(Form("cSourceComparison_%d", 1),Form("cSourceComparison_%d", 1),800, 600);
    cSourceComaprison->cd();
    cSourceComaprison->DrawFrame(0., 0., 140., 0.25, "Source functions comparison; r (fm); S(r)");
    SetHistInfo(hTerminatorSource, kTeal+1, 20, 1.0, "Terminator Source", "r (fm)", "S(r)", 1);

    hTerminatorSource->Draw("L same");

    TH1F* totalMCsourceHist = TF1ToHist(fTotalSource_noWeight, hTerminatorSource, "totalMCsourceHist");
    NormalizeHist(totalMCsourceHist,totalMCsourceHist->GetXaxis()->GetXmin(),totalMCsourceHist->GetXaxis()->GetXmax());
    SetHistInfo(totalMCsourceHist, kOrange +7, 20, 1.0, "Total MC Source", "r (fm)", "S(r)", 1);
    totalMCsourceHist->Draw("L same");

    TLegend *legendSourceComparison = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendSourceComparison->AddEntry(hTerminatorSource, "Terminator Source", "l");
    legendSourceComparison->AddEntry(totalMCsourceHist, "Total Source from fit", "l");
    legendSourceComparison->SetBorderSize(0);
    legendSourceComparison->Draw();
    cSourceComaprison->Write();

        
    //hChi2Map->Write();
    std::cout<<"All repetitions completed. Saving output file..."<<std::endl;
    outputFile->Close();
}