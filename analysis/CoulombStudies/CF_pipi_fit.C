R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path

#include "/home/feriorob/DLM/install/include/CATS.h"
#include "/home/feriorob/DLM/install/include/DLM_Histo.h"
#include "/home/feriorob/DLM/install/include/DLM_Ck.h"
#include "/home/feriorob/DLM/install/include/DLM_CkDecomposition.h"
#include "/home/feriorob/DLM/install/include/DLM_CkDecomp.h"
#include "/home/feriorob/DLM/install/include/DLM_CkModels.h"
#include "/home/feriorob/DLM/install/include/DLM_Fitters.h"
#include "/home/feriorob/DLM/install/include/DLM_Potentials.h"
#include "/home/feriorob/DLM/install/include/DLM_Source.h"
#include "/home/feriorob/DLM/install/include/DLM_RootFit.h"
#include "/home/feriorob/DLM/install/include/DLM_ResponseMatrix.h"
#include "/home/feriorob/DLM/install/include/DLM_RootWrapper.h"
#include "/home/feriorob/DLM/install/include/CommonAnaFunctions.h"

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"
#include "/home/feriorob/PhD_analysis/analysis/utils_physics.cpp"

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



void CF_pipi_fit() // take a TH2 with WF value, integrate the source with 3 Gauss and fit them
{
    bool CombinedFit = true; // if true use same parameters for both, if false fit with indipendent parameters
    double frac_res_higher5fm = 0.12; // fraction of pions from resonances with c*tau > 5 fm, from MC
    //double lParGen = LambdaParameters_pipi::LambdaPar_pipi_Gen*(1-frac_res_higher5fm)*(1-frac_res_higher5fm);
    double lParGen=0.8;
    double lParFlat = 1-lParGen;

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

    TFile *InputTerminatorSourceFile = new TFile("/home/feriorob/data/CoulombStudies/Source_terminator.root","read");

    TH1F *hData_qinv_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1");  //table 1= same charge
    TH1F *hSystErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e1");

    TH1F *hData_qinv_MC = (TH1F*)InputDataFile -> Get("Table 2/Hist1D_y1");  // table 2 = opposite charge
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

    // Convert the qinv histograms to k* histograms (k* = qinv/2) and from GeV to MeV for consinstency with the WF histograms
    TH1F *hData_SC = new TH1F("hData","hData",hData_qinv_SC->GetNbinsX(),hData_qinv_SC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_SC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){
       hData_SC->SetBinContent(idexBin,hData_qinv_SC->GetBinContent(idexBin));
       hData_SC->SetBinError(idexBin,hData_qinv_SC->GetBinError(idexBin));
    }
    TH1F *hData_MC = new TH1F("hData","hData",hData_qinv_MC->GetNbinsX(),hData_qinv_MC->GetXaxis()->GetXmin()*1000./2.,hData_qinv_MC->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv_MC->GetNbinsX(); idexBin++){
       hData_MC->SetBinContent(idexBin,hData_qinv_MC->GetBinContent(idexBin));
       hData_MC->SetBinError(idexBin,hData_qinv_MC->GetBinError(idexBin));
    }

    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipi_CombinedFit_LowLambdaPar_termComp.root", "RECREATE");

    std::vector<double> lambda_variations = {1.};
    //std::vector<double> lambda_variations = {0.8,0.81,0.82,0.83,0.84,0.85,0.86,0.87,0.88,0.89,0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1.0,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1,1.11,1.12,1.13,1.14,1.15,1.16,1.17,1.18,1.19,1.2}; //10% variations on lambda parameters
    int nRep=lambda_variations.size();
    //TH1F* hChi2Map = new TH1F("hChi2Map","Chi2 map for variations of r0 and lambda parameters; r0 (fm); lambda variation",  nRep, 0.795, 1.205); // to store the chi2 values for each variation of r0 and lambda parameters, for the posterior evaluation

    double lCoeff=0.;
    double LGenVal=0;
    double LFlatVal=0;

    outputFile->cd();
     
    for(int index_rep=0; index_rep<nRep; index_rep++){
        std::cout<<"Starting repetition "<<index_rep+1<<" out of "<<nRep<<std::endl;
        lCoeff = lambda_variations[index_rep];

        LFlatVal= lCoeff * lParFlat; //LGen will be 1 - lFlatVal
        std::cout<<"Lambda flat value: "<<LFlatVal<<std::endl;

        std::cout<<"cout1"<<std::endl;

        TF1* fit_pipi_SC = new TF1(
            Form("fit_pipi_%d_SC",index_rep),
            [LFlatVal](double* x, double* par)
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
            hData_SC->GetXaxis()->GetXmax(),
            5
        );

        std::cout<<"cout2"<<std::endl;
        TF1* fit_pipi_MC = new TF1(
            Form("fit_pipi_%d_MC",index_rep),
            [LFlatVal](double* x, double* par)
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
            hData_MC->GetXaxis()->GetXmax(),
            5
        );

        std::cout<<"cout3"<<std::endl;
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


        if(!CombinedFit){
            //******************************Same charge fit***************************************
            fit_pipi_SC->SetParNames(
                "Norm",
                "p",
                "r_p",
                "r_r",
                "lambda"
            );

            fit_pipi_SC->SetParameters(
                1.0,   // Norm
                0.35,   // p
                7.,   // rp fm
                10.,   // rr fm
                0.2
            );

            fit_pipi_SC->SetParLimits(0, 0.9, 1.1); // p
            fit_pipi_SC->SetParLimits(1, 0.1, 0.99); // p
            fit_pipi_SC->SetParLimits(2, 0.1, 10.); // rp
            fit_pipi_SC->SetParLimits(3, 2., 30.); // rr
            fit_pipi_SC->SetParLimits(4, 0.01, 0.55); // lambda
        

            std::cout<<"*******************FIT SAME CHARGE********************"<<std::endl;
            std::cout<<" "<<std::endl;
            hData_SC->Fit(fit_pipi_SC,"MRN", "", 0., hData_SC->GetXaxis()->GetXmax());
        
            double chi2 = fit_pipi_SC->GetChisquare();
            std::cout<<"Chi2 = "<<chi2<<std::endl;
            double ndf = fit_pipi_SC->GetNDF();
            std::cout<<"cout4"<<std::endl;
            //hChi2Map->Fill( lCoeff, chi2);

            norm_SC= fit_pipi_SC->GetParameter(0);
            p_SC= fit_pipi_SC->GetParameter(1);
            rp_SC= fit_pipi_SC->GetParameter(2);
            rr_SC= fit_pipi_SC->GetParameter(3);
            rpr_SC= sqrt((rp_SC*rp_SC + rr_SC*rr_SC)/2.);
            lambdaParSC = fit_pipi_SC->GetParameter(4);

            fPrim_SC = new TF1(
                Form("SC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-lambdaParSC)* 
                        p_SC*p_SC*
                        GetCorrFunc(k,rp_SC,hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );
            
            fMix_SC = new TF1(
                Form("SC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-lambdaParSC)*
                        2.*p_SC*(1.-p_SC)*
                        GetCorrFunc(k,rpr_SC,hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fRes_SC = new TF1(
                Form("SC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-lambdaParSC)*
                        (1.-p_SC)*(1.-p_SC)*
                        GetCorrFunc(k,rr_SC,hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fFlat_SC = new TF1(
                Form("SC_fFlat_%d",index_rep),
                Form("%f",norm_SC*lambdaParSC),
                0.,
                hData_SC->GetXaxis()->GetXmax()
            );

            fSp_SC = new TF1(
                Form("SC_fSp_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-p_SC)*(1.-p_SC)*GaussSource(x[0],rp_SC);
                },
                0.,100.,
                0
            );

            fSpr_SC = new TF1(
                Form("SC_fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return 2.*p_SC*(1.-p_SC)*GaussSource(x[0],rpr_SC);
                },
                0.,100.,
                0
            );

            fSr_SC = new TF1(
                Form("SC_fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-p_SC)*(1.-p_SC)*GaussSource(x[0],rr_SC);
                },
                0.,100.,
                0
            );

            TotalSource_SC = new TF1(
                Form("SC_totalSource_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-p_SC)*(1.-p_SC)*fSr_SC->Eval(x[0]) + 2.*p_SC*(1.-p_SC)*fSpr_SC->Eval(x[0]) + p_SC*p_SC*fSp_SC->Eval(x[0]);
                },
                0.,100.,
                0
            );
              //******************************Mixed charge fit***************************************
            fit_pipi_MC->SetParNames(
                "Norm",
                "p",
                "r_p",
                "r_r",
                "lambda"
            );

            fit_pipi_MC->SetParameters(
                1.0,   // Norm
                0.35,   // p
                7.,   // rp fm
                10.,   // rr fm
                0.2    // lambda
            );
            fit_pipi_MC->SetParLimits(0, 0.9, 1.1); // p
            fit_pipi_MC->SetParLimits(1, 0.1, 0.99); // p
            fit_pipi_MC->SetParLimits(2, 1., 10.); // rp
            fit_pipi_MC->SetParLimits(3, 2., 30.); // rr
            fit_pipi_MC->SetParLimits(4, 0.01, 0.55); // lambda
            std::cout<<"*******************FIT MIXED CHARGE********************"<<std::endl;
            std::cout<<" "<<std::endl;
            hData_MC->Fit(fit_pipi_MC,"MRN", "", 0., hData_MC->GetXaxis()->GetXmax());
            std::cout<<"cout5"<<std::endl;

            double chi2_MC = fit_pipi_MC->GetChisquare();
            std::cout<<"Chi2 = "<<chi2_MC<<std::endl;
            double ndf_MC = fit_pipi_MC->GetNDF();
            //hChi2Map->Fill( lCoeff, chi2_MC);   

            norm_MC= fit_pipi_MC->GetParameter(0);
            p_MC= fit_pipi_MC->GetParameter(1);
            rp_MC= fit_pipi_MC->GetParameter(2);
            rr_MC= fit_pipi_MC->GetParameter(3);
            rpr_MC= sqrt((rp_MC*rp_MC + rr_MC*rr_MC)/2.);

            fPrim_MC = new TF1(
                Form("MC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-lambdaParMC)*
                        p_MC*p_MC*
                        GetCorrFunc(k,rp_MC,hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fMix_MC = new TF1(
                Form("MC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-lambdaParMC)*
                        2.*p_MC*(1.-p_MC)*
                        GetCorrFunc(k,rpr_MC,hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fRes_MC = new TF1(
                Form("MC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-lambdaParMC)*
                        (1.-p_MC)*(1.-p_MC)*
                        GetCorrFunc(k,rr_MC,hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fFlat_MC = new TF1(
                Form("MC_fFlat_%d",index_rep),
                Form("%f",norm_MC*lambdaParMC),
                0.,
                hData_MC->GetXaxis()->GetXmax()
            );

            fSp_MC = new TF1(
                Form("MC_fSp_%d",index_rep),
                [=](double* x, double*)
                {
                    return p_MC*p_MC*GaussSource(x[0],rp_MC);
                },
                0.,100.,
                0
            );

            fSpr_MC = new TF1(
                Form("MC_fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return 2.*p_MC*(1.-p_MC)*GaussSource(x[0],rpr_MC);
                },
                0.,100.,
                0
            );

            fSr_MC = new TF1(
                Form("MC_fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-p_MC)*(1.-p_MC)*GaussSource(x[0],rr_MC);
                },
                0.,100.,
                0
            );
            
            TotalSource_MC = new TF1(
                Form("MC_TotalSource_%d",index_rep),
                [=](double* x, double*)
                {
                    return fSr_MC->Eval(x[0]) + fSpr_MC->Eval(x[0]) + fSp_MC->Eval(x[0]);
                },
                0.,100.,
                0
            );
        }

        // ******** combined fit for both same charge and mixed charge with shared parameters ********
        else{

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
                    // P[0] baseline MC
                    // P[1] baseline SC
                    // P[2] p_val
                    // P[3] r_p
                    // P[4] r_r

                    double parsMC[5] = {
                        P[0], // baseline MC
                        P[2], // p_val
                        P[3], // r_p
                        P[4],  // r_r
                        P[5]  // lambda
                    };

                    double parsSC[5] = {
                        P[1], // baseline SC
                        P[2], // p_val
                        P[3], // r_p
                        P[4],  // r_r
                        P[5]  // lambda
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

            ROOT::Math::Functor fcn(combinedChi2,6);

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
                0.35,
                0.001
            );

            minim->SetVariable(
                3,
                "r_p",
                7.,
                0.01
            );

            minim->SetVariable(
                4,
                "r_r",
                12.,
                0.01
            );

            minim->SetVariable(
                5,
                "lambda",
                0.24,
                0.001
            );

            //minim->SetVariableLimits(0, 0.9, 1.1); // Norm_MC
            //minim->SetVariableLimits(1, 0.9, 1.1); // Norm_SC
            minim->FixVariable(0); // Fix Norm_MC
            minim->FixVariable(1); // Fix Norm_SC
            minim->SetVariableLimits(2, 0.1, 0.99); // p_val
            minim->SetVariableLimits(3, 1., 10.); // r_p
            minim->SetVariableLimits(4, 1., 30.); // r_r
            minim->FixVariable(5); // Fix lambda
            //minim->SetVariableLimits(5, 0.01, 0.55); // lambda

            minim->Minimize();
            // **** checks ******
            double okminim = minim->Minimize();
            std::cout << "Minimization status: " << okminim << ", status code: " << minim->Status() << std::endl;
            const double* results = minim->X();

            const double* errors = minim->Errors();
            for (int i = 0; i < 6; ++i) std::cout << minim->VariableName(i) << " = " << results[i] << " +/- " << errors[i] << std::endl;

            std::cout << "Combined Fit results for repetition " << index_rep + 1 << ": " << std::endl;
            double chi2 = minim->MinValue();
            std::cout << "Chi2 = " << chi2 << std::endl;
            int nFreePars = 6; // number of free parameters in the combined fit
            int ndf = hData_MC->GetNbinsX() + hData_SC->GetNbinsX() -nFreePars; // sum of the degrees of freedom from both histograms
            std::cout << "NDF = " << ndf << std::endl;
            std::cout <<"Norm_MC = " << results[0] << std::endl;
            std::cout <<"Norm_SC = " << results[1] << std::endl;
            std::cout <<"p_val = " << results[2] << std::endl;
            std::cout <<"r_p = " << results[3] << std::endl;
            std::cout <<"r_r = " << results[4] << std::endl;
            std::cout << "r_pr = " << sqrt((results[3]*results[3] + results[4]*results[4])/2.) << std::endl;
            std::cout <<"lambda = " << results[5] << std::endl;

            for (int i = 0; i < 6; ++i) { //covariance matrix
                for (int j = i+1; j < 6; ++j) {
                double corr = minim->Correlation(i, j);
                std::cout << minim->VariableName(i) << " vs " << minim->VariableName(j)<< " : " << corr << std::endl;
                }
            }


            fit_pipi_MC->SetParameters(results[0], results[2], results[3], results[4], results[5]);
            fit_pipi_SC->SetParameters(results[1], results[2], results[3], results[4], results[5]);

            fPrim_MC = new TF1(
                Form("MC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        results[2]*results[2]*
                        GetCorrFunc(k,results[3],hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fPrim_MC_noWeight = new TF1(
                Form("MC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        GetCorrFunc(k,results[3],hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );
           
            fMix_MC = new TF1(
                Form("MC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        2.*results[2]*(1.-results[2])*
                        GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fMix_MC_noWeight = new TF1(
                Form("MC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );
        
            fRes_MC = new TF1(
                Form("MC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        (1.-results[2])*(1.-results[2])*
                        GetCorrFunc(k,results[4],hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fRes_MC_noWeight = new TF1(
                Form("MC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[0]*(1.-results[5])*
                        GetCorrFunc(k,results[4],hWF_MC);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            fFlat_MC = new TF1(
                Form("MC_fFlat_%d",index_rep),
                Form("%f",results[0]*results[5]),
                0.,
                hData_MC->GetXaxis()->GetXmax()
            );

            fPrim_SC = new TF1(
                Form("SC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        results[2]*results[2]*
                        GetCorrFunc(k,results[3],hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fPrim_SC_noWeight = new TF1(
                Form("SC_fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        GetCorrFunc(k,results[3],hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fMix_SC = new TF1(
                Form("SC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        2.*results[2]*(1.-results[2])*
                        GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fMix_SC_noWeight = new TF1(
                Form("SC_fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        GetCorrFunc(k,sqrt((results[3]*results[3] + results[4]*results[4])/2.),hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fRes_SC = new TF1(
                Form("SC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        (1.-results[2])*(1.-results[2])*
                        GetCorrFunc(k,results[4],hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fRes_SC_noWeight = new TF1(
                Form("SC_fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return results[1]*(1.-results[5])*
                        GetCorrFunc(k,results[4],hWF_SC);
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                0
            );

            fFlat_SC = new TF1(
                Form("SC_fFlat_%d",index_rep),
                Form("%f",results[1]*results[5]),
                0.,
                hData_SC->GetXaxis()->GetXmax()
            );

            fSp_MC = new TF1(
                Form("MC_fSp_%d",index_rep),
                [=](double* x, double*)
                {
                    return results[2]*results[2]*GaussSource(x[0],results[3]);
                },
                0.,100.,
                0
            );

            fSp_MC_noWeight = new TF1(
                Form("MC_fSp_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],results[3]);
                },
                0.,100.,
                0
            );

            fSpr_MC = new TF1(
                Form("MC_fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
                },
                0.,100.,
                0
            );

            fSpr_MC_noWeight = new TF1(
                Form("MC_fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
                },
                0.,100.,
                0
            );

            fSr_MC = new TF1(
                Form("MC_fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]);
                },
                0.,100.,
                0
            );

            fSr_MC_noWeight = new TF1(
                Form("MC_fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],results[4]);
                },
                0.,100.,
                0
            );


            fSpr_SC = new TF1(
                Form("SC_fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.));
                },
                0.,100.,
                0
            );

            fSr_SC = new TF1(
                Form("SC_fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]);
                },
                0.,100.,
                0
            );

            TotalSource_MC = new TF1(
                Form("MC_TotalSource_%d",index_rep),
                [=](double* x, double*)
                {
                    return (1.-results[2])*(1.-results[2])*GaussSource(x[0],results[4]) + 2.*results[2]*(1.-results[2])*GaussSource(x[0],sqrt((results[3]*results[3] + results[4]*results[4])/2.)) + results[2]*results[2]*GaussSource(x[0],results[3]);
                },
                0.,100.,
                0
            );

        }

        TCanvas *cFitData = new TCanvas(Form("cFitData_%d", index_rep),Form("cFitData_%d", index_rep),800, 600);
        cFitData->Divide(2,1);
        cFitData->cd(1);
        gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
        SetHistInfo(hData_SC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "k* (MeV/c)", "C(k*)", 1);
        hData_SC->Draw("E same");
        
        std::cout<<"cout6"<<std::endl;
        SetTF1info(fit_pipi_SC, kRed, 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1, 24);
        fit_pipi_SC->Draw("L same");
        std::cout<<"cout7"<<std::endl;
        SetTF1info(fPrim_SC, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 24);
        fPrim_SC->Draw("L same");
        std::cout<<"cout8"<<std::endl;
        SetTF1info(fMix_SC, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4, 24);
        fMix_SC->Draw("L same");
        std::cout<<"cout9"<<std::endl;
        SetTF1info(fRes_SC, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9, 24);
        fRes_SC->Draw("L same");
        std::cout<<"cout10"<<std::endl;
        SetTF1info(fFlat_SC, kMagenta, 20, 1.0, "Flat", "r (fm)", "S(r)", 3, 24);
        fFlat_SC->Draw("L same");
        
        double baseline_value = fit_pipi_SC->GetParameter(0);
        TLine *line_SC = new TLine(0., baseline_value, hData_SC->GetXaxis()->GetXmax(), baseline_value);
        line_SC->SetLineColor(kGray);
        line_SC->SetLineStyle(2);
        line_SC->Draw("Same");

        TLegend *legend_SC = new TLegend(0.6, 0.7, 0.9, 0.9); 
        legend_SC->AddEntry(hData_SC, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "lep"); //same charge
        legend_SC->AddEntry(fit_pipi_SC, "Fit with CF", "l");
        legend_SC->AddEntry(fPrim_SC, "Primary-Primary", "l");
        legend_SC->AddEntry(fMix_SC, "Primary-Resonance", "l");
        legend_SC->AddEntry(fRes_SC, "Resonance-Resonance", "l");
        legend_SC->AddEntry(fFlat_SC, "Flat", "l");
        legend_SC->AddEntry(line_SC, "Baseline", "l");
        legend_SC->SetBorderSize(0);
        legend_SC->Draw();
        
        cFitData->cd(2);
        gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; k* (MeV/c); C(k*)");
        
        SetHistInfo(hData_MC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "k* (MeV/c)", "C(k*)", 1);
        hData_MC->Draw("E same");
        SetTF1info(fit_pipi_MC, kOrange, 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1, 24);
        fit_pipi_MC->Draw("L same");
        std::cout<<"cout11"<<std::endl;
        SetTF1info(fPrim_MC, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 24);
        fPrim_MC->Draw("L same");
        std::cout<<"cout12"<<std::endl;
        SetTF1info(fMix_MC, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4, 24);
        fMix_MC->Draw("L same");
        std::cout<<"cout13"<<std::endl;
        SetTF1info(fRes_MC, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9, 24);
        fRes_MC->Draw("L same");
        std::cout<<"cout14"<<std::endl;
        SetTF1info(fFlat_MC, kMagenta, 20, 1.0, "Flat", "r (fm)", "S(r)", 3, 24);
        fFlat_MC->Draw("L same");

        double baseline_value_MC = fit_pipi_MC->GetParameter(0);
        TLine *line_MC = new TLine(0., baseline_value_MC, hData_MC->GetXaxis()->GetXmax(), baseline_value_MC);
        line_MC->SetLineColor(kGray);
        line_MC->SetLineStyle(2);
        line_MC->Draw("Same");

        TLegend *legend_MC = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend_MC->AddEntry(hData_MC, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "lep"); //different charge
        legend_MC->AddEntry(fit_pipi_MC, "Fit with CF", "l");
        legend_MC->AddEntry(fPrim_MC, "Primary-Primary", "l");
        legend_MC->AddEntry(fMix_MC, "Primary-Resonance", "l");
        legend_MC->AddEntry(fRes_MC, "Resonance-Resonance", "l");
        legend_MC->AddEntry(fFlat_MC, "Flat", "l");
        legend_MC->AddEntry(line_MC, "Baseline", "l");
        legend_MC->SetBorderSize(0);
        legend_MC->Draw();

        cFitData->Write();

        TCanvas *cCAnvasNo_weight = new TCanvas(Form("cCAnvasNo_weight_%d", index_rep),Form("cCAnvasNo_weight_%d", index_rep),800, 600);
        cCAnvasNo_weight->Divide(2,1);
        cCAnvasNo_weight->cd(1);
        gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-} without weight; k* (MeV/c); C(k*)");
        SetHistInfo(hData_SC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{+} #oplus #pi^{-}# pi^{-}", "k* (MeV/c)", "C(k*)", 1);
        hData_SC->Draw("E same");
        std::cout<<"cout15"<<std::endl;
        SetTF1info(fit_pipi_SC, kRed, 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1, 24);
        fit_pipi_SC->Draw("L same");
        std::cout<<"cout16"<<std::endl;
        SetTF1info(fPrim_SC_noWeight, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 24);
        fPrim_SC_noWeight->Draw("L same");  
        fMix_SC_noWeight->SetLineColor(kViolet+9);
        fMix_SC_noWeight->SetLineWidth(2);
        fMix_SC_noWeight->SetLineStyle(4);
        fMix_SC_noWeight->Draw("L same");
        fRes_SC_noWeight->SetLineColor(kViolet-8);
        fRes_SC_noWeight->SetLineWidth(2);
        fRes_SC_noWeight->SetLineStyle(9);
        fRes_SC_noWeight->Draw("L same");
        std::cout<<"cout17"<<std::endl;
        SetTF1info(fFlat_SC, kMagenta, 20, 1.0, "Flat", "r (fm)", "S(r)", 3, 24);   
        fFlat_SC->Draw("L same");
        double baseline_value_noWeight_SC = fit_pipi_SC->GetParameter(0);
        TLine *line_noWeight_SC = new TLine(0., baseline_value_noWeight_SC, hData_SC->GetXaxis()->GetXmax(), baseline_value_noWeight_SC);
        line_noWeight_SC->SetLineColor(kGray);
        line_noWeight_SC->SetLineStyle(2);
        line_noWeight_SC->Draw("Same");
        TLegend *legend_noWeight_SC = new TLegend(0.6, 0.7, 0.9, 0.9); 
        legend_noWeight_SC->AddEntry(hData_SC, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "lep"); //same charge
        legend_noWeight_SC->AddEntry(fit_pipi_SC, "Fit with CF", "l");
        legend_noWeight_SC->AddEntry(fPrim_SC_noWeight, "Primary-Primary", "l");
        legend_noWeight_SC->AddEntry(fMix_SC_noWeight, "Primary-Resonance", "l");
        legend_noWeight_SC->AddEntry(fRes_SC_noWeight, "Resonance-Resonance", "l");
        legend_noWeight_SC->AddEntry(fFlat_SC, "Flat", "l");
        legend_noWeight_SC->AddEntry(line_noWeight_SC, "Baseline", "l");
        legend_noWeight_SC->SetBorderSize(0);
        legend_noWeight_SC->Draw();

        cCAnvasNo_weight->cd(2);
        gPad->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+} without weight; k* (MeV/c); C(k*)");
        SetHistInfo(hData_MC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "k* (MeV/c)", "C(k*)", 1);
        hData_MC->Draw("E same");
        std::cout<<"cout18"<<std::endl;
        SetTF1info(fit_pipi_MC, kOrange, 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1, 24);
        fit_pipi_MC->Draw("L same");
        std::cout<<"cout19"<<std::endl;
        SetTF1info(fPrim_MC_noWeight, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 24);
        fPrim_MC_noWeight->Draw("L same");
        fMix_MC_noWeight->SetLineColor(kViolet+9);
        fMix_MC_noWeight->SetLineWidth(2);
        fMix_MC_noWeight->SetLineStyle(4);
        fMix_MC_noWeight->Draw("L same");
        fRes_MC_noWeight->SetLineColor(kViolet-8);
        fRes_MC_noWeight->SetLineWidth(2);
        fRes_MC_noWeight->SetLineStyle(9);
        fRes_MC_noWeight->Draw("L same");
        std::cout<<"cout20"<<std::endl;
        SetTF1info(fFlat_MC, kMagenta, 20, 1.0, "Flat", "r (fm)", "S(r)", 3, 24);
        fFlat_MC->Draw("L same");
        double baseline_value_noWeight_MC = fit_pipi_MC->GetParameter(0);
        TLine *line_noWeight_MC = new TLine(0., baseline_value_noWeight_MC, hData_MC->GetXaxis()->GetXmax(), baseline_value_noWeight_MC);
        line_noWeight_MC->SetLineColor(kGray);
        line_noWeight_MC->SetLineStyle(2);
        line_noWeight_MC->Draw("Same");
        TLegend *legend_noWeight_MC = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend_noWeight_MC->AddEntry(hData_MC, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "lep"); //different charge
        legend_noWeight_MC->AddEntry(fit_pipi_MC, "Fit with CF", "l");
        legend_noWeight_MC->AddEntry(fPrim_MC_noWeight, "Primary-Primary", "l");
        legend_noWeight_MC->AddEntry(fMix_MC_noWeight, "Primary-Resonance", "l");
        legend_noWeight_MC->AddEntry(fRes_MC_noWeight, "Resonance-Resonance", "l");
        legend_noWeight_MC->AddEntry(fFlat_MC, "Flat", "l");
        legend_noWeight_MC->AddEntry(line_noWeight_MC, "Baseline", "l");
        legend_noWeight_MC->SetBorderSize(0);
        legend_noWeight_MC->Draw();
        cCAnvasNo_weight->Write();


        if(!CombinedFit){
            TCanvas *cCanvasSource_SC = new TCanvas(Form("cCanvasSource_%d_SC", index_rep),Form("cCanvasSource_%d_SC", index_rep),800, 600);
            cCanvasSource_SC->cd();
            cCanvasSource_SC->DrawFrame(0., 0., 100., 0.25, "Source functions for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
            std::cout<<"cout21"<<std::endl;
            SetTF1info(fSp_SC, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 100);
            fSp_SC->Draw("L same");
            std::cout<<"cout22"<<std::endl;
            SetTF1info(fSpr_SC, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4, 100);
            fSpr_SC->Draw("L same");
            std::cout<<"cout23"<<std::endl;
            SetTF1info(fSr_SC, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9, 100);
            fSr_SC->Draw("L same");
            std::cout<<"cout24"<<std::endl;
            SetTF1info(TotalSource_SC, kRed +2, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1, 100);
            TotalSource_SC->Draw("L same");   
            TLegend *legendSource = new TLegend(0.6, 0.7, 0.9, 0.9);
            legendSource->AddEntry(TotalSource_SC, "Total Source", "l");
            legendSource->AddEntry(fSp_SC, "Primary-Primary", "l");
            legendSource->AddEntry(fSpr_SC, "Primary-Resonance", "l");
            legendSource->AddEntry(fSr_SC, "Resonance-Resonance", "l");
            legendSource->SetBorderSize(0);
            legendSource->Draw();
            cCanvasSource_SC->Write();
        }

        TCanvas *cCanvasSource_MC = new TCanvas(Form("cCanvasSource_%d_MC", index_rep),Form("cCanvasSource_%d_MC", index_rep),800, 600);
        cCanvasSource_MC->cd();
        cCanvasSource_MC->DrawFrame(0., 0., 100., 0.25, "Source functions for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; r (fm); S(r)");
        SetTF1info(fSp_MC, kViolet-1, 20, 1.0, "#p^2 #cdot Primary-Primary", "r (fm)", "S(r)", 2, 100);
        fSp_MC->Draw("L same");
        std::cout<<"cout25"<<std::endl;

        SetTF1info(fSpr_MC, kViolet+9, 20, 1.0, "#p(1-p) #cdot Primary-Resonance", "r (fm)", "S(r)", 4, 100);
        fSpr_MC->Draw("L same");
        std::cout<<"cout26"<<std::endl;

        SetTF1info(fSr_MC, kViolet-8, 20, 1.0, "(1-p)^2 #cdot Resonance-Resonance", "r (fm)", "S(r)", 9, 100);
        fSr_MC->Draw("L same");
        std::cout<<"cout27"<<std::endl;
        if(CombinedFit){
            SetTF1info(TotalSource_MC, kOrange +7, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1, 100);
        }
        else{
            std::cout<<"cout28"<<std::endl;
            SetTF1info(TotalSource_MC, kOrange, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1, 100);
        }
        TotalSource_MC->Draw("L same");

        TLegend *legendSource_MC = new TLegend(0.6, 0.7, 0.9, 0.9);
        legendSource_MC->AddEntry(TotalSource_MC, "Total Source", "l");
        legendSource_MC->AddEntry(fSp_MC, "Primary-Primary", "l");
        legendSource_MC->AddEntry(fSpr_MC, "Primary-Resonance", "l");
        legendSource_MC->AddEntry(fSr_MC, "Resonance-Resonance", "l");
        legendSource_MC->SetBorderSize(0);
        legendSource_MC->Draw();
        cCanvasSource_MC->Write();

        TCanvas *cSourceComaprison = new TCanvas(Form("cSourceComparison_%d", index_rep),Form("cSourceComparison_%d", index_rep),800, 600);
        cSourceComaprison->cd();
        cSourceComaprison->DrawFrame(0., 0., 100., 0.25, "Source functions comparison; r (fm); S(r)");
        SetHistInfo(hTerminatorSource, kTeal+1, 20, 1.0, "Terminator Source", "r (fm)", "S(r)", 1);
        hTerminatorSource->Draw("L same");
        TH1F* totalMCsourceHist = TF1ToHist(TotalSource_MC, hTerminatorSource, "totalMCsourceHist");
        NormalizeHist(totalMCsourceHist,totalMCsourceHist->GetXaxis()->GetXmin(),totalMCsourceHist->GetXaxis()->GetXmax());
        SetHistInfo(totalMCsourceHist, kOrange +7, 20, 1.0, "Total MC Source", "r (fm)", "S(r)", 1);
        totalMCsourceHist->Draw("L same");

        TLegend *legendSourceComparison = new TLegend(0.6, 0.7, 0.9, 0.9);
        legendSourceComparison->AddEntry(hTerminatorSource, "Terminator Source", "l");
        legendSourceComparison->AddEntry(totalMCsourceHist, "Total Source from fit", "l");
        legendSourceComparison->SetBorderSize(0);
        legendSourceComparison->Draw();
        cSourceComaprison->Write();

        if(CombinedFit){
            TCanvas *cCanvasSource_MC_noWeight = new TCanvas(Form("cCanvasSource_%d_MC_noWeight", index_rep),Form("cCanvasSource_%d_MC_noWeight", index_rep),800, 600);
            cCanvasSource_MC_noWeight->cd();
            cCanvasSource_MC_noWeight->DrawFrame(0., 0., 100., 0.25, "Source functions for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+} without weight; r (fm); S(r)");
            SetTF1info(fSp_MC_noWeight, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2, 100);
            fSp_MC_noWeight->Draw("L same");
            SetTF1info(fSpr_MC_noWeight, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4, 100);
            fSpr_MC_noWeight->Draw("L same");
            SetTF1info(fSr_MC_noWeight, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9, 100);
            fSr_MC_noWeight->Draw("L same");
            SetTF1info(TotalSource_MC, kOrange +7, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1, 100);
            TotalSource_MC->Draw("L same");
            TLegend *legendSource_MC_noWeight = new TLegend(0.6, 0.7, 0.9, 0.9);
            legendSource_MC_noWeight->AddEntry(TotalSource_MC, "Total Source", "l");
            legendSource_MC_noWeight->AddEntry(fSp_MC_noWeight, "Primary-Primary", "l");
            legendSource_MC_noWeight->AddEntry(fSpr_MC_noWeight, "Primary-Resonance", "l");
            legendSource_MC_noWeight->AddEntry(fSr_MC_noWeight, "Resonance-Resonance", "l");
            legendSource_MC_noWeight->SetBorderSize(0);
            legendSource_MC_noWeight->Draw();
            cCanvasSource_MC_noWeight->Write();
        }
    }

    //hChi2Map->Write();
    std::cout<<"All repetitions completed. Saving output file..."<<std::endl;
    outputFile->Close();
}