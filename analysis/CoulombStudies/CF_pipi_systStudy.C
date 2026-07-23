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

void CF_pipi_systStudy()
{
    double Purity_fraction_2=0.8;
    double fraction_res_cut=0.042;

    double lParGen=Purity_fraction_2*(1-fraction_res_cut)*(1-fraction_res_cut);
    double lParFlat=1.-lParGen;
    
    std::vector<double> lCoeffa ={0.9, 1.0, 1.1};
    int n_lCoeffa = lCoeffa.size();
    std::vector<double> p_values = {0.3551,0.3828};
    int n_p_values = p_values.size();

    //*************************** Input  / output files ***************************//
    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/pipiWF_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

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

    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_05_cut25.root", "RECREATE");
    outputFile->cd();

    //******************************loop on p and lambda values *****************************************************+/
    double Rp_max = 0.;
    double Rp_min= 1000.;
    double Rr_max = 0.;
    double Rr_min= 1000.;
    std:vector<TGraph> CF_samecharge_graphs;
    std:vector<TGraph> CF_mixedcharge_graphs;

    for(int i_lCoeffa=0; i_lCoeffa<n_lCoeffa; i_lCoeffa++){
        for(int i_p_values=0; i_p_values<n_p_values; i_p_values++){

            double lambda_flat=lCoeffa[i_lCoeffa]*lParFlat;
            double p_value = p_values[i_p_values];
            std::cout << "Fitting with coeff ="<<lCoeffa[i_lCoeffa]<<"l_flat=" << lambda_flat << " and p_value = " << p_value << std::endl;

            /*********************************************** TF1 builder ***********************************************/
            TF1* fit_pipi_SC = new TF1(
                Form("fit_pipi_%d_SC",i_p_values),
                [lambda_flat](double* x, double* par)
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
                
                    return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + lambdaFlat); 
                },
                0.,
                hData_SC->GetXaxis()->GetXmax(),
                5
            );

            TF1* fit_pipi_MC = new TF1(
                Form("fit_pipi_%d_MC",i_p_values),
                    [lambda_flat](double* x, double* par)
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
                        return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + lambdaFlat); 
                    },
                    0.,
                    hData_MC->GetXaxis()->GetXmax(),
                    5
            );

            double norm_SC = 0., p_SC = 0., rp_SC = 0., rr_SC = 0., rpr_SC = 0.;
            double norm_MC = 0., p_MC = 0., rp_MC = 0., rr_MC = 0., rpr_MC = 0.;
            double lambdaParSC = 0., lambdaParMC = 0.

            //******************************. chi2 builder ***********************************/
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
                p_value,
                0.001
            );

            minim->SetVariable(
                3,
                "r_p",
                2.,
                0.01
            );

            minim->SetVariable(
                4,
                "r_r",
                7.,
                0.01
            );

            minim->SetVariable(
                5,
                "lambda",
                lambda_flat,
                0.001
            );

            minim->FixVariable(0); // Fix Norm_MC
            minim->FixVariable(1); // Fix Norm_SC
            minim->FixVariable(2); // Fix p_val
            minim->SetVariableLimits(3, 1., 12.); // r_p
            minim->SetVariableLimits(4, 1., 30.); // r_r
            minim->FixVariable(5); // Fix lambda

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

            fit_pipi_MC->SetParameters(results[0], results[2], results[3], results[4], results[5]);
            fit_pipi_SC->SetParameters(results[1], results[2], results[3], results[4], results[5]);

            if(results[3] > Rp_max) Rp_max = results[3];
            if(results[3] < Rp_min) Rp_min = results[3];
            if(results[4] > Rr_max) Rr_max = results[4];
            if(results[4] < Rr_min) Rr_min = results[4];

        }
    }
    std::cout << "Rp_max = " << Rp_max << ", Rp_min = " << Rp_min << std::endl;
    std::cout << "Rr_max = " << Rr_max << ", Rr_min = " << Rr_min << std::endl;
}