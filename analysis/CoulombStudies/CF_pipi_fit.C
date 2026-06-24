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
    const double lParGen = LambdaParameters_pipi::LambdaPar_pipi_Gen;
    const double lParFlat = LambdaParameters_pipi::LambdaPar_pipi_Flat;

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/pipiWF_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/pipiWF_MC.root","read");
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

    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/CF_pipi_MC_fit.root", "RECREATE");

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

        TF1* fit_pipi_SC = new TF1(
            Form("fit_pipi_%d",index_rep),
            [LFlatVal](double* x, double* par)
            {
                double k = x[0]; 
                double baseline = par[0];
                double p_val    = par[1];
                double r_p      = par[2];
                double r_r      = par[3];
                double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs

                double CF_p  = GetCorrFunc(k,r_p,hWF);
                double CF_r  = GetCorrFunc(k,r_r,hWF);
                double CF_pr = GetCorrFunc(k,r_pr,hWF);
                return baseline * ((1. - LFlatVal) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + LFlatVal); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            4
        );

        TF1* fit_pipi_MC = new TF1(
            Form("fit_pipi_%d",index_rep),
            [LFlatVal](double* x, double* par)
            {
                double k = x[0]; 
                double baseline = par[0];
                double p_val    = par[1];
                double r_p      = par[2];
                double r_r      = par[3];
                double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs

                double CF_p  = GetCorrFunc(k,r_p,hWF);
                double CF_r  = GetCorrFunc(k,r_r,hWF);
                double CF_pr = GetCorrFunc(k,r_pr,hWF);
                return baseline * ((1. - LFlatVal) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + LFlatVal); // source is sum of 3 gauss, possible to separate the integral in 3 different CF
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            4
        );

        if(!CombinedFit){
            //******************************Same charge fit***************************************
            fit_pipi_SC->SetParNames(
                "Norm",
                "p",
                "r_p",
                "r_r"
            );

            fit_pipi_SC->SetParameters(
                1.0,   // Norm
                0.35,   // p
                7.,   // rp fm
                10.    // rr fm
            );
            fit_pipi_SC->SetParLimits(0, 0.9, 1.1); // p
            fit_pipi_SC->SetParLimits(1, 0.1, 0.99); // p
            fit_pipi_SC->SetParLimits(2, 2., 10.); // rp
            fit_pipi_SC->SetParLimits(3, 0., 30.); // rr
        
            hData_SC->Fit(fit_pipi_SC,"MRN", "", 0., hData_SC->GetXaxis()->GetXmax());
        

            std::cout<<"Fit results for repetition "<<index_rep+1<<": "<<std::endl;
            double chi2 = fit_pipi_SC->GetChisquare();
            std::cout<<"Chi2 = "<<chi2<<std::endl;
            double ndf = fit_pipi_SC->GetNDF();
            hChi2Map->Fill( lCoeff, chi2);

            double norm_SC= fit_pipi_SC->GetParameter(0);
            double p_SC= fit_pipi_SC->GetParameter(1);
            double rp_SC= fit_pipi_SC->GetParameter(2);
            double rr_SC= fit_pipi_SC->GetParameter(3);
            double rpr_SC= sqrt((rp_SC*rp_SC + rr_SC*rr_SC)/2.);

            TF1* fPrim_SC = new TF1(
                Form("fPrim_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-LFlatVal)*
                        p_SC*p_SC*
                        GetCorrFunc(k,rp_SC,hWF);
                },
                0.,
                hData->GetXaxis()->GetXmax(),
                0
            );
            
            TF1* fMix_SC = new TF1(
                Form("fMix_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-LFlatVal)*
                        2.*p_SC*(1.-p_SC)*
                        GetCorrFunc(k,rpr_SC,hWF);
                },
                0.,
                hData->GetXaxis()->GetXmax(),
                0
            );

            TF1* fRes_SC = new TF1(
                Form("fRes_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_SC*(1.-LFlatVal)*
                        (1.-p_SC)*(1.-p_SC)*
                        GetCorrFunc(k,rr_SC,hWF);
                },
                0.,
                hData->GetXaxis()->GetXmax(),
                0
            );

            TF1* fFlat_SC = new TF1(
                Form("fFlat_%d",index_rep),
                Form("%f",norm_SC*LFlatVal),
                0.,
                hData->GetXaxis()->GetXmax()
            );

            TF1* fSp_SC = new TF1(
                Form("fSp_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rp_SC);
                },
                0.,50.,
                0
            );

            TF1* fSpr_SC = new TF1(
                Form("fSpr_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rpr_SC);
                },
                0.,50.,
                0
            );

            TF1* fSr_SC = new TF1(
                Form("fSr_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rr_SC);
                },
                0.,50.,
                0
            );
              //******************************Mixed charge fit***************************************
            fit_pipi_MC->SetParNames(
                "Norm",
                "p",
                "r_p",
                "r_r"
            );

            fit_pipi_MC->SetParameters(
                1.0,   // Norm
                0.35,   // p
                7.,   // rp fm
                10.    // rr fm
            );
            fit_pipi_MC->SetParLimits(0, 0.9, 1.1); // p
            fit_pipi_MC->SetParLimits(1, 0.1, 0.99); // p
            fit_pipi_MC->SetParLimits(2, 2., 10.); // rp
            fit_pipi_MC->SetParLimits(3, 0., 30.); // rr
            hData_MC->Fit(fit_pipi_MC,"MRN", "", 0., hData_MC->GetXaxis()->GetXmax());

            std::cout<<"Fit results for repetition "<<index_rep+1<<": "<<std::endl;
            double chi2_MC = fit_pipi_MC->GetChisquare();
            std::cout<<"Chi2 = "<<chi2_MC<<std::endl;
            double ndf_MC = fit_pipi_MC->GetNDF();
            hChi2Map->Fill( lCoeff, chi2_MC);   

            double norm_MC= fit_pipi_MC->GetParameter(0);
            double p_MC= fit_pipi_MC->GetParameter(1);
            double rp_MC= fit_pipi_MC->GetParameter(2);
            double rr_MC= fit_pipi_MC->GetParameter(3);
            double rpr_MC= sqrt((rp_MC*rp_MC + rr_MC*rr_MC)/2.);

            TF1* fPrim_MC = new TF1(
                Form("fPrim_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-LFlatVal)*
                        p_MC*p_MC*
                        GetCorrFunc(k,rp_MC,hWF);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            TF1* fMix_MC = new TF1(
                Form("fMix_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-LFlatVal)*
                        2.*p_MC*(1.-p_MC)*
                        GetCorrFunc(k,rpr_MC,hWF);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            TF1* fRes_MC = new TF1(
                Form("fRes_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    double k = x[0];
                    return norm_MC*(1.-LFlatVal)*
                        (1.-p_MC)*(1.-p_MC)*
                        GetCorrFunc(k,rr_MC,hWF);
                },
                0.,
                hData_MC->GetXaxis()->GetXmax(),
                0
            );

            TF1* fFlat_MC = new TF1(
                Form("fFlat_MC_%d",index_rep),
                Form("%f",norm_MC*LFlatVal),
                0.,
                hData_MC->GetXaxis()->GetXmax()
            );

            TF1* fSp_MC = new TF1(
                Form("fSp_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rp_MC);
                },
                0.,50.,
                0
            );

            TF1* fSpr_MC = new TF1(
                Form("fSpr_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rpr_MC);
                },
                0.,50.,
                0
            );

            TF1* fSr_MC = new TF1(
                Form("fSr_MC_%d",index_rep),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],rr_MC);
                },
                0.,50.,
                0
            );
            // To do: evaluate total source with weighting of the different contributions. Add weight also to single contributors. Plot in the same canvas in every case


        
        }

        // **** combined fit for both same charge and mixed charge with shared parameters *****
        else{

            struct GlobalChi2 {

                TH1D* hMC;
                TH1D* hSC;
                TF1* fMC;
                TF1* fSC;

                GlobalChi2(
                    TH1D* hMC_,
                    TH1D* hSC_,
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
                    double parsMC[4] = {
                        P[0], // baseline MC
                        P[2], // p_val
                        P[3], // r_p
                        P[4]  // r_r
                    };

                    double parsSC[4] = {
                        P[1], // baseline SC
                        P[2], // p_val
                        P[3], // r_p
                        P[4]  // r_r
                    };
                    // individual chi2
                    for(int ib=1; ib<=hMC->GetNbinsX(); ib++)
                    {
                        double err=hMC->GetBinError(ib);
                        if(err<=0)
                            continue;
                        double x=hMC->GetBinCenter(ib);
                        double y=hMC->GetBinContent(ib);
                        double model=
                        fMC->EvalPar(&x,parsMC);
                        chi2 += pow((y-model)/err,2);
                    }

                    for(int ib=1; ib<=hSC->GetNbinsX(); ib++)
                    {
                        double err=hSC->GetBinError(ib);
                        if(err<=0)
                            continue;
                        double x=hSC->GetBinCenter(ib);
                        double y=hSC->GetBinContent(ib);
                        double model=
                        fSC->EvalPar(&x,parsSC);
                        chi2 += pow((y-model)/err,2);
                    }
                    return chi2;
                }
            };
            // commun minuit
            CombinedChi2 chi2(
                hData_MC,
                hData_SC,
                fit_pipi_MC,
                fit_pipi_SC
            );

            ROOT::Math::Functor fcn(chi2,5);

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

            minim->SetVariableLimits(0, 0.9, 1.1); // Norm_MC
            minim->SetVariableLimits(1, 0.9, 1.1); // Norm_SC
            minim->SetVariableLimits(2, 0.1, 0.99); // p_val
            minim->SetVariableLimits(3, 2., 10.); // r_p
            minim->SetVariableLimits(4, 0., 30.); // r_r

            minim->Minimize();

            std::cout << "Fit results for repetition " << index_rep + 1 << ": " << std::endl;
            double chi2 = minim->MinValue();
            std::cout << "Chi2 = " << chi2 << std::endl;
            double ndf = hData_MC->GetNDF() + hData_SC->GetNDF(); // sum of the degrees of freedom from both histograms
            std::cout << "NDF = " << ndf << std::endl;
            std::cout <<"Norm_MC = " << results[0] << std::endl;
            std::cout <<"Norm_SC = " << results[1] << std::endl;
            std::cout <<"p_val = " << results[2] << std::endl;
            std::cout <<"r_p = " << results[3] << std::endl;
            std::cout <<"r_r = " << results[4] << std::endl;

            fit_pipi_MC->SetParameters(results[0], results[2], results[3], results[4]);
            fit_pipi_SC->SetParameters(results[1], results[2], results[3], results[4]);

        }

        TCanvas *cFitData = new TCanvas(Form("cFitData_%d", index_rep),Form("cFitData_%d", index_rep),800, 600);
        cFitData->Divide(2,1);

        cFitData->cd(1);
        cFitData->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");

        SetHistInfo(hData_SC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "k* (MeV/c)", "C(k*)", 1);
        hData_SC->Draw("E same");

        fit_pipi_SC->SetLineColor(kRed); 
        fit_pipi_MC->SetNpx(24);
        fit_pipi_MC->Draw("L same");
        fPrim_SC->SetLineColor(kViolet-1);
        fPrim_SC->SetLineStyle(2);
        fPrim_SC->SetNpx(24);
        fPrim_SC->Draw("L same");
        fMix_SC->SetLineColor(kViolet+9);
        fMix_SC->SetLineStyle(4);
        fMix_SC->SetNpx(24);
        fMix_SC->Draw("L same");
        fRes_SC->SetLineColor(kViolet-8);
        fRes_SC->SetLineStyle(9);
        fRes_SC->SetNpx(24);
        fRes_SC->Draw("L same");
        fFlat_SC->SetLineColor(kMagenta);
        fFlat_SC->SetLineStyle(3);
        fFlat_SC->SetNpx(24);
        fFlat_SC->Draw("L same");

        double baseline_value = fit_pipi_SC->GetParameter(0);
        TLine *line_SC = new TLine(0., baseline_value, hData_SC->GetXaxis()->GetXmax(), baseline_value);
        line_SC->SetLineColor(kGray);
        line_SC->SetLineStyle(2);
        line_SC->Draw("Same");

        TLegend *legend = new TLegend(0.6, 0.7, 0.9, 0.9);
        //legend->AddEntry(hData, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "lep"); //same charge    
        legend->AddEntry(hData_SC, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "lep"); //different charge
        legend->AddEntry(fit_pipi_SC, "Fit with CF", "l");
        legend->AddEntry(fPrim_SC, "Primary-Primary", "l");
        legend->AddEntry(fMix_SC, "Primary-Resonance", "l");
        legend->AddEntry(fRes_SC, "Resonance-Resonance", "l");
        legend->AddEntry(fFlat_SC, "Flat", "l");
        legend->AddEntry(line_SC, "Baseline", "l");
        legend->SetBorderSize(0);
        legend->Draw();

        cFitData->cd(2);
        cFitData->DrawFrame(0., 0., 35., 5., "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; k* (MeV/c); C(k*)");

        SetHistInfo(hData_MC, kBlack, 20, 1.0, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "k* (MeV/c)", "C(k*)", 1);
        hData_MC->Draw("E same");
        fit_pipi_MC->SetLineColor(kAzure+1);
        fit_pipi_MC->SetNpx(24);
        fit_pipi_MC->Draw("L same");
        fPrim_MC->SetLineColor(kViolet-1);
        fPrim_MC->SetLineStyle(2);
        fPrim_MC->SetNpx(24);
        fPrim_MC->Draw("L same");
        fMix_MC->SetLineColor(kViolet+9);
        fMix_MC->SetLineStyle(4);
        fMix_MC->SetNpx(24);
        fMix_MC->Draw("L same");
        fRes_MC->SetLineColor(kViolet-8);
        fRes_MC->SetLineStyle(9);
        fRes_MC->SetNpx(24);
        fRes_MC->Draw("L same");
        fFlat_MC->SetLineColor(kMagenta);
        fFlat_MC->SetLineStyle(3);
        fFlat_MC->SetNpx(24);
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

        TCanvas *cCanvasSource = new TCanvas(Form("cCanvasSource_%d", index_rep),Form("cCanvasSource_%d", index_rep),800, 600);
        cCanvasSource->cd();
        cCanvasSource->DrawFrame(0., 0., 50., 0.25, "Source functions for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
        fSp->SetLineColor(kViolet-1);
        fSp->SetLineStyle(2);
        fSp->SetNpx(100);
        fSp->Draw("L same");
        fSpr->SetLineColor(kViolet+9);
        fSpr->SetLineStyle(4);
        fSpr->SetNpx(100);
        fSpr->Draw("L same");
        fSr->SetLineColor(kViolet-8);
        fSr->SetLineStyle(9);
        fSr->SetNpx(100);
        fSr->Draw("L same");    
        TLegend *legendSource = new TLegend(0.6, 0.7, 0.9, 0.9);
        legendSource->AddEntry(fSp, "Primary-Primary", "l");
        legendSource->AddEntry(fSpr, "Primary-Resonance", "l");
        legendSource->AddEntry(fSr, "Resonance-Resonance", "l");
        legendSource->SetBorderSize(0);
        legendSource->Draw();
        cCanvasSource->Write();
    }

    //hChi2Map->Write();

    outputFile->Close();
}