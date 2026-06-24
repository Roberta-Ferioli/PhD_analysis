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

TH2F* hWF = nullptr;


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
        double WF_val = hWaveFun->GetBinContent(ik,ir); // data are in GeV, WF in MeV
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



void CF_pipi_fit() // take a TH2 with WF value, integrate the source with 4 Gauss and fit them
{
    const double lParGen = LambdaParameters_pipi::LambdaPar_pipi_Gen;
    const double lParFlat = LambdaParameters_pipi::LambdaPar_pipi_Flat;

    TFile *InputFileWF = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/pipiWF_SC_test2fm.root","read");
    TH2F *h_WF = (TH2F*)InputFileWF -> Get("hWFpipi"); //WF histogram for pp
    hWF = h_WF; // assign to global variable for use in the fit function

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

    TH1F *hData_qinv = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1");  //table 1= same charge, table 2 = opposite charge
    TH1F *hSystErrData = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e2");
    TH1F *hStatErrData = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e1");

    for (int idexBin=1; idexBin<=hData_qinv->GetNbinsX(); idexBin++){
        double systErr = hSystErrData->GetBinContent(idexBin);
        double statErr = hStatErrData->GetBinContent(idexBin);
        double totalErr = sqrt(systErr*systErr + statErr*statErr);
        hData_qinv->SetBinError(idexBin, totalErr);
    }

    TH1F *hData = new TH1F("hData","hData",hData_qinv->GetNbinsX(),hData_qinv->GetXaxis()->GetXmin()*1000./2.,hData_qinv->GetXaxis()->GetXmax()*1000./2.);
    for (int idexBin=1; idexBin<=hData_qinv->GetNbinsX(); idexBin++){
       hData->SetBinContent(idexBin,hData_qinv->GetBinContent(idexBin));
       hData->SetBinError(idexBin,hData_qinv->GetBinError(idexBin));
    }



    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/CF_pipi_SC_fit.root", "RECREATE");

    std::vector<double> lambda_variations = {1.};
    //std::vector<double> lambda_variations = {0.8,0.81,0.82,0.83,0.84,0.85,0.86,0.87,0.88,0.89,0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1.0,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1,1.11,1.12,1.13,1.14,1.15,1.16,1.17,1.18,1.19,1.2}; //10% variations on lambda parameters
    int nRep=lambda_variations.size();
    TH1F* hChi2Map = new TH1F("hChi2Map","Chi2 map for variations of r0 and lambda parameters; r0 (fm); lambda variation",  nRep, 0.795, 1.205); // to store the chi2 values for each variation of r0 and lambda parameters, for the posterior evaluation

    double lCoeff=0.;
    
    double LGenVal=0;
    double LFlatVal=0;

    outputFile->cd();
     
    for(int index_rep=0; index_rep<nRep; index_rep++){
        std::cout<<"Starting repetition "<<index_rep+1<<" out of "<<nRep<<std::endl;
        lCoeff = lambda_variations[index_rep];

        LFlatVal= lCoeff * lParFlat; //LGen will be 1- lFlatVal
        std::cout<<"Lambda flat value: "<<LFlatVal<<std::endl;

        TF1* fit_pipi = new TF1(
            Form("fit_pipi_%d",index_rep),
            [LFlatVal](double* x, double* par)
            {
                double k = x[0]; 
                double baseline = par[0];
                double p_val    = par[1];
                double r_p      = par[2];
                double r_r      = par[3];

                double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.);


                double CF_p  = GetCorrFunc(k,r_p,hWF);
                double CF_r  = GetCorrFunc(k,r_r,hWF);
                double CF_pr = GetCorrFunc(k,r_pr,hWF);
                return baseline * ((1. - LFlatVal) * ( p_val*p_val*CF_p + 2.*p_val*(1-p_val)*CF_pr + (1-p_val)*(1-p_val)*CF_r ) + LFlatVal);
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            4
        );

        fit_pipi->SetParNames(
            "Norm",
            "p",
            "r_p",
            "r_r"
        );

        fit_pipi->SetParameters(
            1.0,   // Norm
            0.35,   // p
            7.,   // rp fm
            10.    // rr fm
        );
        fit_pipi->SetParLimits(0, 0.9, 1.1); // p
        fit_pipi->SetParLimits(1, 0.1, 0.99); // p
        fit_pipi->SetParLimits(2, 2., 10.); // rp
        fit_pipi->SetParLimits(3, 0., 20.); // rr
    
        hData->Fit(fit_pipi,"MRN", "", 0., hData->GetXaxis()->GetXmax());
        std::cout<<"parameters of fit: "<<std::endl;
        std::cout<<"Norm: "<<fit_pipi->GetParameter(0)<<" +-"<<fit_pipi->GetParError(0)<<std::endl;
        std::cout<<"p: "<<fit_pipi->GetParameter(1)<<" +-"<<fit_pipi->GetParError(1)<<std::endl;
        std::cout<<"r_p: "<<fit_pipi->GetParameter(2)<<" +-"<<fit_pipi->GetParError(2)<<std::endl;
        std::cout<<"r_r: "<<fit_pipi->GetParameter(3)<<" +-"<<fit_pipi->GetParError(3)<<std::endl;
    

        std::cout<<"Fit results for repetition "<<index_rep+1<<": "<<std::endl;
        double chi2 = fit_pipi->GetChisquare();
        std::cout<<"Chi2 = "<<chi2<<std::endl;
        double ndf = fit_pipi->GetNDF();
        hChi2Map->Fill( lCoeff, chi2);

        double norm= fit_pipi->GetParameter(0);
        double p= fit_pipi->GetParameter(1);
        double rp= fit_pipi->GetParameter(2);
        double rr= fit_pipi->GetParameter(3);
        double rpr= sqrt((rp*rp + rr*rr)/2.);

        TF1* fPrim = new TF1(
            Form("fPrim_%d",index_rep),
            [=](double* x, double*)
            {
                double k = x[0];
                return norm*(1.-LFlatVal)*
                    p*p*
                    GetCorrFunc(k,rp,hWF);
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            0
        );
        
        TF1* fMix = new TF1(
            Form("fMix_%d",index_rep),
            [=](double* x, double*)
            {
                double k = x[0];
                return norm*(1.-LFlatVal)*
                    2.*p*(1.-p)*
                    GetCorrFunc(k,rpr,hWF);
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            0
        );

        TF1* fRes = new TF1(
            Form("fRes_%d",index_rep),
            [=](double* x, double*)
            {
                double k = x[0];
                return norm*(1.-LFlatVal)*
                    (1.-p)*(1.-p)*
                    GetCorrFunc(k,rr,hWF);
            },
            0.,
            hData->GetXaxis()->GetXmax(),
            0
        );

        TF1* fFlat = new TF1(
            Form("fFlat_%d",index_rep),
            Form("%f",norm*LFlatVal),
            0.,
            hData->GetXaxis()->GetXmax()
        );

        TF1* fSp = new TF1(
            Form("fSp_%d",index_rep),
            [=](double* x, double*)
            {
                return GaussSource(x[0],rp);
            },
            0.,50.,
            0
        );

        TF1* fSpr = new TF1(
            Form("fSpr_%d",index_rep),
            [=](double* x, double*)
            {
                return GaussSource(x[0],rpr);
            },
            0.,50.,
            0
        );

       TF1* fSr = new TF1(
            Form("fSr_%d",index_rep),
            [=](double* x, double*)
            {
                return GaussSource(x[0],rr);
            },
            0.,50.,
            0
        );

        TCanvas *cFitData = new TCanvas(Form("cFitData_%d", index_rep),Form("cFitData_%d", index_rep),800, 600);
        cFitData->cd();
        cFitData->DrawFrame(0., 0., 35., 2., "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
        hData->SetMarkerStyle(20);
        hData->SetMarkerSize(1);
        hData->SetMarkerColor(kBlack);
        hData->SetLineColor(kBlack);
        hData->Draw("E same");
        hData->GetXaxis()->SetTitle("k* (GeV/c)");
        hData->GetYaxis()->SetTitle("C(k*)");
        fit_pipi->SetLineColor(kRed); //same charge
        //fit_pipi->SetLineColor(kOrange); //different cherge
        fit_pipi->SetNpx(24);
        fit_pipi->Draw("L same");
        fPrim->SetLineColor(kViolet-1);
        fPrim->SetLineStyle(2);
        fPrim->SetNpx(24);
        fPrim->Draw("L same");
        fMix->SetLineColor(kViolet+9);
        fMix->SetLineStyle(4);
        fMix->SetNpx(24);
        fMix->Draw("L same");
        fRes->SetLineColor(kViolet-8);
        fRes->SetLineStyle(9);
        fRes->SetNpx(24);
        fRes->Draw("L same");
        fFlat->SetLineColor(kMagenta);
        fFlat->SetLineStyle(3);
        fFlat->SetNpx(24);
        fFlat->Draw("L same");

        double baseline_value = fit_pipi->GetParameter(0);
        TLine *line = new TLine(0., baseline_value, hData->GetXaxis()->GetXmax(), baseline_value);
        line->SetLineColor(kGray);
        line->SetLineStyle(2);
        line->Draw("Same");

        TLegend *legend = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend->AddEntry(hData, "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", "lep"); //same charge    
        //legend->AddEntry(hData, "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", "lep"); //different charge
        legend->AddEntry(fit_pipi, "Fit with CF", "l");
        legend->AddEntry(fPrim, "Primary-Primary", "l");
        legend->AddEntry(fMix, "Primary-Resonance", "l");
        legend->AddEntry(fRes, "Resonance-Resonance", "l");
        legend->AddEntry(fFlat, "Flat", "l");
        legend->AddEntry(line, "Baseline", "l");
        legend->SetBorderSize(0);
        legend->Draw();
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

    hChi2Map->Write();

    outputFile->Close();
}