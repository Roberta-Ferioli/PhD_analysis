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



void Fond_source_WF_pp() // take a TH2 with WF value, integrate the source with 4 Gauss and fit them. FOR NOW ONLY GENUINE FOR TEST
{
    const double lParGen = LambdaParameters_pipi::LambdaPar_pipi_Gen;
    const double lParFlat = LambdaParameters_pipi::LambdaPar_pipi_Flat;

    TFile *InputFileWF = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/ppWF_Source_test.root","read");
    TH2F *h_WF = (TH2F*)InputFileWF -> Get("hWFpp"); //WF histogram for pp
    hWF = h_WF; // assign to global variable for use in the fit function



    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/CF_pp_fondTest.root", "RECREATE");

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

        LFlatVal= 0.; //LGen will be 1- lFlatVal
        std::cout<<"Lambda flat value: "<<LFlatVal<<std::endl;
        

        TF1* fit_pp = new TF1(
            Form("fit_pipi_%d",index_rep),
            [LFlatVal](double* x, double* par)
            {
                double k = x[0]; 
                double r0val = par[0];
                double CF_pp  = GetCorrFunc(k,r0val,hWF);
                return ((1. - LFlatVal) * CF_pp + LFlatVal);
            },
            0.,
            375.,
            1
        );

        fit_pp->SetParNames(
            "r0"
        );

        fit_pp->FixParameter(
            0,
            1.25   // r0 fm
        );
    
        double r0value= fit_pp->GetParameter(0);
        TF1* fSp = new TF1(
            Form("fSp_%d",index_rep),
            [=](double* x, double*)
            {
                return GaussSource(x[0],r0value);
            },
            0.,50.,
            0
        );


        TCanvas *cFitData = new TCanvas(Form("cFitData_%d", index_rep),Form("cFitData_%d", index_rep),800, 600);
        cFitData->cd();
        cFitData->DrawFrame(0., 0., 400., 2., "genuine tesp for pp; k* (MeV/c); C(k*)");
        fit_pp->SetLineColor(kRed); //same charge
        //fit_pipi->SetLineColor(kOrange); //different cherge
        fit_pp->SetNpx(1024);
        fit_pp->Draw("L same");
        cFitData->Write();


        TCanvas *cCanvasSource = new TCanvas(Form("cCanvasSource_%d", index_rep),Form("cCanvasSource_%d", index_rep),800, 600);
        cCanvasSource->cd();
        cCanvasSource->DrawFrame(0., 0., 50., 0.25, "Source functions for pp from script; r (fm); S(r)");
        fSp->SetLineColor(kViolet-1);
        fSp->SetLineStyle(2);
        fSp->SetNpx(100);
        fSp->Draw("L same");  
        cCanvasSource->Write();
    }

    hChi2Map->Write();

    outputFile->Close();
}