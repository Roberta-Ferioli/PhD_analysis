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


void CF_pipi_SingleFit_kstarDep()
{
    double f_LL_array[6] = {0.074772, 0.050456, 0.037109, 0.029233, 0.024373, 0.021073};

    double f_hadsqaured_array[6] = {0.10703, 0.13583, 0.16822, 0.1984, 0.22202, 0.24254};
    double f_had_array[6] = {0., 0., 0., 0., 0., 0.};
    for (int i = 0; i < 6; i++)
    {
        f_had_array[i] = std::pow(f_hadsqaured_array[i], 0.5);
    }

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root", "read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC->Get("hWFpipi"); // WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root", "read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC->Get("hWFpipi");
    hWF_MC = h_WF_mc;

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root", "read");

    TFile *InputPurityFile = new TFile("/home/feriorob/coulomb3b/data/pair_purities.root", "read");
    TFile *InputFracDCA = new TFile("/home/feriorob/coulomb3b/data/pair_frac.root", "read");
    TGraph *gPairFrac_sc = (TGraph*)InputFracDCA->Get("gPairFrac_sc");
    TGraph *gPairFrac_mc = (TGraph*)InputFracDCA->Get("gPairFrac_oc");

    for (int i = 0; i < 6; i++)
    {
        TString graphNameSc = Form("Table 1/Graph1D_y%d", i + 1);
        TString graphNameMc = Form("Table 2/Graph1D_y%d", i + 1);

        TGraphErrors *gCF_sc_GeV = (TGraphErrors*)InputDataFile->Get(graphName);
         if (!gCF)
        {
            std::cout << "Error: graph " << graphName << " not found" << std::endl;
            continue;
        }

        const int nPoints = gCF->GetN();

        TGraphErrors *gData_SC = new TGraphErrors(nPoints);
        gData_SC->SetName(Form("gData_SC_%d", i));
        gData_SC->SetTitle(Form("gData_SC_%d", i));

        for (int j = 0; j < nPoints; j++)
        {
            double x, y;
            gCF->GetPoint(j, x, y);

            double kstar = x * 1000. / 2.;        // qinv GeV/c -> k* MeV/c
            double ex    = gCF->GetErrorX(j) * 1000. / 2.;
            double ey    = gCF->GetErrorY(j);

            gData_SC->SetPoint(j, kstar, y);
            gData_SC->SetPointError(j, ex, ey);
        }
       


        double f_LL  = f_LL_array[i];
        double f_had = f_had_array[i];
    }
}


