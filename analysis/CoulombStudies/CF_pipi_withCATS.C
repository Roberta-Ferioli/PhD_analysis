R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path


#include "/home/feriorob/DLM/install/include/CATS.h"
#include "/home/feriorob/DLM/install/include/CATSconstants.h"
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
//#include "/home/feriorob/PhD_analysis/analysis/utils.h" // contains some utility functions, such as SetGraphStyle, GetColor etc.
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
#include <TGraphErrors.h>
#include <vector>

void CF_pipi_withCATS()
{
    const double massPion = ParticleMass::MassPionPlusMinus;
    const double mu12=massPion/2.; // m1*m2/(m1+m2)
    const int nBins = 200;
    const double kmin = 0.;
    const double kmax = 400.;
    const double rmax = 100; //fm
    const int nRadBins = 100;
    std::vector<double> r0_values = {5.26,9.45,12.29};
    std::vector<int> colors = {kBlack,kBlue,kGreen+2};
    bool SameCharge=true;

    std::vector<TGraph*> CkGraphs;
    std::vector<TH1F*> SourceGraphs;

    for(int index_r=0; index_r<r0_values.size(); index_r++)
    {
        double r0 = r0_values[index_r];
        std::cout << "r0 = " << r0 << std::endl;

        CATS Kitty;
        Kitty.SetMomBins(nBins,kmin,kmax);
        Kitty.SetRedMass(mu12);

        if(SameCharge)
        {
            Kitty.SetQ1Q2(1); // 1 same charge; 0 neutral charge; -1
            Kitty.SetQuantumStatistics(true); // set it to true if you want quantum statistics
        }
        else
        {
            Kitty.SetQ1Q2(-1); // 1 same charge; 0 neutral charge; -1
            Kitty.SetQuantumStatistics(false); // set it to true if you want quantum statistics
        }
        DLM_CommonAnaFunctions AnalysisObject;
        AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

        AnalysisObject.SetUpCats_pipi(Kitty,"Gauss",0);
        Kitty.SetAnaSource(0, r0);

        if(!SameCharge){
            Kitty.SetQ1Q2(-1);
        }
        Kitty.KillTheCat(); 

        TGraph *gCFpipi = new TGraph(); 
        gCFpipi->SetName(("r_{0} = "+std::to_string(r0)+" fm").c_str());
        for (int i=0; i<nBins; i++){
            double CorrFuncValue=Kitty.GetCorrFun(i);
            double kstar = Kitty.GetMomentum(i);
            gCFpipi->SetPoint(i, kstar, CorrFuncValue);
        }
        CkGraphs.push_back(gCFpipi);

        TH1F *hSource = new TH1F(Form("Source_r_{0} = %f", r0), Form("Source_r_{0} = %f", r0), nRadBins, 0., rmax);
        hSource->SetName(("Source_r_{0} = "+std::to_string(r0)+" fm").c_str());
        for (unsigned short iRad=0; iRad<nRadBins; iRad++){
            double radius=hSource->GetXaxis()->GetBinCenter(iRad+1);
            double SourceValue=Kitty.EvaluateTheSource(0.,radius,0.);
            hSource->SetBinContent(iRad+1,SourceValue);
        }
        SourceGraphs.push_back(hSource);

    }

    TFile *fileOut = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipi_samecharge_withCATS.root","RECREATE");
    fileOut->cd();
    for(int index_r=0; index_r<r0_values.size(); index_r++)
    {
        CkGraphs[index_r]->SetLineColor(colors[index_r]);
        CkGraphs[index_r]->SetMarkerColor(colors[index_r]);
        SourceGraphs[index_r]->SetLineColor(colors[index_r]);
        SourceGraphs[index_r]->SetMarkerColor(colors[index_r]);
    }
    TCanvas *cSource = new TCanvas("cSource","cSource",800,600);
    cSource->cd();
    for(int index_r=0; index_r<r0_values.size(); index_r++)
    {
        if(index_r==0)
        {
            SourceGraphs[index_r]->Draw("HIST");    
        }
        else
        {
            SourceGraphs[index_r]->Draw("HIST SAME");
        }
    }
    cSource->BuildLegend();
    cSource->Write();

    TCanvas *cCF = new TCanvas("cCF","cCF",800,600);
    cCF->cd();
    for(int index_r=0; index_r<r0_values.size(); index_r++)
    {
        if(index_r==0)
        {
            CkGraphs[index_r]->GetXaxis()->SetTitle("k* (MeV/c)");
            CkGraphs[index_r]->GetYaxis()->SetTitle("C(k*)");
            CkGraphs[index_r]->SetMinimum(0.8);
            CkGraphs[index_r]->SetMaximum(2.);
            CkGraphs[index_r]->Draw("AL");
        }
        else
        {
            CkGraphs[index_r]->Draw("L SAME");
        }
    }
    cCF->BuildLegend();
    cCF->Write();
    fileOut->Close();
}