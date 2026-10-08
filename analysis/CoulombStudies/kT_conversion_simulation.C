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

void MakeRealKtDistributionSC(TRandom3& rand, TH1F *h_pT_real, TH1F *h_kT, int number_of_events=100000)
{
    for(int i_event=0; i_event<number_of_events; i_event++)
    {
        double pt1 =h_pT_real->GetRandom(&rand);
        double pt2 =h_pT_real->GetRandom(&rand);

        double phi1 = rand.Uniform(0., 2.*TMath::Pi());
        double phi2 = rand.Uniform(0., 2.*TMath::Pi());

        double px1 = pt1*cos(phi1);
        double py1 = pt1*sin(phi1);
        double px2 = pt2*cos(phi2);
        double py2 = pt2*sin(phi2);

        double k_T = sqrt((px1+px2)*(px1+px2) + (py1+py2)*(py1+py2))/2.;
        h_kT->Fill(k_T);
    }
}




void MakeRealKtDistributionMC(TRandom3& rand, TH1F *h_pT_realPlus, TH1F *h_pT_realMinus, TH1F *h_kT, int number_of_events=100000)
{
    for(int i_event=0; i_event<number_of_events; i_event++)
    {
        double pt1 =h_pT_realPlus->GetRandom(&rand);
        double pt2 =h_pT_realMinus->GetRandom(&rand);

        double phi1 = rand.Uniform(0., 2.*TMath::Pi());
        double phi2 = rand.Uniform(0., 2.*TMath::Pi());

        double px1 = pt1*cos(phi1);
        double py1 = pt1*sin(phi1);
        double px2 = pt2*cos(phi2);
        double py2 = pt2*sin(phi2);

        double k_T = sqrt((px1+px2)*(px1+px2) + (py1+py2)*(py1+py2))/2.;
        h_kT->Fill(k_T);
    }
}


void Simulate_kT_distribution(TRandom3& rand,TH1F *h_kT, int number_of_events=100000)
{
     for(int i_event=0; i_event<number_of_events; i_event++)
    {
        double px1 = rand.Uniform(-2000., 2000.);
        double py1 = rand.Uniform(-2000., 2000.);
        double pz1 = rand.Uniform(-1000., 1000.);
        double px2 = rand.Uniform(-2000., 2000.);
        double py2 = rand.Uniform(-2000., 2000.);
        double pz2 = rand.Uniform(-2000., 2000.);

        double k_T = sqrt((px1+px2)*(px1+px2) + (py1+py2)*(py1+py2))/2.;
        h_kT->Fill(k_T);
    }
}



void kT_conversion_simulation()
{
    int number_of_events = 100;
    TRandom3 rand(3);

    TFile *f_InputRun1 = new TFile("/home/feriorob/data/CoulombStudies/PionSpectra_pt_Run1PbPb.root", "READ");
    TH1F *h_pT_piPlus_GeV = (TH1F*)f_InputRun1->Get("Table 1/Hist1D_y1");
    TH1F *h_pT_piMinus_GeV = (TH1F*)f_InputRun1->Get("Table 1/Hist1D_y2");

    TH1F *h_pT_piPlus = new TH1F("h_pT_piPlus", "pT distribution of #pi^{+}", 2000, 0, 2000 ); //MeV/c
    TH1F *h_pT_piMinus = new TH1F("h_pT_piMinus", "pT distribution of #pi^{-}", 2000, 0, 2000 ); //MeV/c

    for(int i_bin=1; i_bin<=h_pT_piPlus_GeV->GetNbinsX(); i_bin++)
    {
        double pT = h_pT_piPlus_GeV->GetBinCenter(i_bin)*1000.; // convert to MeV/c
        double weight = h_pT_piPlus_GeV->GetBinContent(i_bin);
        h_pT_piPlus->Fill(pT, weight);
    }

    for(int i_bin=1; i_bin<=h_pT_piMinus_GeV->GetNbinsX(); i_bin++)
    {
        double pT = h_pT_piMinus_GeV->GetBinCenter(i_bin)*1000.; // convert to MeV/c
        double weight = h_pT_piMinus_GeV->GetBinContent(i_bin);
        h_pT_piMinus->Fill(pT, weight);
    }

    TH1F *h_kTreal_piPlus = new TH1F("h_kTreal_piPlus", "kT distribution of #pi^{+}", 2000, 0, 2000 ); //MeV/c
    TH1F *h_kTreal_piMinus = new TH1F("h_kTreal_piMinus", "kT distribution of #pi^{-}", 2000, 0, 2000 ); //MeV/c
    TH1F *h_kTreal_piPlus_minus = new TH1F("h_kTreal_piPlus_MixedCharge", "kT distribution of #pi^{+} and #pi^{-}", 2000, 0, 2000 ); //MeV/c

    MakeRealKtDistributionSC(rand, h_pT_piPlus, h_kTreal_piPlus, number_of_events);
    MakeRealKtDistributionSC(rand, h_pT_piMinus, h_kTreal_piMinus, number_of_events);
    MakeRealKtDistributionMC(rand, h_pT_piPlus, h_pT_piMinus, h_kTreal_piPlus_minus, number_of_events);


    //**************************Simulate kT distribution **************************************/
    TH1F *h_kT = new TH1F("h_kT", "kT distribution", 2000, 0, 2000 ); //simulated kt distribution assuming uniform p distribution (MeV/c)


    Simulate_kT_distribution(rand, h_kT, number_of_events);

    //**************************Save the histograms to a file **************************************/
    TFile *f_output = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/kT-KT_simulation.root", "RECREATE");
    f_output->cd();

    TCanvas *c1 = new TCanvas("realKt", "realKt", 800, 600);
    c1->cd();
    h_kTreal_piPlus->SetLineColor(kRed);
    h_kTreal_piMinus->SetLineColor(kBlue);
    h_kTreal_piPlus_minus->SetLineColor(kGreen+1);
    h_kT->SetLineColor(kBlack);

    h_kTreal_piPlus->Draw("HIST");
    h_kTreal_piMinus->Draw("HIST SAME");
    h_kTreal_piPlus_minus->Draw("HIST SAME");
    h_kT->Draw("HIST SAME");

    TLegend *legend = new TLegend(0.6, 0.7, 0.9, 0.9);
    legend->AddEntry(h_kTreal_piPlus, "#pi^{+} from real pT distribution", "l");
    legend->AddEntry(h_kTreal_piMinus, "#pi^{-} from real pT distribution", "l");
    legend->AddEntry(h_kTreal_piPlus_minus, "Mixed Charge from real pT distribution", "l");
    legend->AddEntry(h_kT, "Simulated kT distribution", "l");
    legend->Draw();
    c1->Write();

    h_kT->Write("h_kT_fromSimulation");
    f_output->Close();
}
