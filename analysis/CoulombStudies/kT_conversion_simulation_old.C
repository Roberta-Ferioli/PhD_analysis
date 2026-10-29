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
        double px1 = rand.Uniform(-1., 1.);
        double py1 = rand.Uniform(-1., 1.);
        double pz1 = rand.Uniform(-1., 1.);
        double px2 = rand.Uniform(-1., 1.);
        double py2 = rand.Uniform(-1., 1.);
        double pz2 = rand.Uniform(-1., 1.);

        double k_T = sqrt((px1+px2)*(px1+px2) + (py1+py2)*(py1+py2))/2.;
        h_kT->Fill(k_T);
    }
}

void ThreeParticle_kT_conversion(TRandom3& rand, TH1F *h_pT_real1, TH1F *h_pT_real2,
                                 TFile* outputFile, TString cahrgeType = "MixedCharge",
                                 int number_of_events = 1000000)
{

    TH1F *h_kT_3B = new TH1F(Form("h_kT3b_%s", cahrgeType.Data()), Form("h_kT3b_%s", cahrgeType.Data()), 80, 0, 1.); 
    TH1F *hkt12 = new TH1F(Form("h_kT12_%s", cahrgeType.Data()), Form("h_kT12_%s", cahrgeType.Data()), 80, 0, 1.);
    TH1F *hkt23 = new TH1F(Form("h_kT23_%s", cahrgeType.Data()), Form("h_kT23_%s", cahrgeType.Data()), 80, 0, 1.);
    TH1F *hkt13 = new TH1F(Form("h_kT13_%s", cahrgeType.Data()), Form("h_kT13_%s", cahrgeType.Data()), 80, 0, 1.);

    TH2F *h_kT_3B_vs_kT12 = new TH2F(Form("h_kT_vs_pT1_%s", cahrgeType.Data()), Form("h_kT_vs_pT1_%s", cahrgeType.Data()), 80, 0, 1., 80, 0, 1. ); 
    TH2F *h_kT_3B_vs_kT23 = new TH2F(Form("h_kT_vs_pT2_%s", cahrgeType.Data()), Form("h_kT_vs_pT2_%s", cahrgeType.Data()), 80, 0, 1., 80, 0, 1. ); 
    TH2F *h_kT_3B_vs_kT13 = new TH2F(Form("h_kT_vs_pT3_%s", cahrgeType.Data()), Form("h_kT_vs_pT3_%s", cahrgeType.Data()), 80, 0, 1., 80, 0, 1. );

    for (int i_event=0; i_event<number_of_events; i_event++)
    {
        double pt1 =h_pT_real1->GetRandom(&rand);
        double pt2 =h_pT_real2->GetRandom(&rand);
        double pt3 =h_pT_real2->GetRandom(&rand);

        double phi1 = rand.Uniform(0., 2.*TMath::Pi());
        double phi2 = rand.Uniform(0., 2.*TMath::Pi());
        double phi3 = rand.Uniform(0., 2.*TMath::Pi());

        double px1 = pt1*cos(phi1);
        double py1 = pt1*sin(phi1);
        double px2 = pt2*cos(phi2);
        double py2 = pt2*sin(phi2);
        double px3 = pt3*cos(phi3);
        double py3 = pt3*sin(phi3);

        double k_T = sqrt((px1+px2+px3)*(px1+px2+px3) + (py1+py2+py3)*(py1+py2+py3))/3.;
        h_kT_3B->Fill(k_T);
     
        double k_t12 = sqrt((px1+px2)*(px1+px2) + (py1+py2)*(py1+py2))/2.;
        double k_t23 = sqrt((px2+px3)*(px2+px3) + (py2+py3)*(py2+py3))/2.;
        double k_t13 = sqrt((px1+px3)*(px1+px3) + (py1+py3)*(py1+py3))/2.;

        hkt12->Fill(k_t12);
        hkt23->Fill(k_t23);
        hkt13->Fill(k_t13);

        h_kT_3B_vs_kT12->Fill(k_t12, k_T);
        h_kT_3B_vs_kT23->Fill(k_t23, k_T);
        h_kT_3B_vs_kT13->Fill(k_t13, k_T);

    }
    outputFile->cd();
    h_kT_3B_vs_kT12->GetXaxis()->SetTitle("k12_{T} (GeV/c)");
    h_kT_3B_vs_kT12->GetYaxis()->SetTitle("K3_{T} (GeV/c)");
    h_kT_3B_vs_kT23->GetXaxis()->SetTitle("k23_{T} (GeV/c)");
    h_kT_3B_vs_kT23->GetYaxis()->SetTitle("K3_{T} (GeV/c)");
    h_kT_3B_vs_kT13->GetXaxis()->SetTitle("k13_{T} (GeV/c)");
    h_kT_3B_vs_kT13->GetYaxis()->SetTitle("K3_{T} (GeV/c)");

    hkt12->GetXaxis()->SetTitle("k12_{T} (GeV/c)");
    hkt23->GetXaxis()->SetTitle("k23_{T} (GeV/c)");
    hkt13->GetXaxis()->SetTitle("k13_{T} (GeV/c)");
    h_kT_3B->GetXaxis()->SetTitle("K3_{T} (GeV/c)");
    hkt12->Write();
    hkt23->Write();
    hkt13->Write();

    h_kT_3B->Write();
    h_kT_3B_vs_kT12->Write();
    h_kT_3B_vs_kT23->Write();
    h_kT_3B_vs_kT13->Write();
}



void kT_conversion_simulation()
{
    int number_of_events = 1000000;
    TRandom3 rand(3);

    TFile *f_InputRun1 = new TFile("/home/feriorob/data/CoulombStudies/PionSpectra_pt_Run1PbPb.root", "READ");
    TH1F *h_pT_piPlus = (TH1F*)f_InputRun1->Get("Table 1/Hist1D_y1");
    TH1F *h_pT_piMinus = (TH1F*)f_InputRun1->Get("Table 1/Hist1D_y2");


    TH1F *h_kTreal_piPlus = new TH1F("h_kTreal_piPlus", "kT distribution of #pi^{+}", 80, 0, 1.); //GeV/c
    TH1F *h_kTreal_piMinus = new TH1F("h_kTreal_piMinus", "kT distribution of #pi^{-}", 80, 0, 1); //GeV/c
    TH1F *h_kTreal_piPlus_minus = new TH1F("h_kTreal_piPlus_MixedCharge", "kT distribution of #pi^{+} and #pi^{-}", 80, 0, 1. ); //GeV/c

    MakeRealKtDistributionSC(rand, h_pT_piPlus, h_kTreal_piPlus, number_of_events);
    MakeRealKtDistributionSC(rand, h_pT_piMinus, h_kTreal_piMinus, number_of_events);
    MakeRealKtDistributionMC(rand, h_pT_piPlus, h_pT_piMinus, h_kTreal_piPlus_minus, number_of_events);


    //**************************Simulate kT distribution **************************************/
    /*TH1F *h_kT = new TH1F("h_kT", "kT distribution", 40, 0, 1000 ); //simulated kt distribution assuming uniform p distribution (GeV/c)

    Simulate_kT_distribution(rand, h_kT, number_of_events);*/

    //**************************Save the histograms to a file **************************************/
    TFile *f_output = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/kT-KT_simulation2.root", "RECREATE");
    f_output->cd();

    TCanvas *c1 = new TCanvas("realKt", "realKt", 800, 600);
    c1->cd();
    h_kTreal_piPlus->SetLineColor(kRed);
    h_kTreal_piMinus->SetLineColor(kBlue);
    h_kTreal_piPlus_minus->SetLineColor(kGreen+1);
    //h_kT->SetLineColor(kBlack);

    h_kTreal_piPlus->Draw("HIST");
    h_kTreal_piMinus->Draw("HIST SAME");
    h_kTreal_piPlus_minus->Draw("HIST SAME");
    //h_kT->Draw("HIST SAME");

    TLegend *legend = new TLegend(0.6, 0.7, 0.9, 0.9);
    legend->AddEntry(h_kTreal_piPlus, "#pi^{+} from real pT distribution", "l");
    legend->AddEntry(h_kTreal_piMinus, "#pi^{-} from real pT distribution", "l");
    legend->AddEntry(h_kTreal_piPlus_minus, "Mixed Charge from real pT distribution", "l");
    //legend->AddEntry(h_kT, "Simulated kT distribution", "l");
    legend->Draw();
    c1->Write();

    h_pT_piPlus->Write("h_pT_piPlus");
    h_pT_piMinus->Write("h_pT_piMinus");
    h_kTreal_piPlus->Write("h_kTreal_piPlus");
    h_kTreal_piMinus->Write("h_kTreal_piMinus");
    h_kTreal_piPlus_minus->Write("h_kTreal_piPlus_minus");

    ThreeParticle_kT_conversion(rand, h_pT_piPlus, h_pT_piMinus, f_output, "MixedCharge", number_of_events);
    ThreeParticle_kT_conversion(rand, h_pT_piPlus, h_pT_piPlus,  f_output, "SameCharge",  number_of_events);


    f_output->Close();
}
