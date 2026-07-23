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


TF1* getRealCF(TGraph *g, const char* name, double xmin,double xmax,double norm, double lambdaFlat)
{
    TF1* CF_func = new TF1(name,
        [g](double *x, double *p) {
            double fgen = g->Eval(x[0], 0, "S"); 
            return p[0] * ((1.0 - p[1]) * fgen + p[1]);
        },
        xmin, xmax, 2);

    CF_func->SetParNames("norm", "lambdaFlat");
    CF_func->SetParameters(norm, lambdaFlat);
    return CF_func;
}


void plotMartinSource()
{
    std::vector<double> x, y1, y2, y3;
    std::vector<double> x_2, y1_2, y2_2, y3_2;

    std::ifstream infile("/home/feriorob/data/CoulombStudies/pi+pi+pi+_3B_source_cut5fm.dat");
    if (!infile.is_open()) {
        std::cerr << "Errore: impossibile aprire il primo file .dat" << std::endl;
        return;
    }

    std::ifstream infile2("/home/feriorob/data/CoulombStudies/pi+pi+pi+_3B_source_cut25fm.dat");
    if (!infile2.is_open()) {
        std::cerr << "Errore: impossibile aprire il secondo file .dat" << std::endl;
        return;
    }

    TFile *dataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");

    TH1F *hData_qinv_SC = (TH1F*)dataFile -> Get("Table 6/Hist1D_y1");  //table 1= same charge
    TH1F *hSystErrData_SC = (TH1F*)dataFile -> Get("Table 6/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)dataFile -> Get("Table 6/Hist1D_y1_e1");

    //put errors on bin contents
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){ 
        double systErr = hSystErrData_SC->GetBinContent(idexBin);
        double statErr = hStatErrData_SC->GetBinContent(idexBin);
        double totalErr = sqrt(systErr*systErr + statErr*statErr);
        hData_qinv_SC->SetBinError(idexBin, totalErr);
    }
    TH1F *hData_SC = new TH1F("hData","hData",hData_qinv_SC->GetNbinsX(),hData_qinv_SC->GetXaxis()->GetXmin()*1000.,hData_qinv_SC->GetXaxis()->GetXmax()*1000.);
    for (int idexBin=1; idexBin<=hData_qinv_SC->GetNbinsX(); idexBin++){
        hData_SC->SetBinContent(idexBin,hData_qinv_SC->GetBinContent(idexBin));
        hData_SC->SetBinError(idexBin,hData_qinv_SC->GetBinError(idexBin));
    }

    // --- Lettura primo file ---
    std::string header;
    std::getline(infile, header); // salta intestazione

    double xi, y1i, y2i, y3i;
    while (infile >> xi >> y1i >> y2i >> y3i) {
        x.push_back(xi);
        y1.push_back(y1i);
        y2.push_back(y2i);
        y3.push_back(y3i);
    }
    infile.close();

    int n = x.size();
    std::cout << "Letti " << n << " punti dal primo file" << std::endl;

    // --- Lettura secondo file ---
    std::string header2;
    std::getline(infile2, header2); // salta intestazione

    double xi2, y1i2, y2i2, y3i2;
    while (infile2 >> xi2 >> y1i2 >> y2i2 >> y3i2) {
        x_2.push_back(xi2);
        y1_2.push_back(y1i2);
        y2_2.push_back(y2i2);
        y3_2.push_back(y3i2);
    }
    infile2.close();

    int n2 = x_2.size();
    std::cout << "Letti " << n2 << " punti dal secondo file" << std::endl;

    // Crea i TGraph del primo file
    TGraph *g1 = new TGraph(n, &x[0], &y1[0]);
    TGraph *g2 = new TGraph(n, &x[0], &y2[0]);
    TGraph *g3 = new TGraph(n, &x[0], &y3[0]);

    // Crea i TGraph del secondo file
    TGraph *g1_2 = new TGraph(n2, &x_2[0], &y1_2[0]);
    TGraph *g2_2 = new TGraph(n2, &x_2[0], &y2_2[0]);
    TGraph *g3_2 = new TGraph(n2, &x_2[0], &y3_2[0]);

    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipipi.root", "RECREATE");

    // Stile grafici primo file (linea continua, marker pieno)
    g1->SetLineColor(kRed);
    g1->SetMarkerColor(kRed);
    g1->SetMarkerStyle(20);
    g1->SetLineWidth(2);
    g1->SetTitle("kmax = 70, cut =5fm");

    g2->SetLineColor(kOrange);
    g2->SetMarkerColor(kOrange);
    g2->SetMarkerStyle(21);
    g2->SetLineWidth(2);
    g2->SetTitle("kmax = 130, cut =5fm");

    g3->SetLineColor(kAzure+2);
    g3->SetMarkerColor(kAzure+2);
    g3->SetMarkerStyle(22);
    g3->SetLineWidth(2);
    g3->SetTitle("kmax = 100, cut =5fm");

    // Stile grafici secondo file (linea tratteggiata, marker vuoto, stessi colori)
    g1_2->SetLineColor(kRed+2);
    g1_2->SetMarkerColor(kRed+2);
    g1_2->SetMarkerStyle(24);
    g1_2->SetLineStyle(2);
    g1_2->SetLineWidth(2);
    g1_2->SetTitle("kmax = 70, cut =25fm");

    g2_2->SetLineColor(kOrange+2);
    g2_2->SetMarkerColor(kOrange+2);
    g2_2->SetMarkerStyle(25);
    g2_2->SetLineStyle(2);
    g2_2->SetLineWidth(2);
    g2_2->SetTitle("kmax = 130, cut =25fm");

    g3_2->SetLineColor(kAzure+4);
    g3_2->SetMarkerColor(kAzure+4);
    g3_2->SetMarkerStyle(26);
    g3_2->SetLineStyle(2);
    g3_2->SetLineWidth(2);
    g3_2->SetTitle("kmax = 100 , cut =25fm");

    // Canvas
    TCanvas *c1 = new TCanvas("c1", "3B CF", 900, 700);

    // TMultiGraph per combinare tutto
    TMultiGraph *mg = new TMultiGraph();
    mg->Add(g1, "LP");
    //mg->Add(g2, "LP");
    //mg->Add(g3, "LP");
    mg->Add(g1_2, "LP");
    //mg->Add(g2_2, "LP");
    //mg->Add(g3_2, "LP");

    mg->SetTitle("Comparison CF;Q3 (MeV/c) ;C_{#pi^{+}#pi^{+}#pi^{+}}");
    mg->Draw("A");

    hData_SC->SetMarkerStyle(20);
    hData_SC->SetMarkerColor(kBlack);
    hData_SC->SetLineColor(kBlack);
    hData_SC->Draw("same PL");

    // Legenda
    TLegend *leg = new TLegend(0.65, 0.6, 0.9, 0.9);
    leg->AddEntry(hData_SC, "Data", "lp");
    leg->AddEntry(g1, "kmax = 70, cut =5fm", "lp");
    leg->AddEntry(g1_2, "kmax = 70, cut =25fm", "lp");
    leg->Draw();

    c1->Write();
    outputFile->Close();
}