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
#include <TMultiGraph.h>
#include <TLegend.h>
#include <TLatex.h>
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


// -----------------------------------------------------------------------
// Struttura per contenere i dati letti da un file .dat di Martin:
// colonna 0 = x, colonne 1..8 = le 8 funzioni y in funzione di x
// -----------------------------------------------------------------------
struct DatData {
    std::vector<double> x;
    std::vector<double> y[8];
};

// Legge un file .dat: le prime 4 righe sono intestazione, poi 9 colonne
// (x, y1, y2, ..., y8) per riga.
bool readDatFile(const char* path, DatData &data)
{
    std::ifstream infile(path);
    std::cout << "Leggo il file " << path << std::endl;
    if (!infile.is_open()) {
        std::cerr << "Errore: impossibile aprire il file " << path << std::endl;
        return false;
    }

    std::string line;
    for (int i = 0; i < 4; i++) std::getline(infile, line); // salta le 4 righe di intestazione

    double xi, yi[8];
    while (infile >> xi >> yi[0] >> yi[1] >> yi[2] >> yi[3] >> yi[4] >> yi[5] >> yi[6] >> yi[7]) {
        data.x.push_back(xi);
        for (int c = 0; c < 8; c++) data.y[c].push_back(yi[c]);
    }
    infile.close();

    std::cout << "Letti " << data.x.size() << " punti dal file " << path << std::endl;
    return true;
}

// Costruisce la funzione del modello totale: p0 * ((1-p1)*fgen(x) + p1)
TF1* getRealCF(TGraph *g, const char* name, double xmin, double xmax, double norm, double lambdaFlat)
{
    std::cout << "Costruisco la funzione di correlazione totale: " << name << std::endl;
    TF1* CF_func = new TF1(name,
        [g](double *x, double *p) {
            double fgen = g->Eval(x[0], 0, "S");
            return p[0] * ((1.0 - p[1]) * fgen + p[1]);
        },
        xmin, xmax, 2);

    CF_func->SetParNames("norm", "lambdaFlat");
    CF_func->SetParameters(norm, lambdaFlat);
    std::cout << "Funzione di correlazione totale costruita: " << name << std::endl;
    return CF_func;
}

// Costruisce la componente flat: p0 * p1
TF1* getFlatCF(const char* name, double xmin, double xmax, double norm, double lambdaFlat)
{
    std::cout << "Costruisco la componente flat della funzione di correlazione: " << name << std::endl;
    TF1* CF_flat = new TF1(name, [](double *x, double *p) { return p[0] * p[1]; }, xmin, xmax, 2);
    CF_flat->SetParameters(norm, lambdaFlat);
    std::cout << "Componente flat costruita: " << name << std::endl;
    return CF_flat;
}


void plotMartinSource()
{
    double norm = 1.0;           // Normalizzazione della funzione di correlazione
    double lambdaGenData = 0.8;  // Lambda da purezza e frazione primaria

    double fractionCut5fm  = 0.122; // frazione di pioni da risonanze con c*tau > 5 fm (ThermalFIST)
    double fractionCut25fm = 0.0342; // frazione di pioni da risonanze con c*tau > 25 fm (ThermalFIST)

    // NB: la stessa formula "3-body" viene usata sia per C3p (SC) sia per C2p1m (MC),
    // dato che entrambi i casi sono combinazioni di 3 pioni.
    double lambdaGen3B5fm  = pow(lambdaGenData * (1.0 - fractionCut5fm)  * (1.0 - fractionCut5fm),  1.5);
    double lambdaGen3B25fm = pow(lambdaGenData * (1.0 - fractionCut25fm) * (1.0 - fractionCut25fm), 1.5);
    std::cout << "Lambda 3B per cut 5fm: "  << lambdaGen3B5fm  << std::endl;
    std::cout << "Lambda 3B per cut 25fm: " << lambdaGen3B25fm << std::endl;

    double lambdaFlat3B5fm  = 1.0 - lambdaGen3B5fm;
    double lambdaFlat3B25fm = 1.0 - lambdaGen3B25fm;

    std::cout << "Lambda flat 3B per cut 5fm: "  << lambdaFlat3B5fm  << std::endl;
    std::cout << "Lambda flat 3B per cut 25fm: " << lambdaFlat3B25fm << std::endl;

    //*************************+ Lettura file Martin ***********************+/
    const char* pathC3p_5    = "/home/feriorob/data/CoulombStudies/MartinData_September/C3p_5.dat";
    const char* pathC3p_25   = "/home/feriorob/data/CoulombStudies/MartinData_September/C3p_25.dat";
    const char* pathC2p1m_5  = "/home/feriorob/data/CoulombStudies/MartinData_September/C2p1m_5.dat";
    const char* pathC2p1m_25 = "/home/feriorob/data/CoulombStudies/MartinData_September/C2p1m_25.dat";

    DatData data_C3p_5, data_C3p_25, data_C2p1m_5, data_C2p1m_25;

    if (!readDatFile(pathC3p_5,    data_C3p_5))    return;
    if (!readDatFile(pathC3p_25,   data_C3p_25))   return;
    if (!readDatFile(pathC2p1m_5,  data_C2p1m_5))  return;
    if (!readDatFile(pathC2p1m_25, data_C2p1m_25)) return;

    //*************************+ File dati sperimentali ***********************+/
    TFile *dataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root", "read");

    TH1F *hData_qinv_SC   = (TH1F*)dataFile->Get("Table 6/Hist1D_y1");   // table 6 = same charge
    TH1F *hSystErrData_SC = (TH1F*)dataFile->Get("Table 6/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)dataFile->Get("Table 6/Hist1D_y1_e1");

    TH1F *hData_qinv_MC   = (TH1F*)dataFile->Get("Table 12/Hist1D_y1");  // table 12 = mixed charge
    TH1F *hSystErrData_MC = (TH1F*)dataFile->Get("Table 12/Hist1D_y1_e2");
    TH1F *hStatErrData_MC = (TH1F*)dataFile->Get("Table 12/Hist1D_y1_e1");

    // errori totali sui bin
    for (int idexBin = 1; idexBin <= hData_qinv_SC->GetNbinsX(); idexBin++) {
        double systErr = hSystErrData_SC->GetBinContent(idexBin);
        double statErr = hStatErrData_SC->GetBinContent(idexBin);
        hData_qinv_SC->SetBinError(idexBin, sqrt(systErr * systErr + statErr * statErr));
    }
    for (int idexBin = 1; idexBin <= hData_qinv_MC->GetNbinsX(); idexBin++) {
        double systErr = hSystErrData_MC->GetBinContent(idexBin);
        double statErr = hStatErrData_MC->GetBinContent(idexBin);
        hData_qinv_MC->SetBinError(idexBin, sqrt(systErr * systErr + statErr * statErr));
    }

    TH1F *hData_SC = new TH1F("hData_SC", "hData_SC", hData_qinv_SC->GetNbinsX(),
        hData_qinv_SC->GetXaxis()->GetXmin() * 1000., hData_qinv_SC->GetXaxis()->GetXmax() * 1000.);
    for (int idexBin = 1; idexBin <= hData_qinv_SC->GetNbinsX(); idexBin++) {
        hData_SC->SetBinContent(idexBin, hData_qinv_SC->GetBinContent(idexBin));
        hData_SC->SetBinError(idexBin, hData_qinv_SC->GetBinError(idexBin));
    }

    TH1F *hData_MC = new TH1F("hData_MC", "hData_MC", hData_qinv_MC->GetNbinsX(),
        hData_qinv_MC->GetXaxis()->GetXmin() * 1000., hData_qinv_MC->GetXaxis()->GetXmax() * 1000.);
    for (int idexBin = 1; idexBin <= hData_qinv_MC->GetNbinsX(); idexBin++) {
        hData_MC->SetBinContent(idexBin, hData_qinv_MC->GetBinContent(idexBin));
        hData_MC->SetBinError(idexBin, hData_qinv_MC->GetBinError(idexBin));
    }

    std::cout << "Dati sperimentali caricati e processati." << std::endl;

    //*************************+ TGraph delle colonne 2 e 3 (le prime due y) di ogni file ***********************+/
    // Convenzione colonne nel file: col1 = x, col2 = y[0], col3 = y[1]
    // C3p (confrontato con SC)
    TGraph *g_C3p_5_col2  = new TGraph(data_C3p_5.x.size(),  &data_C3p_5.x[0],  &data_C3p_5.y[0][0]);
    TGraph *g_C3p_5_col3  = new TGraph(data_C3p_5.x.size(),  &data_C3p_5.x[0],  &data_C3p_5.y[1][0]);
    TGraph *g_C3p_25_col2 = new TGraph(data_C3p_25.x.size(), &data_C3p_25.x[0], &data_C3p_25.y[0][0]);
    TGraph *g_C3p_25_col3 = new TGraph(data_C3p_25.x.size(), &data_C3p_25.x[0], &data_C3p_25.y[1][0]);

    std::cout << "TGraph costruiti per C3p." << std::endl;

    // C2p1m (confrontato con MC)
    TGraph *g_C2p1m_5_col2  = new TGraph(data_C2p1m_5.x.size(),  &data_C2p1m_5.x[0],  &data_C2p1m_5.y[0][0]);
    TGraph *g_C2p1m_5_col3  = new TGraph(data_C2p1m_5.x.size(),  &data_C2p1m_5.x[0],  &data_C2p1m_5.y[1][0]);
    TGraph *g_C2p1m_25_col2 = new TGraph(data_C2p1m_25.x.size(), &data_C2p1m_25.x[0], &data_C2p1m_25.y[0][0]);
    TGraph *g_C2p1m_25_col3 = new TGraph(data_C2p1m_25.x.size(), &data_C2p1m_25.x[0], &data_C2p1m_25.y[1][0]);

    std::cout << "TGraph costruiti per C2p1m." << std::endl;

    if (data_C3p_5.x.empty() ||
        data_C3p_25.x.empty() ||
        data_C2p1m_5.x.empty() ||
            data_C2p1m_25.x.empty()) {

            std::cerr << "Errore: almeno uno dei file non contiene dati." << std::endl;
            return;
    }

    double xmin_C3p   = data_C3p_5.x.front();
    std::cout << "xmin_C3p: " << xmin_C3p << std::endl;
    double xmax_C3p   = data_C3p_5.x.back();
    std::cout << "xmax_C3p: " << xmax_C3p << std::endl;
    double xmin_C2p1m = data_C2p1m_5.x.front();
    std::cout << "xmin_C2p1m: " << xmin_C2p1m << std::endl;
    double xmax_C2p1m = data_C2p1m_5.x.back();
    std::cout << "xmax_C2p1m: " << xmax_C2p1m << std::endl;

    //*************************+ Modelli totali e flat ***********************+/
    // 4 modelli totali per plot: uno per ciascuna combinazione (col2/col3) x (5fm/25fm)
    std::cout << "Costruisco i modelli totali e flat." << std::endl;
    TF1* CF_func_C3p_col2_5fm  = getRealCF(g_C3p_5_col2,  "CF_func_C3p_col2_5fm",  xmin_C3p, xmax_C3p, norm, lambdaFlat3B5fm);
    TF1* CF_func_C3p_col3_5fm  = getRealCF(g_C3p_5_col3,  "CF_func_C3p_col3_5fm",  xmin_C3p, xmax_C3p, norm, lambdaFlat3B5fm);
    TF1* CF_func_C3p_col2_25fm = getRealCF(g_C3p_25_col2, "CF_func_C3p_col2_25fm", xmin_C3p, xmax_C3p, norm, lambdaFlat3B25fm);
    TF1* CF_func_C3p_col3_25fm = getRealCF(g_C3p_25_col3, "CF_func_C3p_col3_25fm", xmin_C3p, xmax_C3p, norm, lambdaFlat3B25fm);

    TF1* CF_func_C2p1m_col2_5fm  = getRealCF(g_C2p1m_5_col2,  "CF_func_C2p1m_col2_5fm",  xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B5fm);
    TF1* CF_func_C2p1m_col3_5fm  = getRealCF(g_C2p1m_5_col3,  "CF_func_C2p1m_col3_5fm",  xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B5fm);
    TF1* CF_func_C2p1m_col2_25fm = getRealCF(g_C2p1m_25_col2, "CF_func_C2p1m_col2_25fm", xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B25fm);
    TF1* CF_func_C2p1m_col3_25fm = getRealCF(g_C2p1m_25_col3, "CF_func_C2p1m_col3_25fm", xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B25fm);
    std::cout << "Modelli totali costruiti." << std::endl;

    for (TF1* f : {CF_func_C3p_col2_5fm, CF_func_C3p_col3_5fm}) { f->FixParameter(0, norm); f->FixParameter(1, lambdaFlat3B5fm); }
    for (TF1* f : {CF_func_C3p_col2_25fm, CF_func_C3p_col3_25fm}) { f->FixParameter(0, norm); f->FixParameter(1, lambdaFlat3B25fm); }
    for (TF1* f : {CF_func_C2p1m_col2_5fm, CF_func_C2p1m_col3_5fm}) { f->FixParameter(0, norm); f->FixParameter(1, lambdaFlat3B5fm); }
    for (TF1* f : {CF_func_C2p1m_col2_25fm, CF_func_C2p1m_col3_25fm}) { f->FixParameter(0, norm); f->FixParameter(1, lambdaFlat3B25fm); }
    std::cout << "Modelli totali costruiti 2." << std::endl;

    // La componente flat e' la stessa per col2 e col3 dello stesso file (dipende solo dal cut),
    // quindi restano 2 curve flat per plot (5fm, 25fm).
    TF1* CF_flat_3B_5fm_C3p    = getFlatCF("CF_flat_3B_5fm_C3p",    xmin_C3p,   xmax_C3p,   norm, lambdaFlat3B5fm);
    TF1* CF_flat_3B_25fm_C3p   = getFlatCF("CF_flat_3B_25fm_C3p",   xmin_C3p,   xmax_C3p,   norm, lambdaFlat3B25fm);
    TF1* CF_flat_3B_5fm_C2p1m  = getFlatCF("CF_flat_3B_5fm_C2p1m",  xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B5fm);
    TF1* CF_flat_3B_25fm_C2p1m = getFlatCF("CF_flat_3B_25fm_C2p1m", xmin_C2p1m, xmax_C2p1m, norm, lambdaFlat3B25fm);

    std::cout << "Modelli flat costruiti 3 ." << std::endl;

    //*************************+ Stile ***********************+/
    // Stili di linea: 5fm -> 1 (solida), 25fm -> 7. Sfumature diverse per col2/col3.
    const int STYLE_5FM  = 1;
    const int STYLE_25FM = 9;

    // Curve "modello originale" (dati grezzi, col2/col3): rosso, sfumature diverse per colonna
    auto styleRaw = [&](TGraph* g, int colorShade, int lstyle, const char* title){
        g->SetLineColor(colorShade); g->SetLineWidth(2); g->SetLineStyle(lstyle); g->SetTitle(title);
    };
    g_C3p_5_col2->SetLineColor(kRed); g_C3p_5_col2->SetLineWidth(2); g_C3p_5_col2->SetLineStyle(STYLE_5FM); g_C3p_5_col2->SetTitle("C3p, col2, cut = 5fm");
    g_C3p_5_col3->SetLineColor(kRed+2); g_C3p_5_col3->SetLineWidth(2); g_C3p_5_col3->SetLineStyle(STYLE_5FM); g_C3p_5_col3->SetTitle("C3p, col3, cut = 5fm");
    g_C3p_25_col2->SetLineColor(kRed+2); g_C3p_25_col2->SetLineWidth(2); g_C3p_25_col2->SetLineStyle(STYLE_25FM); g_C3p_25_col2->SetTitle("C3p, col2, cut = 25fm");
    g_C3p_25_col3->SetLineColor(kOrange); g_C3p_25_col3->SetLineWidth(2); g_C3p_25_col3->SetLineStyle(STYLE_25FM); g_C3p_25_col3->SetTitle("C3p, col3, cut = 25fm");

    g_C2p1m_5_col2->SetLineColor(kRed); g_C2p1m_5_col2->SetLineWidth(2); g_C2p1m_5_col2->SetLineStyle(STYLE_5FM); g_C2p1m_5_col2->SetTitle("C2p1m, col2, cut = 5fm");
    g_C2p1m_5_col3->SetLineColor(kRed+2); g_C2p1m_5_col3->SetLineWidth(2); g_C2p1m_5_col3->SetLineStyle(STYLE_5FM); g_C2p1m_5_col3->SetTitle("C2p1m, col3, cut = 5fm");
    g_C2p1m_25_col2->SetLineColor(kRed+2); g_C2p1m_25_col2->SetLineWidth(2); g_C2p1m_25_col2->SetLineStyle(STYLE_25FM); g_C2p1m_25_col2->SetTitle("C2p1m, col2, cut = 25fm");
    //g_C2p1m_25_col3->SetLineColor(kOrange); g_C2p1m_25_col3->SetLineWidth(2); g_C2p1m_25_col3->SetLineStyle(STYLE_25FM); g_C2p1m_25_col3->SetTitle("C２p１ｍ, col3, cut = ２５fm");

    // Modelli totali: azzurro (Azure), sfumature diverse per colonna, stile per cut
    auto styleModel = [&](TF1* f, int colorShade, int lstyle){
        f->SetLineColor(colorShade); f->SetLineWidth(2); f->SetLineStyle(lstyle);
    };

    

    CF_func_C3p_col2_5fm->SetLineColor(kAzure + 1); CF_func_C3p_col2_5fm->SetLineWidth(2); CF_func_C3p_col2_5fm->SetLineStyle(STYLE_5FM); CF_func_C3p_col2_5fm->SetTitle("C3p, col2, cut = 5fm");
    CF_func_C3p_col3_5fm->SetLineColor(kAzure +10); CF_func_C3p_col3_5fm->SetLineWidth(2); CF_func_C3p_col3_5fm->SetLineStyle(STYLE_5FM); CF_func_C3p_col3_5fm->SetTitle("C3p, col3, cut = 5fm");
    CF_func_C3p_col2_25fm->SetLineColor(kBlue); CF_func_C3p_col2_25fm->SetLineWidth(2); CF_func_C3p_col2_25fm->SetLineStyle(STYLE_25FM); CF_func_C3p_col2_25fm->SetTitle("C3p, col2, cut = 25fm");
    CF_func_C3p_col3_25fm->SetLineColor(kAzure -9); CF_func_C3p_col3_25fm->SetLineWidth(2); CF_func_C3p_col3_25fm->SetLineStyle(STYLE_25FM); CF_func_C3p_col3_25fm->SetTitle("C3p, col3, cut = 25fm");

    CF_func_C2p1m_col2_5fm->SetLineColor(kAzure + 1); CF_func_C2p1m_col2_5fm->SetLineWidth(2); CF_func_C2p1m_col2_5fm->SetLineStyle(STYLE_5FM); CF_func_C2p1m_col2_5fm->SetTitle("C2p1m, col2, cut = 5fm");
    CF_func_C2p1m_col3_5fm->SetLineColor(kAzure +10); CF_func_C2p1m_col3_5fm->SetLineWidth(2); CF_func_C2p1m_col3_5fm->SetLineStyle(STYLE_5FM); CF_func_C2p1m_col3_5fm->SetTitle("C2p1m, col3, cut = 5fm");
    CF_func_C2p1m_col2_25fm->SetLineColor(kBlue); CF_func_C2p1m_col2_25fm->SetLineWidth(2); CF_func_C2p1m_col2_25fm->SetLineStyle(STYLE_25FM); CF_func_C2p1m_col2_25fm->SetTitle("C2p1m, col2, cut = 25fm");
    CF_func_C2p1m_col3_25fm->SetLineColor(kAzure -9); CF_func_C2p1m_col3_25fm->SetLineWidth(2); //CF_func_C2p1m_col3_25fm->SetLineStyle(STYLE_25FM); CF_func_C2p1m_col3_25fm->SetTitle("C２p１ｍ, col3, cut = ２５fm");

    // Flat: verde, stile per cut
    CF_flat_3B_5fm_C3p->SetLineColor(kGreen + 1);  CF_flat_3B_5fm_C3p->SetLineWidth(2);  CF_flat_3B_5fm_C3p->SetLineStyle(STYLE_5FM);
    CF_flat_3B_25fm_C3p->SetLineColor(kGreen + 3); CF_flat_3B_25fm_C3p->SetLineWidth(2); CF_flat_3B_25fm_C3p->SetLineStyle(STYLE_25FM);
    CF_flat_3B_5fm_C2p1m->SetLineColor(kGreen + 1);  CF_flat_3B_5fm_C2p1m->SetLineWidth(2);  CF_flat_3B_5fm_C2p1m->SetLineStyle(STYLE_5FM);
    CF_flat_3B_25fm_C2p1m->SetLineColor(kGreen + 3); CF_flat_3B_25fm_C2p1m->SetLineWidth(2); CF_flat_3B_25fm_C2p1m->SetLineStyle(STYLE_25FM);


    hData_SC->SetMarkerStyle(20); hData_SC->SetMarkerColor(kBlack); hData_SC->SetLineColor(kBlack);
    hData_MC->SetMarkerStyle(20); hData_MC->SetMarkerColor(kBlack); hData_MC->SetLineColor(kBlack);

    //*************************+ File di output ***********************+/
    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipipiDecompose_Total.root", "RECREATE");

    //*************************+ Canvas 1: C3p vs dati SC ***********************+/
    TCanvas *c1 = new TCanvas("c1", "C3p vs SC data", 900, 700);

    TMultiGraph *mg_C3p = new TMultiGraph();
    mg_C3p->Add(g_C3p_5_col2,  "L");
    //mg_C3p->Add(g_C3p_5_col3,  "L");
    mg_C3p->Add(g_C3p_25_col2, "L");
    //mg_C3p->Add(g_C3p_25_col3, "L");
    mg_C3p->SetTitle("C3p (same charge);Q_{3} (MeV/c);C_{#pi^{+}#pi^{+}#pi^{+}}(Q_{3})");
    mg_C3p->Draw("AL");
    mg_C3p->GetYaxis()->SetRangeUser(0, 5);

    hData_SC->Draw("same P");

    CF_flat_3B_5fm_C3p->Draw("same");
    CF_flat_3B_25fm_C3p->Draw("same");

    CF_func_C3p_col2_5fm->Draw("same");
    //CF_func_C3p_col3_5fm->Draw("same");
    CF_func_C3p_col2_25fm->Draw("same");
    //CF_func_C3p_col3_25fm->Draw("same");

    TLegend *leg1 = new TLegend(0.6, 0.55, 0.9, 0.9);
    leg1->AddEntry(hData_SC, "Data (SC)", "lp");
    leg1->AddEntry(g_C3p_5_col2,  "C3p, Model cut = 5fm", "l");
    //leg1->AddEntry(g_C3p_5_col3,  "C3p, Model hyp source cut = 5fm", "l");
    leg1->AddEntry(g_C3p_25_col2, "C3p, Model cut = 25fm", "l");
    //leg1->AddEntry(g_C3p_25_col3, "C3p, Model hyp source cut = 25fm", "l");
    leg1->AddEntry(CF_func_C3p_col2_5fm,  "Total model, cut = 5fm", "l");
    //leg1->AddEntry(CF_func_C3p_col3_5fm, "Total model, hyp source, cut = 5fm", "l");
    leg1->AddEntry(CF_func_C3p_col2_25fm, "Total model, cut = 25fm", "l");
    //leg1->AddEntry(CF_func_C3p_col3_25fm, "Total model, hyp source cut = 25fm", "l");
    leg1->AddEntry(CF_flat_3B_5fm_C3p,  "Flat, cut = 5fm", "l");
    leg1->AddEntry(CF_flat_3B_25fm_C3p, "Flat, cut = 25fm", "l");
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    leg1->Draw();

    TLatex *text1 = new TLatex(0.15, 0.85, "#pi^{-}#pi^{-}#pi^{-} #oplus #pi^{+}#pi^{+}#pi^{+}, #sqrt{s_{NN}} = 2.76 TeV");
    text1->SetNDC(); text1->SetTextSize(0.035); text1->Draw();
    TLatex *text1b = new TLatex(0.15, 0.8, "0-5%, 0.16 < k_{t,3} < 0.3 GeV/c");
    text1b->SetNDC(); text1b->SetTextSize(0.035); text1b->Draw();

    c1->Write();

    TCanvas *c2 = new TCanvas("c2", "C2p1m vs MC data", 900, 700);

    // -----------------------------------------------------------------------
    // FRAME: questo controlla ESCLUSIVAMENTE gli assi
    // -----------------------------------------------------------------------

    double xMinFrame = 11.;
    double xMaxFrame = xmax_C2p1m;

    double yMinFrame = 0.0;
    double yMaxFrame = 2.5;   // <-- QUI fissi il massimo della Y

    TH1F *hFrame_MC = new TH1F(
        "hFrame_MC",
        "",
        100,
        xMinFrame,
        xMaxFrame
    );

    hFrame_MC->SetMinimum(yMinFrame);
    hFrame_MC->SetMaximum(yMaxFrame);

    hFrame_MC->SetStats(0);

    // Titoli degli assi
    hFrame_MC->GetXaxis()->SetTitle("Q_{3} (MeV/c)");
    hFrame_MC->GetYaxis()->SetTitle(
        "C_{#pi^{+}#pi^{+}#pi^{-}}(Q_{3})"
    );

    // Disegna SOLO il frame
    hFrame_MC->Draw();

    // -----------------------------------------------------------------------
    // MODELLO ORIGINALE: disegna direttamente i TGraph
    // NON usare TMultiGraph
    // -----------------------------------------------------------------------

    g_C2p1m_5_col2->Draw("L SAME");
   // g_C2p1m_5_col3->Draw("L SAME");

    g_C2p1m_25_col2->Draw("L SAME");
    //g_C2p1m_25_col3->Draw("L SAME");

    // -----------------------------------------------------------------------
    // DATI SPERIMENTALI
    // -----------------------------------------------------------------------

    hData_MC->Draw("P SAME");

    // -----------------------------------------------------------------------
    // COMPONENTI FLAT
    // -----------------------------------------------------------------------

    CF_flat_3B_5fm_C2p1m->Draw("SAME");
    CF_flat_3B_25fm_C2p1m->Draw("SAME");

    // -----------------------------------------------------------------------
    // MODELLI TOTALI
    // -----------------------------------------------------------------------

    CF_func_C2p1m_col2_5fm->Draw("SAME");
    //CF_func_C2p1m_col3_5fm->Draw("SAME");

    CF_func_C2p1m_col2_25fm->Draw("SAME");
    //CF_func_C2p1m_col3_25fm->Draw("SAME");

    // -----------------------------------------------------------------------
    // LEGEND
    // -----------------------------------------------------------------------

    TLegend *leg2 = new TLegend(0.6, 0.55, 0.9, 0.9);

    leg2->AddEntry(
        hData_MC,
        "Data (MC)",
        "lp"
    );

    leg2->AddEntry(
        g_C2p1m_5_col2,
        "C2p1m, Model cut = 5fm",
        "l"
    );

    /*leg2->AddEntry(
        g_C2p1m_5_col3,
        "C2p1m, Model hyp source cut = 5fm",
        "l"
    );*/
    leg2->AddEntry(
        g_C2p1m_25_col2,
        "C2p1m, Model cut = 25fm",
        "l"
    );

    //leg2->AddEntry(
       // g_C2p1m_25_col3,
       // "C2p1m, Model hyp source cut = 25fm",
       // "l"
    //);

    leg2->AddEntry(
        CF_func_C2p1m_col2_5fm,
        "Total model, cut = 5fm",
        "l"
    );

    //leg2->AddEntry(
        CF_func_C2p1m_col3_5fm,
        //"Total model, hyp source cut = 5fm",
        //"l"
    //
    leg2->AddEntry(
        CF_func_C2p1m_col2_25fm,
        "Total model, cut = 25fm",
        "l"
    );

    leg2->AddEntry(
        CF_func_C2p1m_col3_25fm,
        "Total model, hyp source cut = 25fm",
        "l"
    );

    leg2->AddEntry(
        CF_flat_3B_5fm_C2p1m,
        "Flat, cut = 5fm",
        "l"
    );

    leg2->AddEntry(
        CF_flat_3B_25fm_C2p1m,
        "Flat, cut = 25fm",
        "l"
    );

    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->Draw();

    // -----------------------------------------------------------------------
    // TESTO
    // -----------------------------------------------------------------------

    TLatex *text2 = new TLatex(
        0.15,
        0.85,
        "#pi^{+}#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{-}#pi^{+}, #sqrt{s_{NN}} = 2.76 TeV"
    );

    text2->SetNDC();
    text2->SetTextSize(0.035);
    text2->Draw();

    TLatex *text2b = new TLatex(
        0.15,
        0.8,
        "0-5%, 0.16 < k_{t,3} < 0.3 GeV/c"
    );

    text2b->SetNDC();
    text2b->SetTextSize(0.035);
    text2b->Draw();

    // -----------------------------------------------------------------------
    // Salva canvas
    // -----------------------------------------------------------------------

    c2->Write();
    c2->SaveAs("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/CF_pipipiDecompose_Total_C2p1m_vs_MCdata.png");


    outputFile->Close();
}