// Final3B_code.C
#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <TFile.h>
#include <TDirectory.h>
#include <TKey.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TH1F.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLine.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TMath.h>
#include <TString.h>
#include <TClass.h>
#include <TList.h>

// -----------------------------------------------------------------------
// PARAMETRI DA CONTROLLARE
// -----------------------------------------------------------------------
const double baseline = 1.0;
// i 3 valori di lambdaFlat (tabella: lam0, lam1, lam2). Modificali se servono.
const int    NLAMBDA = 1; //3;
//const double lambdaFlat2B[NLAMBDA] = {0.24511, 0.26568, 0.28625};
const double lambdaFlat2B[NLAMBDA] = {0.26568}; // 
double lambdaFlat3B[NLAMBDA] = {
    1. - std::pow(1. - lambdaFlat2B[0], 1.5),
    //1. - std::pow(1. - lambdaFlat2B[1], 1.5),
    //1. - std::pow(1. - lambdaFlat2B[2], 1.5)
};
// indice del lambdaFlat usato per il grafico "nominal" con flat (1 = valore centrale)
const int ILAMBDA_NOM = 0;

// -----------------------------------------------------------------------
// Banda: min e max punto per punto
// -----------------------------------------------------------------------
struct Band {
    std::vector<double> x, ymin, ymax;
    bool init = false;

    void Add(const std::vector<double> &xs, const std::vector<double> &ys) {
        if (!init) {
            x = xs; ymin = ys; ymax = ys; init = true;
            return;
        }
        size_t n = std::min(x.size(), ys.size());
        x.resize(n); ymin.resize(n); ymax.resize(n);
        for (size_t i = 0; i < n; i++) {
            ymin[i] = std::min(ymin[i], ys[i]);
            ymax[i] = std::max(ymax[i], ys[i]);
        }
    }
    void Add(TGraph *g) {
        std::vector<double> xs, ys;
        for (int i = 0; i < g->GetN(); i++) { xs.push_back(g->GetPointX(i)); ys.push_back(g->GetPointY(i)); }
        Add(xs, ys);
    }

    // Poligono chiuso per il disegno con "F"
    TGraph* Polygon(const char *name) const {
        TGraph *p = new TGraph();
        p->SetName(name);
        int n = x.size();
        for (int i = 0; i < n; i++) p->SetPoint(i, x[i], ymin[i]);
        for (int i = n - 1; i >= 0; i--) p->SetPoint(2 * n - 1 - i, x[i], ymax[i]);
        return p;
    }
    // Banda come punto centrale +/- semi-ampiezza
    TGraphAsymmErrors* Asymm(const char *name) const {
        TGraphAsymmErrors *g = new TGraphAsymmErrors();
        g->SetName(name);
        for (size_t i = 0; i < x.size(); i++) {
            double mid = 0.5 * (ymin[i] + ymax[i]);
            g->SetPoint(i, x[i], mid);
            g->SetPointError(i, 0, 0, mid - ymin[i], ymax[i] - mid);
        }
        return g;
    }
    TGraph* MinGraph(const char *name) const {
        TGraph *g = new TGraph(); g->SetName(name);
        for (size_t i = 0; i < x.size(); i++) g->SetPoint(i, x[i], ymin[i]);
        return g;
    }
    TGraph* MaxGraph(const char *name) const {
        TGraph *g = new TGraph(); g->SetName(name);
        for (size_t i = 0; i < x.size(); i++) g->SetPoint(i, x[i], ymax[i]);
        return g;
    }
};

// -----------------------------------------------------------------------
// Dati sperimentali (errore totale stat (+) syst, asse x in MeV)
// -----------------------------------------------------------------------
// Cerca ricorsivamente un TGraph per nome dentro una lista di primitive
// (gestisce anche pad annidati e TMultiGraph)
TGraph* FindGraphInList(TList *list, const char *name)
{
    if (!list) return nullptr;
    TIter it(list);
    TObject *obj;
    while ((obj = it())) {
        if (obj->InheritsFrom("TGraph") && TString(obj->GetName()) == name)
            return (TGraph*)obj;
        if (obj->InheritsFrom("TPad")) {
            TGraph *g = FindGraphInList(((TPad*)obj)->GetListOfPrimitives(), name);
            if (g) return g;
        }
        if (obj->InheritsFrom("TMultiGraph")) {
            TGraph *g = FindGraphInList(((TMultiGraph*)obj)->GetListOfGraphs(), name);
            if (g) return g;
        }
    }
    return nullptr;
}

// Punti dal file con i canvas, errori (stat (+) syst) dal file originale dei dati.
// canvasName: "canvas;1" oppure "canvas;2"
TGraphErrors* LoadDataShifted(TFile *shiftFile, const char *canvasName, const char *graphName,
                              TFile *errFile, const char *table, const char *newName)
{
    // --- punti dal canvas ---
    TCanvas *cv = (TCanvas*)shiftFile->Get(canvasName);
    if (!cv) { std::cerr << "ERRORE: canvas " << canvasName << " non trovato" << std::endl; return nullptr; }
    TGraph *gShift = FindGraphInList(cv->GetListOfPrimitives(), graphName);
    if (!gShift) { std::cerr << "ERRORE: grafico " << graphName << " non trovato in " << canvasName << std::endl; return nullptr; }

    // --- errori dal file originale ---
    TH1F *hSys = (TH1F*)errFile->Get(Form("%s/Hist1D_y1_e2", table));
    TH1F *hSta = (TH1F*)errFile->Get(Form("%s/Hist1D_y1_e1", table));
    if (!hSys || !hSta) { std::cerr << "ERRORE: errori non trovati in " << table << std::endl; return nullptr; }

    int n = gShift->GetN();
    if (n != hSys->GetNbinsX()) {
        std::cerr << "ERRORE: " << graphName << " ha " << n << " punti, ma " << table
                  << " ha " << hSys->GetNbinsX() << " bin. Non posso associare gli errori." << std::endl;
        return nullptr;
    }

    // Se la x e' in GeV la porto in MeV (i dati originali erano moltiplicati per 1000)
    double xScale = 1.;
    double xmaxG = TMath::MaxElement(n, gShift->GetX());
    if (xmaxG < 1.) { xScale = 1000.; std::cout << graphName << ": x in GeV, converto in MeV" << std::endl; }

    TGraphErrors *g = new TGraphErrors();
    g->SetName(newName);
    g->SetTitle(newName);
    for (int i = 0; i < n; i++) {
        double s = hSys->GetBinContent(i + 1), t = hSta->GetBinContent(i + 1);
        g->SetPoint(i, gShift->GetPointX(i) * xScale, gShift->GetPointY(i));
        g->SetPointError(i, 0., sqrt(s * s + t * t));
    }
    g->SetMarkerStyle(20); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack);
    return g;
}

// Dati NON shiftati: punti (Hist1D_y1) ed errori (stat (+) syst) dallo stesso file originale.
// x = centro del bin (convertita in MeV se il file e' in GeV).
TGraphErrors* LoadDataUnshifted(TFile *dataFile, const char *table, const char *newName)
{
    TH1 *hVal = (TH1*)dataFile->Get(Form("%s/Hist1D_y1", table));
    TH1 *hSys = (TH1*)dataFile->Get(Form("%s/Hist1D_y1_e2", table));
    TH1 *hSta = (TH1*)dataFile->Get(Form("%s/Hist1D_y1_e1", table));
    if (!hVal || !hSys || !hSta) {
        std::cerr << "ERRORE: istogrammi (Hist1D_y1, _e1, _e2) non trovati in " << table << std::endl;
        return nullptr;
    }

    int n = hVal->GetNbinsX();
    // Se la x e' in GeV la porto in MeV
    double xScale = 1.;
    if (hVal->GetXaxis()->GetXmax() < 1.) { xScale = 1000.; std::cout << newName << ": x in GeV, converto in MeV" << std::endl; }

    TGraphErrors *g = new TGraphErrors();
    g->SetName(newName);
    g->SetTitle(newName);
    for (int i = 1; i <= n; i++) {
        double s = hSys->GetBinContent(i), t = hSta->GetBinContent(i);
        g->SetPoint(i - 1, hVal->GetBinCenter(i) * xScale, hVal->GetBinContent(i));
        g->SetPointError(i - 1, 0., sqrt(s * s + t * t));
    }
    g->SetMarkerStyle(20); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack);
    return g;
}

// -----------------------------------------------------------------------
// Rapporto (Nominal - Dati)/Nominal
// Punti: riferimento = grafico nominal (con flat), errore = sigma_dati/nominal.
//        Se gNom e' nullptr si usa il centro della banda.
// Banda: range del modello propagato, con dati centrali.
// Il modello e' valutato alle x dei dati (interpolazione lineare).
// -----------------------------------------------------------------------
void BuildRatio(const Band &bTot, TGraphErrors *gData, const char *family, TGraph *gNom,
                TGraphErrors *&gRatio, TGraph *&pRatioBand)
{
    TGraph *gMin = bTot.MinGraph("tmpMin");
    TGraph *gMax = bTot.MaxGraph("tmpMax");
    double xlo = bTot.x.front(), xhi = bTot.x.back();

    gRatio = new TGraphErrors();
    gRatio->SetName(Form("gRatio_%s", family));
    gRatio->SetLineColor(kRed);

    std::vector<double> xs, rLo, rHi;
    int k = 0;
    for (int i = 0; i < gData->GetN(); i++) {
        double x = gData->GetPointX(i), d = gData->GetPointY(i), ed = gData->GetErrorY(i);
        if (x < xlo || x > xhi) continue;
        double mMin = gMin->Eval(x), mMax = gMax->Eval(x);
        double mRef = gNom ? gNom->Eval(x) : 0.5 * (mMin + mMax);
        if (mRef <= 0 || mMin <= 0 || mMax <= 0) continue;
        gRatio->SetPoint(k, x, (mRef - d) / mRef);
        gRatio->SetPointError(k, 0., ed / mRef);
        k++;
        xs.push_back(x);
        rLo.push_back(1. - d / mMin);   // M piccolo -> rapporto piu' basso
        rHi.push_back(1. - d / mMax);   // M grande  -> rapporto piu' alto
    }

    Band bR;
    if (!xs.empty()) { bR.Add(xs, rLo); bR.Add(xs, rHi); }
    pRatioBand = bR.Polygon(Form("pRatioBand_%s", family));
    pRatioBand->SetFillColorAlpha(kOrange, 0.65);
    pRatioBand->SetLineColor(kOrange);

    delete gMin; delete gMax;
}

// -----------------------------------------------------------------------
// Elaborazione di una famiglia (PiPiPi oppure PiPiPiOC)
// -----------------------------------------------------------------------
void ProcessFamily(TFile *in, TFile *out, const char *family, TGraphErrors *gData,
                   const char *yTitle, const char *label, double yMax)
{
    TDirectory *dIn = in->GetDirectory(Form("%s/AllCFtotal", family));
    if (!dIn) { std::cerr << "ERRORE: cartella " << family << "/AllCFtotal non trovata" << std::endl; return; }

    // --- carica tutti i grafici hCFtotal_* ---
    std::vector<TGraph*> graphs;
    std::vector<std::string> suffixes;
    TIter next(dIn->GetListOfKeys());
    TKey *key;
    while ((key = (TKey*)next())) {
        TClass *cl = TClass::GetClass(key->GetClassName());
        if (!cl || !cl->InheritsFrom("TGraph")) continue;
        TString nm = key->GetName();
        if (!nm.BeginsWith("hCFtotal_")) continue;
        graphs.push_back((TGraph*)key->ReadObj());
        suffixes.push_back(nm.Data() + 9);   // tutto cio' che segue "hCFtotal_"
    }
    std::cout << family << ": trovati " << graphs.size() << " grafici" << std::endl;
    if (graphs.empty()) return;

    TDirectory *dOut = out->mkdir(family);
    TDirectory *dModel = dOut->mkdir("Model");
    TDirectory *dComp  = dOut->mkdir("DataComparison");
    TDirectory *dInd   = dComp->mkdir("Individual");

    // --- 1) banda del modello (solo CF genuina, senza flat) ---
    Band bModel;
    for (auto g : graphs) bModel.Add(g);

    // --- 2) confronto con i dati: per ogni grafico e per ogni lambdaFlat ---
    //        C = norm * ((1 - lambdaFlat) * fgen + lambdaFlat)
    Band bComp, bFlat;
    for (size_t ig = 0; ig < graphs.size(); ig++) {
        for (int il = 0; il < NLAMBDA; il++) {
            TGraph *gc = new TGraph();
            gc->SetName(Form("hCFcomp_%s_lam%d", suffixes[ig].c_str(), il));
            gc->SetTitle(Form("%s, lambdaFlat = %.5f", suffixes[ig].c_str(), lambdaFlat3B[il]));
            for (int i = 0; i < graphs[ig]->GetN(); i++) {
                double fgen = graphs[ig]->GetPointY(i);
                gc->SetPoint(i, graphs[ig]->GetPointX(i),
                             baseline * ((1. - lambdaFlat3B[il]) * fgen + lambdaFlat3B[il]));
            }
            bComp.Add(gc);
            dInd->cd();
            gc->Write();
            delete gc;
        }
    }

    // --- 2b) grafico "nominal" con flat (lambdaFlat ILAMBDA_NOM): linea rossa e riferimento del ratio ---
    TGraph *gNomTot = nullptr;
    for (size_t ig = 0; ig < graphs.size(); ig++) {
        TString s = suffixes[ig].c_str(); s.ToLower();
        if (!s.Contains("nominal")) continue;
        if (gNomTot) {
            std::cerr << "ATTENZIONE: piu' di un grafico 'nominal' in " << family
                      << ", uso il primo (ignoro " << suffixes[ig] << ")" << std::endl;
            continue;
        }
        std::cout << family << ": nominal = hCFtotal_" << suffixes[ig] << std::endl;
        gNomTot = new TGraph();
        gNomTot->SetName(Form("hCFnominal_%s", family));
        for (int i = 0; i < graphs[ig]->GetN(); i++) {
            double fgen = graphs[ig]->GetPointY(i);
            gNomTot->SetPoint(i, graphs[ig]->GetPointX(i),
                              baseline * ((1. - lambdaFlat3B[ILAMBDA_NOM]) * fgen + lambdaFlat3B[ILAMBDA_NOM]));
        }
        gNomTot->SetLineColor(kRed); gNomTot->SetLineWidth(1);
    }
    if (!gNomTot)
        std::cerr << "ATTENZIONE: nessun grafico 'nominal' in " << family
                  << ", il ratio usa il centro della banda" << std::endl;

    // --- 3) banda del flat: baseline * lambdaFlat, varia solo con lambda ---
    {
        std::vector<double> xs;
        for (int i = 0; i < graphs[0]->GetN(); i++) xs.push_back(graphs[0]->GetPointX(i));
        for (int il = 0; il < NLAMBDA; il++) {
            std::vector<double> yv(xs.size(), baseline * lambdaFlat3B[il]);
            bFlat.Add(xs, yv);
        }
    }

    // --- salvataggio bande ---
    dModel->cd();
    bModel.Polygon("band_model_polygon")->Write();
    bModel.Asymm("band_model_asymm")->Write();
    bModel.MinGraph("band_model_min")->Write();
    bModel.MaxGraph("band_model_max")->Write();

    dComp->cd();
    bComp.Polygon("band_total_polygon")->Write();
    bComp.Asymm("band_total_asymm")->Write();
    bComp.MinGraph("band_total_min")->Write();
    bComp.MaxGraph("band_total_max")->Write();
    bFlat.Polygon("band_flat_polygon")->Write();
    bFlat.Asymm("band_flat_asymm")->Write();
    bFlat.MinGraph("band_flat_min")->Write();
    bFlat.MaxGraph("band_flat_max")->Write();

    // --- canvas: dati + 3 bande, con pad del rapporto sotto ---
    TGraph *pModel = bModel.Polygon("pModel");
    TGraph *pComp  = bComp.Polygon("pComp");
    TGraph *pFlat  = bFlat.Polygon("pFlat");
    pModel->SetFillColorAlpha(kRed, 0.65);      pModel->SetLineColor(kRed);
    pComp->SetFillColorAlpha(kOrange, 0.65); pComp->SetLineColor(kOrange);
    pFlat->SetFillColorAlpha(kGreen + 1, 0.65); pFlat->SetLineColor(kGreen + 1);

    // rapporto (Modello - Dati)/Modello, con Modello = banda totale (con flat)
    TGraphErrors *gRatio = nullptr;
    TGraph *pRatioBand = nullptr;
    BuildRatio(bComp, gData, family, gNomTot, gRatio, pRatioBand);

    TCanvas *c = new TCanvas(Form("c_%s", family), Form("%s", family), 900, 900);
    TPad *pad1 = new TPad(Form("pad1_%s", family), "", 0, 0.3, 1, 1);
    TPad *pad2 = new TPad(Form("pad2_%s", family), "", 0, 0.0, 1, 0.3);
    pad1->SetBottomMargin(0.0);
    pad2->SetTopMargin(0.0);
    pad2->SetBottomMargin(0.35);
    pad1->Draw(); pad2->Draw();

    double xmin = bModel.x.front(), xmax = 120.;

    // ---- pad superiore ----
    pad1->cd();
    TH1F *frame = new TH1F(Form("frame_%s", family), "", 100, xmin, xmax);
    frame->SetMinimum(0); frame->SetMaximum(yMax); frame->SetStats(0);
    frame->GetXaxis()->SetLabelSize(0);
    frame->GetXaxis()->SetTitleSize(0);
    frame->GetYaxis()->SetTitle(yTitle);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleOffset(1.1);
    frame->Draw();

    //pModel->Draw("F SAME");
    //pFlat->Draw("F SAME");
    pComp->Draw("F SAME");
    if (gNomTot) gNomTot->Draw("L SAME");
    gData->Draw("PE SAME");

    TLegend *leg = new TLegend(0.6, 0.6, 0.9, 0.9);
    leg->AddEntry(gData, "Data", "lp");
    //leg->AddEntry(pModel, "Model band (max - min)", "f");
    leg->AddEntry(pComp, "Total model", "f");
    //leg->AddEntry(pFlat, "Flat band", "f");
    if (gNomTot) leg->AddEntry(gNomTot, "Default parameters value", "l");
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->Draw();

    TLatex *t = new TLatex(0.15, 0.85, label);
    t->SetNDC(); t->SetTextSize(0.035); t->Draw();
    TLatex *t2 = new TLatex(0.15, 0.8, "0-5%, 0.16 < k_{t,3} < 0.3 GeV/c");
    t2->SetNDC(); t2->SetTextSize(0.035); t2->Draw();

    // ---- pad inferiore: (Model - Data)/Model ----
    pad2->cd();
    double rMin = 0., rMax = 0.;
    for (int i = 0; i < gRatio->GetN(); i++) {
        double y = gRatio->GetPointY(i), e = gRatio->GetErrorY(i);
        rMin = std::min(rMin, y - e); rMax = std::max(rMax, y + e);
    }
    for (int i = 0; i < pRatioBand->GetN(); i++) {
        double y = pRatioBand->GetPointY(i);
        rMin = std::min(rMin, y); rMax = std::max(rMax, y);
    }
    double span = std::max(rMax - rMin, 0.1);
    rMin -= 0.1 * span; rMax += 0.1 * span;
    // Per un range fisso: rMin = -1.; rMax = 1.;

    TH1F *frameR = new TH1F(Form("frameR_%s", family), "", 100, xmin, xmax);
    frameR->SetMinimum(rMin); frameR->SetMaximum(rMax); frameR->SetStats(0);
    frameR->GetXaxis()->SetTitle("Q_{3} (MeV/c)");
    frameR->GetXaxis()->SetTitleSize(0.11);
    frameR->GetXaxis()->SetLabelSize(0.09);
    frameR->GetXaxis()->SetTitleOffset(1.);
    frameR->GetYaxis()->SetTitle(gNomTot ? "(Nominal - Data)/Nominal" : "(Model - Data)/Model");
    frameR->GetYaxis()->SetTitleSize(0.09);
    frameR->GetYaxis()->SetLabelSize(0.08);
    frameR->GetYaxis()->SetTitleOffset(0.5);
    frameR->GetYaxis()->SetNdivisions(505);
    frameR->Draw();

    pRatioBand->Draw("F SAME");
    TLine *l0 = new TLine(xmin, 0., xmax, 0.);
    l0->SetLineStyle(2); l0->Draw();
        // solo linea rossa, senza barre d'errore (copia senza errori)
    TGraph *gRatioLine = new TGraph(gRatio->GetN(), gRatio->GetX(), gRatio->GetY());
    gRatioLine->SetName(Form("gRatioLine_%s", family));
    gRatioLine->SetLineColor(kRed);
    gRatioLine->SetLineWidth(1);
    gRatioLine->Draw("L SAME");

    // --- salvataggio ---
    dOut->cd();
    c->Write();
    gData->Write();
    gRatio->Write();
    pRatioBand->Write();
    if (gNomTot) gNomTot->Write();
}

// -----------------------------------------------------------------------
// MAIN
// -----------------------------------------------------------------------
void Final3B_code(const char *inputFile = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/all3body.root",
                  const char *outputFile = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/3bodyFinalComparison_noShift2.root",
                  const char *dataFileName = "/home/feriorob/data/CoulombStudies/pipiRun1data.root",
                  const char *shiftFileName = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/DataME_shifted_3body.root",
                  bool shiftData = false)   // true: dati shiftati (canvas), false: dati dall'istogramma originale
{
    std::cout << "lambdaFlat3B:";
    for (int i = 0; i < NLAMBDA; i++) std::cout << " " << lambdaFlat3B[i];
    std::cout << std::endl;

    TFile *in = TFile::Open(inputFile, "read");
    if (!in || in->IsZombie()) { std::cerr << "ERRORE: impossibile aprire " << inputFile << std::endl; return; }

    TFile *dataFile = TFile::Open(dataFileName, "read");
    if (!dataFile || dataFile->IsZombie()) { std::cerr << "ERRORE: impossibile aprire " << dataFileName << std::endl; return; }

    // PiPiPi = same charge (canvas;1, Table 6), PiPiPiOC = mixed charge (canvas;2, Table 12)
    TFile *shiftFile = nullptr;
    TGraphErrors *gData_SC = nullptr, *gData_MC = nullptr;
    if (shiftData) {
        shiftFile = TFile::Open(shiftFileName, "read");
        if (!shiftFile || shiftFile->IsZombie()) { std::cerr << "ERRORE: impossibile aprire " << shiftFileName << std::endl; return; }
        gData_SC = LoadDataShifted(shiftFile, "canvas;1", "ShiftedDataGraph_Same Charge",
                                   dataFile, "Table 6", "gData_SC");
        gData_MC = LoadDataShifted(shiftFile, "canvas;2", "ShiftedDataGraph_Mixed Charge",
                                   dataFile, "Table 12", "gData_MC");
    } else {
        std::cout << "Dati NON shiftati: uso gli istogrammi del file originale" << std::endl;
        gData_SC = LoadDataUnshifted(dataFile, "Table 6",  "gData_SC");
        gData_MC = LoadDataUnshifted(dataFile, "Table 12", "gData_MC");
    }
    if (!gData_SC || !gData_MC) return;

    TFile *out = new TFile(outputFile, "recreate");

    ProcessFamily(in, out, "PiPiPi",   gData_SC, "C_{#pi^{+}#pi^{+}#pi^{+}}(Q_{3})",
                  "#pi^{-}#pi^{-}#pi^{-} #oplus #pi^{+}#pi^{+}#pi^{+}, #sqrt{s_{NN}} = 2.76 TeV", 2.5);
    ProcessFamily(in, out, "PiPiPiOC", gData_MC, "C_{#pi^{+}#pi^{+}#pi^{-}}(Q_{3})",
                  "#pi^{+}#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{-}#pi^{+}, #sqrt{s_{NN}} = 2.76 TeV", 2.5);

    out->Close();
    in->Close();
    dataFile->Close();
    if (shiftFile) shiftFile->Close();
    std::cout << "Done" << std::endl;
}