#include "/home/feriorob/PhD_analysis/analysis/constants.h"
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "TFile.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TF1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMath.h"
#include "TPad.h"
#include "TBox.h"
#include "TLine.h"
#include "TColor.h"
#include "TROOT.h"
#include "TStyle.h"

double GaussSource(double r, double r0)
{
    return 4.*TMath::Pi()*r*r*pow(4.*TMath::Pi()*r0*r0,-1.5)*exp(-(r*r)/(4.*r0*r0));
}


double GetCorrFunc(double k, double r0, TH2F* hWaveFun)
{
    double source_int = 0., sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for (int ir = 1; ir <= hWaveFun->GetNbinsX(); ++ir) {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double S  = GaussSource(r, r0);
        sum        += hWaveFun->GetBinContent(ir, ik)*S*dr;
        source_int += S*dr;
    }
    if (source_int > 1 + 1e-4) sum /= source_int;
    return sum;
}


// Stile degli assi con font in pixel: stesso aspetto nei due pad di altezza diversa
void StyleFrame(TH1* h, bool top)
{
    for (TAxis* ax : {h->GetXaxis(), h->GetYaxis()}) {
        ax->SetLabelFont(43);
        ax->SetTitleFont(43);
        ax->SetLabelSize(16);
        ax->SetTitleSize(18);
    }
    h->GetYaxis()->SetTitleOffset(1.6);
    h->GetXaxis()->SetTitleOffset(3.6);
    h->GetYaxis()->SetNdivisions(506);
    if (top) {
        h->GetXaxis()->SetLabelSize(0);
        h->GetXaxis()->SetTitleSize(0);
    }
}



void FoldWF_source_test(double r0 = 10.)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // NB: i file NON vanno chiusi: i TF1 (lambda) leggono gli istogrammi a ogni valutazione
    TFile* fWF_SC_StrongInt = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC_strongInt4.root","read");
    TFile* fWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F* hWF_SC_StrongInt = (TH2F*)fWF_SC_StrongInt->Get("hWFpipi");
    TH2F* hWF_SC = (TH2F*)fWF_SC->Get("hWFpipi");

    TFile* outFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC_Folded_chat.root","recreate");

    const double xmin = 0., xmax = 50.;

    // le lambda devono catturare anche gli istogrammi (variabili locali)
    TF1* fCorrFunc_SC_StrongInt = new TF1(
        "fCorrFunc_SC_StrongInt",
        [r0, hWF_SC_StrongInt](double* x, double* p) {
            return GetCorrFunc(x[0], r0, hWF_SC_StrongInt);
        },
        xmin, xmax, 0);
    TF1* fCorrFunc_SC = new TF1(
        "fCorrFunc_SC",
        [r0, hWF_SC](double* x, double* p) {
            return GetCorrFunc(x[0], r0, hWF_SC);
        },
        xmin, xmax, 0);

    // rapporto (con strong int) / (senza strong int)
    TF1* fRatio = new TF1(
        "fRatio",
        [fCorrFunc_SC_StrongInt, fCorrFunc_SC](double* x, double* p) {
            double den = fCorrFunc_SC->Eval(x[0]);
            return (den != 0.) ? fCorrFunc_SC_StrongInt->Eval(x[0]) / den : 0.;
        },
        xmin, xmax, 0);

    fCorrFunc_SC_StrongInt->SetNpx(500);
    fCorrFunc_SC->SetNpx(500);
    fRatio->SetNpx(500);

    fCorrFunc_SC_StrongInt->SetLineColor(kRed + 1);
    fCorrFunc_SC_StrongInt->SetLineWidth(2);
    fCorrFunc_SC->SetLineColor(kBlue + 1);
    fCorrFunc_SC->SetLineWidth(2);
    fRatio->SetLineColor(kBlack);
    fRatio->SetLineWidth(2);

    // ---- range degli assi y: campionamento delle funzioni ----
    const int nS = 200;
    double ymin = 1e30, ymax = -1e30, rmin = 1e30, rmax = -1e30;
    for (int i = 0; i < nS; ++i) {
        double x  = xmin + (xmax - xmin) * i / (nS - 1);
        double y1 = fCorrFunc_SC_StrongInt->Eval(x);
        double y2 = fCorrFunc_SC->Eval(x);
        double r  = (y2 != 0.) ? y1 / y2 : 1.;
        ymin = std::min({ymin, y1, y2});
        ymax = std::max({ymax, y1, y2});
        rmin = std::min(rmin, r);
        rmax = std::max(rmax, r);
    }
    double dy = 0.08 * (ymax - ymin);
    if (dy <= 0.) dy = 0.1;
    ymin -= dy;  ymax += dy;
    rmin = std::min(rmin, 1.);  rmax = std::max(rmax, 1.);   // include sempre la linea a 1
    if (rmax - rmin < 1e-3) { rmin -= 5e-4; rmax += 5e-4; }
    double dr = 0.08 * (rmax - rmin);
    rmin -= dr;  rmax += dr;

    // ---- canvas diviso in due pad ----
    TCanvas* cCompare = new TCanvas("cCompare", "cCompare", 700, 750);
    TPad* pTop = new TPad("pTop", "pTop", 0, 0.30, 1, 1.0);
    TPad* pBot = new TPad("pBot", "pBot", 0, 0.00, 1, 0.30);
    pTop->SetBottomMargin(0.0);  pTop->SetTopMargin(0.06);
    pTop->SetLeftMargin(0.14);   pTop->SetRightMargin(0.04);
    pBot->SetTopMargin(0.0);     pBot->SetBottomMargin(0.36);
    pBot->SetLeftMargin(0.14);   pBot->SetRightMargin(0.04);
    pTop->Draw();
    pBot->Draw();

    // pad alto: confronto delle due TF1
    pTop->cd();
    TH1F* frTop = pTop->DrawFrame(xmin, ymin, xmax, ymax, ";;C(k*)");
    StyleFrame(frTop, true);
    fCorrFunc_SC->Draw("SAME");
    fCorrFunc_SC_StrongInt->Draw("SAME");

    TLegend* leg = new TLegend(0.55, 0.72, 0.93, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(43);
    leg->SetTextSize(16);
    leg->AddEntry(fCorrFunc_SC, "no strong ", "l");
    leg->AddEntry(fCorrFunc_SC_StrongInt, "With strong int", "l");
    leg->Draw();

    // pad basso: rapporto
    pBot->cd();
    TH1F* frBot = pBot->DrawFrame(xmin, rmin, xmax, rmax, ";k* (MeV/c);With / Without");
    StyleFrame(frBot, false);
    fRatio->Draw("SAME");
    TLine* lOne = new TLine(xmin, 1., xmax, 1.);
    lOne->SetLineColor(kGray + 2);
    lOne->SetLineStyle(3);
    lOne->Draw();


    outFile->cd();
    cCompare->Write();
    outFile->Close();
}