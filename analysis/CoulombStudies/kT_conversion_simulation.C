//R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"
#include "/home/feriorob/PhD_analysis/analysis/include/ThermalModels.h"
//#include "/home/feriorob/PhD_analysis/analysis/utils_physics.cpp"

#include <iostream>
#include <cmath>
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TMath.h"
#include "TRandom3.h"

// Levy-Tsallis, pT in GeV/c. Parameters: [0] = dN/dy, [1] = n, [2] = C (GeV/c)
//   d2N/(dpT dy) = dN/dy * pT * (n-1)(n-2) / [nC (nC + m0 (n-2))] * (1 + (mT - m0)/(nC))^(-n)
// The input spectra are 1/Nev * 1/(2 pi pT) d2N/(dpT dy), so the fit uses the
// form divided by 2 pi pT and the sampling uses d2N/(dpT dy).
static const double kMassPion_GeV = 0.13957039;

TString LevyTsallisFormula(bool forSampling)
{
    TString core = Form("([1]-1)*([1]-2)/([1]*[2]*([1]*[2]+%.10f*([1]-2)))"
                        "*pow(1+(sqrt(x*x+%.10f)-%.10f)/([1]*[2]),-[1])",
                        kMassPion_GeV, kMassPion_GeV * kMassPion_GeV, kMassPion_GeV);
    if (forSampling) return TString("[0]*x*") + core;
    return TString("[0]*") + core + TString("/(2*TMath::Pi())");
}

TF1 *FitLevyTsallis(TH1F *h, const char *name)
{
    double xminData = h->GetXaxis()->GetBinLowEdge(1);
    double xmaxData = h->GetXaxis()->GetBinUpEdge(h->GetNbinsX());

    // the function range is the data range during the fit ("R" option)
    TString formula = LevyTsallisFormula(false);
    TF1 *f = new TF1(name, formula.Data(), xminData, xmaxData);
    f->SetParNames("dNdy", "n", "C");

    // starting values; dN/dy estimated from the first bin
    f->SetParameters(1., 7., 0.15);
    double f1 = f->Eval(h->GetBinCenter(1));
    double dNdy0 = (f1 > 0.) ? h->GetBinContent(1) / f1 : 1.;
    f->SetParameters(dNdy0, 7., 0.15);

    f->SetParLimits(0, 0., 1e9);
    f->SetParLimits(1, 2.1, 100.);
    f->SetParLimits(2, 0.01, 1.);

    h->Fit(f, "RQM+");

    // after the fit the function is defined from pT = 0 (extrapolation below the data)
    f->SetRange(0., xmaxData);

    std::cout << name << ": chi2/ndf = " << f->GetChisquare() << " / " << f->GetNDF()
              << ",  dN/dy = " << f->GetParameter(0)
              << ",  n = " << f->GetParameter(1)
              << ",  C = " << f->GetParameter(2) << std::endl;
    return f;
}

// d2N/(dpT dy) with the fitted parameters, used to sample pT.
// The range is the one of the fit function: from 0 to the end of the data.
TF1 *MakeSamplingFunction(TF1 *fFit, const char *name)
{
    TString formula = LevyTsallisFormula(true);
    TF1 *f = new TF1(name, formula.Data(), fFit->GetXmin(), fFit->GetXmax());
    f->SetParameters(fFit->GetParameters());
    f->SetNpx(10000);
    return f;
}

void ThreeParticle_kT_conversion(TRandom3 &rng, TF1 *f_pT1, TF1 *f_pT2,
                                 TFile *outputFile, TString chargeType = "MixedCharge",
                                 Long64_t number_of_events = 1000000)
{
    const int kBins = 200;
    const double kMax = 1.; // GeV/c

    outputFile->cd();

    TH1F *h_kT_3B = new TH1F(Form("h_kT3_%s", chargeType.Data()),
                             Form("k_{T,3} (%s);k_{T,3} (GeV/c);Counts", chargeType.Data()),
                             kBins, 0, kMax);
    TH2F *h_kT_3B_vs_kT12 = new TH2F(Form("h_kT3_vs_kT12_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,12} (%s);k_{T,12} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);
    TH2F *h_kT_3B_vs_kT23 = new TH2F(Form("h_kT3_vs_kT23_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,23} (%s);k_{T,23} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);
    TH2F *h_kT_3B_vs_kT13 = new TH2F(Form("h_kT3_vs_kT13_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,13} (%s);k_{T,13} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);

    h_kT_3B_vs_kT12->GetZaxis()->SetTitle("Counts");
    h_kT_3B_vs_kT23->GetZaxis()->SetTitle("Counts");
    h_kT_3B_vs_kT13->GetZaxis()->SetTitle("Counts");

    TH1F *h_kT12 = new TH1F(Form("h_kT12_%s", chargeType.Data()),
                             Form("k_{T,12} (%s);k_{T,12} (GeV/c);Counts", chargeType.Data()),
                             kBins, 0, kMax);
    TH1F *h_kT23 = new TH1F(Form("h_kT23_%s", chargeType.Data()),
                             Form("k_{T,23} (%s);k_{T,23} (GeV/c);Counts", chargeType.Data()),
                             kBins, 0, kMax);
    TH1F *h_kT13 = new TH1F(Form("h_kT13_%s", chargeType.Data()),
                             Form("k_{T,13} (%s);k_{T,13} (GeV/c);Counts", chargeType.Data()),
                             kBins, 0, kMax);

    TH1F *h_px = new TH1F(Form("QA_h_px_%s", chargeType.Data()), Form("px (%s);px (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *h_py = new TH1F(Form("QA_h_py_%s", chargeType.Data()), Form("py (%s);py (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *h_phi1 = new TH1F(Form("QA_h_phi1_%s", chargeType.Data()), Form("phi1 (%s);phi1 (rad);Counts", chargeType.Data()), 314, 0, 6.28);
    TH1F *h_cos_phi1 = new TH1F(Form("QA_h_cos_phi1_%s", chargeType.Data()), Form("cos(phi1) (%s);cos(phi1);Counts", chargeType.Data()), kBins, -1, 1);
    TH1F *h_sin_phi1 = new TH1F(Form("QA_h_sin_phi1_%s", chargeType.Data()), Form("sin(phi1) (%s);sin(phi1);Counts", chargeType.Data()), kBins, -1, 1);
    TH1F *totPx = new TH1F(Form("QA_totPx_%s", chargeType.Data()), Form("Total px (%s);px (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *TotPx2b = new TH1F(Form("QA_TotPx2b_%s", chargeType.Data()), Form("Total px 2b (%s);px (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *Px_2 = new TH1F(Form("QA_Px_2_%s", chargeType.Data()), Form("px squared (2B) (%s);px (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *Py_2 = new TH1F(Form("QA_Py_2_%s", chargeType.Data()), Form("py squared (2B) (%s);py (GeV/c);Counts", chargeType.Data()), kBins, -kMax, kMax);
    TH1F *Pt_2 = new TH1F(Form("QA_Pt_2_%s", chargeType.Data()), Form("pt squared (2B) (%s);pt (GeV/c);Counts", chargeType.Data()), kBins, 0, kMax);

    TH1F *hP_T_campionate = new TH1F(Form("QA_P_T_campionate_%s", chargeType.Data()), Form("pt campionate (%s);pt (GeV/c);Counts", chargeType.Data()), kBins, 0, kMax);

    for (Long64_t i_event = 0; i_event < number_of_events; i_event++)
    {
        double pt1 = f_pT1->GetRandom(&rng);
        double pt2 = f_pT2->GetRandom(&rng);
        double pt3 = f_pT2->GetRandom(&rng);

        double phi1 = rng.Uniform(0., 2. * TMath::Pi());
        double phi2 = rng.Uniform(0., 2. * TMath::Pi());
        double phi3 = rng.Uniform(0., 2. * TMath::Pi());

        h_phi1->Fill(phi1);
        h_cos_phi1->Fill(cos(phi1));
        h_sin_phi1->Fill(sin(phi1));

        hP_T_campionate->Fill(pt1);

        double px1 = pt1 * cos(phi1);
        double py1 = pt1 * sin(phi1);
        double px2 = pt2 * cos(phi2);
        double py2 = pt2 * sin(phi2);
        double px3 = pt3 * cos(phi3);
        double py3 = pt3 * sin(phi3);

        double k_T = sqrt((px1 + px2 + px3) * (px1 + px2 + px3) + (py1 + py2 + py3) * (py1 + py2 + py3)) / 3.;
        double k_t12 = sqrt((px1 + px2) * (px1 + px2) + (py1 + py2) * (py1 + py2)) / 2.;
        double k_t23 = sqrt((px2 + px3) * (px2 + px3) + (py2 + py3) * (py2 + py3)) / 2.;
        double k_t13 = sqrt((px1 + px3) * (px1 + px3) + (py1 + py3) * (py1 + py3)) / 2.;

        h_kT_3B->Fill(k_T);
        h_kT_3B_vs_kT12->Fill(k_t12, k_T);
        h_kT_3B_vs_kT23->Fill(k_t23, k_T);
        h_kT_3B_vs_kT13->Fill(k_t13, k_T);

        h_kT12->Fill(k_t12);
        h_kT23->Fill(k_t23);
        h_kT13->Fill(k_t13);

        h_px->Fill(px1);
        h_py->Fill(py1);
        totPx->Fill(px1 + px2 + px3);
        TotPx2b->Fill(px1 + px2);

        Py_2->Fill((py1 + py2) * (py1 + py2));
        Px_2->Fill((px1 + px2) * (px1 + px2));
        Pt_2->Fill((px1 + px2) * (px1 + px2) + (py1 + py2) * (py1 + py2));
    }

    outputFile->cd();
    h_kT_3B->Write();
    h_kT_3B_vs_kT12->Write();
    h_kT_3B_vs_kT23->Write();
    h_kT_3B_vs_kT13->Write();
    h_px->Write();
    h_py->Write();
    h_phi1->Write();
    h_cos_phi1->Write();
    h_sin_phi1->Write();
    totPx->Write();
    TotPx2b->Write();
    Px_2->Write();
    Py_2->Write();
    Pt_2->Write();
    h_kT12->Write();
    h_kT23->Write();
    h_kT13->Write();
    hP_T_campionate->Write();
}

void kT_conversion_simulation()
{
    Long64_t number_of_events = 1000000;
    TRandom3 rng(3);

    // input spectra (GeV/c), detached from the file so they survive Close()
    TFile *f_input = TFile::Open("/home/feriorob/data/CoulombStudies/PionSpectra_pt_Run1PbPb.root", "READ");
    if (!f_input || f_input->IsZombie())
    {
        std::cerr << "Input file not found" << std::endl;
        return;
    }

    TH1F *h_pT_piPlus_GeV = (TH1F *)f_input->Get("Table 1/Hist1D_y1");
    TH1F *h_pT_piPlus_GeV_stat = (TH1F *)f_input->Get("Table 1/Hist1D_y1_e1");
    TH1F *h_pT_piPlus_GeV_syst = (TH1F *)f_input->Get("Table 1/Hist1D_y1_e2");

    TH1F *h_pT_piMinus_GeV = (TH1F *)f_input->Get("Table 1/Hist1D_y2");
    TH1F *h_pT_piMinus_GeV_stat = (TH1F *)f_input->Get("Table 1/Hist1D_y2_e1");
    TH1F *h_pT_piMinus_GeV_syst = (TH1F *)f_input->Get("Table 1/Hist1D_y2_e2");

    if (!h_pT_piPlus_GeV || !h_pT_piMinus_GeV)
    {
        std::cerr << "pT histograms not found" << std::endl;
        return;
    }

    std::cout << "number of bins in pT histograms: " << h_pT_piPlus_GeV->GetNbinsX() << std::endl;
    for (int i_bin = 1; i_bin <= h_pT_piPlus_GeV->GetNbinsX() + 1; i_bin++)
    {
        double statErr = h_pT_piPlus_GeV_stat->GetBinContent(i_bin);
        double systErr = h_pT_piPlus_GeV_syst->GetBinContent(i_bin);
        double totalErr = sqrt(statErr * statErr + systErr * systErr);
        h_pT_piPlus_GeV->SetBinError(i_bin, totalErr);

        statErr = h_pT_piMinus_GeV_stat->GetBinContent(i_bin);
        systErr = h_pT_piMinus_GeV_syst->GetBinContent(i_bin);
        totalErr = sqrt(statErr * statErr + systErr * systErr);
        h_pT_piMinus_GeV->SetBinError(i_bin, totalErr);
    }

    h_pT_piPlus_GeV->SetDirectory(nullptr);
    h_pT_piMinus_GeV->SetDirectory(nullptr);
    f_input->Close();

    // output file
    TString outDir = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies";
    gSystem->mkdir(outDir.Data(), kTRUE);
    TString outName = outDir + "/kT-KT_simulation3.root";
    TFile *f_output = TFile::Open(outName.Data(), "RECREATE");
    if (!f_output || f_output->IsZombie())
    {
        std::cerr << "Cannot open output file " << outName << std::endl;
        return;
    }

    // fits (fitted in the data range, defined from pT = 0)
    TF1 *f_fit_piPlus = FitLevyTsallis(h_pT_piPlus_GeV, "f_fit_piPlus");
    TF1 *f_fit_piMinus = FitLevyTsallis(h_pT_piMinus_GeV, "f_fit_piMinus");

    // fit canvas
    gStyle->SetOptStat(0);
    TCanvas *c_fit = new TCanvas("c_fit", "Levy-Tsallis fits", 900, 700);
    c_fit->SetLogy();
    c_fit->SetLeftMargin(0.14);

    h_pT_piPlus_GeV->SetTitle("");
    h_pT_piPlus_GeV->SetLineColor(kRed + 1);
    h_pT_piPlus_GeV->SetLineWidth(2);
    h_pT_piMinus_GeV->SetLineColor(kBlue + 1);
    h_pT_piMinus_GeV->SetLineWidth(2);

    const char *xTitle = "p_{T} (GeV/c)";
    const char *yTitle = "1/N_{ev} 1/(2#pip_{T}) d^{2}N/(dp_{T}dy) [(GeV/c)^{-2}]";
    h_pT_piPlus_GeV->GetXaxis()->SetTitle(xTitle);
    h_pT_piPlus_GeV->GetYaxis()->SetTitle(yTitle);
    h_pT_piMinus_GeV->GetXaxis()->SetTitle(xTitle);
    h_pT_piMinus_GeV->GetYaxis()->SetTitle(yTitle);

    // frame starting at pT = 0 so that the extrapolated fit below the data is visible
    double yMax = TMath::Max(h_pT_piPlus_GeV->GetMaximum(), h_pT_piMinus_GeV->GetMaximum());
    double yMin = TMath::Min(h_pT_piPlus_GeV->GetMinimum(0.), h_pT_piMinus_GeV->GetMinimum(0.));
    double xMaxData = f_fit_piPlus->GetXmax();
    TH1F *frame = c_fit->DrawFrame(0., yMin * 0.3, xMaxData, yMax * 3., Form(";%s;%s", xTitle, yTitle));
    frame->GetYaxis()->SetTitleOffset(1.5);

    h_pT_piPlus_GeV->Draw("hist SAME");
    h_pT_piMinus_GeV->Draw("hist SAME");

    f_fit_piPlus->SetNpx(1000);
    f_fit_piPlus->SetLineColor(kRed + 1);
    f_fit_piPlus->SetLineWidth(3);
    f_fit_piPlus->Draw("SAME");

    f_fit_piMinus->SetNpx(1000);
    f_fit_piMinus->SetLineColor(kBlue + 1);
    f_fit_piMinus->SetLineWidth(3);
    f_fit_piMinus->Draw("SAME");

    TLegend *leg_fit = new TLegend(0.45, 0.62, 0.88, 0.88);
    leg_fit->SetBorderSize(0);
    leg_fit->AddEntry(h_pT_piPlus_GeV, "#pi^{+} data", "l");
    leg_fit->AddEntry(f_fit_piPlus,
                      Form("Levy-Tsallis fit #pi^{+}  (#chi^{2}/ndf = %.1f/%d)", f_fit_piPlus->GetChisquare(), (int)f_fit_piPlus->GetNDF()), "l");
    leg_fit->AddEntry(h_pT_piMinus_GeV, "#pi^{-} data", "l");
    leg_fit->AddEntry(f_fit_piMinus,
                      Form("Levy-Tsallis fit #pi^{-}  (#chi^{2}/ndf = %.1f/%d)", f_fit_piMinus->GetChisquare(), (int)f_fit_piMinus->GetNDF()), "l");
    leg_fit->Draw();

    c_fit->Modified();
    c_fit->Update();

    f_output->cd();
    c_fit->Write();
    h_pT_piPlus_GeV->Write("h_pT_piPlus_GeV");
    h_pT_piMinus_GeV->Write("h_pT_piMinus_GeV");
    f_fit_piPlus->Write();
    f_fit_piMinus->Write();

    // pT sampling functions (range from 0) and three-particle kT
    TF1 *f_pT_piPlus = MakeSamplingFunction(f_fit_piPlus, "f_pT_piPlus");
    TF1 *f_pT_piMinus = MakeSamplingFunction(f_fit_piMinus, "f_pT_piMinus");

    ThreeParticle_kT_conversion(rng, f_pT_piPlus, f_pT_piMinus, f_output, "MixedCharge", number_of_events);
    ThreeParticle_kT_conversion(rng, f_pT_piPlus, f_pT_piPlus, f_output, "SameCharge", number_of_events);

    f_output->Close();
}