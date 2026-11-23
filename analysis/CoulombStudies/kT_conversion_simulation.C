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
#include "TLorentzVector.h"

// Levy-Tsallis, pT in GeV/c. Parameters: [0] = dN/dy, [1] = n, [2] = C (GeV/c)
//   d2N/(dpT dy) = dN/dy * pT * (n-1)(n-2) / [nC (nC + m0 (n-2))] * (1 + (mT - m0)/(nC))^(-n)
// The input spectra are 1/Nev * 1/(2 pi pT) d2N/(dpT dy), so the fit uses the
// form divided by 2 pi pT and the sampling uses d2N/(dpT dy).
static const double kMassPion_GeV = 0.13957039;

// q_ij^2 Negative Minkowski metric, q_ij^2 = -(p_i - p_j)^2
double Q2_pair(const TLorentzVector &pi, const TLorentzVector &pj)
{
    TLorentzVector P = pi + pj;
    TLorentzVector d = pi - pj;
    TLorentzVector q = d - (d.Dot(P) / P.Dot(P)) * P;
    return q.Dot(q);
}


double ComputeQ3(const TLorentzVector &p1, const TLorentzVector &p2, const TLorentzVector &p3)
{
    double s = -(Q2_pair(p1, p2) + Q2_pair(p2, p3) + Q2_pair(p3, p1));
    return std::sqrt(std::max(0., s));
}


void DistributionForEachInterval(TH2F* h_KT3_kt,TFile* outputFile,TString ChargeCombo ="Mixed",TString ktval ="kt12") // y: KT3, x: kT12, kT23, kT13
{
    std::vector<double> kT12_bins = {0.2,0.3,0.4,0.5,0.6,0.7,0.8};
    double probs[2] = {0.16,0.84};
    double quantiles[2] = {0.,0.};

    TGraphAsymmErrors* g_KT3_kt12_mode = new TGraphAsymmErrors();
    g_KT3_kt12_mode->SetName(Form("g_KT3_kt_mode_%s_%s", ChargeCombo.Data(), ktval.Data()));
    g_KT3_kt12_mode->SetTitle("Mode of k_{T,3} for each k_{T,12} interval; k_{T,12} (GeV/c); mode of k_{T,3} (GeV/c)");
    g_KT3_kt12_mode->SetMarkerStyle(20);
    g_KT3_kt12_mode->SetMarkerColor(kBlue);
    g_KT3_kt12_mode->SetLineColor(kBlue);

    TGraphErrors* g_KT3_kt12_mean = new TGraphErrors();
    g_KT3_kt12_mean->SetName(Form("g_KT3_kt_mean_%s_%s", ChargeCombo.Data(), ktval.Data()));
    g_KT3_kt12_mean->SetTitle("Mean of k_{T,3} for each k_{T,12} interval; k_{T,12} (GeV/c); mean of k_{T,3} (GeV/c)");
    g_KT3_kt12_mean->SetMarkerStyle(21);
    g_KT3_kt12_mean->SetMarkerColor(kRed);
    g_KT3_kt12_mean->SetLineColor(kRed);

    outputFile->cd();

    for(int i_bin = 0; i_bin < kT12_bins.size()-1; i_bin++)
    {
        double kT12_min = kT12_bins[i_bin];
        double kT12_max = kT12_bins[i_bin+1];

        TH1F* h_KT3_kt12 = (TH1F*)h_KT3_kt->ProjectionY(Form("h_KT3_kt%s_%.2f_%.2f_ChargeSyst=%s",ktval.Data(),kT12_min,kT12_max,ChargeCombo.Data()),h_KT3_kt->GetXaxis()->FindBin(kT12_min),h_KT3_kt->GetXaxis()->FindBin(kT12_max));

        double mode = h_KT3_kt12->GetBinCenter(h_KT3_kt12->GetMaximumBin());
        h_KT3_kt12->GetQuantiles(2, quantiles, probs);
        double q16 = quantiles[0];
        double q84 = quantiles[1];


        g_KT3_kt12_mode->SetPoint(i_bin, (kT12_min + kT12_max) / 2, mode);
        g_KT3_kt12_mode->SetPointError(i_bin, (kT12_max - kT12_min) / 2, (kT12_max - kT12_min) / 2, mode - q16, q84 - mode);

        g_KT3_kt12_mean->SetPoint(i_bin, (kT12_min + kT12_max) / 2, h_KT3_kt12->GetMean());
        g_KT3_kt12_mean->SetPointError(i_bin, (kT12_max - kT12_min) / 2, h_KT3_kt12->GetRMS());

        h_KT3_kt12->SetTitle(Form("k_{T,3} distribution for %.2f < k_{T,12} < %.2f",kT12_min,kT12_max));
        h_KT3_kt12->GetXaxis()->SetTitle("k_{T,3} (GeV/c)");
        h_KT3_kt12->GetYaxis()->SetTitle("Counts");

        h_KT3_kt12->Write();

      

        std::cout << "For kT2b = " << ktval <<"System=" << ChargeCombo << " in [" << kT12_min << "," << kT12_max << "] the mode of kT3 is " << mode << " and the quantiles are " << q16 << " and " << q84 << std::endl;
    }
    TCanvas* c_KT3_kt12 = new TCanvas(Form("c_KT3_kt%s_%s",ktval.Data(),ChargeCombo.Data()),Form("c_KT3_kt%s_%s",ktval.Data(),ChargeCombo.Data()),900,700);
    c_KT3_kt12->cd();
    g_KT3_kt12_mode->Draw("AP");
    g_KT3_kt12_mean->Draw("P SAME");
    TLegend* leg_KT3_kt12 = new TLegend(0.45,0.62,0.88,0.88);
    leg_KT3_kt12->AddEntry(g_KT3_kt12_mode,"Mode of k_{T,3}","p");
    leg_KT3_kt12->AddEntry(g_KT3_kt12_mean,"Mean of k_{T,3}","p");
    leg_KT3_kt12->Draw();
    c_KT3_kt12->Write();
}

void FixHist_pTNormalization(TH1F* hist,TFile *outputFile)
{
    for (int i_bin = 1; i_bin <= hist->GetNbinsX(); i_bin++)
    {
        double binContent = hist->GetBinContent(i_bin);
        double pt_val= hist->GetBinCenter(i_bin);
        hist->SetBinContent(i_bin, binContent * 2 * TMath::Pi() * pt_val);
        hist->SetBinError(i_bin, hist->GetBinError(i_bin) * 2 * TMath::Pi() * pt_val);
    }
    outputFile->cd();
    TString histName = hist->GetName();
    hist->GetYaxis()->SetTitle("1/N_{ev} d^{2}N/(dp_{T}dy) [(GeV/c)^{-1}]");
    hist->GetXaxis()->SetTitle("p_{T} (GeV/c)");
    hist->Write(Form("pT_Normalized_%s",histName.Data()));
}

TF1 *GetBlastWave(double mass, TH1F *h, TFile *outputFile, bool fixShape = true)
{
    const double T_kin  = 0.095;                  // GeV
    const double k      = 0.712;                  // exponent of the velocity profile
    const double beta_s = 0.651 * (2. + k) / 2.;  // from <beta_T>

    ThermalModels *tm = new ThermalModels(); // default kdNdpt: x * integral = d2N/(dpT dy)
    TF1 *f = tm->GetBGBW(mass, beta_s, T_kin, k, 1.0, Form("fBGBW_%s", h->GetName()));
    // par: 0 = mass (fixed), 1 = beta_s, 2 = T, 3 = n, 4 = norm

    // starting norm from the data (the function is linear in norm)
    int b = h->FindBin(0.5);
    double f1 = f->Eval(h->GetBinCenter(b));
    double norm0 = (f1 > 0.) ? h->GetBinContent(b) / f1 : 1.;
    f->SetParameter(4, norm0);
    f->SetParLimits(4, 1e-3 * norm0, 1e3 * norm0);

    if (fixShape)
    {
        f->FixParameter(1, beta_s);
        f->FixParameter(2, T_kin);
        f->FixParameter(3, k);
    }
    else
    {
        f->SetParLimits(1, 0.3, 0.99);
        f->SetParLimits(2, 0.05, 0.20);
        f->SetParLimits(3, 0.1, 5.);
    }

    f->SetRange(0.0, 1.2);            // ALICE fit range for pions
    h->Fit(f, "RQ+");
    f->SetRange(0., h->GetXaxis()->GetXmax());

    std::cout << h->GetName() << ": chi2/ndf = " << f->GetChisquare() << "/" << f->GetNDF()
              << "  beta_s=" << f->GetParameter(1) << " T=" << f->GetParameter(2)
              << " n=" << f->GetParameter(3) << " norm=" << f->GetParameter(4) << std::endl;
    return f;
}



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
                                 Long64_t number_of_events = 100000000, bool doQA = false)
{
    const int kBins = 100;
    const double kMax = 1.; // GeV/c

    outputFile->cd();

    TH1F *h_kT_3B = new TH1F(Form("h_kT3_%s", chargeType.Data()),
                             Form("k_{T,3} (%s);k_{T,3} (GeV/c);Counts", chargeType.Data()),
                             kBins, 0, kMax);

    TH1F *h_Q3_Tot = new TH1F(Form("h_Q3_Tot_%s", chargeType.Data()),Form("Q_{3,Tot} (%s);Q_{3,Tot} (GeV/c);Counts", chargeType.Data()),kBins/4, 0,200);
    TH1F *h_Q3_FirstBin = new TH1F(Form("h_FirstBin_%s", chargeType.Data()),Form("Q_{3,FirstBin} (%s);Q_{3,FirstBin} (GeV/c);Counts", chargeType.Data()),100, 0, 200);
    TH1F *h_Q3_SecondBin = new TH1F(Form("h_SecondBin_%s", chargeType.Data()),Form("Q_{3,SecondBin} (%s);Q_{3,SecondBin} (GeV/c);Counts", chargeType.Data()),100, 0, 200);

    TH2F *h_kT_3B_vs_kT12 = new TH2F(Form("h_kT3_vs_kT12_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,12} (%s);k_{T,12} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0.16, 0.3);
    TH2F *h_kT_3B_vs_kT23 = new TH2F(Form("h_kT3_vs_kT23_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,23} (%s);k_{T,23} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0.16, 0.3);
    TH2F *h_kT_3B_vs_kT13 = new TH2F(Form("h_kT3_vs_kT13_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,13} (%s);k_{T,13} (GeV/c);k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);


    TH2F* h_kT_3B_vs_kT12_q3cut = new TH2F(Form("h_kT3_vs_kT12_q3cut_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,12} (%s) with Q3 cut; k_{T,12} (GeV/c); k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);

    TH2F* h_kT_3B_vs_kT23_q3cut = new TH2F(Form("h_kT3_vs_kT23_q3cut_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,23} (%s) with Q3 cut; k_{T,23} (GeV/c); k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);

    TH2F* h_kT_3B_vs_kT13_q3cut = new TH2F(Form("h_kT3_vs_kT13_q3cut_%s", chargeType.Data()),
                                     Form("k_{T,3} vs k_{T,13} (%s) with Q3 cut; k_{T,13} (GeV/c); k_{T,3} (GeV/c)", chargeType.Data()),
                                     kBins, 0, kMax, kBins, 0, kMax);

    TH2F *hPalla12_23 = new TH2F(Form("hPalla12_%s", chargeType.Data()), Form("hPalla12 (%s);k_{T,12} (GeV/c);k_{T,23} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);
    TH2F *hPalla23_13 = new TH2F(Form("hPalla23_%s", chargeType.Data()), Form("hPalla23 (%s);k_{T,23} (GeV/c);k_{T,13} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);
    TH2F *hPalla13_12 = new TH2F(Form("hPalla13_%s", chargeType.Data()), Form("hPalla13 (%s);k_{T,13} (GeV/c);k_{T,12} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);

    TH2F *hPalla12_23_secondBin = new TH2F(Form("hPalla12_secondBin_%s", chargeType.Data()), Form("hPalla12_secondBin (%s);k_{T,12} (GeV/c);k_{T,23} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);
    TH2F *hPalla23_13_secondBin = new TH2F(Form("hPalla23_secondBin_%s", chargeType.Data()), Form("hPalla23_secondBin (%s);k_{T,23} (GeV/c);k_{T,13} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);
    TH2F *hPalla13_12_secondBin = new TH2F(Form("hPalla13_secondBin_%s", chargeType.Data()), Form("hPalla13_secondBin (%s);k_{T,13} (GeV/c);k_{T,12} (GeV/c)", chargeType.Data()), kBins, 0, kMax, kBins, 0, kMax);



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
        double pt1 = f_pT1->GetRandom(0.16, f_pT1->GetXmax(), &rng);
        double pt2 = f_pT2->GetRandom(0.16, f_pT2->GetXmax(), &rng);
        double pt3 = f_pT2->GetRandom(0.16, f_pT2->GetXmax(), &rng);


        double phi1 = rng.Uniform(0., 2. * TMath::Pi());
        double phi2 = rng.Uniform(0., 2. * TMath::Pi());
        double phi3 = rng.Uniform(0., 2. * TMath::Pi());

        if(doQA)
        {
            h_phi1->Fill(phi1);
            h_cos_phi1->Fill(cos(phi1));
            h_sin_phi1->Fill(sin(phi1));
            hP_T_campionate->Fill(pt1);
        }

        double y1 = rng.Uniform(-0.5, 0.5); //rapidity
        double y2 = rng.Uniform(-0.5, 0.5);
        double y3 = rng.Uniform(-0.5, 0.5);

        double mt1=sqrt(pt1 * pt1 + kMassPion_GeV * kMassPion_GeV);
        double mt2=sqrt(pt2 * pt2 + kMassPion_GeV * kMassPion_GeV);
        double mt3=sqrt(pt3 * pt3 + kMassPion_GeV * kMassPion_GeV);

        double pz1=mt1 * sinh(y1);
        double pz2=mt2 * sinh(y2);
        double pz3=mt3 * sinh(y3);

        double px1 = pt1 * cos(phi1);
        double py1 = pt1 * sin(phi1);
        double px2 = pt2 * cos(phi2);
        double py2 = pt2 * sin(phi2);
        double px3 = pt3 * cos(phi3);
        double py3 = pt3 * sin(phi3);

        TLorentzVector p1(px1, py1, pz1, mt1*cosh(y1));
        TLorentzVector p2(px2, py2, pz2, mt2*cosh(y2));
        TLorentzVector p3(px3, py3, pz3, mt3*cosh(y3));

        double Q3_Tot = ComputeQ3(p1, p2, p3)*1000.; // MeV/c
        h_Q3_Tot->Fill(Q3_Tot);
        //if(Q3_Tot > 0.12) continue;
      
        double k_T = sqrt((px1 + px2 + px3) * (px1 + px2 + px3) + (py1 + py2 + py3) * (py1 + py2 + py3)) / 3.;
        double k_t12 = sqrt((px1 + px2) * (px1 + px2) + (py1 + py2) * (py1 + py2)) / 2.;
        double k_t23 = sqrt((px2 + px3) * (px2 + px3) + (py2 + py3) * (py2 + py3)) / 2.;
        double k_t13 = sqrt((px1 + px3) * (px1 + px3) + (py1 + py3) * (py1 + py3)) / 2.;

        h_kT_3B->Fill(k_T);
        h_kT_3B_vs_kT12->Fill(k_t12, k_T);
        h_kT_3B_vs_kT23->Fill(k_t23, k_T);
        h_kT_3B_vs_kT13->Fill(k_t13, k_T);

        if(0.16 <= k_T && k_T <= 0.3)
        {
            hPalla12_23->Fill(k_t12, k_t23);
            hPalla23_13->Fill(k_t23, k_t13);
            hPalla13_12->Fill(k_t13, k_t12);
            h_Q3_FirstBin->Fill(Q3_Tot);
        }

        if(0.3 < k_T && k_T <= 1)
        {
            hPalla12_23_secondBin->Fill(k_t12, k_t23);
            hPalla23_13_secondBin->Fill(k_t23, k_t13);
            hPalla13_12_secondBin->Fill(k_t13, k_t12);
            h_Q3_SecondBin->Fill(Q3_Tot);
        }

        if (Q3_Tot < 0.12)
        {
            h_kT_3B_vs_kT12_q3cut->Fill(k_t12, k_T);
            h_kT_3B_vs_kT23_q3cut->Fill(k_t23, k_T);
            h_kT_3B_vs_kT13_q3cut->Fill(k_t13, k_T);
        }

        if(doQA)
        {
            h_px->Fill(px1);
            h_py->Fill(py1);
            totPx->Fill(px1 + px2 + px3);
            TotPx2b->Fill(px1 + px2);

            Py_2->Fill((py1 + py2) * (py1 + py2));
            Px_2->Fill((px1 + px2) * (px1 + px2));
            Pt_2->Fill((px1 + px2) * (px1 + px2) + (py1 + py2) * (py1 + py2));
        }
    }

    outputFile->cd();

    DistributionForEachInterval(h_kT_3B_vs_kT12,outputFile,chargeType,"kt12");
    DistributionForEachInterval(h_kT_3B_vs_kT23,outputFile,chargeType,"kt23");
    DistributionForEachInterval(h_kT_3B_vs_kT13,outputFile,chargeType,"kt13");

    h_kT_3B->Write();
    h_kT_3B_vs_kT12->Write();
    h_kT_3B_vs_kT23->Write();
    h_kT_3B_vs_kT13->Write();

    if(doQA)
    {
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
        hP_T_campionate->Write();
    }

    h_kT12->Write();
    h_kT23->Write();
    h_kT13->Write();
    hPalla12_23->Write();
    hPalla23_13->Write();
    hPalla13_12->Write();
    h_Q3_FirstBin->Write();
    h_Q3_Tot->Write();
    h_Q3_SecondBin->Write();
    hPalla12_23_secondBin->Write();
    hPalla23_13_secondBin->Write();
    hPalla13_12_secondBin->Write();
    h_kT_3B_vs_kT12_q3cut->Write();
    h_kT_3B_vs_kT23_q3cut->Write();
    h_kT_3B_vs_kT13_q3cut->Write();
}



void kT_conversion_simulation()
{
    Long64_t number_of_events = 100000000;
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
    TString outName = outDir + "/kT-KT_simulationIntResults_Q3Nocut.root";
    TFile *f_output = TFile::Open(outName.Data(), "RECREATE");
    if (!f_output || f_output->IsZombie())
    {
        std::cerr << "Cannot open output file " << outName << std::endl;
        return;
    }

    FixHist_pTNormalization(h_pT_piPlus_GeV, f_output);
    FixHist_pTNormalization(h_pT_piMinus_GeV, f_output);

    // fits (fitted in the data range, defined from pT = 0)
    TF1 *f_fit_piPlus = GetBlastWave(kMassPion_GeV, h_pT_piPlus_GeV, f_output);
    TF1 *f_fit_piMinus = GetBlastWave(kMassPion_GeV, h_pT_piMinus_GeV, f_output);

    // fit canvas
    gStyle->SetOptStat(0);
    TCanvas *c_fit = new TCanvas("c_fit", "Blast Wave fits", 900, 700);
    c_fit->SetLogy();
    c_fit->SetLeftMargin(0.14);

    h_pT_piPlus_GeV->SetTitle("");
    h_pT_piPlus_GeV->SetLineColor(kRed + 1);
    h_pT_piPlus_GeV->SetLineWidth(2);
    h_pT_piMinus_GeV->SetLineColor(kBlue + 1);
    h_pT_piMinus_GeV->SetLineWidth(2);

    const char *xTitle = "p_{T} (GeV/c)";
    const char *yTitle = "1/N_{ev} d^{2}N/(dp_{T}dy) [(GeV/c)^{-1}]";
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
                      Form("Blast Wave fit #pi^{+}  (#chi^{2}/ndf = %.1f/%d)", f_fit_piPlus->GetChisquare(), (int)f_fit_piPlus->GetNDF()), "l");
    leg_fit->AddEntry(h_pT_piMinus_GeV, "#pi^{-} data", "l");
    leg_fit->AddEntry(f_fit_piMinus,
                      Form("Blast Wave fit #pi^{-}  (#chi^{2}/ndf = %.1f/%d)", f_fit_piMinus->GetChisquare(), (int)f_fit_piMinus->GetNDF()), "l");
    leg_fit->Draw();

    c_fit->Modified();
    c_fit->Update();

    f_output->cd();
    c_fit->Write();
    h_pT_piPlus_GeV->Write("h_pT_piPlus_GeV");
    h_pT_piMinus_GeV->Write("h_pT_piMinus_GeV");
    f_fit_piPlus->Write();
    f_fit_piMinus->Write();

    

    ThreeParticle_kT_conversion(rng, f_fit_piPlus, f_fit_piMinus, f_output, "MixedCharge", number_of_events,false);
    ThreeParticle_kT_conversion(rng, f_fit_piPlus, f_fit_piPlus, f_output, "SameCharge", number_of_events,false);

    f_output->Close();
}