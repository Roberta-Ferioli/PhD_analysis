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

double Q2_pair(const TLorentzVector &pi, const TLorentzVector &pj)
{
    TLorentzVector P = pi + pj;
    TLorentzVector d = pi - pj;
    TLorentzVector q = d - (d.Dot(P) / P.Dot(P)) * P;
    return q.Dot(q);
}


float getkstar(double px1, double py1, double pz1, double mass1,
               double px2, double py2, double pz2, double mass2)
{
  const ROOT::Math::PxPyPzMVector vecpart1(px1 , py1 , pz1 , mass1);
  const ROOT::Math::PxPyPzMVector vecpart2(px2 , py2 , pz2 , mass2);
  const ROOT::Math::PxPyPzMVector trackSum = vecpart1 + vecpart2;

  const float beta = trackSum.Beta();
  const float betax = beta * std::cos(trackSum.Phi()) * std::sin(trackSum.Theta());
  const float betay = beta * std::sin(trackSum.Phi()) * std::sin(trackSum.Theta());
  const float betaz = beta * std::cos(trackSum.Theta());

  ROOT::Math::PxPyPzMVector PartOneCMS(vecpart1);
  ROOT::Math::PxPyPzMVector PartTwoCMS(vecpart2);

  const ROOT::Math::Boost boostPRF = ROOT::Math::Boost(-betax, -betay, -betaz);
  PartOneCMS = boostPRF(PartOneCMS);
  PartTwoCMS = boostPRF(PartTwoCMS);

  const ROOT::Math::PxPyPzMVector trackRelK = PartOneCMS - PartTwoCMS;
  return 0.5 * trackRelK.P();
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


void MixedEventSim(TRandom3 &rng, TF1 *f1, TF1 *f2, TFile *outputFile, const char *name, Long64_t nEvents)
{
    const int kBins = 500;
    const double kmax = 50; // GeV/c
    TH1F *hKstar = new TH1F(Form("hKstar_%s", name), Form("k* distribution (%s)", name), kBins, 0., kmax);
    outputFile->cd();

    for(Long64_t iEvent = 0; iEvent < nEvents; iEvent++)
    {
        double pt1 = f1->GetRandom(&rng);
        double pt2 = f2->GetRandom(&rng);

        if (pt1 < 0.16 || pt2 < 0.16) continue;

        double phi1 = rng.Uniform(0., 2 * TMath::Pi());
        double phi2 = rng.Uniform(0., 2 * TMath::Pi());

        double y1 = rng.Uniform(-0.5, 0.5);
        double y2 = rng.Uniform(-0.5, 0.5);

        double mt1 = sqrt(pt1 * pt1 + kMassPion_GeV * kMassPion_GeV);
        double mt2 = sqrt(pt2 * pt2 + kMassPion_GeV * kMassPion_GeV);

        double pz1 = mt1 * sinh(y1);
        double pz2 = mt2 * sinh(y2);

        double p1x = pt1 * cos(phi1);
        double p1y = pt1 * sin(phi1);
        double p2x = pt2 * cos(phi2);
        double p2y = pt2 * sin(phi2);

        float kstar = getkstar(p1x, p1y, pz1, kMassPion_GeV, p2x, p2y, pz2, kMassPion_GeV);
        hKstar->Fill(kstar*1000.); // GeV/c -> MeV/c
    }
    outputFile->cd();
    hKstar->GetXaxis()->SetTitle("k* (GeV/c)");
    hKstar->GetYaxis()->SetTitle("Counts");
    hKstar->SetTitle(Form("k* distribution (%s)", name));
    hKstar->Write();
}


void kTME_2bodySimulation()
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
    TString outName = outDir + "/2body_kstar_simME.root";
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
   
    MixedEventSim(rng, f_fit_piPlus, f_fit_piMinus, f_output, "MixedCharge", number_of_events);
    MixedEventSim(rng, f_fit_piPlus, f_fit_piPlus, f_output, "SameCharge", number_of_events);
    f_output->Close();
    std::cout << "Simulation completed. Output file: " << outName << std::endl;
}