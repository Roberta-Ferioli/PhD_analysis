// Combined fit of the pi-pi correlation functions (same charge "SC" + opposite charge "MC")
// with shared source parameters (p, r_p, r_r, lambda) and separate baselines, plus a systematic study.
//
// Systematic variations (full grid, nested loops):
//   p_val (2) x fracResCut (2) x baseline {constant, a + b*k*} (2) x kmin (2) x kmax (2) x purity*fracDCA (3)
//   = 96 configurations, plus 1 nominal reference fit (index 0, outside the grid).
// In every configuration p_val and lambdaFlat are FIXED to the values of that configuration
// (as in the previous single-fit systematic study); the radii and the baselines are free.
// The systematic band is the real envelope (min/max, not symmetric) of all fits, nominal included.
//
// Structure of this file:
//   1) physics helpers and CF model
//   2) data preparation
//   3) combined chi2 and combined fit
//   4) plotting (nominal fit, systematic band + pull)
//   5) main macro

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // constants used in the analysis
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"

#include <iostream>
#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TFile.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TF1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TColor.h"
#include "TMath.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"

// ===========================================================================
// 1) Physics helpers and CF model
// ===========================================================================

double GaussSource(double r, double r0)
{
    return 4.*TMath::Pi()*r*r*
           pow(4.*TMath::Pi()*r0*r0,-1.5)*
           exp(-(r*r)/(4.*r0*r0));
}

// Correlation function from the wave function histogram integrated over a Gaussian source
// (the warning printed when the source integral exceeds 1 was removed: it would flood the output)
double GetCorrFunc(double k, double r0, TH2F* hWaveFun)
{
    double source_int = 0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for (int ir = 1; ir <= hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir, ik); // data are in GeV, WF in MeV
        double S = GaussSource(r, r0);
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if (source_int > 1 + 1e-4) sum /= source_int;
    return sum;
}

// CF model: baseline * ( (1-lambdaFlat) * (p^2 CF_p + 2p(1-p) CF_pr + (1-p)^2 CF_r) + lambdaFlat )
// The source is the sum of 3 Gaussians (primary-primary, primary-resonance, resonance-resonance).
// Parameters: 0 = baseline a, 1 = p_val, 2 = r_p, 3 = r_r, 4 = lambdaFlat, 5 = slope b
// The baseline is a + b*k* (b = 0 gives the constant baseline).
TF1* MakeModel(const TString& name, TH2F* wf, double kmaxHist)
{
    return new TF1(name,
        [wf](double* x, double* par)
        {
            double k = x[0];
            double baseline   = par[0] + par[5]*k;
            double p_val      = par[1];
            double r_p        = par[2];
            double r_r        = par[3];
            double lambdaFlat = par[4];
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.); // effective radius for the mixed pairs

            double CF_p  = GetCorrFunc(k, r_p,  wf);
            double CF_r  = GetCorrFunc(k, r_r,  wf);
            double CF_pr = GetCorrFunc(k, r_pr, wf);
            return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1.-p_val)*CF_pr + (1.-p_val)*(1.-p_val)*CF_r ) + lambdaFlat);
        },
        0., kmaxHist, 6);
}

// ===========================================================================
// 2) Data preparation
// ===========================================================================

// Build the k* histogram (k* = qinv/2, GeV -> MeV, as the WF histograms) with total error = stat (+) syst
TH1F* PrepareData(TFile* f, const char* table, const char* newName)
{
    TH1F* h  = (TH1F*)f->Get(Form("%s/Hist1D_y1",    table));
    TH1F* hs = (TH1F*)f->Get(Form("%s/Hist1D_y1_e2", table));  // syst error
    TH1F* ht = (TH1F*)f->Get(Form("%s/Hist1D_y1_e1", table));  // stat error
    if (!h || !hs || !ht) return nullptr;

    TH1F* out = new TH1F(newName, newName, h->GetNbinsX(),
                         h->GetXaxis()->GetXmin()*1000./2.,
                         h->GetXaxis()->GetXmax()*1000./2.);
    out->SetDirectory(nullptr);
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        out->SetBinContent(i, h->GetBinContent(i));
        out->SetBinError(i, sqrt(pow(hs->GetBinContent(i),2) + pow(ht->GetBinContent(i),2)));
    }
    return out;
}

// ===========================================================================
// 3) Combined chi2 and combined fit
// ===========================================================================

// Limits of the linear baseline (used only in the "linear baseline" variations)
const double aLinMin = 0.90, aLinMax = 1.10;   // limits of the intercept a
const double slopeMaxRel = 0.20;               // |b|*kmax <= 0.20 (baseline changes at most 20% over the range)

// x max of the canvases for the nominal fit (as in the original macro)
const double kPlotXmax = 35.;

// Result of one combined fit
struct FitRes {
    bool   valid = false;       // false if the fit was not performed (not enough bins) or failed
    int    minStatus = -1;      // Minuit2 status code
    double normMC = NAN, normSC = NAN, p = NAN, rp = NAN, rr = NAN, lambda = NAN;
    double slopeMC = NAN, slopeSC = NAN;
    double drp = NAN, drr = NAN;
    double chi2 = NAN, chi2MC = NAN, chi2SC = NAN;
    int    nBinsMC = 0, nBinsSC = 0, nFree = 0;
    double ndf = 0.;
};

// One fit configuration
struct Config {
    TString name;
    double purityDCA = 0., fracRes = 0., p = 0.;   // input
    double lambdaFlat = 0.;                         // derived
    bool   linBase = false;                         // baseline a + b*k instead of constant
    double kFitMin = 0.;                            // MeV/c
    double kFitMax = -1.;                           // MeV/c, -1 = no upper cut (histogram maximum)
    FitRes res;
};

// Global chi2 = chi2(MC) + chi2(SC) with shared source parameters.
// Minimizer parameters:
//   P[0] Norm_MC, P[1] Norm_SC, P[2] p_val, P[3] r_p, P[4] r_r, P[5] lambda, P[6] slope_MC, P[7] slope_SC
struct GlobalChi2 {

    TH1F* hMC;
    TH1F* hSC;
    TF1*  fMC;
    TF1*  fSC;
    double kLo, kHi;   // fit range (bins outside are ignored; same range for both channels)

    GlobalChi2(TH1F* hMC_, TH1F* hSC_, TF1* fMC_, TF1* fSC_, double kLo_, double kHi_)
        : hMC(hMC_), hSC(hSC_), fMC(fMC_), fSC(fSC_), kLo(kLo_), kHi(kHi_) {}

    // Number of bins used in the fit (inside the range and with positive error)
    int CountBins(const TH1F* h) const
    {
        int n = 0;
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            double x = h->GetBinCenter(ib);
            if (h->GetBinError(ib) > 0. && x >= kLo && x <= kHi) ++n;
        }
        return n;
    }

    // Split the minimizer parameters into the parameter arrays of the two models
    static void Unpack(const double* P, double* parsMC, double* parsSC)
    {
        parsMC[0] = P[0]; parsMC[1] = P[2]; parsMC[2] = P[3]; parsMC[3] = P[4]; parsMC[4] = P[5]; parsMC[5] = P[6];
        parsSC[0] = P[1]; parsSC[1] = P[2]; parsSC[2] = P[3]; parsSC[3] = P[4]; parsSC[4] = P[5]; parsSC[5] = P[7];
    }

    // Chi2 of one channel
    double Chi2Channel(const TH1F* h, TF1* f, const double* pars) const
    {
        double chi2 = 0.;
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            double err = h->GetBinError(ib);
            if (err <= 0.) continue;
            double x = h->GetBinCenter(ib);
            if (x < kLo || x > kHi) continue;
            double y     = h->GetBinContent(ib);
            double model = f->EvalPar(&x, pars);
            chi2 += pow((y - model)/err, 2);
        }
        return chi2;
    }

    double operator()(const double* P) const
    {
        double parsMC[6], parsSC[6];
        Unpack(P, parsMC, parsSC);
        return Chi2Channel(hMC, fMC, parsMC) + Chi2Channel(hSC, fSC, parsSC);
    }
};

// One combined fit.
//  - freeFractions = false: p_val and lambda are fixed to cfg.p and cfg.lambdaFlat
//  - freeFractions = true : p_val and lambda are free with the limits of the original combined fit
//  - verbose: print the full fit information (status, parameters, chi2, correlations)
FitRes FitCombined(const Config& cfg, bool freeFractions, TH1F* hSC, TH1F* hMC,
                   TF1* modelSC, TF1* modelMC, bool verbose)
{
    FitRes res;
    const double kref = std::max(hSC->GetXaxis()->GetXmax(), hMC->GetXaxis()->GetXmax());
    const double kLo  = cfg.kFitMin;
    const double kHi  = (cfg.kFitMax > 0.) ? cfg.kFitMax : 1e9;

    GlobalChi2 chi2fn(hMC, hSC, modelMC, modelSC, kLo, kHi);
    res.nBinsMC = chi2fn.CountBins(hMC);
    res.nBinsSC = chi2fn.CountBins(hSC);
    if (res.nBinsMC < 6 || res.nBinsSC < 6) {   // not enough bins: fit not performed
        std::cerr << "NOTE: " << cfg.name << " skipped (bins in range: MC " << res.nBinsMC
                  << ", SC " << res.nBinsSC << ")" << std::endl;
        return res;
    }

    std::unique_ptr<ROOT::Math::Minimizer> minim(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    minim->SetPrintLevel(0);
    ROOT::Math::Functor fcn(chi2fn, 8);
    minim->SetFunction(fcn);

    // baselines (constant: a in [0.99, 1.01] and slope fixed to 0; linear: a and b free)
    const double aLo = cfg.linBase ? aLinMin : 0.99;
    const double aHi = cfg.linBase ? aLinMax : 1.01;
    minim->SetLimitedVariable(0, "Norm_MC", 1., 0.001, aLo, aHi);
    minim->SetLimitedVariable(1, "Norm_SC", 1., 0.001, aLo, aHi);

    // fractions
    if (freeFractions) {
        minim->SetLimitedVariable(2, "p_val",  0.4100, 0.001, 0.39, 0.43);
        minim->SetLimitedVariable(5, "lambda", 0.399,  0.001, 0.36, 0.44);
    } else {
        minim->SetFixedVariable(2, "p_val",  cfg.p);
        minim->SetFixedVariable(5, "lambda", cfg.lambdaFlat);
    }

    // source radii
    minim->SetLimitedVariable(3, "r_p", 6.72,  0.01, 6.6, 6.8);
    minim->SetLimitedVariable(4, "r_r", 15.16, 0.01, 13., 16.);

    // slopes of the baselines
    if (cfg.linBase) {
        const double sMax = slopeMaxRel/kref;
        minim->SetLimitedVariable(6, "slope_MC", 0., 0.01*sMax, -sMax, sMax);
        minim->SetLimitedVariable(7, "slope_SC", 0., 0.01*sMax, -sMax, sMax);
    } else {
        minim->SetFixedVariable(6, "slope_MC", 0.);
        minim->SetFixedVariable(7, "slope_SC", 0.);
    }

    bool ok = minim->Minimize();
    const double* X = minim->X();
    const double* E = minim->Errors();

    res.minStatus = minim->Status();
    res.normMC = X[0]; res.normSC = X[1]; res.p = X[2]; res.rp = X[3]; res.rr = X[4]; res.lambda = X[5];
    res.slopeMC = X[6]; res.slopeSC = X[7];
    res.drp = E[3]; res.drr = E[4];
    res.chi2  = minim->MinValue();
    res.nFree = minim->NFree();
    res.ndf   = res.nBinsMC + res.nBinsSC - res.nFree;

    double parsMC[6], parsSC[6];
    GlobalChi2::Unpack(X, parsMC, parsSC);
    res.chi2MC = chi2fn.Chi2Channel(hMC, modelMC, parsMC);
    res.chi2SC = chi2fn.Chi2Channel(hSC, modelSC, parsSC);
    res.valid  = std::isfinite(res.chi2) && res.ndf > 0.;

    if (verbose) {
        std::cout << "Minimization status: " << ok << ", status code: " << minim->Status() << std::endl;
        for (int i = 0; i < 8; ++i)
            std::cout << minim->VariableName(i) << " = " << X[i] << " +/- " << E[i] << std::endl;
        std::cout << "Chi2 = " << res.chi2 << " (MC: " << res.chi2MC << ", SC: " << res.chi2SC << ")" << std::endl;
        std::cout << "NDF = " << res.ndf << " (free parameters: " << res.nFree << ")" << std::endl;
        std::cout << "r_pr = " << sqrt((res.rp*res.rp + res.rr*res.rr)/2.) << std::endl;
        for (int i = 0; i < 8; ++i) {            // correlations between free parameters
            if (minim->IsFixedVariable(i)) continue;
            for (int j = i+1; j < 8; ++j) {
                if (minim->IsFixedVariable(j)) continue;
                std::cout << minim->VariableName(i) << " vs " << minim->VariableName(j)
                          << " : " << minim->Correlation(i, j) << std::endl;
            }
        }
    }
    return res;
}

// ===========================================================================
// 4) Plotting
// ===========================================================================

// One panel: data, fit, components, flat part, baseline and legend
void DrawFitPanel(TH1F* hData, TF1* fit, int fitColor,
                  TF1* fPrim, TF1* fMix, TF1* fRes, TF1* fFlat,
                  const char* frameTitle, const char* dataLabel)
{
    gPad->DrawFrame(0., 0., kPlotXmax, 5., frameTitle);
    SetHistInfo(hData, kBlack, 20, 1.0, dataLabel, "k* (MeV/c)", "C(k*)", 1);
    hData->Draw("E same");

    SetTF1info(fit, fitColor, 20, 1.0, "Fit with CF", "r (fm)", "S(r)", 1);
    fit->Draw("L same");
    SetTF1info(fPrim, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2);
    fPrim->Draw("L same");
    SetTF1info(fMix, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4);
    fMix->Draw("L same");
    SetTF1info(fRes, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9);
    fRes->Draw("L same");
    SetTF1info(fFlat, kMagenta, 20, 1.0, "Flat", "r (fm)", "S(r)", 3);
    fFlat->Draw("L same");

    double baseline_value = fit->GetParameter(0);
    TLine* line = new TLine(0., baseline_value, hData->GetXaxis()->GetXmax(), baseline_value);
    line->SetLineColor(kGray);
    line->SetLineStyle(2);
    line->Draw("Same");

    TLegend* legend = new TLegend(0.6, 0.7, 0.9, 0.9);
    legend->AddEntry(hData, dataLabel, "lep");
    legend->AddEntry(fit, "Fit with CF", "l");
    legend->AddEntry(fPrim, "Primary-Primary", "l");
    legend->AddEntry(fMix, "Primary-Resonance", "l");
    legend->AddEntry(fRes, "Resonance-Resonance", "l");
    legend->AddEntry(fFlat, "Flat", "l");
    legend->AddEntry(line, "Baseline", "l");
    legend->SetBorderSize(0);
    legend->Draw();
}

// Canvases of the nominal fit: components (weighted and not), source functions, source comparison
void PlotNominalFit(const FitRes& r, TH1F* hSC, TH1F* hMC, TH2F* wfSC, TH2F* wfMC,
                    TF1* fitSC, TF1* fitMC, TH1F* hTerminatorSource)
{
    const double xmaxSC = hSC->GetXaxis()->GetXmax();
    const double xmaxMC = hMC->GetXaxis()->GetXmax();
    const double p = r.p, lam = r.lambda, rp = r.rp, rr = r.rr;
    const double rpr = sqrt((rp*rp + rr*rr)/2.);

    // CF component: coef * CF(k*, radius)
    auto comp = [](const TString& name, TH2F* wf, double xmax, double coef, double radius) -> TF1* {
        return new TF1(name, [=](double* x, double*) { return coef*GetCorrFunc(x[0], radius, wf); }, 0., xmax, 0);
    };
    // Source component: weight * Gauss(r, radius)
    auto src = [](const TString& name, double weight, double radius) -> TF1* {
        return new TF1(name, [=](double* x, double*) { return weight*GaussSource(x[0], radius); }, 0., 100., 0);
    };

    // ---- decomposed components (weighted) ----
    TF1* fPrim_MC = comp("MC_fPrim", wfMC, xmaxMC, r.normMC*(1.-lam)*p*p,            rp);
    TF1* fMix_MC  = comp("MC_fMix",  wfMC, xmaxMC, r.normMC*(1.-lam)*2.*p*(1.-p),    rpr);
    TF1* fRes_MC  = comp("MC_fRes",  wfMC, xmaxMC, r.normMC*(1.-lam)*(1.-p)*(1.-p),  rr);
    TF1* fFlat_MC = new TF1("MC_fFlat", Form("%f", r.normMC*lam), 0., xmaxMC);

    TF1* fPrim_SC = comp("SC_fPrim", wfSC, xmaxSC, r.normSC*(1.-lam)*p*p,            rp);
    TF1* fMix_SC  = comp("SC_fMix",  wfSC, xmaxSC, r.normSC*(1.-lam)*2.*p*(1.-p),    rpr);
    TF1* fRes_SC  = comp("SC_fRes",  wfSC, xmaxSC, r.normSC*(1.-lam)*(1.-p)*(1.-p),  rr);
    TF1* fFlat_SC = new TF1("SC_fFlat", Form("%f", r.normSC*lam), 0., xmaxSC);

    // ---- decomposed components (no weight, for shape comparison) ----
    TF1* fPrim_MC_noWeight = comp("MC_fPrim_noWeight", wfMC, xmaxMC, r.normMC*(1.-lam), rp);
    TF1* fMix_MC_noWeight  = comp("MC_fMix_noWeight",  wfMC, xmaxMC, r.normMC*(1.-lam), rpr);
    TF1* fRes_MC_noWeight  = comp("MC_fRes_noWeight",  wfMC, xmaxMC, r.normMC*(1.-lam), rr);

    TF1* fPrim_SC_noWeight = comp("SC_fPrim_noWeight", wfSC, xmaxSC, r.normSC*(1.-lam), rp);
    TF1* fMix_SC_noWeight  = comp("SC_fMix_noWeight",  wfSC, xmaxSC, r.normSC*(1.-lam), rpr);
    TF1* fRes_SC_noWeight  = comp("SC_fRes_noWeight",  wfSC, xmaxSC, r.normSC*(1.-lam), rr);

    // ---- source functions (shared between SC and MC, drawn once) ----
    TF1* fSp_MC  = src("MC_fSp",  p*p,             rp);
    TF1* fSpr_MC = src("MC_fSpr", 2.*p*(1.-p),     rpr);
    TF1* fSr_MC  = src("MC_fSr",  (1.-p)*(1.-p),   rr);
    TF1* fSp_MC_noWeight  = src("MC_fSp_noWeight",  1., rp);
    TF1* fSpr_MC_noWeight = src("MC_fSpr_noWeight", 1., rpr);
    TF1* fSr_MC_noWeight  = src("MC_fSr_noWeight",  1., rr);
    TF1* TotalSource_MC = new TF1("MC_TotalSource",
        [=](double* x, double*)
        {
            return (1.-p)*(1.-p)*GaussSource(x[0], rr)
                 + 2.*p*(1.-p)*GaussSource(x[0], rpr)
                 + p*p*GaussSource(x[0], rp);
        }, 0., 100., 0);

    // ---- canvas: fit + data (weighted components) ----
    TCanvas* cFitData = new TCanvas("cFitData", "cFitData", 1200, 600);
    cFitData->Divide(2, 1);
    cFitData->cd(1);
    DrawFitPanel(hSC, fitSC, kRed, fPrim_SC, fMix_SC, fRes_SC, fFlat_SC,
                 "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)",
                 "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}");
    cFitData->cd(2);
    DrawFitPanel(hMC, fitMC, kOrange, fPrim_MC, fMix_MC, fRes_MC, fFlat_MC,
                 "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; k* (MeV/c); C(k*)",
                 "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}");
    cFitData->Write();

    // ---- canvas: fit + data (no-weight components) ----
    TCanvas* cNoWeight = new TCanvas("cCanvasNo_weight", "cCanvasNo_weight", 1200, 600);
    cNoWeight->Divide(2, 1);
    cNoWeight->cd(1);
    DrawFitPanel(hSC, fitSC, kRed, fPrim_SC_noWeight, fMix_SC_noWeight, fRes_SC_noWeight, fFlat_SC,
                 "Fit of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-} without weight; k* (MeV/c); C(k*)",
                 "Data #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}");
    cNoWeight->cd(2);
    DrawFitPanel(hMC, fitMC, kOrange, fPrim_MC_noWeight, fMix_MC_noWeight, fRes_MC_noWeight, fFlat_MC,
                 "Fit of CF for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+} without weight; k* (MeV/c); C(k*)",
                 "Data #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}");
    cNoWeight->Write();

    // ---- canvas: source decomposition ----
    TCanvas* cCanvasSource_MC = new TCanvas("cCanvasSource_MC", "cCanvasSource_MC", 800, 600);
    cCanvasSource_MC->cd();
    cCanvasSource_MC->DrawFrame(0., 0., 100., 0.25, "Source functions for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}; r (fm); S(r)");
    SetTF1info(fSp_MC, kViolet-1, 20, 1.0, "#p^2 #cdot Primary-Primary", "r (fm)", "S(r)", 2);
    fSp_MC->Draw("L same");
    SetTF1info(fSpr_MC, kViolet+9, 20, 1.0, "#p(1-p) #cdot Primary-Resonance", "r (fm)", "S(r)", 4);
    fSpr_MC->Draw("L same");
    SetTF1info(fSr_MC, kViolet-8, 20, 1.0, "(1-p)^2 #cdot Resonance-Resonance", "r (fm)", "S(r)", 9);
    fSr_MC->Draw("L same");
    SetTF1info(TotalSource_MC, kOrange+7, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1);
    TotalSource_MC->Draw("L same");

    TLegend* legendSource_MC = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendSource_MC->AddEntry(TotalSource_MC, "Total Source", "l");
    legendSource_MC->AddEntry(fSp_MC, "Primary-Primary", "l");
    legendSource_MC->AddEntry(fSpr_MC, "Primary-Resonance", "l");
    legendSource_MC->AddEntry(fSr_MC, "Resonance-Resonance", "l");
    legendSource_MC->SetBorderSize(0);
    legendSource_MC->Draw();
    cCanvasSource_MC->Write();

    // ---- canvas: comparison with the terminator source ----
    TCanvas* cSourceComparison = new TCanvas("cSourceComparison", "cSourceComparison", 800, 600);
    cSourceComparison->cd();
    cSourceComparison->DrawFrame(0., 0., 100., 0.25, "Source functions comparison; r (fm); S(r)");
    SetHistInfo(hTerminatorSource, kTeal+1, 20, 1.0, "Terminator Source", "r (fm)", "S(r)", 1);
    hTerminatorSource->Draw("L same");

    TH1F* totalMCsourceHist = TF1ToHist(TotalSource_MC, hTerminatorSource, "totalMCsourceHist");
    NormalizeHist(totalMCsourceHist, totalMCsourceHist->GetXaxis()->GetXmin(), totalMCsourceHist->GetXaxis()->GetXmax());
    SetHistInfo(totalMCsourceHist, kOrange+7, 20, 1.0, "Total MC Source", "r (fm)", "S(r)", 1);
    totalMCsourceHist->Draw("L same");

    TLegend* legendSourceComparison = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendSourceComparison->AddEntry(hTerminatorSource, "Terminator Source", "l");
    legendSourceComparison->AddEntry(totalMCsourceHist, "Total Source from fit", "l");
    legendSourceComparison->SetBorderSize(0);
    legendSourceComparison->Draw();
    cSourceComparison->Write();

    // ---- canvas: source decomposition (no weight) ----
    TCanvas* cCanvasSource_MC_noWeight = new TCanvas("cCanvasSource_MC_noWeight", "cCanvasSource_MC_noWeight", 800, 600);
    cCanvasSource_MC_noWeight->cd();
    cCanvasSource_MC_noWeight->DrawFrame(0., 0., 100., 0.25, "Source functions for #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+} without weight; r (fm); S(r)");
    SetTF1info(fSp_MC_noWeight, kViolet-1, 20, 1.0, "Primary-Primary", "r (fm)", "S(r)", 2);
    fSp_MC_noWeight->Draw("L same");
    SetTF1info(fSpr_MC_noWeight, kViolet+9, 20, 1.0, "Primary-Resonance", "r (fm)", "S(r)", 4);
    fSpr_MC_noWeight->Draw("L same");
    SetTF1info(fSr_MC_noWeight, kViolet-8, 20, 1.0, "Resonance-Resonance", "r (fm)", "S(r)", 9);
    fSr_MC_noWeight->Draw("L same");
    SetTF1info(TotalSource_MC, kOrange+7, 20, 1.0, "Total Source", "r (fm)", "S(r)", 1);
    TotalSource_MC->Draw("L same");

    TLegend* legendSource_MC_noWeight = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendSource_MC_noWeight->AddEntry(TotalSource_MC, "Total Source", "l");
    legendSource_MC_noWeight->AddEntry(fSp_MC_noWeight, "Primary-Primary", "l");
    legendSource_MC_noWeight->AddEntry(fSpr_MC_noWeight, "Primary-Resonance", "l");
    legendSource_MC_noWeight->AddEntry(fSr_MC_noWeight, "Resonance-Resonance", "l");
    legendSource_MC_noWeight->SetBorderSize(0);
    legendSource_MC_noWeight->Draw();
    cCanvasSource_MC_noWeight->Write();
}

// Systematic band canvas: data + nominal fit + real envelope of all the fits (top),
// n-sigma pull including the band as uncertainty (bottom).
// fits[0] is the nominal fit, fits[j>0] are the variations (nullptr = fit skipped).
void DrawBandCanvas(TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, int col, bool doFill)
{
    const int N = 200;
    double kmax = h->GetXaxis()->GetXmax();
    std::vector<double> xs(N), lo(N), hi(N);
    for (int i = 0; i < N; ++i) {
        double k = kmax*(i+0.5)/N;
        xs[i] = k;
        // real envelope of all the fits (nominal included): lo and hi are NOT symmetric around the nominal
        double v0 = fits[0]->Eval(k);
        const bool ok0 = std::isfinite(v0);
        lo[i] = ok0 ? v0 : 1e9;
        hi[i] = ok0 ? v0 : -1e9;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;                     // skipped fit
            double v = fits[j]->Eval(k);
            if (!std::isfinite(v)) continue;
            lo[i] = std::min(lo[i], v);
            hi[i] = std::max(hi[i], v);
        }
        if (lo[i] > hi[i]) {                            // no valid fit at this k
            double v = fits[0]->Eval(k);
            lo[i] = hi[i] = std::isfinite(v) ? v : 0.;
        }
    }
    // diagnostics: maximum band width
    double maxW = 0.;
    for (int i = 0; i < N; ++i) maxW = std::max(maxW, hi[i]-lo[i]);
    printf("[%s] maximum band width = %.4f ; Eval(nominal, k=0.5*kmax) = %.4f\n",
           cname, maxW, fits[0]->Eval(0.5*kmax));

    // band polygon, clamped to the frame range to avoid clipping problems
    const double yFrameMin = 0., yFrameMax = 5.;
    auto clampY = [&](double y) { return std::min(std::max(y, yFrameMin), yFrameMax); };
    TGraph* gb = new TGraph(2*N);
    for (int i = 0; i < N; ++i) {
        gb->SetPoint(i,   xs[i],      clampY(hi[i]));
        gb->SetPoint(N+i, xs[N-1-i],  clampY(lo[N-1-i]));
    }
    // solid (non transparent) fill colour = line colour lightened towards white
    float cr = 0.f, cg = 0.f, cb = 0.f;
    gROOT->GetColor(col)->GetRGB(cr, cg, cb);
    const float w = 0.65f;
    Int_t fillCol = TColor::GetColor(1.f - (1.f-cr)*(1.f-w), 1.f - (1.f-cg)*(1.f-w), 1.f - (1.f-cb)*(1.f-w));
    gb->SetFillColor(fillCol);
    gb->SetFillStyle(1001);
    gb->SetLineColor(fillCol);

    // ---------------- canvas with two pads: CF on top, pull below ----------------
    TCanvas* c = new TCanvas(cname, cname, 800, 800);
    TPad* pad1 = new TPad(Form("%s_p1", cname), "", 0., 0.30, 1., 1.);
    TPad* pad2 = new TPad(Form("%s_p2", cname), "", 0., 0.00, 1., 0.30);
    pad1->SetBottomMargin(0.02);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.35);
    pad1->Draw(); pad2->Draw();

    // ---- top pad: data + fit + band ----
    pad1->cd();
    TH1F* fr1 = (TH1F*)gPad->DrawFrame(0., 0., kmax, 5., title);
    fr1->GetXaxis()->SetLabelSize(0.);       // the x axis is shown in the pull pad
    fr1->GetXaxis()->SetTitleSize(0.);
    if (doFill) gb->Draw("F same");
    fits[0]->SetLineColor(col); fits[0]->SetLineWidth(2); fits[0]->SetLineStyle(1);
    fits[0]->Draw("L same");
    h->SetMarkerStyle(20); h->SetMarkerColor(kBlack); h->SetLineColor(kBlack);
    h->Draw("E same");
    TLegend* l = new TLegend(0.6, 0.72, 0.9, 0.9);
    l->AddEntry(h, "Data", "lep");
    l->AddEntry(fits[0], "default fit", "l");
    if (doFill) l->AddEntry(gb, "Systematics variations", "f");
    l->SetBorderSize(0);
    l->Draw();
    gPad->RedrawAxis();

    // ---- bottom pad: pull in n-sigma, WITH the band ----
    //   nsigma = (data - fit_nom) / sqrt( err_data^2 + delta_band^2 )
    //   err_data   = stat (+) syst of the data
    //   delta_band = distance fit_nom -> band edge on the side of the data
    //                (max - nom if data > nom ; nom - min if data < nom)
    // If the data point is inside the band, |nsigma| < 1.
    pad2->cd();
    TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -4., kmax, 4., ";k* (MeV/c);n#sigma");
    fr2->GetXaxis()->SetLabelSize(0.10);
    fr2->GetXaxis()->SetTitleSize(0.12);
    fr2->GetXaxis()->SetTitleOffset(1.0);
    fr2->GetYaxis()->SetLabelSize(0.09);
    fr2->GetYaxis()->SetTitleSize(0.11);
    fr2->GetYaxis()->SetTitleOffset(0.40);
    fr2->GetYaxis()->SetNdivisions(505);

    const int nb = h->GetNbinsX();
    TGraph* gPull = new TGraph();
    double maxAbsPull = 0.;
    std::vector<double> xv, nv;        // points for the connecting line
    for (int ib = 1; ib <= nb; ++ib) {
        double xc  = h->GetBinCenter(ib);
        double d   = h->GetBinContent(ib);
        double err = h->GetBinError(ib);
        if (err <= 0.) continue;
        double fnom = fits[0]->Eval(xc);
        if (!std::isfinite(fnom)) continue;
        double fmin = fnom, fmax = fnom;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;                     // skipped fit
            double fv = fits[j]->Eval(xc);
            if (!std::isfinite(fv)) continue;
            fmin = std::min(fmin, fv);
            fmax = std::max(fmax, fv);
        }
        double delta  = (d >= fnom) ? (fmax - fnom) : (fnom - fmin);
        double sigTot = sqrt(err*err + delta*delta);
        double nsig   = (d - fnom)/sigTot;
        gPull->SetPoint(gPull->GetN(), xc, nsig);
        xv.push_back(xc);
        nv.push_back(std::min(std::max(nsig, -4.), 4.));   // clamp to the frame
        maxAbsPull = std::max(maxAbsPull, fabs(nsig));
    }
    // pull points connected by a solid line
    if (!xv.empty()) {
        TGraph* gCurve = new TGraph((int)xv.size());
        for (size_t i = 0; i < xv.size(); ++i) gCurve->SetPoint(i, xv[i], nv[i]);
        gCurve->SetLineColor(col);
        gCurve->SetLineWidth(2);
        gCurve->SetLineStyle(1);
        gCurve->Draw("L same");
    }
    gPull->SetMarkerStyle(20); gPull->SetMarkerSize(0.8); gPull->SetMarkerColor(kBlack);
    gPull->Draw("P same");

    // reference lines at 0, +-1, +-2, +-3 sigma
    TLine* l0 = new TLine(0., 0., kmax, 0.);
    l0->SetLineColor(kBlack); l0->SetLineStyle(1); l0->Draw("same");
    for (int s = 1; s <= 3; ++s)
        for (int sign = -1; sign <= 1; sign += 2) {
            TLine* ls = new TLine(0., sign*s, kmax, sign*s);
            ls->SetLineColor(kGray+1); ls->SetLineStyle(1); ls->Draw("same");
        }
    printf("[%s] max |n-sigma| (with band) = %.2f\n", cname, maxAbsPull);

    c->cd();
    c->Write();
}

// ===========================================================================
// 5) Main macro
// ===========================================================================

void CF_Fit_pipi_Combined_Syst()
{
    // ===================== nominal values =====================
    const double purityDCA_nom = 0.84*0.93;   // purity x fracDCA
    const double fracRes_nom   = 0.1197;      // fracResCut
    const double p_nom         = 0.40;

    // ===================== variation ranges of the fractions (TO ADAPT) =====================
    const double relVarPD = 0.10;                        // +-10% on purity x fracDCA
    const double fResLow = 0.1187,  fResHigh = 0.12055;  // extremes of fracResCut
    const double pLow    = 0.386,   pHigh    = 0.4148;   // extremes of p_val

    // ===================== fit range: SET BY HAND (values in MeV/c, same for SC and MC) =====================
    // Parts of the range outside the histogram are ignored (clipped to the data range).
    const double kMinNom = 0.;                           // kmin of the nominal reference fit
    const double kMaxNom = -1.;                          // kmax of the nominal reference fit (-1 = histogram maximum)
    const double kMinVals[1] = {0.};                 // PLACEHOLDER: the 2 kmin values of the grid
    const double kMaxVals[2] = {35., 29.};               // PLACEHOLDER: the 2 kmax values of the grid

    // Nominal reference fit: p and lambda fixed to the nominal values (false)
    // or free with the limits of the original combined fit (true)
    const bool nominalFreeFractions = false;

    // Draw the fill of the systematic band
    const bool fillSC = true, fillMC = true;

    // ===================== inputs =====================
    TFile* InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root", "read");
    TH2F*  wfSC = (TH2F*)InputFileWF_SC->Get("hWFpipi");   // WF histogram, same charge

    TFile* InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root", "read");
    TH2F*  wfMC = (TH2F*)InputFileWF_MC->Get("hWFpipi");   // WF histogram, opposite charge

    TFile* InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root", "read");
    TH1F*  hSC = PrepareData(InputDataFile, "Table 1", "hData_SC");   // table 1 = same charge
    TH1F*  hMC = PrepareData(InputDataFile, "Table 2", "hData_MC");   // table 2 = opposite charge

    TFile* InputTerminatorSourceFile = new TFile("/home/feriorob/data/CoulombStudies/Source_terminator.root", "read");
    TGraph* gTerminatorSource = (TGraph*)InputTerminatorSourceFile->Get("graph");

    if (!wfSC || !wfMC || !hSC || !hMC || !gTerminatorSource) {
        std::cerr << "ERROR: could not read one of the inputs (WF, data or terminator source)" << std::endl;
        return;
    }

    TH1F* hTerminatorSource = GraphToHist(gTerminatorSource, "hTerminatorSource");
    NormalizeHist(hTerminatorSource, hTerminatorSource->GetXaxis()->GetXmin(), hTerminatorSource->GetXaxis()->GetXmax());
    std::cout << "Terminator source integral: " << hTerminatorSource->Integral("width") << std::endl;

    const double kmaxSC = hSC->GetXaxis()->GetXmax();
    const double kmaxMC = hMC->GetXaxis()->GetXmax();
    printf("SC histogram range: [%.3f, %.3f] MeV/c, %d bins, bin width %.3f\n",
           hSC->GetXaxis()->GetXmin(), kmaxSC, hSC->GetNbinsX(), hSC->GetXaxis()->GetBinWidth(1));
    printf("MC histogram range: [%.3f, %.3f] MeV/c, %d bins, bin width %.3f\n",
           hMC->GetXaxis()->GetXmin(), kmaxMC, hMC->GetNbinsX(), hMC->GetXaxis()->GetBinWidth(1));

    // ===================== output =====================
    TFile* outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_CombinedFit_Syst_5_bin1.root", "RECREATE");
    outputFile->cd();

    // ===================== list of configurations =====================
    std::vector<Config> cfgs;
    auto add = [&](const TString& n, double pd, double fr, double p) -> Config& {
        Config c; c.name = n; c.purityDCA = pd; c.fracRes = fr; c.p = p;
        // genuine lambda = purity*fracDCA*(1-fracRes)^2 ; lambdaFlat = 1 - genuine lambda
        c.lambdaFlat = 1. - pd*(1.-fr)*(1.-fr);
        c.kFitMin = kMinNom;  c.kFitMax = kMaxNom;       // nominal range
        cfgs.push_back(c);
        return cfgs.back();
    };

    add("nominal", purityDCA_nom, fracRes_nom, p_nom);   // index 0 = nominal reference fit

    // full grid: 3 x 2 x 2 x 2 x 2 x 2 = 96 configurations
    const double pdVals[3] = { purityDCA_nom*(1.-relVarPD), purityDCA_nom, purityDCA_nom*(1.+relVarPD) };
    const double frVals[2] = { fResLow, fResHigh };
    const double pVals[2]  = { pLow, pHigh };
    for (int ipd = 0; ipd < 3; ++ipd)                  // purity x fracDCA: -10%, nominal, +10%
      for (int ifr = 0; ifr < 2; ++ifr)                // fracResCut: low / high extreme
        for (int ip = 0; ip < 2; ++ip)                 // p_val: low / high extreme
          for (int ilin = 0; ilin < 2; ++ilin)         // baseline: 0 = constant, 1 = a + b*k
            for (int ikmin = 0; ikmin < 1; ++ikmin)    // kmin of the fit
              for (int ikmax = 0; ikmax < 2; ++ikmax) {// kmax of the fit
                  Config& c = add(Form("pd%d_fr%d_p%d_lin%d_kmin%d_kmax%d", ipd, ifr, ip, ilin, ikmin, ikmax),
                                  pdVals[ipd], frVals[ifr], pVals[ip]);
                  c.linBase = (ilin == 1);
                  c.kFitMin = kMinVals[ikmin];
                  c.kFitMax = kMaxVals[ikmax];
              }
    printf("Configurations: %zu variations + 1 nominal\n", cfgs.size()-1);

    // ===================== fits =====================
    // models used inside the chi2 (parameters are passed explicitly through EvalPar)
    TF1* modelSC = MakeModel("model_SC", wfSC, kmaxSC);
    TF1* modelMC = MakeModel("model_MC", wfMC, kmaxMC);

    std::vector<TF1*> fitsSC, fitsMC;   // best-fit curves (nullptr if the fit was skipped)
    for (size_t i = 0; i < cfgs.size(); ++i) {
        Config& c = cfgs[i];
        std::cout << "Fit " << i+1 << " / " << cfgs.size() << " : " << c.name << std::endl;

        const bool freeFractions = (i == 0 && nominalFreeFractions);
        const bool verbose       = (i == 0);          // full printout only for the nominal fit
        c.res = FitCombined(c, freeFractions, hSC, hMC, modelSC, modelMC, verbose);

        TF1 *fSC = nullptr, *fMC = nullptr;
        if (c.res.valid) {
            fSC = MakeModel("fit_SC_" + c.name, wfSC, kmaxSC);
            fSC->SetParameters(c.res.normSC, c.res.p, c.res.rp, c.res.rr, c.res.lambda, c.res.slopeSC);
            fMC = MakeModel("fit_MC_" + c.name, wfMC, kmaxMC);
            fMC->SetParameters(c.res.normMC, c.res.p, c.res.rp, c.res.rr, c.res.lambda, c.res.slopeMC);
        }
        fitsSC.push_back(fSC);
        fitsMC.push_back(fMC);
    }
    if (!cfgs[0].res.valid) {
        std::cerr << "ERROR: the nominal fit failed, cannot continue" << std::endl;
        return;
    }

    // ===================== table =====================
    printf("\n%-28s %7s %6s %3s %6s %6s | %7s %7s | %9s %5s %8s | %9s %9s | %4s\n",
           "config", "lamFlat", "p", "lin", "kmin", "kmax", "r_p", "r_r", "chi2", "ndf", "chi2/ndf", "chi2_SC", "chi2_MC", "stat");
    for (auto& c : cfgs) {
        const FitRes& r = c.res;
        printf("%-28s %7.4f %6.3f %3d %6.1f %6.1f | %7.3f %7.3f | %9.2f %5.0f %8.3f | %9.2f %9.2f | %4d\n",
               c.name.Data(), r.lambda, r.p, (int)c.linBase, c.kFitMin, (c.kFitMax > 0. ? c.kFitMax : kmaxSC),
               r.rp, r.rr, r.chi2, r.ndf, r.chi2/r.ndf, r.chi2SC, r.chi2MC, r.minStatus);
    }
    printf("(NB: the fit range and the baseline change the NDF, so compare chi2/ndf, not the raw chi2)\n");

    // ===================== systematics: real envelope of ALL the variations =====================
    // skipped fits have NaN values and are ignored by min/max
    auto report = [&](const char* label, auto getter) {
        double nom = getter(cfgs[0]);
        double vmin = nom, vmax = nom;
        for (size_t i = 1; i < cfgs.size(); ++i) {
            double v = getter(cfgs[i]);
            vmin = std::min(vmin, v);
            vmax = std::max(vmax, v);
        }
        printf("%-14s nominal = %8.3f   +%.3f / -%.3f   (min = %.3f, max = %.3f)\n",
               label, nom, vmax-nom, nom-vmin, vmin, vmax);
    };

    printf("\n===== Systematic variation (envelope of all the variations) =====\n");
    report("r_p",      [](const Config& c){ return c.res.rp; });
    report("r_r",      [](const Config& c){ return c.res.rr; });
    report("chi2/ndf", [](const Config& c){ return c.res.chi2/c.res.ndf; });
    printf("Nominal: chi2 = %.2f, NDF = %.0f, chi2/NDF = %.3f\n",
           cfgs[0].res.chi2, cfgs[0].res.ndf, cfgs[0].res.chi2/cfgs[0].res.ndf);

    // ===================== plots =====================
    outputFile->cd();
    PlotNominalFit(cfgs[0].res, hSC, hMC, wfSC, wfMC, fitsSC[0], fitsMC[0], hTerminatorSource);

    DrawBandCanvas(hSC, fitsSC, "cBand_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", kRed, fillSC);
    DrawBandCanvas(hMC, fitsMC, "cBand_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", kOrange, fillMC);

    std::cout << "All fits completed. Saving output file..." << std::endl;
    outputFile->Close();
}