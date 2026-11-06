// Combined fit of the pi-pi correlation functions (same charge "SC" + opposite charge "MC")
// with a six-term source (primary, resonance, omega and their mixed pairs), shared source parameters
// (r_p, delta_r, delta_o) and separate baselines, plus a systematic study.
//
// Systematic variations (full grid, nested loops):
//   fraction sets (p_val, q_val, t_val, fracLL change TOGETHER)  x  lambdaFlat from data (3: -10%, nominal, +10%)
//   x kmin (1) x kmax (2)
//   = nSets x 3 x 1 x 2 configurations, plus 1 nominal reference fit (index 0, outside the grid).
// In every configuration p_val, q_val, t_val and lambdaFlat are FIXED to the values of that configuration;
// the radii (r_p, delta_r, delta_o) and the two baselines are free.
// lambdaFlat = 1 - (1 - lambdaFlatData) * (1 - fracLL)^2, with lambdaFlatData = 1 - purity*fracDCA
// (varied by +-10% as in the previous systematic macro).
// The systematic band is the real envelope (min/max, not symmetric) of all fits, nominal included.
//
// Structure of this file:
//   1) physics helpers and CF model
//   2) data preparation
//   3) combined chi2 and combined fit
//   4) systematic-band plotting (nominal fit + band + pull)
//   5) component bands
//   6) main macro
#include <iostream>
#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>
#include "TString.h"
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

// In the original macro the SC model used r_o = r_p + delta_o, while the MC model, the components and the
// source functions used r_o = r_p + delta_r + delta_o. With a source shared between SC and MC the second
// definition is the consistent one and is used here for both channels.
// Set to true to reproduce the original SC definition (r_o = r_p + delta_o in the SC model only).
const bool kOmegaWithoutDeltaRInSC = false;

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

// Pair correlation functions of the six-term source: cf[0..5] = pp, rr, oo, pr, po, ro
//   r_p = r_p ; r_r = r_p + delta_r ; r_o = r_p + delta_r + delta_o   (oNoDr: r_o = r_p + delta_o)
//   mixed pairs use the effective radius sqrt((r_a^2 + r_b^2)/2)
void SixGaussTerms(double k, double rp, double dr, double dO, bool oNoDr, TH2F* wf, double* cf)
{
    const double r_p  = rp;
    const double r_r  = rp + dr;
    const double r_o  = rp + dO + (oNoDr ? 0. : dr);
    const double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.);
    const double r_po = sqrt((r_p*r_p + r_o*r_o)/2.);
    const double r_ro = sqrt((r_r*r_r + r_o*r_o)/2.);
    cf[0] = GetCorrFunc(k, r_p,  wf);
    cf[1] = GetCorrFunc(k, r_r,  wf);
    cf[2] = GetCorrFunc(k, r_o,  wf);
    cf[3] = GetCorrFunc(k, r_pr, wf);
    cf[4] = GetCorrFunc(k, r_po, wf);
    cf[5] = GetCorrFunc(k, r_ro, wf);
}

// Weights of the pair terms: w[0..5] = p^2, q^2, t^2, 2pq, 2pt, 2qt (same order as SixGaussTerms)
void SixGaussWeights(double p, double q, double t, double* w)
{
    w[0] = p*p;  w[1] = q*q;  w[2] = t*t;
    w[3] = 2.*p*q;  w[4] = 2.*p*t;  w[5] = 2.*q*t;
}

// CF model: baseline * ( (1-lambdaFlat) * sum_i w_i CF_i + lambdaFlat )
// Parameters: 0 = baseline, 1 = p_val, 2 = q_val, 3 = t_val, 4 = r_p, 5 = delta_r, 6 = delta_o, 7 = lambdaFlat
TF1* MakeModel(const TString& name, TH2F* wf, double kmaxHist, bool oNoDr)
{
    return new TF1(name,
        [wf, oNoDr](double* x, double* par)
        {
            const double k = x[0];
            double cf[6], w[6];
            SixGaussTerms(k, par[4], par[5], par[6], oNoDr, wf, cf);
            SixGaussWeights(par[1], par[2], par[3], w);
            double sum = 0.;
            for (int i = 0; i < 6; ++i) sum += w[i]*cf[i];
            return par[0] * ((1. - par[7]) * sum + par[7]);
        },
        0., kmaxHist, 8);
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
// Result of one combined fit
struct FitRes {
    bool   valid = false;       // false if the fit was not performed (not enough bins) or failed
    int    minStatus = -1;      // Minuit2 status code
    double normMC = NAN, normSC = NAN;
    double p = NAN, q = NAN, t = NAN, lambda = NAN;
    double rp = NAN, dr = NAN, dO = NAN;           // r_p, delta_r, delta_o
    double erp = NAN, edr = NAN, edO = NAN;        // errors
    double chi2 = NAN, chi2MC = NAN, chi2SC = NAN;
    int    nBinsMC = 0, nBinsSC = 0, nFree = 0;
    double ndf = 0.;
    double Rr() const { return rp + dr; }          // resonance radius
    double Ro() const { return rp + dr + dO; }     // omega radius
};

// One set of fractions: p_val, q_val, t_val and fracLL change together
struct FractionSet {
    double p, q, t, fracLL;
};

// One fit configuration
struct Config {
    TString name;
    int    iSet = 0;                                // index of the fraction set
    double p = 0., q = 0., t = 0., fracLL = 0.;     // input fractions
    double LambdaFlatData = 0.;                     // lambdaFlat from data (1 - purity*fracDCA), possibly varied
    double lambdaFlat = 0.;                         // derived: 1 - (1 - LambdaFlatData)*(1 - fracLL)^2
    double kFitMin = 0.;                            // MeV/c
    double kFitMax = -1.;                           // MeV/c, -1 = no upper cut (histogram maximum)
    FitRes res;
};

// Global chi2 = chi2(MC) + chi2(SC) with shared source parameters.
// Minimizer parameters:
//   P[0] Norm_MC, P[1] Norm_SC, P[2] p_val, P[3] q_val, P[4] t_val,
//   P[5] r_p, P[6] delta_r, P[7] delta_o, P[8] lambdaFlat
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
    // model parameters: 0 baseline, 1 p, 2 q, 3 t, 4 r_p, 5 delta_r, 6 delta_o, 7 lambdaFlat
    static void Unpack(const double* P, double* parsMC, double* parsSC)
    {
        parsMC[0] = P[0];
        parsSC[0] = P[1];
        for (int i = 1; i < 8; ++i) { parsMC[i] = P[i+1]; parsSC[i] = P[i+1]; }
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
        double parsMC[8], parsSC[8];
        Unpack(P, parsMC, parsSC);
        return Chi2Channel(hMC, fMC, parsMC) + Chi2Channel(hSC, fSC, parsSC);
    }
};

// One combined fit: p_val, q_val, t_val and lambdaFlat are fixed to the values of the configuration.
//  - verbose: print the full fit information (status, parameters, chi2, correlations)
FitRes FitCombined(const Config& cfg, TH1F* hSC, TH1F* hMC, TF1* modelSC, TF1* modelMC, bool verbose)
{
    FitRes res;
    const double kLo = cfg.kFitMin;
    const double kHi = (cfg.kFitMax > 0.) ? cfg.kFitMax : 1e9;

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
    ROOT::Math::Functor fcn(chi2fn, 9);
    minim->SetFunction(fcn);

    // all variables MUST be defined in index order 0..8 (Minuit2 requirement)
    bool setupOK = true;
    setupOK &= minim->SetLimitedVariable(0, "Norm_MC", 1., 0.001, 0.99, 1.01);
    setupOK &= minim->SetLimitedVariable(1, "Norm_SC", 1., 0.001, 0.99, 1.01);
    setupOK &= minim->SetFixedVariable  (2, "p_val",      cfg.p);
    setupOK &= minim->SetFixedVariable  (3, "q_val",      cfg.q);
    setupOK &= minim->SetFixedVariable  (4, "t_val",      cfg.t);
    setupOK &= minim->SetLimitedVariable(5, "r_p",     6.5, 0.001, 0.1, 10.);
    setupOK &= minim->SetLimitedVariable(6, "delta_r", 8.0, 0.01,  0.1, 10.);
    setupOK &= minim->SetLimitedVariable(7, "delta_o", 2.0, 0.01,  0.1, 30.);
    setupOK &= minim->SetFixedVariable  (8, "lambdaFlat", cfg.lambdaFlat);
    if (!setupOK || minim->NDim() != 9) {
        std::cerr << "ERROR: minimizer setup failed for " << cfg.name
                  << " (NDim = " << minim->NDim() << ")" << std::endl;
        return res;
    }

    bool ok = minim->Minimize();
    const double* X = minim->X();
    const double* E = minim->Errors();

    res.minStatus = minim->Status();
    res.normMC = X[0]; res.normSC = X[1];
    res.p = X[2]; res.q = X[3]; res.t = X[4];
    res.rp = X[5]; res.dr = X[6]; res.dO = X[7];
    res.lambda = X[8];
    res.erp = E[5]; res.edr = E[6]; res.edO = E[7];
    res.chi2  = minim->MinValue();
    res.nFree = minim->NFree();
    res.ndf   = res.nBinsMC + res.nBinsSC - res.nFree;

    double parsMC[8], parsSC[8];
    GlobalChi2::Unpack(X, parsMC, parsSC);
    res.chi2MC = chi2fn.Chi2Channel(hMC, modelMC, parsMC);
    res.chi2SC = chi2fn.Chi2Channel(hSC, modelSC, parsSC);
    res.valid  = std::isfinite(res.chi2) && res.ndf > 0.;

    if (verbose) {
        std::cout << "Minimization status: " << ok << ", status code: " << minim->Status() << std::endl;
        for (int i = 0; i < 9; ++i)
            std::cout << minim->VariableName(i) << " = " << X[i] << " +/- " << E[i] << std::endl;
        std::cout << "Chi2 = " << res.chi2 << " (MC: " << res.chi2MC << ", SC: " << res.chi2SC << ")" << std::endl;
        std::cout << "NDF = " << res.ndf << " (free parameters: " << res.nFree << ")" << std::endl;
        std::cout << "Rr = " << res.Rr() << std::endl;
        std::cout << "Ro = " << res.Ro() << std::endl;
        for (int i = 0; i < 9; ++i) {            // correlations between free parameters
            if (minim->IsFixedVariable(i)) continue;
            for (int j = i+1; j < 9; ++j) {
                if (minim->IsFixedVariable(j)) continue;
                std::cout << minim->VariableName(i) << " vs " << minim->VariableName(j)
                          << " : " << minim->Correlation(i, j) << std::endl;
            }
        }
    }
    return res;
}

// ===========================================================================
// 4) Systematic-band plotting
// ===========================================================================
// Standard ROOT fill colour for a given line colour (always defined, never created at run time)
Int_t FillColorOf(int col)
{
    return (col >= kGray && col <= kGray + 3) ? (Int_t)kGray : (Int_t)(col - 9);
}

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
    // diagnostics: band width
    double maxW = 0., minW = 1e9;
    for (int i = 0; i < N; ++i) {
        double width = hi[i] - lo[i];
        maxW = std::max(maxW, width);
        minW = std::min(minW, width);
    }
    printf("[%s] min width = %.8f, max width = %.8f\n", cname, minW, maxW);

    // band polygon, clamped to the frame range to avoid clipping problems
    const double yFrameMin = 0., yFrameMax = 5.;
    auto clampY = [&](double y) { return std::min(std::max(y, yFrameMin), yFrameMax); };
    TGraph* gb = new TGraph(2*N);
    gb->SetName(Form("%s_band", cname));
    for (int i = 0; i < N; ++i) {
        gb->SetPoint(i,   xs[i],      clampY(hi[i]));
        gb->SetPoint(N+i, xs[N-1-i],  clampY(lo[N-1-i]));
    }
    const Int_t fillCol = col;
    gb->SetFillColor(fillCol);
    gb->SetFillStyle(3001);
    gb->SetLineColor(fillCol);

    // nominal fit as a graph: a TF1 built from a lambda cannot be re-evaluated after reading the file back
    // (used by the external plotter, which reads the graph named <cname>_nom)
    TGraph* gNomFit = new TGraph(N);
    gNomFit->SetName(Form("%s_nom", cname));
    for (int i = 0; i < N; ++i) {
        const double v = fits[0]->Eval(xs[i]);
        gNomFit->SetPoint(i, xs[i], std::isfinite(v) ? v : 0.);
    }
    gNomFit->SetLineColor(col); gNomFit->SetLineWidth(2); gNomFit->SetLineStyle(1);

    // ---------------- canvas with two pads: CF on top, pull below ----------------
    TCanvas* c = new TCanvas(cname, cname, 800, 800);
    c->cd();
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
    gNomFit->Draw("L same");
    h->SetMarkerStyle(20); h->SetMarkerColor(kBlack); h->SetLineColor(kBlack);
    h->Draw("E same");
    TLegend* l = new TLegend(0.6, 0.72, 0.9, 0.9);
    l->AddEntry(h, "Data", "lep");
    l->AddEntry(gNomFit, "default fit", "l");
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
    TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -5., kmax, 5., ";k* (MeV/c);n#sigma");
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
        nv.push_back(std::min(std::max(nsig, -5.), 5.));   // clamp to the frame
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

    c->Write();
}

// ===========================================================================
// 5) Component bands
// ===========================================================================
// Curves shown: baseline and the six pair terms of the source
const int kNComp = 7;
const char* kCompName[kNComp]  = {"Baseline", "Primary-Primary", "Resonance-Resonance", "Omega-Omega",
                                  "Primary-Resonance", "Primary-Omega", "Resonance-Omega"};
const int   kCompColor[kNComp] = {kGray+2, kAzure+1, kOrange, kGreen+2, kMagenta, kBlue+1, kOrange+7};

// Components of the fitted CF at k* (same convention as the previous macro: pair terms without baseline):
//   out[0]   = baseline
//   out[1+i] = 1 + (1-lambdaFlat) * w_i * (CF_i - 1),   i = pp, rr, oo, pr, po, ro
// (the flat part is equal to the baseline here, so it is not shown separately)
void EvalComponents(double k, const FitRes& r, bool isMC, TH2F* wf, double* out)
{
    const double base = isMC ? r.normMC : r.normSC;
    const bool oNoDr = (!isMC) && kOmegaWithoutDeltaRInSC;
    double cf[6], w[6];
    SixGaussTerms(k, r.rp, r.dr, r.dO, oNoDr, wf, cf);
    SixGaussWeights(r.p, r.q, r.t, w);

    out[0] = base;
    for (int i = 0; i < 6; ++i) out[1+i] = 1. + (1. - r.lambda)*w[i]*(cf[i] - 1.);
}

// Real (not symmetric) variation band of every component: min/max over all the valid fits, nominal included.
// Prints the maximum upward/downward variation of each component and draws a 4x2 canvas:
// one pad per curve (nominal line + band), plus a summary pad with data, fit and nominal curves.
void ComponentBands(const std::vector<Config>& cfgs, bool isMC, TH2F* wf, TH1F* hData, TF1* fitNom,
                    const char* cname, const char* chanTitle, int fitColor, bool doFill)
{
    const int N = 100;
    const double kmax = hData->GetXaxis()->GetXmax();

    std::vector<double> xs(N);
    std::vector<double> nom[kNComp], lo[kNComp], hi[kNComp];
    for (int ic = 0; ic < kNComp; ++ic) { nom[ic].resize(N); lo[ic].resize(N); hi[ic].resize(N); }

    for (int i = 0; i < N; ++i) {
        const double k = kmax*(i+0.5)/N;
        xs[i] = k;
        double v[kNComp];
        EvalComponents(k, cfgs[0].res, isMC, wf, v);                 // nominal fit
        for (int ic = 0; ic < kNComp; ++ic) nom[ic][i] = lo[ic][i] = hi[ic][i] = v[ic];
        for (size_t j = 1; j < cfgs.size(); ++j) {                   // all the variations
            if (!cfgs[j].res.valid) continue;                        // skipped fit
            EvalComponents(k, cfgs[j].res, isMC, wf, v);
            for (int ic = 0; ic < kNComp; ++ic) {
                if (!std::isfinite(v[ic])) continue;
                lo[ic][i] = std::min(lo[ic][i], v[ic]);
                hi[ic][i] = std::max(hi[ic][i], v[ic]);
            }
        }
    }

    // ---- numerical summary: maximum upward / downward variation over k* ----
    printf("\n===== Component variation (%s) =====\n", cname);
    for (int ic = 0; ic < kNComp; ++ic) {
        double maxUp = 0., maxDn = 0., kUp = 0., kDn = 0.;
        for (int i = 0; i < N; ++i) {
            double up = hi[ic][i] - nom[ic][i];
            double dn = nom[ic][i] - lo[ic][i];
            if (up > maxUp) { maxUp = up; kUp = xs[i]; }
            if (dn > maxDn) { maxDn = dn; kDn = xs[i]; }
        }
        printf("%-22s max up = +%.4f (at k*=%.1f)   max down = -%.4f (at k*=%.1f)\n",
               kCompName[ic], maxUp, kUp, maxDn, kDn);
    }

    // ---- canvas: one pad per curve + summary pad ----
    TCanvas* c = new TCanvas(cname, cname, 1800, 900);
    c->Divide(4, 2);

    std::vector<TGraph*> gNom(kNComp);
    for (int ic = 0; ic < kNComp; ++ic) {
        gNom[ic] = new TGraph(N);
        gNom[ic]->SetName(Form("%s_nom", kCompName[ic]));
        for (int i = 0; i < N; ++i) gNom[ic]->SetPoint(i, xs[i], nom[ic][i]);
        gNom[ic]->SetLineColor(kCompColor[ic]);
        gNom[ic]->SetLineWidth(2);
        gNom[ic]->SetLineStyle(1);

        c->cd(ic+1);
        // y range chosen on the band itself so that the variation is visible
        double ymin = 1e9, ymax = -1e9;
        for (int i = 0; i < N; ++i) { ymin = std::min(ymin, lo[ic][i]); ymax = std::max(ymax, hi[ic][i]); }
        const double margin = std::max(0.25*(ymax - ymin), 0.01);
        gPad->DrawFrame(0., ymin - margin, kmax, ymax + margin,
                        Form("%s (%s); k* (MeV/c); %s", kCompName[ic], chanTitle, kCompName[ic]));

        TGraph* gb = new TGraph(2*N);                                // band polygon
        gb->SetName(Form("%s_band", kCompName[ic]));
        for (int i = 0; i < N; ++i) {
            gb->SetPoint(i,   xs[i],     hi[ic][i]);
            gb->SetPoint(N+i, xs[N-1-i], lo[ic][N-1-i]);
        }
        const Int_t fillCol = FillColorOf(kCompColor[ic]);
        gb->SetFillColor(fillCol);
        gb->SetFillStyle(1001);
        gb->SetLineColor(fillCol);
        if (doFill) gb->Draw("F same");
        gNom[ic]->Draw("L same");
        gPad->RedrawAxis();
    }

    // ---- summary pad: data + nominal fit + nominal curves ----
    c->cd(kNComp+1);
    gPad->DrawFrame(0., 0., kmax, 5., Form("Nominal curves (%s); k* (MeV/c); C(k*)", chanTitle));
    hData->SetMarkerStyle(20); hData->SetMarkerColor(kBlack); hData->SetLineColor(kBlack);
    hData->Draw("E same");
    fitNom->SetLineColor(fitColor); fitNom->SetLineWidth(2); fitNom->SetLineStyle(1);
    fitNom->Draw("L same");
    TLegend* leg = new TLegend(0.45, 0.55, 0.9, 0.9);
    leg->AddEntry(hData, "Data", "lep");
    leg->AddEntry(fitNom, "Fit (nominal)", "l");
    for (int ic = 0; ic < kNComp; ++ic) {
        TGraph* g = (TGraph*)gNom[ic]->Clone();
        g->Draw("L same");
        leg->AddEntry(g, kCompName[ic], "l");
    }
    leg->SetBorderSize(0);
    leg->Draw();
    gPad->RedrawAxis();

    c->cd();
    c->Write();
}

// ===========================================================================
// 6) Main macro
// ===========================================================================
void CF_pipi_SixGauss_Syst()
{
    // ===================== nominal values =====================
    const double purityDCA = 0.84*0.93;                     // purity x fracDCA
    const double LambdaFlatDataNom = 1. - purityDCA;        // lambdaFlat from data, nominal
    const double relVarLambda = 0.10;                       // +-10% on lambdaFlat from data

    // ===================== fraction sets: p_val, q_val, t_val and fracLL change TOGETHER (TO ADAPT) =====================
    // {p_val, q_val, t_val, fracLL}; t_val = 1 - p_val - q_val.
    // Set 1 is the nominal one (values of the original macro).
    // PLACEHOLDER: sets 2 and 3 are NOT real values, replace them with yours (add or remove sets as you like).
    const FractionSet fractionSets[] = {
        {0.363416, 0.558521, 0.078063, 0.03047},    // set 1 (nominal)
        {0.3502,   0.5700,   0.0798,   0.03033},    // set 2  PLACEHOLDER
        {0.3770,   0.5450,   0.0780,   0.03058}     // set 3  PLACEHOLDER
    };
    const int nSets = sizeof(fractionSets)/sizeof(fractionSets[0]);

    // ===================== fit range: SET BY HAND (values in MeV/c, same for SC and MC) =====================
    // Parts of the range outside the histogram are ignored (clipped to the data range).
    const double kMinNom = 0.;                           // kmin of the nominal reference fit
    const double kMaxNom = -1.;                          // kmax of the nominal reference fit (-1 = histogram maximum)
    const double kMinVals[1] = {0.};                     // single kmin value in the grid
    const double kMaxVals[2] = {35., 24.};               // PLACEHOLDER: the 2 kmax values of the grid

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
    if (!wfSC || !wfMC || !hSC || !hMC) {
        std::cerr << "ERROR: could not read one of the inputs (WF or data)" << std::endl;
        return;
    }
    const double kmaxSC = hSC->GetXaxis()->GetXmax();
    const double kmaxMC = hMC->GetXaxis()->GetXmax();
    printf("SC histogram range: [%.3f, %.3f] MeV/c, %d bins, bin width %.3f\n",
           hSC->GetXaxis()->GetXmin(), kmaxSC, hSC->GetNbinsX(), hSC->GetXaxis()->GetBinWidth(1));
    printf("MC histogram range: [%.3f, %.3f] MeV/c, %d bins, bin width %.3f\n",
           hMC->GetXaxis()->GetXmin(), kmaxMC, hMC->GetNbinsX(), hMC->GetXaxis()->GetBinWidth(1));

    // ===================== output =====================
    TFile* outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_SixGauss_Syst.root", "RECREATE");
    outputFile->cd();
    TGraph* gCorr_rp_rr = new TGraph();
    gCorr_rp_rr->SetName("gCorrelation_rp_rr");
    TGraph* gCorr_rr_ro = new TGraph();
    gCorr_rr_ro->SetName("gCorrelation_rr_ro");

    // ===================== list of configurations =====================
    std::vector<Config> cfgs;
    auto add = [&](const TString& n, int iSet, double lambdaFlatData) -> Config& {
        const FractionSet& s = fractionSets[iSet];
        Config c; c.name = n; c.iSet = iSet;
        c.p = s.p; c.q = s.q; c.t = s.t; c.fracLL = s.fracLL;
        c.LambdaFlatData = lambdaFlatData;
        // lambdaFlat considering the resonance (long lived) fraction: 1 - lambdaGenuine*(1 - fracLL)^2
        c.lambdaFlat = 1. - (1. - c.LambdaFlatData)*(1. - c.fracLL)*(1. - c.fracLL);
        c.kFitMin = kMinNom;  c.kFitMax = kMaxNom;       // nominal range
        cfgs.push_back(c);
        return cfgs.back();
    };

    // check that the fractions of every set sum to one
    for (int is = 0; is < nSets; ++is) {
        const FractionSet& s = fractionSets[is];
        if (fabs(s.p + s.q + s.t - 1.) > 1e-3)
            std::cerr << "WARNING: p + q + t = " << s.p + s.q + s.t << " (not 1) in fraction set " << is+1 << std::endl;
    }

    add("nominal", 0, LambdaFlatDataNom);                // index 0 = nominal reference fit (set 1, nominal lambda, full range)

    // full grid: nSets x 3 x 1 x 2 configurations
    const double LambdaFlatDataVals[3] = { LambdaFlatDataNom*(1.-relVarLambda), LambdaFlatDataNom, LambdaFlatDataNom*(1.+relVarLambda) };
    for (int iset = 0; iset < nSets; ++iset)             // fraction set (p, q, t, fracLL together)
      for (int ilam = 0; ilam < 3; ++ilam)               // lambdaFlat from data: -10%, nominal, +10%
        for (int ikmin = 0; ikmin < 1; ++ikmin)          // kmin of the fit
          for (int ikmax = 0; ikmax < 2; ++ikmax) {      // kmax of the fit
              Config& c = add(Form("set%d_lam%d_kmin%d_kmax%d", iset+1, ilam, ikmin, ikmax),
                              iset, LambdaFlatDataVals[ilam]);
              c.kFitMin = kMinVals[ikmin];
              c.kFitMax = kMaxVals[ikmax];
          }
    printf("Configurations: %zu variations + 1 nominal\n", cfgs.size()-1);

    // ===================== fits =====================
    // models used inside the chi2 (parameters are passed explicitly through EvalPar)
    TF1* modelSC = MakeModel("model_SC", wfSC, kmaxSC, kOmegaWithoutDeltaRInSC);
    TF1* modelMC = MakeModel("model_MC", wfMC, kmaxMC, false);

    std::vector<TF1*> fitsSC, fitsMC;   // best-fit curves (nullptr if the fit was skipped)
    for (size_t i = 0; i < cfgs.size(); ++i) {
        Config& c = cfgs[i];
        std::cout << "Fit " << i+1 << " / " << cfgs.size() << " : " << c.name << std::endl;
        const bool verbose = (i == 0);                   // full printout only for the nominal fit
        c.res = FitCombined(c, hSC, hMC, modelSC, modelMC, verbose);

        TF1 *fSC = nullptr, *fMC = nullptr;
        if (c.res.valid) {
            const FitRes& r = c.res;
            fSC = MakeModel("fit_SC_" + c.name, wfSC, kmaxSC, kOmegaWithoutDeltaRInSC);
            fSC->SetParameters(r.normSC, r.p, r.q, r.t, r.rp, r.dr, r.dO, r.lambda);
            fMC = MakeModel("fit_MC_" + c.name, wfMC, kmaxMC, false);
            fMC->SetParameters(r.normMC, r.p, r.q, r.t, r.rp, r.dr, r.dO, r.lambda);
        }
        fitsSC.push_back(fSC);
        fitsMC.push_back(fMC);
    }
    if (!cfgs[0].res.valid) {
        std::cerr << "ERROR: the nominal fit failed, cannot continue" << std::endl;
        return;
    }

    // ===================== table =====================
    printf("\n%-24s %3s %7s %6s %6s %6s %7s %6s | %6s %6s %6s | %9s %5s %8s | %9s %9s | %4s\n",
           "config", "set", "lamFlat", "p", "q", "t", "fracLL", "kmax", "r_p", "r_r", "r_o",
           "chi2", "ndf", "chi2/ndf", "chi2_SC", "chi2_MC", "stat");
    for (auto& c : cfgs) {
        const FitRes& r = c.res;
        printf("%-24s %3d %7.4f %6.3f %6.3f %6.3f %7.5f %6.1f | %6.3f %6.3f %6.3f | %9.2f %5.0f %8.3f | %9.2f %9.2f | %4d\n",
               c.name.Data(), c.iSet+1, c.lambdaFlat, c.p, c.q, c.t, c.fracLL,
               (c.kFitMax > 0. ? c.kFitMax : kmaxSC),
               r.rp, r.Rr(), r.Ro(), r.chi2, r.ndf, r.chi2/r.ndf, r.chi2SC, r.chi2MC, r.minStatus);
        if (r.valid) {
            gCorr_rp_rr->SetPoint(gCorr_rp_rr->GetN(), r.rp,   r.Rr());
            gCorr_rr_ro->SetPoint(gCorr_rr_ro->GetN(), r.Rr(), r.Ro());
        }
    }
    printf("(NB: the fit range changes the NDF, so compare chi2/ndf, not the raw chi2)\n");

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
        printf("%-14s nominal = %9.4f   +%.4f / -%.4f   (min = %.4f, max = %.4f)\n",
               label, nom, vmax-nom, nom-vmin, vmin, vmax);
    };

    printf("\n===== Systematic variation (envelope of all the variations) =====\n");
    report("r_p",      [](const Config& c){ return c.res.rp; });
    report("delta_r",  [](const Config& c){ return c.res.dr; });
    report("delta_o",  [](const Config& c){ return c.res.dO; });
    report("r_r",      [](const Config& c){ return c.res.Rr(); });
    report("r_o",      [](const Config& c){ return c.res.Ro(); });
    report("Norm_MC",  [](const Config& c){ return c.res.normMC; });
    report("Norm_SC",  [](const Config& c){ return c.res.normSC; });
    report("chi2/ndf", [](const Config& c){ return c.res.chi2/c.res.ndf; });
    printf("Nominal: chi2 = %.2f, NDF = %.0f, chi2/NDF = %.3f\n",
           cfgs[0].res.chi2, cfgs[0].res.ndf, cfgs[0].res.chi2/cfgs[0].res.ndf);

    // ===================== plots =====================
    outputFile->cd();
    ComponentBands(cfgs, false, wfSC, hSC, fitsSC[0], "cComponents_SC", "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", kRed, fillSC);
    ComponentBands(cfgs, true,  wfMC, hMC, fitsMC[0], "cComponents_MC", "#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", kRed, fillMC);
    DrawBandCanvas(hMC, fitsMC, "cBand_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", kRed, fillMC);
    DrawBandCanvas(hSC, fitsSC, "cBand_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", kRed, fillSC);

    gCorr_rp_rr->SetMarkerStyle(20); gCorr_rp_rr->SetMarkerSize(1); gCorr_rp_rr->SetMarkerColor(kBlack);
    gCorr_rp_rr->SetTitle("Correlation r_{p} vs r_{r}; r_{p} (fm); r_{r} (fm)");
    gCorr_rp_rr->Write();
    gCorr_rr_ro->SetMarkerStyle(20); gCorr_rr_ro->SetMarkerSize(1); gCorr_rr_ro->SetMarkerColor(kBlack);
    gCorr_rr_ro->SetTitle("Correlation r_{r} vs r_{o}; r_{r} (fm); r_{o} (fm)");
    gCorr_rr_ro->Write();

    std::cout << "All fits completed. Saving output file..." << std::endl;
    outputFile->Close();
}