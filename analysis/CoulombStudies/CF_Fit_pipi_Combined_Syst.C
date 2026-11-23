// Combined fit of the pi-pi correlation functions (same charge "SC" + opposite charge "MC")
// with shared source parameters (p, r_p, r_r, lambda) and separate baselines, plus a systematic study.
//
// Systematic variations (full grid, nested loops):
//   purity*fracDCA (3) x [fracResCut and p_val VARIED TOGETHER] (3) x baseline {constant} (1)
//   x kmin (1) x kmax (3: 27, 29 = default, 33)
//   = 27 configurations, plus 1 nominal reference fit (index 0, outside the grid).
// In every configuration p_val and lambdaFlat are FIXED to the values of that configuration;
// the radii and the baselines are free.
// The systematic band is the real envelope (min/max, not symmetric) of all fits, nominal included.
//
// Structure of this file:
//   1) physics helpers and CF model
//   2) data preparation
//   3) combined chi2 and combined fit
//   4) systematic-band plotting (nominal fit + band + pull / ratio)
//   5) main macro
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
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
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
    TH1F* h  = (TH1F*)f->Get(Form("%s/Hist1D_y6",    table));
    TH1F* hs = (TH1F*)f->Get(Form("%s/Hist1D_y6_e2", table));  // syst error
    TH1F* ht = (TH1F*)f->Get(Form("%s/Hist1D_y6_e1", table));  // stat error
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
    double LambdaGenDataVar = 0.;     // lambdagenuine with variation of secondary fraction, from data
    double LambdaFlatData = 0.;       // lambdaFlat from data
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
    // all variables MUST be defined in index order 0..7 (Minuit2 requirement)
    const double aLo = cfg.linBase ? aLinMin : 0.99;
    const double aHi = cfg.linBase ? aLinMax : 1.01;
    const double sMax = slopeMaxRel/kref;
    bool setupOK = true;

    setupOK &= minim->SetLimitedVariable(0, "Norm_MC", 1., 0.001, aLo, aHi);
    setupOK &= minim->SetLimitedVariable(1, "Norm_SC", 1., 0.001, aLo, aHi);

    if (freeFractions) setupOK &= minim->SetLimitedVariable(2, "p_val", 0.4100, 0.001, 0.39, 0.43);
    else               setupOK &= minim->SetFixedVariable  (2, "p_val", cfg.p);

    setupOK &= minim->SetLimitedVariable(3, "r_p", 6.348,  0.01, 1., 10.);
    setupOK &= minim->SetLimitedVariable(4, "r_r", 14.418, 0.01, 10., 20.);

    //minim->SetFixedVariable(3, "r_p", 6.348);
    //minim->SetFixedVariable(4, "r_r", 14.418);

    if (freeFractions) setupOK &= minim->SetLimitedVariable(5, "lambda", 0.399, 0.001, 0.36, 0.44);
    else               setupOK &= minim->SetFixedVariable  (5, "lambda", cfg.lambdaFlat);

    if (cfg.linBase) {
        setupOK &= minim->SetLimitedVariable(6, "slope_MC", 0., 0.01*sMax, -sMax, sMax);
        setupOK &= minim->SetLimitedVariable(7, "slope_SC", 0., 0.01*sMax, -sMax, sMax);
    } else {
        setupOK &= minim->SetFixedVariable(6, "slope_MC", 0.);
        setupOK &= minim->SetFixedVariable(7, "slope_SC", 0.);
    }
    if (!setupOK || minim->NDim() != 8) {
        std::cerr << "ERROR: minimizer setup failed for " << cfg.name
                  << " (NDim = " << minim->NDim() << ")" << std::endl;
        return res;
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
// 4) Systematic-band plotting
// ===========================================================================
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
    double maxW = 0.;
    double minW = 1e9;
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
    int fillCol = 861;
    gb->SetFillColor(fillCol);
    gb->SetFillStyle(3001);
    gb->SetLineColor(fillCol);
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
    fits[0]->SetLineColor(fillCol); fits[0]->SetLineWidth(2); fits[0]->SetLineStyle(1);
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

const int kNComp = 5;
const char* kCompName[kNComp]  = {"Baseline", "Primary-Primary", "Primary-Resonance", "Resonance-Resonance", "Flat"};
const int   kCompColor[kNComp] = {kGray+2, kViolet-1, kViolet+9, kViolet-8, kMagenta};

// Solid (non transparent) colour = given colour lightened towards white
Int_t LightColor(int col, float w = 0.65f)
{
    float cr = 0.f, cg = 0.f, cb = 0.f;
    gROOT->GetColor(col)->GetRGB(cr, cg, cb);
    return TColor::GetColor(1.f - (1.f-cr)*(1.f-w), 1.f - (1.f-cg)*(1.f-w), 1.f - (1.f-cb)*(1.f-w));
}

// ---------------------------------------------------------------------------
// Band canvas with RATIO pad: (model - data) / model, errors NOT considered
//   points : r = (f_nom - d)/f_nom
//   band   : per bin, [min_j r_j , max_j r_j] with r_j = (f_j - d)/f_j over all valid fits
//            (nominal included) -> real envelope of the model variations, asymmetric
// ---------------------------------------------------------------------------
void DrawBandRatioCanvas(TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, int col, bool doFill)
{
    const double kmax = h->GetXaxis()->GetXmax();
    const int fillCol = 861;

    // ---- model band for the top pad (same envelope as in DrawBandCanvas) ----
    const int N = 200;
    std::vector<double> xs(N), lo(N), hi(N);
    for (int i = 0; i < N; ++i) {
        double k = kmax*(i+0.5)/N;
        xs[i] = k;
        double v0 = fits[0]->Eval(k);
        lo[i] = hi[i] = v0;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;
            double v = fits[j]->Eval(k);
            if (!std::isfinite(v)) continue;
            lo[i] = std::min(lo[i], v);
            hi[i] = std::max(hi[i], v);
        }
    }
    const double yFrameMin = 0., yFrameMax = 5.;
    auto clampY = [&](double y) { return std::min(std::max(y, yFrameMin), yFrameMax); };
    TGraph* gb = new TGraph(2*N);
    gb->SetName(Form("%s_band", cname));
    for (int i = 0; i < N; ++i) {
        gb->SetPoint(i,   xs[i],     clampY(hi[i]));
        gb->SetPoint(N+i, xs[N-1-i], clampY(lo[N-1-i]));
    }
    gb->SetFillColor(fillCol); gb->SetFillStyle(3001); gb->SetLineColor(fillCol);

    // ---- ratio points and ratio band (per bin) ----
    TGraph*            gR  = new TGraph();             // nominal ratio, no errors
    TGraphAsymmErrors* gRb = new TGraphAsymmErrors();  // envelope of the ratios over all the fits
    double maxExt = 0.;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double xc = h->GetBinCenter(ib);
        const double d  = h->GetBinContent(ib);
        const double hw = 0.5*h->GetBinWidth(ib);
        if (h->GetBinError(ib) <= 0.) continue;        // same bins as the fit
        const double fnom = fits[0]->Eval(xc);
        if (!std::isfinite(fnom) || fnom == 0.) continue;

        const double rnom = (fnom - d)/fnom;
        double rmin = rnom, rmax = rnom;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;
            const double fj = fits[j]->Eval(xc);
            if (!std::isfinite(fj) || fj == 0.) continue;
            const double rj = (fj - d)/fj;
            rmin = std::min(rmin, rj);
            rmax = std::max(rmax, rj);
        }
        int n = gR->GetN();
        gR->SetPoint(n, xc, rnom);
        gRb->SetPoint(n, xc, rnom);
        gRb->SetPointError(n, hw, hw, rnom - rmin, rmax - rnom);
        maxExt = std::max(maxExt, std::max(fabs(rmin), fabs(rmax)));
    }
    const double yR = std::max(1.2*maxExt, 0.05);      // symmetric automatic range of the ratio pad

    // ---------------- canvas ----------------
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
    TH1F* fr1 = (TH1F*)gPad->DrawFrame(0., yFrameMin, kmax, yFrameMax, title);
    fr1->GetXaxis()->SetLabelSize(0.);
    fr1->GetXaxis()->SetTitleSize(0.);
    if (doFill) gb->Draw("F same");
    fits[0]->SetLineColor(fillCol); fits[0]->SetLineWidth(2); fits[0]->SetLineStyle(1);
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

    // ---- bottom pad: (model - data)/model ----
    pad2->cd();
    TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -yR, kmax, yR, ";k* (MeV/c);(model - data) / model");
    fr2->GetXaxis()->SetLabelSize(0.10);
    fr2->GetXaxis()->SetTitleSize(0.12);
    fr2->GetXaxis()->SetTitleOffset(1.0);
    fr2->GetYaxis()->SetLabelSize(0.09);
    fr2->GetYaxis()->SetTitleSize(0.09);
    fr2->GetYaxis()->SetTitleOffset(0.50);
    fr2->GetYaxis()->SetNdivisions(505);

    gRb->SetFillColor(fillCol); gRb->SetFillStyle(3001); gRb->SetLineColor(fillCol);
    if (doFill) gRb->Draw("2 same");                   // per-bin boxes: envelope of the model variations

    TLine* l0 = new TLine(0., 0., kmax, 0.);
    l0->SetLineColor(kBlack); l0->SetLineStyle(1); l0->Draw("same");

    gR->SetMarkerStyle(20); gR->SetMarkerSize(0.8);
    gR->SetMarkerColor(kBlack);
    gR->Draw("P same");
    gPad->RedrawAxis();

    gR->SetName(Form("%s_ratio", cname));
    gRb->SetName(Form("%s_ratioBand", cname));
    gR->Write();
    gRb->Write();
    c->Write();
}

// Components of the fitted CF at k*, with baseline and weights included
//   out[0] = baseline                    = a + b*k*
//   out[1] = 1 + (1-lambda) p^2      (CF_p  - 1)   (primary-primary)
//   out[2] = 1 + (1-lambda) 2p(1-p)  (CF_pr - 1)   (primary-resonance)
//   out[3] = 1 + (1-lambda) (1-p)^2  (CF_r  - 1)   (resonance-resonance)
//   out[4] = baseline                              (flat: no correlation)
void EvalComponents(double k, const FitRes& r, bool isMC, TH2F* wf, double* out)
{
    const double a    = isMC ? r.normMC  : r.normSC;
    const double b    = isMC ? r.slopeMC : r.slopeSC;
    const double base = a + b*k;
    const double p    = r.p;
    const double lam  = r.lambda;
    const double rpr  = sqrt((r.rp*r.rp + r.rr*r.rr)/2.);   // effective radius for the mixed pairs

    const double w_pp = (1.-lam)*p*p;
    const double w_pr = (1.-lam)*2.*p*(1.-p);
    const double w_rr = (1.-lam)*(1.-p)*(1.-p);

    out[0] = base;
    out[1] = (1. + w_pp*(GetCorrFunc(k, r.rp, wf) - 1.));
    out[2] = (1. + w_pr*(GetCorrFunc(k, rpr,  wf) - 1.));
    out[3] = (1. + w_rr*(GetCorrFunc(k, r.rr, wf) - 1.));
    out[4] = base;                                           // flat: no correlation
}
// Variation bands of the components: min/max over all the valid fits (nominal included).
// The Baseline pad shows one band for the pol0 fits (around cfgs[0]) and, ONLY IF a nominal pol1
// reference is present (cfgs[1] with linBase = true), a second band for the pol1 fits.
// Requires: cfgs[0] = nominal pol0 (and optionally cfgs[1] = nominal pol1).
void ComponentBands(const std::vector<Config>& cfgs, bool isMC, TH2F* wf, TH1F* hData, TF1* fitNom,
                    const char* cname, const char* chanTitle, int fitColor, bool doFill)
{
    const int N = 100;
    const double kmax = hData->GetXaxis()->GetXmax();

    const bool   hasPol1  = (cfgs.size() > 1 && cfgs[1].linBase);   // nominal pol1 reference present?
    const int    nG       = hasPol1 ? 2 : 1;                         // number of baseline groups
    const size_t jStartB  = hasPol1 ? 2 : 1;                         // first config scanned for the baseline bands

    std::vector<double> xs(N);
    std::vector<double> nom[kNComp], lo[kNComp], hi[kNComp];     // all fits (used for components 1..4)
    std::vector<double> nomB[2], loB[2], hiB[2];                 // baseline: [0] = pol0, [1] = pol1
    for (int ic = 0; ic < kNComp; ++ic) { nom[ic].resize(N); lo[ic].resize(N); hi[ic].resize(N); }
    for (int g = 0; g < 2; ++g) { nomB[g].resize(N); loB[g].resize(N); hiB[g].resize(N); }

    for (int i = 0; i < N; ++i) {
        const double k = kmax*(i+0.5)/N;
        xs[i] = k;
        double v[kNComp];

        // components: envelope of all the fits, around the nominal (index 0)
        EvalComponents(k, cfgs[0].res, isMC, wf, v);
        for (int ic = 0; ic < kNComp; ++ic) nom[ic][i] = lo[ic][i] = hi[ic][i] = v[ic];
        for (size_t j = 1; j < cfgs.size(); ++j) {
            if (!cfgs[j].res.valid) continue;
            EvalComponents(k, cfgs[j].res, isMC, wf, v);
            for (int ic = 1; ic < kNComp; ++ic) {
                if (!std::isfinite(v[ic])) continue;
                lo[ic][i] = std::min(lo[ic][i], v[ic]);
                hi[ic][i] = std::max(hi[ic][i], v[ic]);
            }
        }

        // baseline: one band per baseline type
        for (int g = 0; g < nG; ++g) {
            EvalComponents(k, cfgs[g].res, isMC, wf, v);          // nominal of the group
            nomB[g][i] = loB[g][i] = hiB[g][i] = v[0];
            for (size_t j = jStartB; j < cfgs.size(); ++j) {
                if (!cfgs[j].res.valid || cfgs[j].linBase != (g == 1)) continue;
                EvalComponents(k, cfgs[j].res, isMC, wf, v);
                if (!std::isfinite(v[0])) continue;
                loB[g][i] = std::min(loB[g][i], v[0]);
                hiB[g][i] = std::max(hiB[g][i], v[0]);
            }
        }
    }

    // ---- numerical summary: maximum upward / downward variation over k* ----
    printf("\n===== Component variation (%s) =====\n", cname);
    auto printVar = [&](const char* label, const std::vector<double>& nm,
                        const std::vector<double>& l, const std::vector<double>& h) {
        double maxUp = 0., maxDn = 0., kUp = 0., kDn = 0.;
        for (int i = 0; i < N; ++i) {
            double up = h[i] - nm[i];
            double dn = nm[i] - l[i];
            if (up > maxUp) { maxUp = up; kUp = xs[i]; }
            if (dn > maxDn) { maxDn = dn; kDn = xs[i]; }
        }
        printf("%-22s max up = +%.4f (at k*=%.1f)   max down = -%.4f (at k*=%.1f)\n",
               label, maxUp, kUp, maxDn, kDn);
    };
    printVar("Baseline pol0", nomB[0], loB[0], hiB[0]);
    if (hasPol1) printVar("Baseline pol1", nomB[1], loB[1], hiB[1]);
    for (int ic = 1; ic < kNComp; ++ic) printVar(kCompName[ic], nom[ic], lo[ic], hi[ic]);

    // ---- canvas: one pad per component + summary pad ----
    TCanvas* c = new TCanvas(cname, cname, 1500, 900);
    c->Divide(3, 2);

    const int colB[2] = { kGray, kGray+2 };             // baseline colours: pol0, pol1
    const char* nameB[2] = { "pol0", "pol1" };

    std::vector<TGraph*> gNom(kNComp);
    for (int ic = 0; ic < kNComp; ++ic) {
        gNom[ic] = new TGraph(N);
        gNom[ic]->SetName(Form("%s_nom", kCompName[ic]));
        for (int i = 0; i < N; ++i) gNom[ic]->SetPoint(i, xs[i], nom[ic][i]);
        gNom[ic]->SetLineColor(kCompColor[ic]);
        gNom[ic]->SetLineWidth(2);
        gNom[ic]->SetLineStyle(1);

        c->cd(ic+1);

        if (ic == 0) {
            // ---------- Baseline pad: band(s) pol0 (and pol1 if present) ----------
            double ymin = 1e9, ymax = -1e9;
            for (int g = 0; g < nG; ++g)
                for (int i = 0; i < N; ++i) { ymin = std::min(ymin, loB[g][i]); ymax = std::max(ymax, hiB[g][i]); }
            const double margin = std::max(0.25*(ymax - ymin), 0.01);
            gPad->DrawFrame(0., ymin - margin, kmax, ymax + margin,
                            Form("Baseline (%s); k* (MeV/c); Baseline", chanTitle));
            TLegend* lb = new TLegend(0.55, 0.75, 0.9, 0.9);
            lb->SetBorderSize(0);
            for (int g = 0; g < nG; ++g) {
                TGraph* gb = new TGraph(2*N);
                for (int i = 0; i < N; ++i) {
                    gb->SetPoint(i,   xs[i],     hiB[g][i]);
                    gb->SetPoint(N+i, xs[N-1-i], loB[g][N-1-i]);
                }
                Int_t fc = LightColor(colB[g]);
                gb->SetFillColor(fc);
                gb->SetFillStyle(3001);                          // hatched/transparent: the two bands can overlap
                gb->SetLineColor(fc);
                if (doFill) gb->Draw("F same");
                TGraph* gn = new TGraph(N);
                for (int i = 0; i < N; ++i) gn->SetPoint(i, xs[i], nomB[g][i]);
                gn->SetLineColor(colB[g]); gn->SetLineWidth(2); gn->SetLineStyle(1);
                gn->Draw("L same");
                lb->AddEntry(gn, Form("%s nominal", nameB[g]), "l");
                if (doFill) lb->AddEntry(gb, Form("%s variations", nameB[g]), "f");
            }
            lb->Draw();
            gPad->RedrawAxis();
            continue;
        }

        // ---------- other components: envelope of all the fits ----------
        double ymin = 1e9, ymax = -1e9;
        for (int i = 0; i < N; ++i) { ymin = std::min(ymin, lo[ic][i]); ymax = std::max(ymax, hi[ic][i]); }
        const double margin = std::max(0.25*(ymax - ymin), 0.01);
        gPad->DrawFrame(0., ymin - margin, kmax, ymax + margin,
                        Form("%s (%s); k* (MeV/c); %s", kCompName[ic], chanTitle, kCompName[ic]));

        TGraph* gb = new TGraph(2*N);
        for (int i = 0; i < N; ++i) {
            gb->SetPoint(i,   xs[i],     hi[ic][i]);
            gb->SetPoint(N+i, xs[N-1-i], lo[ic][N-1-i]);
        }
        Int_t fillCol = LightColor(kCompColor[ic]);
        gb->SetFillColor(fillCol);
        gb->SetFillStyle(1001);
        gb->SetLineColor(fillCol);
        if (doFill) gb->Draw("F same");
        gNom[ic]->Draw("L same");
        gPad->RedrawAxis();
    }

    // ---- summary pad: data + nominal fit + nominal components ----
    c->cd(kNComp+1);
    gPad->DrawFrame(0., 0., kmax, 5., Form("Nominal components (%s); k* (MeV/c); C(k*)", chanTitle));
    hData->SetMarkerStyle(20); hData->SetMarkerColor(kBlack); hData->SetLineColor(kBlack);
    hData->Draw("E same");
    fitNom->SetLineColor(fitColor); fitNom->SetLineWidth(2); fitNom->SetLineStyle(1);
    fitNom->Draw("L same");
    TLegend* leg = new TLegend(0.55, 0.60, 0.9, 0.9);
    leg->AddEntry(hData, "Data", "lep");
    leg->AddEntry(fitNom, "Fit (nominal pol0)", "l");
    for (int ic = 0; ic < kNComp; ++ic) {
        TGraph* g = (TGraph*)gNom[ic]->Clone();
        g->Draw("L same");
        leg->AddEntry(g, kCompName[ic], "l");
    }
    // nominal pol1 baseline, dashed (only if present)
    if (hasPol1) {
        TGraph* gB1 = new TGraph(N);
        for (int i = 0; i < N; ++i) gB1->SetPoint(i, xs[i], nomB[1][i]);
        gB1->SetLineColor(colB[1]); gB1->SetLineWidth(2); gB1->SetLineStyle(2);
        gB1->Draw("L same");
        leg->AddEntry(gB1, "Baseline pol1 (nominal)", "l");
    }
    leg->SetBorderSize(0);
    leg->Draw();
    gPad->RedrawAxis();

    c->cd();
    c->Write();
}

const int kNSrc = 4;
const char* kSrcName[kNSrc]  = {"Primary-Primary", "Primary-Resonance", "Resonance-Resonance", "Total source"};
const int   kSrcColor[kNSrc] = {kViolet-1, kViolet+9, kViolet-8, kAzure+2};

// Source components at distance r (fm), weighted by the pair fractions (no (1-lambda)):
//   out[0] = p^2        * S(r; r_p)
//   out[1] = 2p(1-p)    * S(r; r_pr)
//   out[2] = (1-p)^2    * S(r; r_r)
//   out[3] = total      = sum of the three (normalised to 1)
void EvalSource(double r, const FitRes& res, double* out)
{
    const double p   = res.p;
    const double rpr = sqrt((res.rp*res.rp + res.rr*res.rr)/2.);
    out[0] = p*p           * GaussSource(r, res.rp);
    out[1] = 2.*p*(1.-p)   * GaussSource(r, rpr);
    out[2] = (1.-p)*(1.-p) * GaussSource(r, res.rr);
    out[3] = out[0] + out[1] + out[2];
}

// Closed polygon (upper edge forward, lower edge backward) from lo/hi
TGraph* MakeBandPolygon(const std::vector<double>& xs, const std::vector<double>& lo,
                        const std::vector<double>& hi, const char* name)
{
    const int N = (int)xs.size();
    TGraph* g = new TGraph(2*N);
    g->SetName(name);
    for (int i = 0; i < N; ++i) {
        g->SetPoint(i,   xs[i],     hi[i]);
        g->SetPoint(N+i, xs[N-1-i], lo[N-1-i]);
    }
    return g;
}

// Variation bands of the source components: min/max over all the valid fits (nominal included).
// Requires: cfgs[0] = nominal.
void SourceBands(const std::vector<Config>& cfgs, const char* cname, const char* chanTitle,
                 bool doFill, double rMax = 100.)
{
    const int N = 200;
    std::vector<double> xs(N);
    std::vector<double> nom[kNSrc], lo[kNSrc], hi[kNSrc];
    for (int ic = 0; ic < kNSrc; ++ic) { nom[ic].resize(N); lo[ic].resize(N); hi[ic].resize(N); }

    for (int i = 0; i < N; ++i) {
        const double r = rMax*(i+0.5)/N;
        xs[i] = r;
        double v[kNSrc];
        EvalSource(r, cfgs[0].res, v);
        for (int ic = 0; ic < kNSrc; ++ic) nom[ic][i] = lo[ic][i] = hi[ic][i] = v[ic];
        for (size_t j = 1; j < cfgs.size(); ++j) {
            if (!cfgs[j].res.valid) continue;
            EvalSource(r, cfgs[j].res, v);
            for (int ic = 0; ic < kNSrc; ++ic) {
                if (!std::isfinite(v[ic])) continue;
                lo[ic][i] = std::min(lo[ic][i], v[ic]);
                hi[ic][i] = std::max(hi[ic][i], v[ic]);
            }
        }
    }

    // numerical summary: maximum upward / downward variation over r
    printf("\n===== Source variation (%s) =====\n", cname);
    for (int ic = 0; ic < kNSrc; ++ic) {
        double maxUp = 0., maxDn = 0., rUp = 0., rDn = 0.;
        for (int i = 0; i < N; ++i) {
            double up = hi[ic][i] - nom[ic][i];
            double dn = nom[ic][i] - lo[ic][i];
            if (up > maxUp) { maxUp = up; rUp = xs[i]; }
            if (dn > maxDn) { maxDn = dn; rDn = xs[i]; }
        }
        printf("%-22s max up = +%.5f (at r=%.1f fm)   max down = -%.5f (at r=%.1f fm)\n",
               kSrcName[ic], maxUp, rUp, maxDn, rDn);
    }

    // ---- canvas: pads 1-3 = PP, PR, RR; pad 4 = total; pad 5 = all together ----
    TCanvas* c = new TCanvas(cname, cname, 1500, 900);
    c->Divide(3, 2);

    std::vector<TGraph*> gNom(kNSrc);
    for (int ic = 0; ic < kNSrc; ++ic) {
        gNom[ic] = new TGraph(N);
        gNom[ic]->SetName(Form("%s_%d_nom", cname, ic));
        for (int i = 0; i < N; ++i) gNom[ic]->SetPoint(i, xs[i], nom[ic][i]);
        gNom[ic]->SetLineColor(kSrcColor[ic]);
        gNom[ic]->SetLineWidth(2);
        gNom[ic]->SetLineStyle(1);

        c->cd(ic+1);
        double ymax = 0.;
        for (int i = 0; i < N; ++i) ymax = std::max(ymax, hi[ic][i]);
        gPad->DrawFrame(0., 0., rMax, 1.25*ymax,
                        Form("%s (%s); r (fm); S(r) (fm^{-1})", kSrcName[ic], chanTitle));

        TGraph* gb = MakeBandPolygon(xs, lo[ic], hi[ic], Form("%s_%d_band", cname, ic));
        Int_t fillCol = LightColor(kSrcColor[ic]);
        gb->SetFillColor(fillCol);
        gb->SetFillStyle(1001);
        gb->SetLineColor(kSrcColor[ic]);
        gb->SetLineWidth(1);
        if (doFill) {
            gb->Draw("F same");                  // filled band
            gb->Draw("L same");                  // band edges
        }
        gNom[ic]->Draw("L same");
        gPad->RedrawAxis();
        gb->Write();                             // band also saved as a standalone TGraph
        gNom[ic]->Write();
    }

    // ---- pad 5: bands (semi-transparent) and nominal lines of all four curves ----
    c->cd(kNSrc+1);
    double ymaxTot = 0.;
    for (int i = 0; i < N; ++i) ymaxTot = std::max(ymaxTot, hi[3][i]);
    gPad->DrawFrame(0., 0., rMax, 1.25*ymaxTot,
                    Form("Nominal source (%s); r (fm); S(r) (fm^{-1})", chanTitle));

    if (doFill) {
        for (int ic = kNSrc-1; ic >= 0; --ic) {   // total first: largest area stays in the background
            TGraph* gbS = MakeBandPolygon(xs, lo[ic], hi[ic], Form("%s_%d_bandSummary", cname, ic));
            gbS->SetFillColorAlpha(kSrcColor[ic], 0.35);
            gbS->SetLineColor(kSrcColor[ic]);
            gbS->SetLineWidth(1);
            gbS->Draw("F same");
            gbS->Draw("L same");
        }
    }

    TLegend* leg = new TLegend(0.50, 0.65, 0.9, 0.9);
    leg->SetBorderSize(0);
    for (int ic = 0; ic < kNSrc; ++ic) {
        TGraph* g = (TGraph*)gNom[ic]->Clone();
        g->Draw("L same");
        leg->AddEntry(g, kSrcName[ic], "l");
    }
    leg->Draw();
    gPad->RedrawAxis();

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
    //const double fracRes_nom   = 0.1197;      // 5 fm fracResCut
    //const double p_nom         = 0.40;        // 5 fm cut
    const double fracRes_nom   = 0.03047;     // 50 fm cut fracResCut
    const double p_nom         = 0.3634;      // 50 fm cut
    // ===================== variation ranges of the fractions (TO ADAPT) =====================
    const double relVarPD = 0.10;                        // +-10% on purity x fracDCA
    //const double fResLow = 0.1187,  fResHigh = 0.12055;  //  5 fm extremes of fracResCut
    //const double pLow    = 0.386,   pHigh    = 0.4148;   // 5 fm extremes of p_val
    const double fResLow = 0.03033,  fResHigh = 0.03058;   // extremes of fracResCut
    const double pLow    = 0.3502,   pHigh    = 0.377;     // extremes of p_val
    // fracRes and p are varied TOGETHER: same index = same cut (low-low, nominal-nominal, high-high)
    const double frVals[3] = {fResLow, fracRes_nom, fResHigh};
    const double pVals[3]  = {pLow, p_nom, pHigh};
    // ===================== fit range: SET BY HAND (values in MeV/c, same for SC and MC) =====================
    // Parts of the range outside the histogram are ignored (clipped to the data range).
    const double kMinNom = 0.;                           // kmin of the nominal reference fit
    const double kMaxNom = 29.;                          // kmax of the nominal reference fit (default)
    const double kMinVals[1] = {0.};                     // single kmin value in the grid
    const double kMaxVals[3] = {27., 29., 33.};      
    // kmax values of the grid: 29 = default, 27 and 33 = variations
    // Nominal reference fit: p and lambda fixed to the nominal values (false)
    // or free with the limits of the original combined fit (true)
    const bool nominalFreeFractions = false;
    // Draw the fill of the systematic band
    const bool fillSC = true, fillMC = true;
    // ===================== inputs =====================
    TFile* InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC_strongInt4.root", "read");
    TH2F*  wfSC = (TH2F*)InputFileWF_SC->Get("hWFpipi");   // WF histogram, same charge
    TFile* InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC_strongInt4.root", "read");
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
    const TString outPath = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin6Components_strongIn.root";
    TFile* outputFile = new TFile(outPath.Data(), "RECREATE");
    outputFile->cd();
    TGraph *gCorrelation_rp_rr = new TGraph();
    gCorrelation_rp_rr->SetName("gCorrelation_rp_rr");
    // ===================== list of configurations =====================
    std::vector<Config> cfgs;
    auto add = [&](const TString& n, double pd, double fr, double p) -> Config& {
        Config c; c.name = n; c.LambdaFlatData = pd; c.fracRes = fr; c.p = p;
        // genuine lambda = purity*fracDCA*(1-fracRes)^2 ; lambdaFlat = 1 - genuine lambda
        c.LambdaGenDataVar = 1.- c.LambdaFlatData;   // lambdagenuine with variation of secondary fraction, from data
        c.lambdaFlat = 1. - c.LambdaGenDataVar*(1-c.fracRes)*(1-c.fracRes);   // lambdaFlat considering resonance variations
        c.kFitMin = kMinNom;  c.kFitMax = kMaxNom;       // nominal range
        cfgs.push_back(c);
        return cfgs.back();
    };

    add("nominal", 1.-purityDCA_nom, fracRes_nom, p_nom);   // index 0 = nominal reference fit
    // full grid: 3 (purity) x 3 (fracRes & p together) x 1 (baseline) x 1 (kmin) x 3 (kmax) = 27 configurations
    const double LambdaFlatDataVals[3] = {(1.-purityDCA_nom)*(1.-relVarPD),(1.-purityDCA_nom),(1.-purityDCA_nom)*(1.+relVarPD)}; // to var 10% lambdaPar

    for (int ipd = 0; ipd < 3; ++ipd)
        for (int ifr = 0; ifr < 3; ++ifr)                      // fracRes and p vary together (same index)
            for (int ilin = 0; ilin < 1; ++ilin)
                for (int ikmin = 0; ikmin < 1; ++ikmin)
                    for (int ikmax = 0; ikmax < 3; ++ikmax) {
                        Config& c = add(Form("pd%d_fr%d_p%d_lin%d_kmin%d_kmax%d",
                                             ipd, ifr, ifr, ilin, ikmin, ikmax),
                                        LambdaFlatDataVals[ipd], frVals[ifr], pVals[ifr]);
                        c.linBase = (ilin == 1);
                        c.kFitMin = kMinVals[ikmin];
                        c.kFitMax = kMaxVals[ikmax];
                        std::cout << "Added configuration: " << c.name << std::endl;
                        std::cout << "LambdaFlatdata: " << c.LambdaFlatData << std::endl;
                        std::cout << "LambdaGenVar: " << 1.-c.LambdaFlatData << std::endl;
                        std::cout << "LambdaFlat: " << c.lambdaFlat << std::endl;
                    }

    printf("Configurations: %zu variations + 1 nominal reference\n", cfgs.size()-1);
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
        gCorrelation_rp_rr->SetPoint(gCorrelation_rp_rr->GetN(), r.rp, r.rr);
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

    // ===================== baseline parameters: min / max for pol0 and pol1 =====================
    // pol0 group = nominal + all the configurations with constant baseline
    // pol1 group = all the configurations with baseline a + b*k*
    auto reportBaseline = [&](const char* groupLabel, bool lin)
    {
        struct Stat { double vmin = 1e30, vmax = -1e30; TString nMin, nMax; };
        auto scan = [&](auto getter) {
            Stat s;
            for (auto& c : cfgs) {
                if (!c.res.valid || c.linBase != lin) continue;
                double v = getter(c.res);
                if (!std::isfinite(v)) continue;
                if (v < s.vmin) { s.vmin = v; s.nMin = c.name; }
                if (v > s.vmax) { s.vmax = v; s.nMax = c.name; }
            }
            return s;
        };
        int nCfg = 0;
        for (auto& c : cfgs) if (c.res.valid && c.linBase == lin) ++nCfg;

        printf("\n----- Baseline %s (%d valid fits) -----\n", groupLabel, nCfg);
        if (nCfg == 0) { printf("no valid fit in this group\n"); return; }

        auto print = [&](const char* name, const Stat& s) {
            printf("%-8s min = %12.5g (%s)\n", name, s.vmin, s.nMin.Data());
            printf("%-8s max = %12.5g (%s)\n", "",   s.vmax, s.nMax.Data());
        };
        print("a_MC", scan([](const FitRes& r){ return r.normMC; }));
        print("a_SC", scan([](const FitRes& r){ return r.normSC; }));
        if (lin) {   // the slope is free only in the pol1 group (fixed to 0 in pol0)
            print("b_MC", scan([](const FitRes& r){ return r.slopeMC; }));
            print("b_SC", scan([](const FitRes& r){ return r.slopeSC; }));
        }
    };
    printf("\n===== Baseline parameters: min / max per baseline type =====\n");
    reportBaseline("pol0 (a), nominal included", false);
    reportBaseline("pol1 (a + b*k*)", true);

    // txt with all the values of p, f_res, lambdaFlat, r_p and r_r (same name as the .root)
    // p, f_res and lambdaFlat are the INPUT values of each configuration (read from Config, not recomputed)
    TString txtPath = outPath;
    txtPath.ReplaceAll(".root", ".txt");
    FILE* ftxt = fopen(txtPath.Data(), "w");
    if (ftxt) {
        fprintf(ftxt, "# config  p  f_res  lambdaFlat  r_p  err_r_p  r_r  err_r_r  chi2  ndf  valid   (first row = nominal)\n");
        for (auto& c : cfgs)
            fprintf(ftxt, "%-30s %8.5f %8.5f %8.5f %9.5f %9.5f %9.5f %9.5f %9.3f %5.0f %d\n", c.name.Data(),
                    c.p, c.fracRes, c.lambdaFlat,
                    c.res.rp, c.res.drp, c.res.rr, c.res.drr, c.res.chi2, c.res.ndf, (int)c.res.valid);
        fclose(ftxt);
    } else {
        std::cerr << "ERROR: cannot open " << txtPath << " for writing" << std::endl;
    }

    // ===================== plots =====================
    outputFile->cd();
    ComponentBands(cfgs, false, wfSC, hSC, fitsSC[0], "cComponents_SC", "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", kAzure+1, fillSC);
    ComponentBands(cfgs, true,  wfMC, hMC, fitsMC[0], "cComponents_MC", "#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", kAzure+1, fillMC);

    SourceBands(cfgs, "cSource_SC", "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", fillSC);
    SourceBands(cfgs, "cSource_MC", "#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", fillMC);

    DrawBandCanvas(hMC, fitsMC, "cBand_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", kAzure+1, fillMC);
    DrawBandCanvas(hSC, fitsSC, "cBand_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", kAzure+1, fillSC);
    DrawBandRatioCanvas(hMC, fitsMC, "cBandRatio_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", kAzure+1, fillMC);
    DrawBandRatioCanvas(hSC, fitsSC, "cBandRatio_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", kAzure+1, fillSC);
    gCorrelation_rp_rr->SetMarkerStyle(20); gCorrelation_rp_rr->SetMarkerSize(1); gCorrelation_rp_rr->SetMarkerColor(kBlack);
    gCorrelation_rp_rr->SetTitle("Correlation r_{p} vs r_{r}; r_{p} (fm); r_{r} (fm)");
    gCorrelation_rp_rr->Write();
    std::cout << "All fits completed. Saving output file..." << std::endl;
    outputFile->Close();
}