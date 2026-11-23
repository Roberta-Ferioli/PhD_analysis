// Combined fit of the pi-pi correlation functions (same charge "SC" + opposite charge "MC")
// with shared source parameters (r_p, r_r) and separate constant baselines (pol0).
//
// Systematic variations (one grid, indices [scenario][lambda][kmax]):
//   scenario : 3 ThermalFIST scenarios (low / nominal / high), p and fracRes VARIED TOGETHER
//   lambda   : 3 values of lambdaFlatData (-10% / nominal / +10%, uniform)
//   kmax     : 3 values (nominal = histogram maximum, 35, 24 MeV/c)
//   = 27 configurations (the nominal one is index 0).
// In every configuration p and lambdaFlat are FIXED; radii and baselines are free.
//
// Systematics on r_p and r_r:
//   3 sources (ThermalFIST pair, lambdaFlat +-10%, kmax); for each source delta = max |shift| over ALL the
//   pairs of fits that differ only in that source (18 shifts per source, all 27 fits used);
//   the three deltas are summed in quadrature. Stat from Minuit.
// Band on the curves: min/max envelope over ALL the 27 fits (visualisation).
#include <iostream>
#include <vector>
#include <array>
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
double GetCorrFunc(double k, double r0, TH2F* hWaveFun)
{
    double source_int = 0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for (int ir = 1; ir <= hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir, ik);
        double S = GaussSource(r, r0);
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if (source_int > 1 + 1e-4) sum /= source_int;
    return sum;
}

// CF model: a * ( (1-lambdaFlat) * (p^2 CF_p + 2p(1-p) CF_pr + (1-p)^2 CF_r) + lambdaFlat )
// Parameters: 0 = baseline a, 1 = p_val, 2 = r_p, 3 = r_r, 4 = lambdaFlat
TF1* MakeModel(const TString& name, TH2F* wf, double kmaxHist)
{
    return new TF1(name,
        [wf](double* x, double* par)
        {
            double k = x[0];
            double baseline   = par[0];
            double p_val      = par[1];
            double r_p        = par[2];
            double r_r        = par[3];
            double lambdaFlat = par[4];
            double r_pr = sqrt((r_p*r_p + r_r*r_r)/2.);
            double CF_p  = GetCorrFunc(k, r_p,  wf);
            double CF_r  = GetCorrFunc(k, r_r,  wf);
            double CF_pr = GetCorrFunc(k, r_pr, wf);
            return baseline * ((1. - lambdaFlat) * ( p_val*p_val*CF_p + 2.*p_val*(1.-p_val)*CF_pr + (1.-p_val)*(1.-p_val)*CF_r ) + lambdaFlat);
        },
        0., kmaxHist, 5);
}

// ===========================================================================
// 2) Data preparation
// ===========================================================================
// k* histogram (k* = qinv/2, GeV -> MeV) with total error = stat (+) syst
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
// Limits of the radii in the fit (also used to flag fits that end on a boundary)
const double rpMin = 1.,  rpMax = 10.;
const double rrMin = 10., rrMax = 20.;

struct FitRes {
    bool   valid = false;       // false if the fit was not performed or failed
    bool   atLimit = false;     // true if r_p or r_r ended on a boundary
    int    minStatus = -1;
    double normMC = NAN, normSC = NAN, p = NAN, rp = NAN, rr = NAN, lambda = NAN;
    double drp = NAN, drr = NAN;
    double corr = NAN;          // correlation r_p vs r_r from the fit
    double chi2 = NAN, chi2MC = NAN, chi2SC = NAN;
    int    nBinsMC = 0, nBinsSC = 0, nFree = 0;
    double ndf = 0.;
};

// One fit configuration
struct Config {
    TString name;
    int    iScen = 1, iLam = 1, iK = 0;   // grid indices (1,1,0 = nominal)
    double p = 0., fracRes = 0.;          // ThermalFIST pair (varied together)
    double lambdaFlatData = 0.;           // lambdaFlat from data (before the resonance correction)
    double lambdaFlat = 0.;               // final lambdaFlat used in the fit
    double kFitMin = 0.;                  // MeV/c
    double kFitMax = -1.;                 // MeV/c, -1 = no upper cut
    FitRes res;
};

// Global chi2 = chi2(MC) + chi2(SC), shared source parameters.
// Minimizer parameters: P[0] Norm_MC, P[1] Norm_SC, P[2] p, P[3] r_p, P[4] r_r, P[5] lambda
struct GlobalChi2 {
    TH1F* hMC; TH1F* hSC; TF1* fMC; TF1* fSC;
    double kLo, kHi;
    GlobalChi2(TH1F* hMC_, TH1F* hSC_, TF1* fMC_, TF1* fSC_, double kLo_, double kHi_)
        : hMC(hMC_), hSC(hSC_), fMC(fMC_), fSC(fSC_), kLo(kLo_), kHi(kHi_) {}

    int CountBins(const TH1F* h) const
    {
        int n = 0;
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            double x = h->GetBinCenter(ib);
            if (h->GetBinError(ib) > 0. && x >= kLo && x <= kHi) ++n;
        }
        return n;
    }
    static void Unpack(const double* P, double* parsMC, double* parsSC)
    {
        parsMC[0] = P[0]; parsMC[1] = P[2]; parsMC[2] = P[3]; parsMC[3] = P[4]; parsMC[4] = P[5];
        parsSC[0] = P[1]; parsSC[1] = P[2]; parsSC[2] = P[3]; parsSC[3] = P[4]; parsSC[4] = P[5];
    }
    double Chi2Channel(const TH1F* h, TF1* f, const double* pars) const
    {
        double chi2 = 0.;
        for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
            double err = h->GetBinError(ib);
            if (err <= 0.) continue;
            double x = h->GetBinCenter(ib);
            if (x < kLo || x > kHi) continue;
            double model = f->EvalPar(&x, pars);
            chi2 += pow((h->GetBinContent(ib) - model)/err, 2);
        }
        return chi2;
    }
    double operator()(const double* P) const
    {
        double parsMC[5], parsSC[5];
        Unpack(P, parsMC, parsSC);
        return Chi2Channel(hMC, fMC, parsMC) + Chi2Channel(hSC, fSC, parsSC);
    }
};

// One combined fit: p and lambda FIXED to the values of the configuration, radii and baselines free.
FitRes FitCombined(const Config& cfg, TH1F* hSC, TH1F* hMC,
                   TF1* modelSC, TF1* modelMC, bool verbose)
{
    FitRes res;
    const double kLo  = cfg.kFitMin;
    const double kHi  = (cfg.kFitMax > 0.) ? cfg.kFitMax : 1e9;
    GlobalChi2 chi2fn(hMC, hSC, modelMC, modelSC, kLo, kHi);
    res.nBinsMC = chi2fn.CountBins(hMC);
    res.nBinsSC = chi2fn.CountBins(hSC);
    if (res.nBinsMC < 6 || res.nBinsSC < 6) {
        std::cerr << "NOTE: " << cfg.name << " skipped (bins in range: MC " << res.nBinsMC
                  << ", SC " << res.nBinsSC << ")" << std::endl;
        return res;
    }

    std::unique_ptr<ROOT::Math::Minimizer> minim(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    minim->SetPrintLevel(0);
    ROOT::Math::Functor fcn(chi2fn, 6);
    minim->SetFunction(fcn);

    bool setupOK = true;
    setupOK &= minim->SetLimitedVariable(0, "Norm_MC", 1., 0.001, 0.99, 1.01);
    setupOK &= minim->SetLimitedVariable(1, "Norm_SC", 1., 0.001, 0.99, 1.01);
    setupOK &= minim->SetFixedVariable  (2, "p_val",  cfg.p);
    setupOK &= minim->SetLimitedVariable(3, "r_p", 6.348,  0.01, rpMin, rpMax);
    setupOK &= minim->SetLimitedVariable(4, "r_r", 14.418, 0.01, rrMin, rrMax);
    setupOK &= minim->SetFixedVariable  (5, "lambda", cfg.lambdaFlat);
    if (!setupOK || minim->NDim() != 6) {
        std::cerr << "ERROR: minimizer setup failed for " << cfg.name << std::endl;
        return res;
    }

    bool ok = minim->Minimize();
    const double* X = minim->X();
    const double* E = minim->Errors();
    res.minStatus = minim->Status();
    res.normMC = X[0]; res.normSC = X[1]; res.p = X[2]; res.rp = X[3]; res.rr = X[4]; res.lambda = X[5];
    res.drp = E[3]; res.drr = E[4];
    res.corr = minim->Correlation(3, 4);
    res.chi2  = minim->MinValue();
    res.nFree = minim->NFree();
    res.ndf   = res.nBinsMC + res.nBinsSC - res.nFree;
    const double eps = 1e-3;
    res.atLimit = (fabs(res.rp - rpMin) < eps || fabs(res.rp - rpMax) < eps ||
                   fabs(res.rr - rrMin) < eps || fabs(res.rr - rrMax) < eps);
    double parsMC[5], parsSC[5];
    GlobalChi2::Unpack(X, parsMC, parsSC);
    res.chi2MC = chi2fn.Chi2Channel(hMC, modelMC, parsMC);
    res.chi2SC = chi2fn.Chi2Channel(hSC, modelSC, parsSC);
    res.valid  = std::isfinite(res.chi2) && res.ndf > 0.;
    if (res.atLimit)
        std::cerr << "WARNING: " << cfg.name << " has a radius on a fit boundary" << std::endl;

    if (verbose) {
        std::cout << "Minimization status: " << ok << ", status code: " << minim->Status() << std::endl;
        for (int i = 0; i < 6; ++i)
            std::cout << minim->VariableName(i) << " = " << X[i] << " +/- " << E[i] << std::endl;
        std::cout << "Chi2 = " << res.chi2 << " (MC: " << res.chi2MC << ", SC: " << res.chi2SC << ")" << std::endl;
        std::cout << "NDF = " << res.ndf << " (free parameters: " << res.nFree << ")" << std::endl;
        std::cout << "corr(r_p, r_r) = " << res.corr << std::endl;
    }
    return res;
}

// ===========================================================================
// 4) Systematics on r_p and r_r: covariance matrices
// ===========================================================================
using M2 = std::array<std::array<double,2>,2>;

M2 Outer(double a, double b, double w) { return M2{{{w*a*a, w*a*b}, {w*a*b, w*b*b}}}; }
M2 AddM(M2 A, const M2& B)
{
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) A[i][j] += B[i][j];
    return A;
}
double Corr(const M2& C)
{
    double d = C[0][0]*C[1][1];
    return d > 0. ? C[0][1]/sqrt(d) : 0.;
}

// Contour of the 2D ellipse of covariance C centred on (x0,y0); dchi2 = 2.30 -> 68.3% joint CL
TGraph* EllipseGraph(double x0, double y0, const M2& C, double dchi2, const char* name)
{
    double a = C[0][0], b = C[0][1], d = C[1][1];
    double tr = a + d, det = a*d - b*b;
    double disc = sqrt(std::max(0., tr*tr/4. - det));
    double l1 = tr/2. + disc, l2 = std::max(0., tr/2. - disc);
    double th = 0.5*atan2(2.*b, a - d);
    const int n = 100;
    TGraph* g = new TGraph(n + 1);
    g->SetName(name);
    for (int i = 0; i <= n; ++i) {
        double t = 2.*TMath::Pi()*i/n;
        double u = sqrt(dchi2*l1)*cos(t), v = sqrt(dchi2*l2)*sin(t);
        g->SetPoint(i, x0 + u*cos(th) - v*sin(th), y0 + u*sin(th) + v*cos(th));
    }
    return g;
}

// Systematic of ONE source, using ALL its variations: pairs (reference, variation) of fits that differ
// ONLY in that source (the other two settings are the same in both fits, whatever their value).
// delta(r) = max over the pairs of |r_var - r_ref|; sign of the correlation from the largest shift (rank-1).
using CfgPairs = std::vector<std::pair<const Config*, const Config*>>;
// as = {r_p up, r_p down, r_r up, r_r down}: one-sided maxima (asymmetric version), >= 0
M2 MaxSource(const CfgPairs& pairs, const char* label, std::array<double,4>& as)
{
    double mp = 0., mr = 0., best = -1.;
    as = {0., 0., 0., 0.};
    int sgn = 1, np = 0;
    std::string where;
    for (auto& pr : pairs) {
        if (!pr.first->res.valid || !pr.second->res.valid) {
            std::cerr << "WARNING: pair " << pr.first->name << " / " << pr.second->name << " skipped (invalid fit)\n";
            continue;
        }
        ++np;
        double dp = pr.second->res.rp - pr.first->res.rp, dr = pr.second->res.rr - pr.first->res.rr;
        mp = std::max(mp, fabs(dp));
        mr = std::max(mr, fabs(dr));
        as[0] = std::max(as[0],  dp); as[1] = std::max(as[1], -dp);
        as[2] = std::max(as[2],  dr); as[3] = std::max(as[3], -dr);
        if (dp*dp + dr*dr > best) {
            best = dp*dp + dr*dr; sgn = (dp*dr >= 0.) ? 1 : -1;
            where = std::string(pr.second->name.Data()) + " vs " + pr.first->name.Data();
        }
    }
    M2 C = {{{mp*mp, sgn*mp*mr}, {sgn*mp*mr, mr*mr}}};
    printf("%-22s (%2d shifts) -> sym: r_p %.3f, r_r %.3f | asym: r_p +%.3f/-%.3f, r_r +%.3f/-%.3f | rho = %+d  (largest: %s)\n",
           label, np, mp, mr, as[0], as[1], as[2], as[3], sgn, where.c_str());
    return C;
}

// idx[iScen][iLam][iK] -> index in cfgs
void ComputeSystematics(const std::vector<Config>& cfgs, int idx[3][3][3], TFile* out)
{
    const FitRes& n = cfgs[0].res;
    auto C = [&](int s, int l, int k) -> const Config& { return cfgs[idx[s][l][k]]; };

    printf("\n===== Systematics on r_p, r_r (max shift per source over all its variations) =====\n");
    CfgPairs pTh, pLam, pK;
    for (int il = 0; il < 3; ++il) for (int ik = 0; ik < 3; ++ik)
        for (int is : {0, 2}) pTh.push_back({&C(1,il,ik), &C(is,il,ik)});     // ThermalFIST pair
    for (int is = 0; is < 3; ++is) for (int ik = 0; ik < 3; ++ik)
        for (int il : {0, 2}) pLam.push_back({&C(is,1,ik), &C(is,il,ik)});    // lambdaFlat +-10%
    for (int is = 0; is < 3; ++is) for (int il = 0; il < 3; ++il)
        for (int ik : {1, 2}) pK.push_back({&C(is,il,0), &C(is,il,ik)});      // kmax
    std::array<double,4> aTh, aLam, aK;
    M2 C_th  = MaxSource(pTh,  "ThermalFIST (p,fRes)", aTh);
    M2 C_lam = MaxSource(pLam, "lambdaFlat +-10%",     aLam);
    M2 C_k   = MaxSource(pK,   "fit range kmax",       aK);

    // absolute upper bound: envelope of ALL the 27 fits (all the sources at their extremes together)
    double pmin = n.rp, pmax = n.rp, rmin = n.rr, rmax = n.rr;
    for (auto& c : cfgs) {
        if (!c.res.valid) continue;
        pmin = std::min(pmin, c.res.rp); pmax = std::max(pmax, c.res.rp);
        rmin = std::min(rmin, c.res.rr); rmax = std::max(rmax, c.res.rr);
    }
    printf("\nEnvelope of ALL the fits: r_p +%.3f/-%.3f   r_r +%.3f/-%.3f\n",
           pmax - n.rp, n.rp - pmin, rmax - n.rr, n.rr - rmin);

    // total systematic: the three sources are independent -> sum in quadrature
    M2 C_sys = AddM(AddM(C_th, C_lam), C_k);
    // asymmetric version: up and down parts of the three sources summed in quadrature separately
    double sysAs[4];
    for (int i = 0; i < 4; ++i) sysAs[i] = sqrt(aTh[i]*aTh[i] + aLam[i]*aLam[i] + aK[i]*aK[i]);

    M2 C_stat = {{{n.drp*n.drp, n.corr*n.drp*n.drr}, {n.corr*n.drp*n.drr, n.drr*n.drr}}};
    M2 C_tot  = AddM(C_stat, C_sys);

    printf("\nr_p = %.3f +- %.3f (stat) +- %.3f (sys)  [tot %.3f]\n", n.rp, n.drp, sqrt(C_sys[0][0]), sqrt(C_tot[0][0]));
    printf("r_r = %.3f +- %.3f (stat) +- %.3f (sys)  [tot %.3f]\n", n.rr, n.drr, sqrt(C_sys[1][1]), sqrt(C_tot[1][1]));
    printf("rho_stat = %+.3f   rho_sys = %+.3f   rho_tot = %+.3f\n", Corr(C_stat), Corr(C_sys), Corr(C_tot));
    printf("\nAsymmetric systematics:\n");
    printf("r_p = %.3f +- %.3f (stat) +%.3f -%.3f (sys)\n", n.rp, n.drp, sysAs[0], sysAs[1]);
    printf("r_r = %.3f +- %.3f (stat) +%.3f -%.3f (sys)\n", n.rr, n.drr, sysAs[2], sysAs[3]);

    // r_r / r_p: gradient g = (-r_r/r_p^2, 1/r_p)  ->  sigma^2 = g^T C g
    auto propRatio = [&](const M2& M) {
        double g0 = -n.rr/(n.rp*n.rp), g1 = 1./n.rp;
        return sqrt(g0*g0*M[0][0] + 2.*g0*g1*M[0][1] + g1*g1*M[1][1]);
    };
    printf("r_r/r_p = %.3f +- %.3f (stat) +- %.3f (sys)\n", n.rr/n.rp, propRatio(C_stat), propRatio(C_sys));

    out->cd();
    TGraph* gS = EllipseGraph(n.rp, n.rr, C_stat, 2.30, "ellipse_stat");
    TGraph* gT = EllipseGraph(n.rp, n.rr, C_tot,  2.30, "ellipse_tot");
    TGraph* gP = new TGraph(1); gP->SetPoint(0, n.rp, n.rr); gP->SetName("nominal_point");
    gS->SetLineColor(kAzure+1); gS->SetLineWidth(2);
    gT->SetLineColor(kRed+1);   gT->SetLineWidth(2);
    gP->SetMarkerStyle(20);
    TCanvas* c = new TCanvas("cEllipse", "cEllipse", 700, 700);
    double dx = 1.3*sqrt(C_tot[0][0]*2.30), dy = 1.3*sqrt(C_tot[1][1]*2.30);
    gPad->DrawFrame(n.rp - dx, n.rr - dy, n.rp + dx, n.rr + dy, ";r_{p} (fm);r_{r} (fm)");
    gS->Draw("L same"); gT->Draw("L same"); gP->Draw("P same");
    TLegend* l = new TLegend(0.55, 0.78, 0.9, 0.9);
    l->AddEntry(gS, "stat (68.3% CL)", "l");
    l->AddEntry(gT, "stat #oplus syst (68.3% CL)", "l");
    l->SetBorderSize(0); l->Draw();
    c->Write(); gS->Write(); gT->Write(); gP->Write();
}

// ===========================================================================
// 5) Plotting (envelope of the curves: visualisation only)
// ===========================================================================
void DrawBandCanvas(TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, bool doFill)
{
    const int N = 200;
    const double kmax = h->GetXaxis()->GetXmax();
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
    const int fillCol = 861;
    gb->SetFillColor(fillCol); gb->SetFillStyle(3001); gb->SetLineColor(fillCol);

    TCanvas* c = new TCanvas(cname, cname, 800, 800);
    TPad* pad1 = new TPad(Form("%s_p1", cname), "", 0., 0.30, 1., 1.);
    TPad* pad2 = new TPad(Form("%s_p2", cname), "", 0., 0.00, 1., 0.30);
    pad1->SetBottomMargin(0.02);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.35);
    pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1F* fr1 = (TH1F*)gPad->DrawFrame(0., yFrameMin, kmax, yFrameMax, title);
    fr1->GetXaxis()->SetLabelSize(0.);
    fr1->GetXaxis()->SetTitleSize(0.);
    if (doFill) gb->Draw("F same");
    fits[0]->SetLineColor(fillCol); fits[0]->SetLineWidth(2);
    fits[0]->Draw("L same");
    h->SetMarkerStyle(20); h->SetMarkerColor(kBlack); h->SetLineColor(kBlack);
    h->Draw("E same");
    TLegend* l = new TLegend(0.6, 0.72, 0.9, 0.9);
    l->AddEntry(h, "Data", "lep");
    l->AddEntry(fits[0], "default fit", "l");
    if (doFill) l->AddEntry(gb, "Systematics variations", "f");
    l->SetBorderSize(0); l->Draw();
    gPad->RedrawAxis();

    // pull with the band: nsigma = (data - fit_nom) / sqrt(err^2 + delta_band^2)
    pad2->cd();
    TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -5., kmax, 5., ";k* (MeV/c);n#sigma");
    fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetXaxis()->SetTitleSize(0.12);
    fr2->GetYaxis()->SetLabelSize(0.09); fr2->GetYaxis()->SetTitleSize(0.11);
    fr2->GetYaxis()->SetTitleOffset(0.40); fr2->GetYaxis()->SetNdivisions(505);
    TGraph* gPull = new TGraph();
    double maxAbsPull = 0.;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        double xc = h->GetBinCenter(ib), d = h->GetBinContent(ib), err = h->GetBinError(ib);
        if (err <= 0.) continue;
        double fnom = fits[0]->Eval(xc);
        if (!std::isfinite(fnom)) continue;
        double fmin = fnom, fmax = fnom;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;
            double fv = fits[j]->Eval(xc);
            if (!std::isfinite(fv)) continue;
            fmin = std::min(fmin, fv); fmax = std::max(fmax, fv);
        }
        double delta = (d >= fnom) ? (fmax - fnom) : (fnom - fmin);
        double nsig  = (d - fnom)/sqrt(err*err + delta*delta);
        gPull->SetPoint(gPull->GetN(), xc, std::min(std::max(nsig, -5.), 5.));
        maxAbsPull = std::max(maxAbsPull, fabs(nsig));
    }
    gPull->SetMarkerStyle(20); gPull->SetMarkerSize(0.8);
    gPull->Draw("PL same");
    TLine* l0 = new TLine(0., 0., kmax, 0.); l0->Draw("same");
    for (int s = 1; s <= 3; ++s)
        for (int sign = -1; sign <= 1; sign += 2) {
            TLine* ls = new TLine(0., sign*s, kmax, sign*s);
            ls->SetLineColor(kGray+1); ls->Draw("same");
        }
    printf("[%s] max |n-sigma| (with band) = %.2f\n", cname, maxAbsPull);
    c->Write();
}

// Band canvas with RATIO pad: (model - data)/model, envelope of the ratios over all the fits
void DrawBandRatioCanvas(TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, bool doFill)
{
    const double kmax = h->GetXaxis()->GetXmax();
    const int fillCol = 861;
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
            lo[i] = std::min(lo[i], v); hi[i] = std::max(hi[i], v);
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

    TGraph*            gR  = new TGraph();
    TGraphAsymmErrors* gRb = new TGraphAsymmErrors();
    double maxExt = 0.;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double xc = h->GetBinCenter(ib), d = h->GetBinContent(ib), hw = 0.5*h->GetBinWidth(ib);
        if (h->GetBinError(ib) <= 0.) continue;
        const double fnom = fits[0]->Eval(xc);
        if (!std::isfinite(fnom) || fnom == 0.) continue;
        const double rnom = (fnom - d)/fnom;
        double rmin = rnom, rmax = rnom;
        for (size_t j = 1; j < fits.size(); ++j) {
            if (!fits[j]) continue;
            const double fj = fits[j]->Eval(xc);
            if (!std::isfinite(fj) || fj == 0.) continue;
            const double rj = (fj - d)/fj;
            rmin = std::min(rmin, rj); rmax = std::max(rmax, rj);
        }
        int n = gR->GetN();
        gR->SetPoint(n, xc, rnom);
        gRb->SetPoint(n, xc, rnom);
        gRb->SetPointError(n, hw, hw, rnom - rmin, rmax - rnom);
        maxExt = std::max(maxExt, std::max(fabs(rmin), fabs(rmax)));
    }
    const double yR = std::max(1.2*maxExt, 0.05);

    TCanvas* c = new TCanvas(cname, cname, 800, 800);
    TPad* pad1 = new TPad(Form("%s_p1", cname), "", 0., 0.30, 1., 1.);
    TPad* pad2 = new TPad(Form("%s_p2", cname), "", 0., 0.00, 1., 0.30);
    pad1->SetBottomMargin(0.02);
    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.35);
    pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1F* fr1 = (TH1F*)gPad->DrawFrame(0., yFrameMin, kmax, yFrameMax, title);
    fr1->GetXaxis()->SetLabelSize(0.); fr1->GetXaxis()->SetTitleSize(0.);
    if (doFill) gb->Draw("F same");
    fits[0]->SetLineColor(fillCol); fits[0]->SetLineWidth(2);
    fits[0]->Draw("L same");
    h->SetMarkerStyle(20); h->SetMarkerColor(kBlack); h->SetLineColor(kBlack);
    h->Draw("E same");
    TLegend* l = new TLegend(0.6, 0.72, 0.9, 0.9);
    l->AddEntry(h, "Data", "lep");
    l->AddEntry(fits[0], "default fit", "l");
    if (doFill) l->AddEntry(gb, "Systematics variations", "f");
    l->SetBorderSize(0); l->Draw();
    gPad->RedrawAxis();

    pad2->cd();
    TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -yR, kmax, yR, ";k* (MeV/c);(model - data) / model");
    fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetXaxis()->SetTitleSize(0.12);
    fr2->GetYaxis()->SetLabelSize(0.09); fr2->GetYaxis()->SetTitleSize(0.09);
    fr2->GetYaxis()->SetTitleOffset(0.50); fr2->GetYaxis()->SetNdivisions(505);
    gRb->SetFillColor(fillCol); gRb->SetFillStyle(3001); gRb->SetLineColor(fillCol);
    if (doFill) gRb->Draw("2 same");
    TLine* l0 = new TLine(0., 0., kmax, 0.); l0->Draw("same");
    gR->SetMarkerStyle(20); gR->SetMarkerSize(0.8);
    gR->Draw("P same");
    gPad->RedrawAxis();

    gR->SetName(Form("%s_ratio", cname));
    gRb->SetName(Form("%s_ratioBand", cname));
    gR->Write(); gRb->Write(); c->Write();
}

// ---------------------------------------------------------------------------
// Components of the fitted CF (baseline pol0)
// ---------------------------------------------------------------------------
const int kNComp = 5;
const char* kCompName[kNComp]  = {"Baseline", "Primary-Primary", "Primary-Resonance", "Resonance-Resonance", "Flat"};
const int   kCompColor[kNComp] = {kGray+2, kViolet-1, kViolet+9, kViolet-8, kMagenta};

Int_t LightColor(int col, float w = 0.65f)
{
    float cr = 0.f, cg = 0.f, cb = 0.f;
    gROOT->GetColor(col)->GetRGB(cr, cg, cb);
    return TColor::GetColor(1.f - (1.f-cr)*(1.f-w), 1.f - (1.f-cg)*(1.f-w), 1.f - (1.f-cb)*(1.f-w));
}

void EvalComponents(double k, const FitRes& r, bool isMC, TH2F* wf, double* out)
{
    const double base = isMC ? r.normMC : r.normSC;
    const double p    = r.p;
    const double lam  = r.lambda;
    const double rpr  = sqrt((r.rp*r.rp + r.rr*r.rr)/2.);
    const double w_pp = (1.-lam)*p*p;
    const double w_pr = (1.-lam)*2.*p*(1.-p);
    const double w_rr = (1.-lam)*(1.-p)*(1.-p);
    out[0] = base;
    out[1] = (1. + w_pp*(GetCorrFunc(k, r.rp, wf) - 1.));
    out[2] = (1. + w_pr*(GetCorrFunc(k, rpr,  wf) - 1.));
    out[3] = (1. + w_rr*(GetCorrFunc(k, r.rr, wf) - 1.));
    out[4] = base;
}

// Variation bands of the components: min/max over all the valid fits (nominal = cfgs[0] included)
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
        EvalComponents(k, cfgs[0].res, isMC, wf, v);
        for (int ic = 0; ic < kNComp; ++ic) nom[ic][i] = lo[ic][i] = hi[ic][i] = v[ic];
        for (size_t j = 1; j < cfgs.size(); ++j) {
            if (!cfgs[j].res.valid) continue;
            EvalComponents(k, cfgs[j].res, isMC, wf, v);
            for (int ic = 0; ic < kNComp; ++ic) {
                if (!std::isfinite(v[ic])) continue;
                lo[ic][i] = std::min(lo[ic][i], v[ic]);
                hi[ic][i] = std::max(hi[ic][i], v[ic]);
            }
        }
    }

    printf("\n===== Component variation (%s) =====\n", cname);
    for (int ic = 0; ic < kNComp; ++ic) {
        double maxUp = 0., maxDn = 0.;
        for (int i = 0; i < N; ++i) {
            maxUp = std::max(maxUp, hi[ic][i] - nom[ic][i]);
            maxDn = std::max(maxDn, nom[ic][i] - lo[ic][i]);
        }
        printf("%-22s max up = +%.4f   max down = -%.4f\n", kCompName[ic], maxUp, maxDn);
    }

    TCanvas* c = new TCanvas(cname, cname, 1500, 900);
    c->Divide(3, 2);
    std::vector<TGraph*> gNom(kNComp);
    for (int ic = 0; ic < kNComp; ++ic) {
        gNom[ic] = new TGraph(N);
        gNom[ic]->SetName(Form("%s_nom", kCompName[ic]));
        for (int i = 0; i < N; ++i) gNom[ic]->SetPoint(i, xs[i], nom[ic][i]);
        gNom[ic]->SetLineColor(kCompColor[ic]);
        gNom[ic]->SetLineWidth(2);

        c->cd(ic+1);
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
        Int_t fc = LightColor(kCompColor[ic]);
        gb->SetFillColor(fc); gb->SetFillStyle(1001); gb->SetLineColor(fc);
        if (doFill) gb->Draw("F same");
        gNom[ic]->Draw("L same");
        gPad->RedrawAxis();
    }

    c->cd(kNComp+1);
    gPad->DrawFrame(0., 0., kmax, 5., Form("Nominal components (%s); k* (MeV/c); C(k*)", chanTitle));
    hData->SetMarkerStyle(20); hData->SetMarkerColor(kBlack); hData->SetLineColor(kBlack);
    hData->Draw("E same");
    fitNom->SetLineColor(fitColor); fitNom->SetLineWidth(2);
    fitNom->Draw("L same");
    TLegend* leg = new TLegend(0.55, 0.60, 0.9, 0.9);
    leg->AddEntry(hData, "Data", "lep");
    leg->AddEntry(fitNom, "Fit (nominal)", "l");
    for (int ic = 0; ic < kNComp; ++ic) {
        TGraph* g = (TGraph*)gNom[ic]->Clone();
        g->Draw("L same");
        leg->AddEntry(g, kCompName[ic], "l");
    }
    leg->SetBorderSize(0); leg->Draw();
    gPad->RedrawAxis();
    c->cd();
    c->Write();
}

// ===========================================================================
// 6) Main macro
// ===========================================================================
void New_CF_pipiCOmbined_Syst()
{
// ===================== nominal values =====================
    const double purityDCA_nom = 0.84*0.93;   // purity x fracDCA
    const double relVarLam     = 0.10;        // +-10% on lambdaFlatData, uniform (experiment convention)

// ===================== ThermalFIST scenarios: (p, fracRes) COUPLED =====================
// Each scenario is one coherent ThermalFIST set: p and fracRes are always used together.
// Order: low, nominal, high (same ordering for p and fracRes).
    struct Scenario { const char* name; double p; double fracRes; };
    const Scenario scen[3] = {
        {"low",  0.3502, 0.03033},
        {"nom",  0.3634, 0.03047},
        {"high", 0.3770, 0.03058}
    };
    // 5 fm cut (alternative):
    // {"low",0.386,0.1187}, {"nom",0.40,0.1197}, {"high",0.4148,0.12055}

// ===================== lambdaFlatData variations =====================
    const double lamDataNom = 1. - purityDCA_nom;
    const double lamDataVals[3] = { lamDataNom*(1.-relVarLam), lamDataNom, lamDataNom*(1.+relVarLam) };

// ===================== fit range (MeV/c); index 0 = nominal =====================
    const double kMin = 0.;
    const double kMaxVals[3] = {-1., 35., 24.};   // -1 = histogram maximum (nominal); 35, 24 = variations

    const bool fillSC = true, fillMC = true;

// ===================== inputs =====================
    TFile* InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root", "read");
    TH2F*  wfSC = (TH2F*)InputFileWF_SC->Get("hWFpipi");
    TFile* InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root", "read");
    TH2F*  wfMC = (TH2F*)InputFileWF_MC->Get("hWFpipi");
    TFile* InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root", "read");
    TH1F*  hSC = PrepareData(InputDataFile, "Table 1", "hData_SC");
    TH1F*  hMC = PrepareData(InputDataFile, "Table 2", "hData_MC");
    if (!wfSC || !wfMC || !hSC || !hMC) {
        std::cerr << "ERROR: could not read one of the inputs (WF or data)" << std::endl;
        return;
    }
    const double kmaxSC = hSC->GetXaxis()->GetXmax();
    const double kmaxMC = hMC->GetXaxis()->GetXmax();

// ===================== output =====================
    const TString outPath = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_Bin6_NEW_Fin.root";
    TFile* outputFile = new TFile(outPath.Data(), "RECREATE");
    outputFile->cd();
    TGraph* gCloud = new TGraph();
    gCloud->SetName("gCorrelation_rp_rr");

// ===================== list of configurations =====================
    std::vector<Config> cfgs;
    int idx[3][3][3];
    for (auto& a : idx) for (auto& b : a) for (auto& c : b) c = -1;

    auto add = [&](int is, int il, int ik) {
        Config c;
        c.iScen = is; c.iLam = il; c.iK = ik;
        c.name = (is==1 && il==1 && ik==0) ? TString("nominal")
                 : Form("sc%d_lam%d_k%d", is, il, ik);
        c.p       = scen[is].p;
        c.fracRes = scen[is].fracRes;
        c.lambdaFlatData = lamDataVals[il];
        // lambdaFlat including the resonance fraction: 1 - (1 - lambdaFlatData)(1 - fracRes)^2
        c.lambdaFlat = 1. - (1. - c.lambdaFlatData)*(1. - c.fracRes)*(1. - c.fracRes);
        c.kFitMin = kMin;
        c.kFitMax = kMaxVals[ik];
        idx[is][il][ik] = (int)cfgs.size();
        cfgs.push_back(c);
    };
    add(1, 1, 0);                                  // index 0 = nominal reference
    for (int is = 0; is < 3; ++is)
        for (int il = 0; il < 3; ++il)
            for (int ik = 0; ik < 3; ++ik) {
                if (is == 1 && il == 1 && ik == 0) continue;   // already added
                add(is, il, ik);
            }
    printf("Configurations: %zu (nominal included)\n", cfgs.size());

// ===================== fits =====================
    TF1* modelSC = MakeModel("model_SC", wfSC, kmaxSC);
    TF1* modelMC = MakeModel("model_MC", wfMC, kmaxMC);
    std::vector<TF1*> fitsSC, fitsMC;
    for (size_t i = 0; i < cfgs.size(); ++i) {
        Config& c = cfgs[i];
        std::cout << "Fit " << i+1 << " / " << cfgs.size() << " : " << c.name << std::endl;
        c.res = FitCombined(c, hSC, hMC, modelSC, modelMC, (i == 0));
        TF1 *fSC = nullptr, *fMC = nullptr;
        if (c.res.valid) {
            fSC = MakeModel("fit_SC_" + c.name, wfSC, kmaxSC);
            fSC->SetParameters(c.res.normSC, c.res.p, c.res.rp, c.res.rr, c.res.lambda);
            fMC = MakeModel("fit_MC_" + c.name, wfMC, kmaxMC);
            fMC->SetParameters(c.res.normMC, c.res.p, c.res.rp, c.res.rr, c.res.lambda);
        }
        fitsSC.push_back(fSC);
        fitsMC.push_back(fMC);
    }
    if (!cfgs[0].res.valid) {
        std::cerr << "ERROR: the nominal fit failed, cannot continue" << std::endl;
        return;
    }
    // all the configurations used by the systematic computation must be valid
    for (int is = 0; is < 3; ++is) for (int il = 0; il < 3; ++il) for (int ik = 0; ik < 3; ++ik) {
        bool used = (is != 1 && il == 1 && ik == 0) || (is == 1 && il != 1 && ik == 0) || (is == 1 && il == 1 && ik > 0);
        if (used && !cfgs[idx[is][il][ik]].res.valid) {
            std::cerr << "ERROR: configuration " << cfgs[idx[is][il][ik]].name
                      << " needed for the systematics is not valid" << std::endl;
            return;
        }
    }

// ===================== table =====================
    printf("\n%-16s %7s %6s %6s %6s | %7s %7s %6s | %9s %5s %8s | %4s %5s\n",
           "config", "lamFlat", "p", "kmin", "kmax", "r_p", "r_r", "rho", "chi2", "ndf", "chi2/ndf", "stat", "limit");
    for (auto& c : cfgs) {
        const FitRes& r = c.res;
        printf("%-16s %7.4f %6.4f %6.1f %6.1f | %7.3f %7.3f %6.2f | %9.2f %5.0f %8.3f | %4d %5d\n",
               c.name.Data(), r.lambda, r.p, c.kFitMin, (c.kFitMax > 0. ? c.kFitMax : kmaxSC),
               r.rp, r.rr, r.corr, r.chi2, r.ndf, r.chi2/r.ndf, r.minStatus, (int)r.atLimit);
        gCloud->SetPoint(gCloud->GetN(), r.rp, r.rr);
    }

// ===================== systematics =====================
    ComputeSystematics(cfgs, idx, outputFile);

    // txt with all the values
    TString txtPath = outPath;
    txtPath.ReplaceAll(".root", ".txt");
    FILE* ftxt = fopen(txtPath.Data(), "w");
    fprintf(ftxt, "# config  r_p  err_r_p  r_r  err_r_r  corr  chi2  ndf  valid  p  lambdaFlat   (first row = nominal)\n");
    for (auto& c : cfgs)
        fprintf(ftxt, "%-16s %9.5f %9.5f %9.5f %9.5f %7.4f %9.3f %5.0f %d %9.5f %9.5f\n", c.name.Data(),
                c.res.rp, c.res.drp, c.res.rr, c.res.drr, c.res.corr, c.res.chi2, c.res.ndf, (int)c.res.valid,
                c.p, c.lambdaFlat);
    fclose(ftxt);

// ===================== plots (envelope: visualisation only) =====================
    outputFile->cd();
    ComponentBands(cfgs, false, wfSC, hSC, fitsSC[0], "cComponents_SC", "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}", kAzure+1, fillSC);
    ComponentBands(cfgs, true,  wfMC, hMC, fitsMC[0], "cComponents_MC", "#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}", kAzure+1, fillMC);
    DrawBandCanvas(hMC, fitsMC, "cBand_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", fillMC);
    DrawBandCanvas(hSC, fitsSC, "cBand_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", fillSC);
    DrawBandRatioCanvas(hMC, fitsMC, "cBandRatio_MC", "CF #pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}: systematic band; k* (MeV/c); C(k*)", fillMC);
    DrawBandRatioCanvas(hSC, fitsSC, "cBandRatio_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: systematic band; k* (MeV/c); C(k*)", fillSC);
    gCloud->SetMarkerStyle(20); gCloud->SetMarkerSize(1);
    gCloud->SetTitle("All the fits; r_{p} (fm); r_{r} (fm)");
    gCloud->Write();
    std::cout << "All fits completed. Saving output file..." << std::endl;
    outputFile->Close();
}