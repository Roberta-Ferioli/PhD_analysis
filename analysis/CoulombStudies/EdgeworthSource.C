// Genera le TF1 di P(r) = 4 pi r^2 S3D(r) (Edgeworth) per ogni terna (R_E, kappa3, kappa4),
// le fitta con la somma di 3 gaussiane e salva nel file .root: P(r), curva di fit, residui e raggi ottenuti.
// Uso:  root -l -b -q EdgeworthSource.C
#include <vector>
#include <cstdio>
#include <cmath>
#include "TF1.h"
#include "TMath.h"
#include "TFile.h"
#include "TString.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TMultiGraph.h"

// Sorgente gaussiana radiale: 4 pi r^2 * S(r), con S(r) ~ exp(-r^2/(4 r0^2))
double GaussSource(double r, double r0)
{
    return 4.*TMath::Pi()*r*r*
           std::pow(4.*TMath::Pi()*r0*r0, -1.5)*
           std::exp(-(r*r)/(4.*r0*r0));
}

// Integrale di Dawson D(x) = exp(-x^2) * Int_0^x exp(t^2) dt  (metodo di Rybicki)
// Implementazione autonoma: non dipende da TMath ne' da GSL.
inline double DawsonD(double x)
{
    const double h = 0.25;
    const int    N = 12;
    const double ax = std::fabs(x);
    if (ax < 0.2) {                       // serie di Taylor per x piccolo
        const double x2 = x * x;
        return x * (1.0 - 2.0*x2/3.0 * (1.0 - 2.0*x2/5.0 * (1.0 - 2.0*x2/7.0 * (1.0 - 2.0*x2/9.0))));
    }
    const double n0 = 2.0 * std::floor(0.5 * ax / h + 0.5);
    const double xp = ax - n0 * h;
    double e1 = std::exp(2.0 * xp * h);
    const double e2 = e1 * e1;
    double d1 = n0 + 1.0, d2 = d1 - 2.0, sum = 0.0;
    for (int i = 0; i < N; ++i) {
        const double c = std::exp(-std::pow((2.0*i + 1.0) * h, 2));
        sum += c * (e1 / d1 + 1.0 / (d2 * e1));
        d1 += 2.0; d2 -= 2.0; e1 *= e2;
    }
    const double res = 0.5641895835477563 * std::exp(-xp * xp) * sum;
    return x < 0 ? -res : res;
}

// par[0] = R_E, par[1] = kappa3, par[2] = kappa4
double P_func(double *x, double *par)
{
    const double r  = x[0];
    const double RE = par[0];
    const double k3 = par[1];
    const double k4 = par[2];

    const double y  = r / (2.0 * RE);
    const double y2 = y * y;
    const double D  = DawsonD(y);          // exp(-y^2) * Int_0^y exp(t^2) dt

    const double norm = 1.0 / (TMath::Power(4.0 * TMath::Pi() * RE * RE, 1.5) * (1.0 + k4 / 8.0));
    const double term4 = TMath::Exp(-y2) * (1.0 + k4 / 6.0 * (y2 * y2 - 2.0 * y2));
    const double term3 = k3 * TMath::Sqrt(2.0) / (3.0 * TMath::Sqrt(TMath::Pi()))
                         * (1.0 - y2 + (2.0 * y * y2 - 3.0 * y) * D);
    return 4.0 * TMath::Pi() * r * r * norm * (term4 + term3);   // P(r) = 4 pi r^2 * S3D(r)
}

void EdgeworthSource()
{
    // ---- DA MODIFICARE: i tuoi valori ----
    const double p_frac = 0.3634;   // from TF fhad/(fhad+fsl)
    std::vector<double> k3 = {0.14, 0.13, 0.12, 0.12, 0.1, 0.094};
    std::vector<double> k4 = {0.29, 0.33, 0.37, 0.38, 0.43, 0.46};
    std::vector<double> RE = {10.5, 9.943, 9.455, 9.021, 8.56, 8.077};   // fm
    std::vector<double> kT = {0.25, 0.35, 0.45, 0.55, 0.65, 0.75};             // GeV/c  <-- ATTENZIONE: valori di esempio, metti i tuoi
    const double rMin = 0.0;        // range delle TF1 P(r)
    const double rMax = 100.0;
    const double rFitMin = 0.1;     // range del fit (rFitMin > 0 per i residui relativi)
    const double rFitMax =100.0;    // P(r) ha una coda a potenza ~1/r^2 che le gaussiane non descrivono
    const int    nPoints = 1000;    // punti campionati di P(r) per il fit
    const double errFrac = 1e-3;    // errore costante sui punti = errFrac * max(P) (serve a Minuit)
    const bool   savePng = false;    // salva anche cComp_i.png nella cartella corrente
    const char *outName = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/EdgewortSource_50cut_pval_freeFrac.root";
    // --------------------------------------

    if (k3.size() != k4.size() || k3.size() != RE.size() || k3.size() != kT.size()) {
        printf("Errore: RE, k3, k4 e kT hanno dimensioni diverse (%zu, %zu, %zu, %zu)\n", RE.size(), k3.size(), k4.size(), kT.size());
        return;
    }

    TFile *fout = TFile::Open(outName, "RECREATE");
    if (!fout || fout->IsZombie()) {
        printf("Errore: impossibile creare %s\n", outName);
        return;
    }

    // Tree con i risultati dei fit (un entry per funzione)
    int    t_idx = 0, t_ndf = 0, t_status = 0;
    double t_RE = 0, t_kT = 0, t_k3 = 0, t_k4 = 0, t_p = 0, t_chi2 = 0;
    double t_rp = 0, t_rp_err = 0, t_dr = 0, t_dr_err = 0;
    double t_rr = 0, t_rr_err = 0, t_rpr = 0, t_rpr_err = 0;
    TTree *tFit = new TTree("tFit", "Risultati fit con 3 gaussiane");
    tFit->Branch("idx",    &t_idx,    "idx/I");
    tFit->Branch("RE",     &t_RE,     "RE/D");
    tFit->Branch("kT",     &t_kT,     "kT/D");
    tFit->Branch("k3",     &t_k3,     "k3/D");
    tFit->Branch("k4",     &t_k4,     "k4/D");
    tFit->Branch("p",      &t_p,      "p/D");
    tFit->Branch("r_p",    &t_rp,     "r_p/D");
    tFit->Branch("r_p_err",&t_rp_err, "r_p_err/D");
    tFit->Branch("delta_r",    &t_dr,     "delta_r/D");
    tFit->Branch("delta_r_err",&t_dr_err, "delta_r_err/D");
    tFit->Branch("r_r",    &t_rr,     "r_r/D");
    tFit->Branch("r_r_err",&t_rr_err, "r_r_err/D");
    tFit->Branch("r_pr",   &t_rpr,    "r_pr/D");
    tFit->Branch("r_pr_err",&t_rpr_err,"r_pr_err/D");
    tFit->Branch("chi2",   &t_chi2,   "chi2/D");
    tFit->Branch("ndf",    &t_ndf,    "ndf/I");
    tFit->Branch("status", &t_status, "status/I");

    // grafici dei raggi estratti in funzione di kT
    TGraphErrors *gRp = new TGraphErrors(k3.size());
    TGraphErrors *gRr = new TGraphErrors(k3.size());
    gRp->SetName("gRp_vs_kT");
    gRr->SetName("gRr_vs_kT");

    std::vector<TF1*> funcs;
    for (size_t i = 0; i < k3.size(); ++i) {
        // ---- P(r) di Edgeworth ----
        TF1 *f = new TF1(Form("fP_%zu", i), P_func, rMin, rMax, 3);
        f->SetParNames("R_E", "kappa3", "kappa4");
        f->SetParameters(RE[i], k3[i], k4[i]);
        f->SetNpx(1000);
        f->SetTitle(Form("P(r), R_{E}=%.3g, #kappa_{3}=%.3g, #kappa_{4}=%.3g;r [fm];P(r)", RE[i], k3[i], k4[i]));
        f->SetLineColor(i + 1 + (i + 1 >= 5 ? 1 : 0));   // salta il giallo
        f->Write();
        funcs.push_back(f);
        printf("Creata %s: RE=%.3g, k3=%.3g, k4=%.3g\n", f->GetName(), RE[i], k3[i], k4[i]);

        // ---- punti da fittare (campionati una volta sola) ----
        const double Pmax = f->GetMaximum(rFitMin, rFitMax);
        TGraphErrors *gP = new TGraphErrors(nPoints);
        for (int j = 0; j < nPoints; ++j) {
            const double r = rFitMin + (rFitMax - rFitMin) * j / (nPoints - 1);
            gP->SetPoint(j, r, f->Eval(r));
            gP->SetPointError(j, 0., errFrac * Pmax);
        }

        // ---- modello: somma di 3 gaussiane ----
        // par[0] = p (fisso), par[1] = r_p, par[2] = delta_r  (r_r = r_p + delta_r)
        TF1 *fFit = new TF1(Form("fFit_%zu", i),
                            [](double *x, double *par) {
                                const double r = x[0];
                                const double p = par[0];
                                const double r_p = par[1];
                                const double r_r = r_p + par[2];
                                const double r_pr = std::sqrt((r_p*r_p + r_r*r_r)/2.);
                                return p*p*GaussSource(r, r_p)
                                     + 2.*p*(1.-p)*GaussSource(r, r_pr)
                                     + (1.-p)*(1.-p)*GaussSource(r, r_r);
                            },
                            rFitMin, rFitMax, 3);
        fFit->SetParNames("p_val", "r_p", "delta_r");
        fFit->SetParameters(p_frac, 6., 3.);
        //fFit->FixParameter(0, p_frac);
        fFit->SetParLimits(1, 1., 10.);
        fFit->SetParLimits(2, 1., 10.);
        fFit->SetParLimits(0,0.1,0.9); // p_frac free, but limited to reasonable range

        TFitResultPtr res = gP->Fit(fFit, "MRS0");

        const double rp  = fFit->GetParameter(1), erp = fFit->GetParError(1);
        const double dr  = fFit->GetParameter(2), edr = fFit->GetParError(2);
        const double cov = res->CovMatrix(1, 2);
        const double rr  = rp + dr;
        const double err_rr  = std::sqrt(erp*erp + edr*edr + 2.*cov);
        const double rpr = std::sqrt((rp*rp + rr*rr)/2.);
        const double a = (rp + rr)/(2.*rpr);   // d r_pr / d r_p   (con r_r = r_p + delta_r)
        const double b = rr/(2.*rpr);          // d r_pr / d delta_r
        const double err_rpr = std::sqrt(a*a*erp*erp + b*b*edr*edr + 2.*a*b*cov);

        printf("Fit di %s: p=%.4g, r_p=%.3g+-%.2g, delta_r=%.3g+-%.2g, r_r=%.3g+-%.2g, r_pr=%.3g+-%.2g, chi2/ndf=%.3g/%d, status=%d\n",
               fFit->GetName(), p_frac, rp, erp, dr, edr, rr, err_rr, rpr, err_rpr,
               fFit->GetChisquare(), fFit->GetNDF(), (int)res);

        // ---- curva di fit e residui relativi (P - F)/P come TGraph ----
        TGraph *gFitCurve = new TGraph(nPoints);
        TGraph *gRes      = new TGraph(nPoints);
        for (int j = 0; j < nPoints; ++j) {
            double r, P;
            gP->GetPoint(j, r, P);
            const double F = fFit->Eval(r);
            gFitCurve->SetPoint(j, r, F);
            gRes->SetPoint(j, r, P > 0. ? (P - F)/P : 0.);
        }
        gRes->SetTitle(Form("Residual of P(r) and fit, R_{E}=%.3g, #kappa_{3}=%.3g, #kappa_{4}=%.3g;r [fm];(P-F)/P",
                            RE[i], k3[i], k4[i]));

        gP->Write(Form("gP_%zu", i));
        gFitCurve->Write(Form("gFit_%zu", i));
        gRes->Write(Form("gResidual_%zu", i));
        fFit->Write();   // NB: una TF1 con lambda non e' utilizzabile dopo la rilettura: usa gFit_i


        // ---- canvas: componenti gaussiane, funzione totale (fit) e P(r) di Edgeworth ----
        const double w_pp = p_frac * p_frac;               // peso gaussiana r_p
        const double w_pr = 2. * p_frac * (1. - p_frac);   // peso gaussiana r_pr
        const double w_rr = (1. - p_frac) * (1. - p_frac); // peso gaussiana r_r

        TF1 *fG1 = new TF1(Form("fG_rp_%zu", i),  [=](double *x, double *) { return w_pp * GaussSource(x[0], rp);  }, rFitMin, rFitMax, 0);
        TF1 *fG2 = new TF1(Form("fG_rpr_%zu", i), [=](double *x, double *) { return w_pr * GaussSource(x[0], rpr); }, rFitMin, rFitMax, 0);
        TF1 *fG3 = new TF1(Form("fG_rr_%zu", i),  [=](double *x, double *) { return w_rr * GaussSource(x[0], rr);  }, rFitMin, rFitMax, 0);
        TF1 *fPplot = (TF1*)f->Clone(Form("fPplot_%zu", i));
        fPplot->SetRange(rFitMin, rFitMax);

        TCanvas *c = new TCanvas(Form("cComp_%zu", i), Form("Composizione %zu", i), 800, 600);
        c->SetTickx(); c->SetTicky();
        fFit->SetTitle(Form("R_{E}=%.3g fm, #kappa_{3}=%.3g, #kappa_{4}=%.3g;r [fm];P(r)", RE[i], k3[i], k4[i]));
        fFit->SetNpx(1000);
        fFit->SetLineColor(kRed + 1);  fFit->SetLineWidth(3);
        fFit->SetMinimum(0.);          fFit->SetMaximum(1.25 * Pmax);
        fFit->Draw();                                      // disegnato per primo: definisce gli assi

        fPplot->SetLineColor(kBlack);  fPplot->SetLineWidth(2); fPplot->SetLineStyle(2);
        fPplot->Draw("same");

        fG1->SetNpx(1000); fG2->SetNpx(1000); fG3->SetNpx(1000);
        fG1->SetLineColor(kBlue );    fG1->SetLineWidth(2);
        fG2->SetLineColor(kGreen + 2);   fG2->SetLineWidth(2);
        fG3->SetLineColor(kMagenta ); fG3->SetLineWidth(2);
        fG1->Draw("same"); fG2->Draw("same"); fG3->Draw("same");

        TLegend *leg = new TLegend(0.55, 0.60, 0.89, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(fPplot, "S(r) Edgeworth", "l");
        leg->AddEntry(fFit,   "Tot (3 Gauss)", "l");
        leg->AddEntry(fG1,    Form("p^{2} G(r_{p}=%.2f fm)",  rp),  "l");
        leg->AddEntry(fG2,    Form("2p(1-p) G(r_{pr}=%.2f fm)", rpr), "l");
        leg->AddEntry(fG3,    Form("(1-p)^{2} G(r_{r}=%.2f fm)", rr), "l");
        leg->Draw();

        c->Write();
        if (savePng) c->SaveAs(Form("cComp_%zu.png", i));

        // ---- riempimento del tree ----
        gRp->SetPoint(i, kT[i], rp);  gRp->SetPointError(i, 0., erp);
        gRr->SetPoint(i, kT[i], rr);  gRr->SetPointError(i, 0., err_rr);

        t_idx = (int)i; t_kT = kT[i]; t_RE = RE[i]; t_k3 = k3[i]; t_k4 = k4[i]; t_p = p_frac;
        t_rp = rp; t_rp_err = erp; t_dr = dr; t_dr_err = edr;
        t_rr = rr; t_rr_err = err_rr; t_rpr = rpr; t_rpr_err = err_rpr;
        t_chi2 = fFit->GetChisquare(); t_ndf = fFit->GetNDF(); t_status = (int)res;
        tFit->Fill();
    }

    // ---- canvas: R_p e R_r estratti dai fit in funzione di kT ----
    gRp->SetMarkerStyle(20); gRp->SetMarkerSize(1.3); gRp->SetMarkerColor(kBlue + 1);    gRp->SetLineColor(kBlue + 1);
    gRr->SetMarkerStyle(21); gRr->SetMarkerSize(1.3); gRr->SetMarkerColor(kRed + 1);     gRr->SetLineColor(kRed + 1);

    TMultiGraph *mg = new TMultiGraph("mgRadii", ";k_{T} (GeV/c);R [fm]");
    mg->Add(gRp, "PE");
    mg->Add(gRr, "PE");

    TCanvas *cR = new TCanvas("cRadii_vs_kT", "R_p e R_r vs kT", 800, 600);
    cR->SetTickx(); cR->SetTicky();
    mg->Draw("A");
    mg->SetMinimum(0.);

    TLegend *legR = new TLegend(0.65, 0.75, 0.89, 0.88);
    legR->SetBorderSize(0);
    legR->SetFillStyle(0);
    legR->AddEntry(gRp, "R_{p}", "pe");
    legR->AddEntry(gRr, "R_{r}", "pe");
    legR->Draw();

    gRp->Write();
    gRr->Write();
    cR->Write();
    if (savePng) cR->SaveAs("cRadii_vs_kT.png");

    tFit->Write();
    fout->Close();
    printf("Salvate %zu funzioni in %s\n", funcs.size(), outName);
}