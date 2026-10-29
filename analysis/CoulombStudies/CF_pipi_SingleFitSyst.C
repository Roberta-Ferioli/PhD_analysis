// Studio sistematico sulle frazioni fissate nel fit della CF pipi (SC + MC)
// Si variano agli ESTREMI: (purity x fracDCA) +-10%, fracResCut [fResLow,fResHigh], p_val [pLow,pHigh]
// -> 2x2x2 = 8 combinazioni (vertici del cubo) + configurazione nominale.
// Vincoli sulle frazioni: sempre soddisfatti per costruzione (vedi spiegazione):
//   p^2 + 2p(1-p) + (1-p)^2 = 1   e   (1-lambdaFlat) + lambdaFlat = 1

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

// ---------------------------------------------------------------------------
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

// ---------------------------------------------------------------------------
struct FitRes {
    double chi2 = 0., ndf = 0.;
    double norm = 0., rp = 0., rr = 0., drp = 0., drr = 0.;
    int status = -1;
};

struct Config {
    TString name;
    double purityDCA, fracRes, p;   // input
    double lambdaFlat;              // derivato
    FitRes sc, mc;
    double chi2Tot() const { return sc.chi2 + mc.chi2; }
    double ndfTot()  const { return sc.ndf  + mc.ndf;  }
};

// Costruisce l'istogramma dei dati in k* (MeV/c) con errore stat (+) syst in quadratura
TH1F* PrepareData(TFile* f, const char* table, const char* newName)
{
    TH1F* h  = (TH1F*)f->Get(Form("%s/Hist1D_y2",    table));
    TH1F* hs = (TH1F*)f->Get(Form("%s/Hist1D_y2_e2", table));  // syst
    TH1F* ht = (TH1F*)f->Get(Form("%s/Hist1D_y2_e1", table));  // stat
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

// Un singolo fit con lambdaFlat e p fissati
FitRes FitOne(TH1F* h, TH2F* wf, double lambdaFlat, double p, bool normFree,
              const TString& tag, TF1*& fOut)
{
    double kmax = h->GetXaxis()->GetXmax();
    fOut = new TF1("f_" + tag,
        [wf](double* x, double* par) {
            double k = x[0], base = par[0], pv = par[1], rp = par[2], rr = par[3], lf = par[4];
            double rpr = sqrt((rp*rp + rr*rr)/2.);
            double Cp  = GetCorrFunc(k, rp,  wf);
            double Cr  = GetCorrFunc(k, rr,  wf);
            double Cpr = GetCorrFunc(k, rpr, wf);
            return base*((1.-lf)*(pv*pv*Cp + 2.*pv*(1.-pv)*Cpr + (1.-pv)*(1.-pv)*Cr) + lf);
        }, 0., kmax, 5);
    fOut->SetParNames("Norm", "p", "r_p", "r_r", "lambdaFlat");
    fOut->SetParameters(1.0, p, 6.501, 14.74, lambdaFlat);
    if (normFree) fOut->SetParLimits(0, 0.98, 1.02);
    else          fOut->FixParameter(0, 1.0);
    fOut->FixParameter(1, p);
    fOut->SetParLimits(2, 3., 9.);
    fOut->SetParLimits(3, 11., 17.);
    fOut->FixParameter(4, lambdaFlat);

    TFitResultPtr r = h->Fit(fOut, "MRNSQ", "", 0., kmax);
    FitRes res;
    res.status = r->Status();
    res.chi2 = fOut->GetChisquare();
    res.ndf  = fOut->GetNDF();
    res.norm = fOut->GetParameter(0);
    res.rp   = fOut->GetParameter(2);  res.drp = fOut->GetParError(2);
    res.rr   = fOut->GetParameter(3);  res.drr = fOut->GetParError(3);
    return res;
}

// ---------------------------------------------------------------------------
void CF_pipi_SingleFitSyst()
{
    // ===================== valori nominali =====================
    const double purityDCA_nom = 0.84*0.93;   // purity x fracDCA
    const double fracRes_nom   =0.03047; // cut 5 fm =0.1197, cut 50 fm =0.03047;      // fracResCut
    const double p_nom         =0.3634; // cut 5 fm =0.40, cut 50 fm =0.3634;      // p_val

    // ===================== range di variazione (DA ADATTARE) =====================
    const double relVarPD = 0.10;                       // +-10% sul prodotto purity x fracDCA
    const double fResLow = 0.03033,  fResHigh = 0.03058; //cut 50 fm
    //const double fResLow = 0.1187,  fResHigh = 0.1206;      // estremi di fracResCut cut 5 fm
        
    const double pLow    = 0.3502,  pHigh    = 0.377; // CUT 50 FM
    //const double pLow    = 0.3861,  pHigh    = 0.4148;      // estremi di p_vaL, CUT 5 FM

    // ===================== input =====================
    TFile* fWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root","read");
    TFile* fWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F* wfSC = (TH2F*)fWF_SC->Get("hWFpipi");
    TH2F* wfMC = (TH2F*)fWF_MC->Get("hWFpipi");
    TFile* fData = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");
    TH1F* hSC = PrepareData(fData, "Table 1", "hData_SC");
    TH1F* hMC = PrepareData(fData, "Table 2", "hData_MC");

    TFile* out = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_SystFractions_50_bin2.root","RECREATE");

    // ===================== lista delle configurazioni =====================
    std::vector<Config> cfgs;
    auto add = [&](const TString& n, double pd, double fr, double p) {
        Config c; c.name = n; c.purityDCA = pd; c.fracRes = fr; c.p = p;
        // lambda "genuina" = purity*fracDCA*(1-fracRes)^2 ; lambdaFlat = 1 - lambda genuina
        c.lambdaFlat = 1. - pd*(1.-fr)*(1.-fr);
        cfgs.push_back(c);
    };

    add("nominal", purityDCA_nom, fracRes_nom, p_nom);   // indice 0 = nominale

    const double pdVals[2] = { purityDCA_nom*(1.-relVarPD), purityDCA_nom*(1.+relVarPD) };
    const double frVals[2] = { fResLow, fResHigh };
    const double pVals[2]  = { pLow, pHigh };
    for (int ipd = 0; ipd < 2; ++ipd)
      for (int ifr = 0; ifr < 2; ++ifr)
        for (int ip = 0; ip < 2; ++ip)
            add(Form("pd%s_fr%s_p%s", ipd?"Hi":"Lo", ifr?"Hi":"Lo", ip?"Hi":"Lo"),
                pdVals[ipd], frVals[ifr], pVals[ip]);

    // ===================== loop sui fit =====================
    std::vector<TF1*> fitsSC, fitsMC;
    for (auto& c : cfgs) {
        TF1 *fs = nullptr, *fm = nullptr;
        c.sc = FitOne(hSC, wfSC, c.lambdaFlat, c.p, true,  "SC_" + c.name, fs);   // Norm libera (come nel tuo codice)
        c.mc = FitOne(hMC, wfMC, c.lambdaFlat, c.p, true, "MC_" + c.name, fm);   // Norm fissa a 1
        fitsSC.push_back(fs);
        fitsMC.push_back(fm);

        // controllo vincoli: le frazioni sommano a 1
        double sumPairs  = c.p*c.p + 2.*c.p*(1.-c.p) + (1.-c.p)*(1.-c.p);
        double sumLambda = (1.-c.lambdaFlat) + c.lambdaFlat;
        if (fabs(sumPairs-1.) > 1e-12 || fabs(sumLambda-1.) > 1e-12)
            std::cerr << "ATTENZIONE: vincolo sulle frazioni violato in " << c.name << std::endl;
    }

    // ===================== tabella =====================
    printf("\n%-16s %7s %7s %6s %8s | %7s %7s %8s | %7s %7s %8s | %9s\n",
           "config","pur*DCA","fRes","p","lamFlat","rp_SC","rr_SC","chi2_SC","rp_MC","rr_MC","chi2_MC","chi2_tot");
    for (auto& c : cfgs)
        printf("%-16s %7.4f %7.4f %6.3f %8.4f | %7.3f %7.3f %8.2f | %7.3f %7.3f %8.2f | %9.2f\n",
               c.name.Data(), c.purityDCA, c.fracRes, c.p, c.lambdaFlat,
               c.sc.rp, c.sc.rr, c.sc.chi2, c.mc.rp, c.mc.rr, c.mc.chi2, c.chi2Tot());

    // ===================== sistematica su Rp, Rr e chi2 =====================
    auto report = [&](const char* label, auto getter) {
        double nom = getter(cfgs[0]);
        double vmin = nom, vmax = nom;
        for (size_t i = 1; i < cfgs.size(); ++i) {
            double v = getter(cfgs[i]);
            vmin = std::min(vmin, v);
            vmax = std::max(vmax, v);
        }
        printf("%-12s nominal = %8.3f   +%.3f / -%.3f   (syst simmetrica (max-min)/2 = %.3f)\n",
               label, nom, vmax-nom, nom-vmin, (vmax-vmin)/2.);
    };

    printf("\n===== Variazione sistematica (inviluppo delle 8 combinazioni) =====\n");
    report("Rp  SC",  [](const Config& c){ return c.sc.rp; });
    report("Rr  SC",  [](const Config& c){ return c.sc.rr; });
    report("Rp  MC",  [](const Config& c){ return c.mc.rp; });
    report("Rr  MC",  [](const Config& c){ return c.mc.rr; });
    report("chi2 SC", [](const Config& c){ return c.sc.chi2; });
    report("chi2 MC", [](const Config& c){ return c.mc.chi2; });
    report("chi2 TOT",[](const Config& c){ return c.chi2Tot(); });
    printf("NDF totale (SC+MC) = %.0f ; chi2tot/NDF nominale = %.3f\n",
           cfgs[0].ndfTot(), cfgs[0].chi2Tot()/cfgs[0].ndfTot());

    // ===================== banda delle funzioni di fit =====================
    auto drawBand = [&](TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, int col, bool doFill) {
        const int N = 200;
        double kmax = h->GetXaxis()->GetXmax();
        std::vector<double> xs(N), lo(N), hi(N);
        for (int i = 0; i < N; ++i) {
            double k = kmax*(i+0.5)/N;
            xs[i] = k; lo[i] = 1e9; hi[i] = -1e9;
            for (size_t j = 1; j < fits.size(); ++j) {      // solo le 8 varianti
                double v = fits[j]->Eval(k);
                if (!std::isfinite(v)) continue;            // salta NaN/inf (fit falliti)
                lo[i] = std::min(lo[i], v);
                hi[i] = std::max(hi[i], v);
            }
            if (lo[i] > hi[i]) {                            // nessuna config valida a questo k
                double v = fits[0]->Eval(k);
                lo[i] = hi[i] = std::isfinite(v) ? v : 0.;
            }
        }
        // diagnostica: larghezza massima della banda
        double maxW = 0.;
        for (int i = 0; i < N; ++i) maxW = std::max(maxW, hi[i]-lo[i]);
        printf("[%s] larghezza massima banda = %.4f ; Eval(nominale, k=0.5*kmax) = %.4f\n",
               cname, maxW, fits[0]->Eval(0.5*kmax));
        for (size_t j = 0; j < fits.size(); ++j)
            printf("   %-16s Eval(k=kmax/10)=%.4f  par: rp=%.3f rr=%.3f norm=%.3f\n",
                   fits[j]->GetName(), fits[j]->Eval(kmax/10.),
                   fits[j]->GetParameter(2), fits[j]->GetParameter(3), fits[j]->GetParameter(0));
        // poligono della banda, clampato al range del frame (0-5) per evitare problemi di clipping
        const double yFrameMin = 0., yFrameMax = 5.;
        auto clampY = [&](double y) { return std::min(std::max(y, yFrameMin), yFrameMax); };
        TGraph* gb = new TGraph(2*N);
        for (int i = 0; i < N; ++i) {
            gb->SetPoint(i,   xs[i],       clampY(hi[i]));
            gb->SetPoint(N+i, xs[N-1-i],   clampY(lo[N-1-i]));
        }
        // colore pieno (non trasparente) = colore della linea schiarito verso il bianco
        float cr = 0.f, cg = 0.f, cb = 0.f;
        gROOT->GetColor(col)->GetRGB(cr, cg, cb);
        const float w = 0.65f;
        Int_t fillCol = TColor::GetColor(1.f - (1.f-cr)*(1.f-w), 1.f - (1.f-cg)*(1.f-w), 1.f - (1.f-cb)*(1.f-w));
        gb->SetFillColor(fillCol);
        gb->SetFillStyle(1001);
        gb->SetLineColor(fillCol);

        // ---------------- canvas con due pad: CF sopra, pull sotto ----------------
        TCanvas* c = new TCanvas(cname, cname, 800, 800);
        TPad* pad1 = new TPad(Form("%s_p1", cname), "", 0., 0.30, 1., 1.);
        TPad* pad2 = new TPad(Form("%s_p2", cname), "", 0., 0.00, 1., 0.30);
        pad1->SetBottomMargin(0.02);
        pad2->SetTopMargin(0.02);
        pad2->SetBottomMargin(0.35);
        pad1->Draw(); pad2->Draw();

        // ---- pad superiore: dati + fit + banda ----
        pad1->cd();
        TH1F* fr1 = (TH1F*)gPad->DrawFrame(0., 0., kmax, 5., title);
        fr1->GetXaxis()->SetLabelSize(0.);       // l'asse x si legge nel pad dei pull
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

        // ---- pad inferiore: pull in n-sigma ----
        // nsigma CON la banda:
        //   nsigma = (dato - fit_nom) / sqrt( err_dato^2 + delta_banda^2 )
        //   err_dato    = stat (+) syst dei dati
        //   delta_banda = distanza fit_nom -> bordo della banda dal lato del dato
        //                 (max - nom se dato > nom ; nom - min se dato < nom)
        // Se il dato e' dentro la banda: |nsigma| < 1 sempre.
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
        TGraph* gPull    = new TGraph();   // con banda
        double maxAbsPull = 0.;
        std::vector<double> xv, nv;        // punti per la linea di collegamento
        for (int ib = 1; ib <= nb; ++ib) {
            double xc  = h->GetBinCenter(ib);
            double d   = h->GetBinContent(ib);
            double err = h->GetBinError(ib);
            if (err <= 0.) continue;
            double fnom = fits[0]->Eval(xc);
            if (!std::isfinite(fnom)) continue;
            double fmin = fnom, fmax = fnom;
            for (size_t j = 1; j < fits.size(); ++j) {      // varianti
                double fv = fits[j]->Eval(xc);
                if (!std::isfinite(fv)) continue;
                fmin = std::min(fmin, fv);
                fmax = std::max(fmax, fv);
            }
            double delta = (d >= fnom) ? (fmax - fnom) : (fnom - fmin);
            double sigTot = sqrt(err*err + delta*delta);
            double nsig    = (d - fnom)/sigTot;
            gPull->SetPoint(gPull->GetN(), xc, nsig);
            xv.push_back(xc);
            nv.push_back(std::min(std::max(nsig, -5.), 5.));   // clamp al frame
            maxAbsPull = std::max(maxAbsPull, fabs(nsig));
        }
        // punti del pull collegati da una linea solida
        if (!xv.empty()) {
            TGraph* gCurve = new TGraph((int)xv.size());
            for (size_t i = 0; i < xv.size(); ++i) gCurve->SetPoint(i, xv[i], nv[i]);
            gCurve->SetLineColor(col);
            gCurve->SetLineWidth(2);
            gCurve->SetLineStyle(1);
            //gCurve->Draw("L same");
        }
        gPull->SetMarkerStyle(20); gPull->SetMarkerSize(0.8); gPull->SetMarkerColor(kBlack);
        gPull->Draw("LP same");

        // linee a 0, +-1, +-2, +-3 sigma
        TLine* l0 = new TLine(0., 0., kmax, 0.);
        l0->SetLineColor(kBlack); l0->SetLineStyle(1); l0->Draw("same");
        for (int s = 1; s <= 3; ++s)
            for (int sign = -1; sign <= 1; sign += 2) {
                TLine* ls = new TLine(0., sign*s, kmax, sign*s);
                ls->SetLineColor(kGray+1); ls->SetLineStyle(1); ls->Draw("same");
            }
        printf("[%s] max |n-sigma| (con banda) = %.2f\n", cname, maxAbsPull);

        c->cd();
        c->Write();
    };
    const bool fillSC = true, fillMC = true;   // metti false per non disegnare il fill

    drawBand(hSC, fitsSC, "cBand_SC", "CF #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}: banda sistematica; k* (MeV/c); C(k*)", kRed, fillSC);
    drawBand(hMC, fitsMC, "cBand_MC", "CF #pi^{-}#pi^{+} #oplus #pi^{+}#pi^{-}: banda sistematica; k* (MeV/c); C(k*)", kBlue, fillMC);

    out->Close();
    std::cout << "Done." << std::endl;
}