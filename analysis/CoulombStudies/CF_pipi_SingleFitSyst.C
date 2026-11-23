// Studio sistematico sul fit della CF pipi (SC + MC): GRIGLIA COMPLETA di variazioni
//   p_val (2) x fracResCut (2) x baseline {costante, a+b*k} (2) x kmin (2) x kmax (2) x purity*fracDCA (3)
//   = 96 configurazioni per canale, piu' 1 fit nominale di riferimento (indice 0, fuori griglia).
// La sistematica e' l'inviluppo (min/max) su tutte le 96 varianti rispetto al nominale.
// Vincoli sulle frazioni: sempre soddisfatti per costruzione:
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
#include "TColor.h"
#include "TROOT.h"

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
    double norm = 0., slope = 0.;
    double rp = 0., rr = 0., drp = 0., drr = 0.;
    int status = -1;
};

struct Config {
    TString name;
    int    group = 0;               // 0 nominale, 1 frazioni, 2 baseline lineare, 3 kmin, 4 kmax
    double purityDCA = 0., fracRes = 0., p = 0.;   // input
    double lambdaFlat = 0.;                         // derivato
    bool   linBase = false;         // baseline a + b*k invece di costante
    double kFitMin = 0.;            // MeV/c
    double kFitMax = -1.;           // MeV/c ; -1 = massimo dell'istogramma
    FitRes sc, mc;
    double chi2Tot() const { return sc.chi2 + mc.chi2; }
    double ndfTot()  const { return sc.ndf  + mc.ndf;  }
};

// Costruisce l'istogramma dei dati in k* (MeV/c) con errore stat (+) syst in quadratura
TH1F* PrepareData(TFile* f, const char* table, const char* newName)
{
    TH1F* h  = (TH1F*)f->Get(Form("%s/Hist1D_y1",    table));
    TH1F* hs = (TH1F*)f->Get(Form("%s/Hist1D_y1_e2", table));  // syst
    TH1F* ht = (TH1F*)f->Get(Form("%s/Hist1D_y1_e1", table));  // stat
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

// Un singolo fit con lambdaFlat e p fissati.
// Baseline: costante par[0] (linBase=false) oppure par[0] + par[5]*k (linBase=true).
// Il fit e' fatto in [kFitMin, kFitMax]; la TF1 resta definita su tutto il range dell'istogramma.
const double aLinMin = 0.90, aLinMax = 1.10;   // limiti di "a" nella baseline lineare
const double slopeMaxRel = 0.20;               // |b|*kmax <= 0.20 (baseline cambia al max del 20% su tutto il range)

FitRes FitOne(TH1F* h, TH2F* wf, double lambdaFlat, double p, bool normFree, bool linBase,
              double kFitMin, double kFitMax, const TString& tag, TF1*& fOut)
{
    double kmaxHist = h->GetXaxis()->GetXmax();

    // range effettivo = range richiesto ritagliato al range dell'istogramma (la parte fuori viene ignorata)
    const double kLo = std::max(kFitMin, h->GetXaxis()->GetXmin());
    const double kHi = std::min(kFitMax, kmaxHist);
    int nBinsFit = 0;
    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        double xc = h->GetBinCenter(ib);
        if (xc >= kLo && xc <= kHi && h->GetBinError(ib) > 0.) ++nBinsFit;
    }
    if (nBinsFit < 6) {                                    // troppo pochi bin: fit non eseguito
        std::cerr << "NOTA: " << tag << " saltato (solo " << nBinsFit << " bin nel range ["
                  << kLo << ", " << kHi << "])" << std::endl;
        fOut = nullptr;
        FitRes skipped;
        skipped.status = -1; skipped.chi2 = NAN; skipped.ndf = 0.; skipped.rp = NAN; skipped.rr = NAN;
        return skipped;
    }

    fOut = new TF1("f_" + tag,
        [wf](double* x, double* par) {
            double k = x[0], pv = par[1], rp = par[2], rr = par[3], lf = par[4];
            double base = par[0] + par[5]*k;                 // a + b*k  (b=0 -> costante)
            double rpr = sqrt((rp*rp + rr*rr)/2.);
            double Cp  = GetCorrFunc(k, rp,  wf);
            double Cr  = GetCorrFunc(k, rr,  wf);
            double Cpr = GetCorrFunc(k, rpr, wf);
            return base*((1.-lf)*(pv*pv*Cp + 2.*pv*(1.-pv)*Cpr + (1.-pv)*(1.-pv)*Cr) + lf);
        }, 0., kmaxHist, 6);
    fOut->SetParNames("Norm", "p", "r_p", "r_r", "lambdaFlat", "slope");
    fOut->SetParameters(1.0, p, 6.348, 14.418, lambdaFlat, 0.);

    if (linBase) {
        if (normFree) fOut->SetParLimits(0, aLinMin, aLinMax);
        else          fOut->FixParameter(0, 1.0);
        fOut->SetParLimits(5, -slopeMaxRel/kmaxHist, slopeMaxRel/kmaxHist);   // b libero
    } else {
        if (normFree) fOut->SetParLimits(0, 0.98, 1.02);
        else          fOut->FixParameter(0, 1.0);
        fOut->FixParameter(5, 0.);                                            // b = 0
    }
    fOut->FixParameter(1, p);
    fOut->SetParLimits(2, 3., 9.);
    fOut->SetParLimits(3, 11., 17.);
    //fOut->FixParameter(2, 6.348);
    //fOut->FixParameter(3, 14.418);
    fOut->FixParameter(4, lambdaFlat);

    fOut->SetRange(kLo, kHi);                               // range del fit (ritagliato)
    TFitResultPtr r = h->Fit(fOut, "MRNSQ", "", kLo, kHi);
    fOut->SetRange(0., kmaxHist);                           // ripristina il range per disegno/Eval

    FitRes res;
    if (r.Get() == nullptr || r->IsEmpty()) {              // nessun dato nel range -> niente crash
        std::cerr << "ERRORE: fit non eseguito (nessun dato nel range) per " << tag << std::endl;
        res.status = -1;
        res.chi2 = NAN; res.ndf = 0.; res.rp = NAN; res.rr = NAN;
        return res;
    }
    res.status = r->Status();
    res.chi2  = fOut->GetChisquare();
    res.ndf   = fOut->GetNDF();
    res.norm  = fOut->GetParameter(0);
    res.slope = fOut->GetParameter(5);
    res.rp    = fOut->GetParameter(2);  res.drp = fOut->GetParError(2);
    res.rr    = fOut->GetParameter(3);  res.drr = fOut->GetParError(3);
    return res;
}

// ---------------------------------------------------------------------------
void CF_pipi_SingleFitSyst()
{
    // ===================== valori nominali =====================
    const double purityDCA_nom = 0.84*0.93;   // purity x fracDCA
    //const double fracRes_nom   = 0.1197;      // fracResCut
    const double fracRes_nom   = 0.03047;      // fracResCut 50 fm
    //const double p_nom         = 0.40; // 5 fm
    const double p_nom = 0.3634; // 5 fm

    // ===================== 1) frazioni: range di variazione (DA ADATTARE) =====================
    const double relVarPD = 0.10;                       // +-10% sul prodotto purity x fracDCA
    //const double fResLow = 0.1187,  fResHigh = 0.12055; // estremi di fracResCut cut 5 fm
    //const double pLow    = 0.386,   pHigh    = 0.4148;  // estremi di p_val cut 5 fm
    const double fResLow = 0.03033,  fResHigh = 0.03058; // estremi di fracResCut cut 50 fm
    const double pLow    = 0.3502,   pHigh    = 0.377;  // estremi di p_val cut 50 fm


    // ===================== range di fit: IMPOSTALI A MANO (valori in MeV/c) =====================
    // Stessi valori per SC e MC.
    const double kMinNom = 0.;                          // minimo del fit nominale (di riferimento)
    const double kMaxNom = -1.;                         // massimo del fit nominale (-1 = massimo dell'istogramma)
    const double kMinVals[1] = {0.};              // SEGNAPOSTO: i 2 valori di kmin della griglia
    const double kMaxVals[2] = {40.};            // SEGNAPOSTO: i 2 valori di kmax della griglia

    // ===================== input =====================
    TFile* fWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC_strongInt3.root","read");
    TFile* fWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F* wfSC = (TH2F*)fWF_SC->Get("hWFpipi");
    TH2F* wfMC = (TH2F*)fWF_MC->Get("hWFpipi");
    TFile* fData = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");
    TH1F* hSC = PrepareData(fData, "Table 1", "hData_SC");
    TH1F* hMC = PrepareData(fData, "Table 2", "hData_MC");
    const double kmaxSC = hSC->GetXaxis()->GetXmax();
    const double kmaxMC = hMC->GetXaxis()->GetXmax();
    auto kMaxOf = [](const Config& c, double kmaxHist) { return c.kFitMax > 0. ? c.kFitMax : kmaxHist; };

    // ---- range degli istogrammi; i range di fit fuori dall'istogramma vengono ritagliati al range dei dati ----
    printf("Range istogramma SC: [%.3f, %.3f] MeV/c, %d bin, larghezza %.3f\n",
           hSC->GetXaxis()->GetXmin(), kmaxSC, hSC->GetNbinsX(), hSC->GetXaxis()->GetBinWidth(1));
    printf("Range istogramma MC: [%.3f, %.3f] MeV/c, %d bin, larghezza %.3f\n",
           hMC->GetXaxis()->GetXmin(), kmaxMC, hMC->GetNbinsX(), hMC->GetXaxis()->GetBinWidth(1));
    {
        const double allKmin[1] = { kMinNom};
        const double allKmax[3] = { kMaxNom, kMaxVals[0], kMaxVals[1] };   // kMaxNom = -1 -> massimo istogramma
        for (int ch = 0; ch < 2; ++ch) {
            TH1F* hh = (ch == 0) ? hSC : hMC;
            const char* nm = (ch == 0) ? "SC" : "MC";
            double hmin = hh->GetXaxis()->GetXmin(), hmax = hh->GetXaxis()->GetXmax();
            for (int i = 0; i < 3; ++i) {
                if (allKmin[i] >= hmax)
                    printf("NOTA [%s]: kmin = %.5f e' oltre il massimo dell'istogramma (%.5f): le configurazioni con questo kmin NON vengono fittate\n",
                           nm, allKmin[i], hmax);
                else if (allKmin[i] < hmin)
                    printf("NOTA [%s]: kmin = %.5f sotto il minimo dell'istogramma: il fit parte da %.3f\n", nm, allKmin[i], hmin);
                if (allKmax[i] > hmax)
                    printf("NOTA [%s]: kmax = %.3f oltre il massimo dell'istogramma: il fit arriva fino a %.3f (come il nominale)\n",
                           nm, allKmax[i], hmax);
            }
        }
    }

    TFile* out = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/systStudyOutput/CF_pipi_SingleFitStrongInt3.root","RECREATE");

    // ===================== lista delle configurazioni =====================
    std::vector<Config> cfgs;
    auto add = [&](const TString& n, int grp, double pd, double fr, double p) -> Config& {
        Config c; c.name = n; c.group = grp; c.purityDCA = pd; c.fracRes = fr; c.p = p;
        // lambda "genuina" = purity*fracDCA*(1-fracRes)^2 ; lambdaFlat = 1 - lambda genuina
        c.lambdaFlat = 1. - pd*(1.-fr)*(1.-fr);
        c.kFitMin = kMinNom;  c.kFitMax = kMaxNom;       // range nominale
        cfgs.push_back(c);
        return cfgs.back();
    };

    add("nominal", 0, purityDCA_nom, fracRes_nom, p_nom);   // indice 0 = nominale

    // --- griglia completa: 3 x 2 x 2 x 2 x 2 x 2 = 96 configurazioni ---
    const double pdVals[3] = { purityDCA_nom, purityDCA_nom*(1.-relVarPD) , purityDCA_nom*(1.+relVarPD) };
    const double frVals[3] = { fracRes_nom,fResLow, fResHigh }; // 2 estremi + nominale
    const double pVals[3]  = { p_nom, pLow, pHigh };
    for (int ipd = 0; ipd < 1; ++ipd)                  // purity x fracDCA: -10%, nominale, +10%
      for (int ifr = 0; ifr < 1; ++ifr)                // fracResCut: estremo basso / alto
        for (int ip = 0; ip < 1; ++ip)                 // p_val: estremo basso / alto
          for (int ilin = 0; ilin < 1; ++ilin)         // baseline: 0 = costante, 1 = a + b*k
            for (int ikmin = 0; ikmin < 1; ++ikmin)    // kmin del fit
              for (int ikmax = 0; ikmax < 1; ++ikmax) {// kmax del fit
                  Config& c = add(Form("pd%d_fr%d_p%d_lin%d_kmin%d_kmax%d", ipd, ifr, ip, ilin, ikmin, ikmax),
                                  1, pdVals[ipd], frVals[ifr], pVals[ip]);
                  c.linBase = (ilin == 1);
                  c.kFitMin = kMinVals[ikmin];
                  c.kFitMax = kMaxVals[ikmax];
              }
    printf("Configurazioni: %zu varianti + 1 nominale\n", cfgs.size()-1);

    // ===================== loop sui fit =====================
    std::vector<TF1*> fitsSC, fitsMC;
    for (auto& c : cfgs) {
        TF1 *fs = nullptr, *fm = nullptr;
        c.sc = FitOne(hSC, wfSC, c.lambdaFlat, c.p, true, c.linBase,
                      c.kFitMin, kMaxOf(c, kmaxSC), "SC_" + c.name, fs);
        c.mc = FitOne(hMC, wfMC, c.lambdaFlat, c.p, true, c.linBase,
                      c.kFitMin, kMaxOf(c, kmaxMC), "MC_" + c.name, fm);
        fitsSC.push_back(fs);
        fitsMC.push_back(fm);

        // controllo vincoli: le frazioni sommano a 1
        double sumPairs  = c.p*c.p + 2.*c.p*(1.-c.p) + (1.-c.p)*(1.-c.p);
        double sumLambda = (1.-c.lambdaFlat) + c.lambdaFlat;
        if (fabs(sumPairs-1.) > 1e-12 || fabs(sumLambda-1.) > 1e-12)
            std::cerr << "ATTENZIONE: vincolo sulle frazioni violato in " << c.name << std::endl;
    }

        // ===================== stampa del primo fit (nominale) =====================
    {
        const Config& c0 = cfgs[0];
        printf("\n===== Risultati del primo fit (%s) =====\n", c0.name.Data());
        printf("lambdaFlat = %.4f   p = %.4f   range fit: [%.1f, %.1f] MeV/c\n",
               c0.lambdaFlat, c0.p, c0.kFitMin, kMaxOf(c0, kmaxSC));
        auto pr = [](const char* ch, const FitRes& f) {
            printf("[%s] Rp = %.5f +- %.5f (stat) fm | Rr = %.5f +- %.5f (stat) fm | "
                   "norm = %.4f | chi2 = %.2f | ndf = %.0f | chi2/ndf = %.3f | status = %d\n",
                   ch, f.rp, f.drp, f.rr, f.drr, f.norm, f.chi2, f.ndf, f.chi2/f.ndf, f.status);
        };
        pr("SC", c0.sc);
        pr("MC", c0.mc);
        printf("[TOT] chi2 = %.2f | ndf = %.0f | chi2/ndf = %.3f\n",
               c0.chi2Tot(), c0.ndfTot(), c0.chi2Tot()/c0.ndfTot());
    }
    // ===================== tabella =====================
    printf("\n%-16s %3s %7s %6s %3s %5s %6s | %7s %7s %9s | %7s %7s %9s | %8s %5s %9s\n",
           "config","grp","lamFlat","p","lin","kmin","kmax","rp_SC","rr_SC","chi2/ndfS","rp_MC","rr_MC","chi2/ndfM",
           "chi2_tot","ndf","chi2/ndf");
    for (auto& c : cfgs)
        printf("%-16s %3d %7.4f %6.3f %3d %5.0f %6.0f | %7.3f %7.3f %9.3f | %7.3f %7.3f %9.3f | %8.2f %5.0f %9.3f\n",
               c.name.Data(), c.group, c.lambdaFlat, c.p, (int)c.linBase, c.kFitMin, std::min(kMaxOf(c, kmaxSC), kmaxSC),
               c.sc.rp, c.sc.rr, c.sc.chi2/c.sc.ndf,
               c.mc.rp, c.mc.rr, c.mc.chi2/c.mc.ndf,
               c.chi2Tot(), c.ndfTot(), c.chi2Tot()/c.ndfTot());
    printf("(NB: variando il range di fit cambia l'NDF, quindi il chi2 grezzo non e' confrontabile: usa chi2/ndf)\n");

    // ===================== sistematica: inviluppo di TUTTE le varianti =====================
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

    printf("\n===== Variazione sistematica (inviluppo di tutte le varianti) =====\n");
    report("Rp  SC",  [](const Config& c){ return c.sc.rp; });
    report("Rr  SC",  [](const Config& c){ return c.sc.rr; });
    report("Rp  MC",  [](const Config& c){ return c.mc.rp; });
    report("Rr  MC",  [](const Config& c){ return c.mc.rr; });
    report("chi2/ndf SC",  [](const Config& c){ return c.sc.chi2/c.sc.ndf; });
    report("chi2/ndf MC",  [](const Config& c){ return c.mc.chi2/c.mc.ndf; });
    report("chi2/ndf TOT", [](const Config& c){ return c.chi2Tot()/c.ndfTot(); });
    printf("NDF totale nominale (SC+MC) = %.0f ; chi2tot/NDF nominale = %.3f\n",
           cfgs[0].ndfTot(), cfgs[0].chi2Tot()/cfgs[0].ndfTot());

    // ===================== banda delle funzioni di fit =====================
    auto drawBand = [&](TH1F* h, std::vector<TF1*>& fits, const char* cname, const char* title, int col, bool doFill) {
        const int N = 200;
        double kmax = h->GetXaxis()->GetXmax();
        std::vector<double> xs(N), lo(N), hi(N);
        for (int i = 0; i < N; ++i) {
            double k = kmax*(i+0.5)/N;
            xs[i] = k;
            // inviluppo REALE di tutti i fit (nominale incluso): lo e hi non sono simmetrici rispetto al nominale
            double v0 = fits[0]->Eval(k);
            const bool ok0 = std::isfinite(v0);
            lo[i] = ok0 ? v0 : 1e9;
            hi[i] = ok0 ? v0 : -1e9;
            for (size_t j = 1; j < fits.size(); ++j) {      // tutte le varianti
                if (!fits[j]) continue;                     // fit saltato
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
        for (size_t j = 0; j < 1; ++j)                      // solo il nominale (le varianti sono 96)
            printf("   %-16s Eval(k=kmax/10)=%.4f  par: rp=%.3f rr=%.3f norm=%.3f slope=%.2e\n",
                   fits[j]->GetName(), fits[j]->Eval(kmax/10.),
                   fits[j]->GetParameter(2), fits[j]->GetParameter(3), fits[j]->GetParameter(0),
                   fits[j]->GetParameter(5));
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
        TH1F* fr2 = (TH1F*)gPad->DrawFrame(0., -4., kmax, 4., ";k* (MeV/c);n#sigma");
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
                if (!fits[j]) continue;                     // fit saltato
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
            nv.push_back(std::min(std::max(nsig, -4.), 4.));   // clamp al frame
            maxAbsPull = std::max(maxAbsPull, fabs(nsig));
        }
        // punti del pull collegati da una linea solida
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
    drawBand(hMC, fitsMC, "cBand_MC", "CF #pi^{-}#pi^{+} #oplus #pi^{+}#pi^{-}: banda sistematica; k* (MeV/c); C(k*)", kOrange, fillMC);

    out->Close();
    std::cout << "Done." << std::endl;
}