//R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"
//#include "/home/feriorob/PhD_analysis/analysis/utils_physics.cpp"

#include <iostream>
#include <complex> 
#include "TString.h"
#include "TSystem.h"
#include <fstream>
#include <string>
#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TF1.h>
#include <TGraph.h>
#include <TChain.h>
#include <TCutG.h>
#include <TPad.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <sstream>
#include <TMinuit.h>
#include <TCanvas.h>
#include "TRandom.h"
#include "TGraphErrors.h"

TH2F* hWF_SC = nullptr;
TH2F* hWF_MC = nullptr;


double GaussSource(double r, double r0)
{
    return 4.*TMath::Pi()*r*r*
           pow(4.*TMath::Pi()*r0*r0,-1.5)*
           exp(-(r*r)/(4.*r0*r0));
}

double GetCorrFunc(double k, double r0, TH2F* hWaveFun)
{
    double source_int=0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for(int ir=1; ir<=hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir,ik); // data are in GeV, WF in MeV
        double S = GaussSource(r,r0);
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if(source_int>1 + 1e-4){
        std::cerr << "Warning: source integral is greater than 1: " << source_int << std::endl;
        sum /= source_int;
    }
    return sum;
}


double CFModel(double kstar, const double *par, TH2F *hWF)
{
    double baseline  = par[0];
    double lambdaGen = par[1];
    double fPrim     = par[2];
    double fReso_sl  = par[3];
    double fReso_ll  = par[4];
    double rp        = par[5];
    double delta_r  = par[6];
    double rr        = rp + delta_r;
    double r_pr      = sqrt((rp*rp + rr*rr)/2.);
 
    double CF_p  = GetCorrFunc(kstar, rp,   hWF);
    double CF_r  = GetCorrFunc(kstar, rr,   hWF);
    double CF_pr = GetCorrFunc(kstar, r_pr, hWF);
 
    return baseline * (1 - lambdaGen*(1-fReso_ll)*(1-fReso_ll)
                       + lambdaGen*( fPrim*fPrim*CF_p
                                   + 2*fPrim*fReso_sl*CF_pr
                                   + fReso_sl*fReso_sl*CF_r));
}

// Chi2 = chi2(SC) + chi2(MC). Only not share par = baseline
// ( parameter global):
//   0 baseline_SC, 1 baseline_MC,
//   2 lambdaGen, 3 fPrim, 4 fReso_sl, 5 fReso_ll, 6 rp, 7 rr  (common  SC e MC)
struct GlobalChi2 {
    GlobalChi2(ROOT::Math::IMultiGenFunction &f1,
               ROOT::Math::IMultiGenFunction &f2)
        : fChi2_1(&f1), fChi2_2(&f2) {}
 
    double operator()(const double *par) const
    {
        double p1[7] = {par[0], par[2], par[3], par[4], par[5], par[6], par[7]};
        double p2[7] = {par[1], par[2], par[3], par[4], par[5], par[6], par[7]};
        return (*fChi2_1)(p1) + (*fChi2_2)(p2);
    }
 
    const ROOT::Math::IMultiGenFunction *fChi2_1;
    const ROOT::Math::IMultiGenFunction *fChi2_2;
};



void CombinedFit_kT()
{
    double f_hadTot=0.3523; //FPrim in formula = hadronization / all
    double f_LLTot=0.1197; //Long lived total: cut at 5 fm = 0.1197, cut at 50 fm = 0,03047
    double f_SlTot=0.52796; // 1 - f_hadTot - f_LLTot fraction of short lived total
 
    double purityPair = 0.93; // purity of the pair, from the purity of the single particle: purityPair = puritySingle^2
    double primaryDcaFrac = 0.84; // pair fraction of primary from DCA
    double lambdaGen = purityPair * primaryDcaFrac;
 
    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root", "read");
    hWF_SC = (TH2F*)InputFileWF_SC->Get("hWFpipi");
 
    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root", "read");
    hWF_MC = (TH2F*)InputFileWF_MC->Get("hWFpipi");
 
    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root", "read");
 
    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/New_CF_pipi_CombinedFit_kT.root", "RECREATE");

    std::ofstream csv("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/New_CF_pipi_CombinedFit_kT_results.csv");
 
    const double kMin = 0.;   // MeV/c, range di fit
    const double kMax = 40.;  // MeV/c
 
 for (int i = 0; i < 6; i++) //6 bin of kT
    {
        TString graphNameSc = Form("Table 1/Graph1D_y%d", i + 1);
        TString graphNameMc = Form("Table 2/Graph1D_y%d", i + 1);
 
        TGraphErrors *gCF_sc_GeV = (TGraphErrors*)InputDataFile->Get(graphNameSc);
        TGraphErrors *gCF_mc_GeV = (TGraphErrors*)InputDataFile->Get(graphNameMc);
        if (!gCF_sc_GeV || !gCF_mc_GeV)
        {
            std::cout << "Error: graph " << graphNameSc << " or " << graphNameMc << " not found" << std::endl;
            continue;
        }
 
        // ---- conversione qinv (GeV/c) -> k* (MeV/c) ----
        auto convert = [](TGraphErrors *gIn, const char *name) {
            const int n = gIn->GetN();
            TGraphErrors *gOut = new TGraphErrors(n);
            gOut->SetName(name);
            gOut->SetTitle(name);
            for (int j = 0; j < n; j++)
            {
                double x, y;
                gIn->GetPoint(j, x, y);
                gOut->SetPoint(j, x * 1000. / 2., y);   // qinv GeV/c -> k* MeV/c
                gOut->SetPointError(j, gIn->GetErrorX(j) * 1000. / 2., gIn->GetErrorY(j));
            }
            return gOut;
        };
        TGraphErrors *gData_SC = convert(gCF_sc_GeV, Form("gData_SC_%d", i+1));
        TGraphErrors *gData_MC = convert(gCF_mc_GeV, Form("gData_MC_%d", i+1));
 
        // ---- parametri fissi, comuni a SC e MC ----
        double primaryDcaFrac = 0.84; // pair fraction of primary from DCA
        double lambdaGen = purityPair * primaryDcaFrac;
 
        // ---- TF1 (usati per i dati del chi2 e per disegnare il risultato) ----
        TF1 *FitFunc_sc = new TF1(
            Form("fit_sc_%d", i),
            [](double *x, double *par) { return CFModel(x[0], par, hWF_SC); },
            kMin, kMax, 7);
 
        TF1 *FitFunc_mc = new TF1(
            Form("fit_mc_%d", i),
            [](double *x, double *par) { return CFModel(x[0], par, hWF_MC); },
            kMin, kMax, 7);
 
        // ---- dati per il fit ----
        ROOT::Fit::DataOptions opt;
        opt.fCoordErrors = false;  // usa solo gli errori in y
        ROOT::Fit::DataRange range;
        range.SetRange(kMin, kMax);
 
        ROOT::Fit::BinData dataSC(opt, range);
        ROOT::Fit::FillData(dataSC, gData_SC);
        ROOT::Fit::BinData dataMC(opt, range);
        ROOT::Fit::FillData(dataMC, gData_MC);
 
        ROOT::Math::WrappedMultiTF1 wfSC(*FitFunc_sc, 1);
        ROOT::Math::WrappedMultiTF1 wfMC(*FitFunc_mc, 1);
 
        ROOT::Fit::Chi2Function chi2SC(dataSC, wfSC);
        ROOT::Fit::Chi2Function chi2MC(dataMC, wfMC);
 
        GlobalChi2 globalChi2(chi2SC, chi2MC);
 
        // ---- configurazione del fitter ----
        const int nPar = 8;
        double par0[nPar] = {
            1.0, 1.0,                                  // baseline_SC, baseline_MC
            lambdaGen, f_hadTot, f_SlTot, f_LLTot,     // lambdaGen, fPrim, fReso_sl, fReso_ll
            6., 12.                                  // rp, rr (fm)
        };
 
        ROOT::Fit::Fitter fitter;
        fitter.Config().SetParamsSettings(nPar, par0);
 
        const char *names[nPar] = {
            "baseline_SC", "baseline_MC",
            "lambdaGen", "fPrim", "fReso_sl", "fReso_ll",
            "rp", "rr"};
        for (int p = 0; p < nPar; p++) fitter.Config().ParSettings(p).SetName(names[p]);
 
        // parametri fissi (comuni)
        for (int p : {2, 3, 4, 5}) fitter.Config().ParSettings(p).Fix();
 
        // parametri liberi: baseline separate, rp e rr comuni
        fitter.Config().ParSettings(0).SetStepSize(0.0001);
        fitter.Config().ParSettings(1).SetStepSize(0.0001);
        fitter.Config().ParSettings(6).SetLimits(1., 10.);
        fitter.Config().ParSettings(6).SetStepSize(0.005);
        fitter.Config().ParSettings(7).SetLimits(0.5, 15.);
        fitter.Config().ParSettings(7).SetStepSize(0.005);
 
        fitter.Config().MinimizerOptions().SetPrintLevel(0);
        fitter.Config().SetMinimizer("Minuit2", "Migrad");
 
        // ---- fit ----
        const int nData = dataSC.Size() + dataMC.Size();
        bool ok = fitter.FitFCN(nPar, globalChi2, nullptr, nData, true);
        if (!ok) std::cout << "Warning: fit of kT bin " << i+1 << " failed" << std::endl;
 
        const ROOT::Fit::FitResult &result = fitter.Result();
        result.Print(std::cout);
        std::cout << "kT bin " << i+1 << ": chi2/ndf = " << result.MinFcnValue()
                  << " / " << result.Ndf() << std::endl;
 
        // ---- scrivi i parametri fittati nei due TF1 per disegnarli/salvarli ----
        const double *pf = result.GetParams();
        const double *pe = result.GetErrors();
 
        // ---- riga nel CSV ----
        double chi2 = result.MinFcnValue();
        int    ndf  = (int)result.Ndf();
        csv << (i + 1) << "," << chi2 << "," << ndf << ","
            << (ndf > 0 ? chi2 / ndf : -1.) << "," << (int)ok;
        for (int p = 0; p < nPar; p++) csv << "," << pf[p] << "," << pe[p];
        csv << "\n";
        csv.flush();
        double pSC[7] = {pf[0], pf[2], pf[3], pf[4], pf[5], pf[6], pf[7]};
        double pMC[7] = {pf[1], pf[2], pf[3], pf[4], pf[5], pf[6], pf[7]};
        FitFunc_sc->SetParameters(pSC);
        FitFunc_mc->SetParameters(pMC);
        FitFunc_sc->SetParError(0, pe[0]);  FitFunc_sc->SetParError(5, pe[6]); FitFunc_sc->SetParError(6, pe[7]);
        FitFunc_mc->SetParError(0, pe[1]);  FitFunc_mc->SetParError(5, pe[6]); FitFunc_mc->SetParError(6, pe[7]);
        FitFunc_sc->SetLineColor(kRed);
        FitFunc_mc->SetLineColor(kOrange);
 
        // ---- canvas ----
        TCanvas *c = new TCanvas(Form("c_kT%d", i+1), Form("Combined fit kT bin %d", i+1), 1400, 600);
        c->Divide(2, 1);
 
        // pad 1: same charge
        c->cd(1);
        gData_SC->SetTitle(Form("Same charge, kT bin %d;k* (MeV/c);C(k*)", i+1));
        gData_SC->GetXaxis()->SetLimits(kMin, kMax);
        gData_SC->Draw("AP");
        FitFunc_sc->Draw("same");
 
        TLegend *legSC = new TLegend(0.50, 0.15, 0.89, 0.40);
        legSC->AddEntry(gData_SC, "Data (SC)", "p");
        legSC->AddEntry(FitFunc_sc, "Combined fit", "l");
        legSC->AddEntry((TObject*)nullptr, Form("baseline = %.4f #pm %.4f", pf[0], pe[0]), "");
        legSC->AddEntry((TObject*)nullptr, Form("r_{p} = %.3f #pm %.3f fm", pf[6], pe[6]), "");
        legSC->AddEntry((TObject*)nullptr, Form("r_{r} = %.3f #pm %.3f fm", pf[7], pe[7]), "");
        legSC->Draw();
 
        // pad 2: opposite charge
        c->cd(2);
        gData_MC->SetTitle(Form("Opposite charge, kT bin %d;k* (MeV/c);C(k*)", i+1));
        gData_MC->GetXaxis()->SetLimits(kMin, kMax);
        gData_MC->Draw("AP");
        FitFunc_mc->Draw("same");
 
        TLegend *legMC = new TLegend(0.50, 0.15, 0.89, 0.40);
        legMC->AddEntry(gData_MC, "Data (MC)", "p");
        legMC->AddEntry(FitFunc_mc, "Combined fit", "l");
        legMC->AddEntry((TObject*)nullptr, Form("baseline = %.4f #pm %.4f", pf[1], pe[1]), "");
        legMC->AddEntry((TObject*)nullptr, Form("r_{p} = %.3f #pm %.3f fm", pf[6], pe[6]), "");
        legMC->AddEntry((TObject*)nullptr, Form("r_{r} = %.3f #pm %.3f fm", pf[7], pe[7]), "");
        legMC->AddEntry((TObject*)nullptr, Form("#chi^{2}/ndf (global) = %.1f/%d", result.MinFcnValue(), (int)result.Ndf()), "");
        legMC->Draw();
 
        // ---- salvataggio ----
        outputFile->cd();
        gData_SC->Write();
        gData_MC->Write();
        FitFunc_sc->Write();
        FitFunc_mc->Write();
        c->Write();
    }
 
    csv.close();
    outputFile->Close();
}
 


