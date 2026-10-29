// Genera le TF1 di P(r) = 4 pi r^2 S3D(r) (Edgeworth) per ogni terna (R_E, kappa3, kappa4),
// le fitta con la somma di 3 gaussiane e salva nel file .root: P(r), curva di fit, residui e raggi ottenuti.
// Uso:  root -l -b -q EdgeworthSource.C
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

TH2F* hWF_MC = nullptr;
TH2F* hWF_SC = nullptr;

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

// r = r [fm], k3 = kappa3, k4 = kappa4, RE = R_E [fm]
double EdgeworthFunc(double r, double k3, double k4, double RE)
{
    const double y  = r / (2.0 * RE);
    const double y2 = y * y;
    const double D  = DawsonD(y);          // exp(-y^2) * Int_0^y exp(t^2) dt

    const double norm = 1.0 / (TMath::Power(4.0 * TMath::Pi() * RE * RE, 1.5) * (1.0 + k4 / 8.0));
    const double term4 = TMath::Exp(-y2) * (1.0 + k4 / 6.0 * (y2 * y2 - 2.0 * y2));
    const double term3 = k3 * TMath::Sqrt(2.0) / (3.0 * TMath::Sqrt(TMath::Pi()))
                         * (1.0 - y2 + (2.0 * y * y2 - 3.0 * y) * D);
    return 4.0 * TMath::Pi() * r * r * norm * (term4 + term3);   // P(r) = 4 pi r^2 * S3D(r)
}

double GetCorrFunc(double k, double k3, double k4, double RE, TH2F* hWaveFun)
{
    double source_int=0.;
    double sum = 0.;
    int ik = hWaveFun->GetYaxis()->FindBin(k);
    for(int ir=1; ir<=hWaveFun->GetNbinsX(); ++ir)
    {
        double r  = hWaveFun->GetXaxis()->GetBinCenter(ir);
        double dr = hWaveFun->GetXaxis()->GetBinWidth(ir);
        double WF_val = hWaveFun->GetBinContent(ir,ik); // data are in GeV, WF in MeV
        double S = EdgeworthFunc(r,k3,k4,RE); // Use EdgeworthFunc instead of GaussSource
        sum += WF_val*S*dr;
        source_int += S*dr;
    }
    if(source_int>1 + 1e-4){
        std::cerr << "Warning: source integral is greater than 1: " << source_int << std::endl;
        sum /= source_int;
    }
    return sum;
}



void FitWithEdgeWort()
{
    // ---- DA MODIFICARE: i tuoi valori ----

    double f_hadTot=0.3523; //FPrim in formula = hadronization / all
    double f_LLTot=0.1197; //Long lived total: cut at 5 fm = 0.1197, cut at 50 fm = 0,03047
    double f_SlTot=0.52796; // 1 - f_hadTot - f_LLTot fraction of short lived total
 
    double purityPair = 0.93; // purity of the pair, from the purity of the single particle: purityPair = puritySingle^2
    double primaryDcaFrac = 0.84; // pair fraction of primary from DCA
    double lambdaGen = purityPair * primaryDcaFrac;
    const double p_frac = 0.3634;   // from TF fhad/(fhad+fsl)

    //std::vector<double> k3 = {0.14, 0.13, 0.12, 0.12, 0.1, 0.094};
    //std::vector<double> k4 = {0.29, 0.33, 0.37, 0.38, 0.43, 0.46};
    std::vector<double> k3 = {0.28, 0.26, 0.12, 0.12, 0.1, 0.094};
    std::vector<double> k4 = {0.58, 0.66, 0.37, 0.38, 0.43, 0.46};
    std::vector<double> RE = {10.5, 9.943, 9.455, 9.021, 8.56, 8.077};  
    std::vector<double> kT = {0.25, 0.35, 0.45, 0.55, 0.65, 0.75};      
    
    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputFileWF_MC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_MC.root","read");
    TH2F *h_WF_mc = (TH2F*)InputFileWF_MC -> Get("hWFpipi"); 
    hWF_MC = h_WF_mc; 

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");
    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FitWithEdgeWort2.root","recreate");
    outputFile->cd();
    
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

        double k3_val = k3[i];
        double k4_val = k4[i];
        double Re_val = RE[i];

        TF1* fit_pipi_SC = new TF1(
            Form("fit_pipi_SC_%d", i+1),
            [k3_val, k4_val, Re_val](double *x, double *par) 
            {
                double k = x[0];
                double lGen = par[0];
                double baseline =par[1]; // baseline parameter

                double CF = GetCorrFunc(k, k3_val, k4_val, Re_val, hWF_SC);
                return baseline*(lGen*CF + (1.0 - lGen));
            },
            kMin, kMax, 2
        );

        TF1* fit_pipi_MC = new TF1(
            Form("fit_pip_MC_%d", i+1),
            [k3_val, k4_val, Re_val](double *x, double *par) 
            {
                double k = x[0];
                double lGen = par[0];
                double baseline =par[1]; // baseline parameter
                double CF = GetCorrFunc(k, k3_val, k4_val, Re_val, hWF_MC);
                return baseline * ( lGen*CF + (1.0 - lGen));
            },
            kMin, kMax, 2
        );

        struct GlobalChi2{
            TGraphErrors* g_SC;
            TGraphErrors* g_MC;
            TF1* fit_SC;
            TF1* fit_MC;

            GlobalChi2(TGraphErrors* g_SC_, TGraphErrors* g_MC_, TF1* fit_SC_, TF1* fit_MC_)
                : g_SC(g_SC_), g_MC(g_MC_), fit_SC(fit_SC_), fit_MC(fit_MC_) {}

            double operator()(const double *par) const {
                double chi2 = 0.0;

                double parsMC[2] = {par[0], par[1]}; // lGen, baseline for MC
                double parsSC[2] = {par[0], par[2]}; // lGen, baseline for SC

                for(int ib=0; ib<g_MC->GetN(); ++ib) {
                    double x, y;
                    g_MC->GetPoint(ib, x, y);
                    double err = g_MC->GetErrorY(ib);
                    if(err <= 0) continue;
                    double model = fit_MC->EvalPar(&x, parsMC);
                    chi2 += pow((y - model) / err, 2);
                }

                for(int ib=0; ib<g_SC->GetN(); ++ib) {
                    double x, y;
                    g_SC->GetPoint(ib, x, y);
                    double err = g_SC->GetErrorY(ib);
                    if(err <= 0) continue;
                    double model = fit_SC->EvalPar(&x, parsSC);
                    chi2 += pow((y - model) / err, 2);
                }

                return chi2;
            }
        };

        GlobalChi2 combinedChi2(gData_SC, gData_MC, fit_pipi_SC, fit_pipi_MC);

        ROOT::Math::Functor fcn(combinedChi2, 3); // 3 parameters: lGen, baseline_SC, and baseline_MC
        auto minimizer = ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
        minimizer->SetFunction(fcn);
        minimizer->SetVariable(0, "lGen", 0.7, 0.001);
        //minimizer->FixVariable(0); // Fix lGen to 0.7 for now, can be freed if needed
        minimizer->SetVariable(1, "baseline_SC", 1.0, 0.001);
        minimizer->SetVariable(2, "baseline_MC", 1.0, 0.001);
        minimizer->SetVariableLimits(0, 0.1, 0.9); // Fix baseline to 1.0 for now, can be freed if needed
        minimizer->SetVariableLimits(1, 0.95, 1.05);
        minimizer->SetVariableLimits(2, 0.95, 1.05);
        minimizer->Minimize();

        // **** checks ******
        double okminim = minimizer->Minimize();
        std::cout << "Minimization status: " << okminim << ", status code: " << minimizer->Status() << std::endl;
        const double* results = minimizer->X();

        const double* errors = minimizer->Errors();
        for (int i = 0; i < 3; ++i) std::cout << minimizer->VariableName(i) << " = " << results[i] << " +/- " << errors[i] << std::endl;

        std::cout << "Combined Fit results for kT bin " << i + 1 << ": " << std::endl;
        std::cout << "lGen = " << results[0] << " +/- " << errors[0] << std::endl;
        std::cout << "baseline_SC = " << results[1] << " +/- " << errors[1] << std::endl;
        std::cout << "baseline_MC = " << results[2] << " +/- " << errors[2] << std::endl;
        std::cout << "Chi2 = " << minimizer->MinValue() << std::endl;
        std::cout << "NDF = " << gData_SC->GetN() + gData_MC->GetN() - 3 << std::endl; // 3 free parameters

        fit_pipi_MC->SetParameters(results[0], results[2]);
        fit_pipi_SC->SetParameters(results[0], results[1]);

        TCanvas *cSource = new TCanvas(Form("cSource_%d", i + 1), Form("Edgeworth Source kT bin %d", i + 1), 800, 600);
        cSource->cd();
        TF1* fPplot = new TF1(Form("fPplot_%d", i + 1), [k3_val, k4_val, Re_val](double *x, double *) {
            return EdgeworthFunc(x[0], k3_val, k4_val, Re_val);
        }, 0, 100, 0);
        fPplot->Draw("L");
        cSource->Write(Form("EdgeworthSource_kT_bin_%d", i + 1));

        TCanvas *cFit = new TCanvas(Form("cFit_%d", i + 1), Form("Combined Fit kT bin %d", i + 1), 800, 600);
        cFit->Divide(2, 1);
        cFit->cd(1);
        gData_SC->Draw("AP");
        fit_pipi_SC->Draw("same");
        cFit->cd(2);
        gData_MC->Draw("AP");
        fit_pipi_MC->Draw("same");
        cFit->Write(Form("CombinedFit_kT_bin_%d.root", i + 1));
    }
    outputFile->Close();
}

    
