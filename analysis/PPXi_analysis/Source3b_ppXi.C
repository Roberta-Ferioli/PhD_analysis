
#include "TF1.h"
#include "TF2.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TMath.h"
#include "TSystem.h"
#include "TString.h"
#include "TFile.h"
//#include "Math/SpecFuncMathMore.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include "gsl/gsl_sf_hyperg.h"
#include "gsl/gsl_sf_gamma.h"
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"

double S_ppXi(double *x, double *par) {

    double rho=x[0];
    double phi=x[1];

    double s = par[0]; //=r0 pp
    double rpXi = par[1]; //=r0 from pXi
    double s3 =std::sqrt(4*std::pow(rpXi,2)-std::pow(s,2));
    //cout << "s3 = " << s3 << std::endl;
    double m=par[2]; //=mp
    double m3 =par[3]; //=mXi
    double M=par[4]; //=mp/2

    double c_2phi=std::cos(2*phi);
    double c2_phi=std::cos(phi)*std::cos(phi);
    double s2_phi=std::sin(phi)*std::sin(phi);

    double expoNum= -(M*std::pow(rho,2) *(m*std::pow(s,2) + m3*(std::pow(s,2)+std::pow(s3,2)) + (m3*std::pow(s3,2) - m*std::pow(s,2))*c_2phi));
    double expoDen=2*m*m3*std::pow(s,2)*(std::pow(s,2)+2*std::pow(s3,2));
    double expo=expoNum/expoDen;

    double preFactorNum=2*std::pow(M,3)*std::pow(rho,5)*c2_phi*s2_phi;
    double preFactorDen=TMath::Pi() * std::pow(std::pow(m,2) * m3 * std::pow(s,2) * (std::pow(s,2) + 2*std::pow(s3,2)),1.5);
    double preFactor=preFactorNum/preFactorDen;

    return preFactor * std::exp(expo) ;
}


double Integrate_S_ppXi(double *x,double *par)
{
    double rho=x[0];
    double phi=x[1];

    double s = par[0]; //=r0 pp
    double rpXi = par[1]; //=r0 from pXi
    double s3 =std::sqrt(4*std::pow(rpXi,2)-std::pow(s,2));
    std::cout << "s3 = " << s3 << std::endl;
    double m=par[2]; //=mp
    double m3 =par[3]; //=mXi
    double M=par[4]; //=mp/2

    double prefactor=(std::pow(M,3)*std::pow(rho,5)/(8*std::pow(m*s,3))) * std::pow((2*m + m3)/(m3*std::pow(s,2) + 2*m3*std::pow(s3,2)), 1.5);

    double expoNum = -M*std::pow(rho,2) * ((m+m3)*std::pow(s,2) + m3*std::pow(s3,2));
    double expoDen = 2*m*m3*std::pow(s,2)*(std::pow(s,2)+2*std::pow(s3,2));
    double expo = expoNum/expoDen;

    double a = m*M*std::pow(s,2)* std::pow(rho,2);
    double b = M*m3*std::pow(s3*rho,2);
    double c = 2*m*m3*std::pow(s,4) + 4*m*m3*std::pow(s*s3,2);

    double hyp = gsl_sf_hyperg_0F1(2.,(std::pow(a-b,2)) / (4*std::pow(c,2)));
    // 0F1[2, (1/256)*(a-b)^2*rho^4]
    double gamma   = gsl_sf_gamma(2.);

    return prefactor * std::exp(expo) * hyp/gamma;
}

void writeGridToFile(TF1 *f1,
                           double xmin = 0.0, double xmax = 100.0,
                           double step = 0.01,
                           const std::string &filename = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/PPXI/PPXiSource.dat")
{
    std::ofstream outFile(filename);
    if (!outFile.is_open()) {
        std::cerr << "Error: could not open " << filename << " for writing." << std::endl;
        return;
    }

    outFile << "# #rho\tSource_ppXi\n";

    for (double x = xmin; x <= xmax + 1e-9; x += step) {
        outFile << x << "\t"
                << f1->Eval(x) << "\t"
                << x << "\n";
    }

    outFile.close();
    std::cout << "Data written to " << filename << std::endl;
}


void Source3b_ppXi()
{
    gSystem->Load("libMathMore.so");
    gStyle->SetOptStat(0);

    double r0_pp = 1.25; // fm
    double r0_pXi = 0.98; // fm
    double mp = 938.272; // MeV/c^2
    double mXi = 1321.7; // MeV/c^2
    double M = mp/2.; // MeV/c^2

    TFile *fout = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/PPXi/3b_Source_ppXi.root", "RECREATE");
    double rho_min = 0.0 , rho_max = 100.;

    TF2 *Source_ppXi = new TF2("Source_ppXi", S_ppXi, rho_min, rho_max, 0.0, TMath::Pi()/2., 5);
    Source_ppXi->SetParameters(r0_pp, r0_pXi, mp, mXi, M);
    Source_ppXi->GetXaxis()->SetTitle("#rho (fm)");
    Source_ppXi->GetYaxis()->SetTitle("#phi (rad)");

    TCanvas *cSource_ppXi = new TCanvas("cSource_ppXi", "cSource_ppXi", 800, 600);
    cSource_ppXi->cd();
    Source_ppXi->Draw("colz");

    TF1 *Source_prr_integrated = new TF1("Source_ppXi_integrated", Integrate_S_ppXi, rho_min, rho_max, 5);
    Source_prr_integrated->SetParameters(r0_pp, r0_pXi, mp, mXi, M);
    Source_prr_integrated->SetParNames("r0_pp", "r0_pXi", "mp", "mXi", "M");
    SetTF1info(Source_prr_integrated, 2, 20, 1.0, "Source ppXi integrated", "#rho (fm)", "S(#rho)", 1, 500);
    double integral_Source_ppXi = Source_prr_integrated->Integral(rho_min, rho_max);
    std::cout << "Integral of Source ppXi: " << integral_Source_ppXi << std::endl;

    writeGridToFile(Source_prr_integrated, 0.0, 100.0, 0.01, "/home/feriorob/PhD_analysis/analysis/analysis_output_files/PPXi/grid_3B_source_ppXi.dat");

    fout->cd();
    Source_prr_integrated->Write();
    cSource_ppXi->Write();
    fout->Close();
}
