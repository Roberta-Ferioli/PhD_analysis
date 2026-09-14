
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
// -----------------------------------------------------------------------
// S(rho, phi; R_r, R_p, norm)
// xx[0]=rho, xx[1]=phi, par[0]=R_r, par[1]=R_p, par[2]=norm   (per la TF2)
// -----------------------------------------------------------------------
double Sppp_rrr_func(double *xx, double *par)
{
    double rho  = xx[0];
    double R   = par[0];
    double norm = par[1];

    double prefactor = std::pow(rho, 5) / (64.*std::pow(R, 6) * std::pow(TMath::Pi(), 3));


    double expo = -(rho * rho / (4.0 *R * R));

    return norm * prefactor * std::exp(expo);
}

double Sprr_func(double *xx, double *par)
{
    double rho  = xx[0];
    double phi  = xx[1];
    double Rr   = par[0];
    double Rp   = par[1];
    double norm = par[2];

    double prefactor = std::pow(rho, 5) *
                        (3.0 * std::sqrt(3.0) / (64.0 * TMath::Pi()*TMath::Pi()*TMath::Pi())) /
                        (std::pow(Rr, 3) * std::pow(2.0 * Rp * Rp + Rr * Rr, 1.5));

    double c2 = std::cos(phi) * std::cos(phi);
    double s2 = std::sin(phi) * std::sin(phi);

    double expo = -(rho * rho / 4.0) *
                  (c2 / (Rr * Rr) + 3.0 * s2 / (2.0 * Rp * Rp + Rr * Rr));

    return norm * prefactor * std::exp(expo);
}

double Sppr_func(double *xx, double *par)
{
    double rho  = xx[0];
    double phi  = xx[1];
    double Rr   = par[0];
    double Rp   = par[1];
    double norm = par[2];

    double prefactor = std::pow(rho, 5) *
                        (3.0 * std::sqrt(3.0) / (64.0 * TMath::Pi()*TMath::Pi()*TMath::Pi())) /
                        (std::pow(Rp, 3) * std::pow(2.0 * Rr * Rr + Rp * Rp, 1.5));

    double c2 = std::cos(phi) * std::cos(phi);
    double s2 = std::sin(phi) * std::sin(phi);

    double expo = -(rho * rho / 4.0) *
                  (c2 / (Rp * Rp) + 3.0 * s2 / (2.0 * Rr * Rr + Rp * Rp));

    return norm * prefactor * std::exp(expo);
}

double I_func_prr(double *xx, double *par) //function integrated
{
    double rho  = xx[0];
    double Rr   = par[0];
    double Rp   = par[1];
    double norm = par[2];

    double prefactor = 3.0 * std::sqrt(3.0) * std::pow(rho, 5) /(64.*std::pow(TMath::Pi(), 3) * std::pow(Rr, 3) * std::pow(2.0 * Rp * Rp + Rr * Rr, 1.5));
    double factor_fromIntegral = TMath::Pi() / 16.0; 
    double a = 1./(Rr*Rr);
    double b = 3./(2.*Rp*Rp + Rr*Rr);
    double expo = -(rho * rho / 8.0) * (a+b);

    double hyp = gsl_sf_hyperg_0F1(2.,(1./256.)*std::pow((a-b),2)*std::pow(rho,4)); // 0F1[2, (1/256)*(a-b)^2*rho^4]
    double gamma   = gsl_sf_gamma(2.);
    //std::cout << "hyp = " << hyp << std::endl;
    //std::cout << "gamma = " << gamma << std::endl;

    return norm * prefactor * factor_fromIntegral * std::exp(expo) * hyp/gamma;
}

double I_func_ppr(double *xx, double *par) //function integrated
{
    double rho  = xx[0];
    double Rr   = par[0];
    double Rp   = par[1];
    double norm = par[2];

    double prefactor = 3.0 * std::sqrt(3.0) * std::pow(rho, 5) /(64.*std::pow(TMath::Pi(), 3) * std::pow(Rp, 3) * std::pow(2.0 * Rr * Rr + Rp * Rp, 1.5));
    double factor_fromIntegral = TMath::Pi() / 16.0;
    double a = 1./(Rp*Rp);
    double b = 3./(2.*Rr*Rr + Rp*Rp);
    double expo = -(rho * rho / 8.0) * (a+b);

    double hyp = gsl_sf_hyperg_0F1(2.,(1./256.)*std::pow((a-b),2)*std::pow(rho,4)); // 0F1[2, (1/256)*(a-b)^2*rho^4]
    double gamma   = gsl_sf_gamma(2.);

    return norm * prefactor * factor_fromIntegral * std::exp(expo) * hyp/gamma;
}


void writeGridToFile(TF1 *f1, TF1 *f2, TF1 *f3, TF1 *f4, TF1 *f5,
                           double xmin = 0.0, double xmax = 100.0,
                           double step = 0.01,
                           const std::string &filename = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/egrid_3B_source.dat")
{
    std::ofstream outFile(filename);
    if (!outFile.is_open()) {
        std::cerr << "Error: could not open " << filename << " for writing." << std::endl;
        return;
    }

    outFile << "# #rho\tSppp(#rho)*#rho^5\tSppr(#rho)*#rho^5\tSprr(#rho)*#rho^5\tSrrr(#rho)*#rho^5\tTot(#rho)*#rho^5\n";

    for (double x = xmin; x <= xmax + 1e-9; x += step) {
        outFile << x << "\t"
                << f1->Eval(x) << "\t"
                << f2->Eval(x) << "\t"
                << f3->Eval(x) << "\t"
                << f4->Eval(x) << "\t"
                << f5->Eval(x) << "\n";
    }

    outFile.close();
    std::cout << "Data written to " << filename << std::endl;
}




void ThreeBodySource_pipipi()
{
    gSystem->Load("libMathMore.so");
    gStyle->SetOptStat(0);

    TFile *fout = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/3BSource_pipipi_new.root", "RECREATE");

    double rho_min = 0.0, rho_max = 100.;
    std::vector<double> Rr_values = {14.52,13.154}; // different effect of resonance
    std::vector<double> Rp_values = { 6.224, 6.570}; 
    std::vector<double> p_values = { 0.3679, 0.4219};
    std::vector<std::string> labels = {"25fm", "5fm"};

    std::vector<int> colors = {kOrange, kAzure};
    std::vector<int> color_sum = {kRed, kGreen+2};

    std::vector<TF1*> TotalSource_vector;

    for (int index_cut = 0; index_cut < Rr_values.size(); index_cut++)
    {
        double Rp=Rp_values[index_cut];
        double Rr=Rr_values[index_cut];
        double p_val=p_values[index_cut];
    

        TF1 *Source_ppp = new TF1(Form("Source_ppp_%d", index_cut), Sppp_rrr_func, rho_min, rho_max, 2);
        Source_ppp->SetParameters(Rp, p_val*p_val*p_val); //cubic developement

        Source_ppp->SetParNames(Form("Rp_%d", index_cut), Form("#p^3_%d", index_cut));
        SetTF1info(Source_ppp, colors[index_cut], 20, 1.0, Form("Source ppp (Rp=%.2f)", Rp), "#rho (fm)", "S(#rho)", 1, 500);


        TF1 *Source_rrr = new TF1(Form("Source_rrr_%d", index_cut), Sppp_rrr_func, rho_min, rho_max, 2);
        Source_rrr->SetParameters(Rr, (1.-p_val)*(1.-p_val)*(1.-p_val)); //cubic developement

        Source_rrr->SetParNames(Form("Rr_%d", index_cut), Form("#(1-p)^3_%d", index_cut));
        SetTF1info(Source_rrr, colors[index_cut]-8, 20, 1.0, Form("Source rrr (Rr=%.2f)", Rr), "#rho (fm)", "S(#rho)", 1, 500);


        TF2 *Source_prr = new TF2(Form("Source_prr_%d", index_cut), Sprr_func, rho_min, rho_max, 0., 0.5*TMath::Pi(), 3);
        Source_prr->SetParameters(Rr, Rp, 3.*p_val*(1.-p_val)*(1.-p_val)); //cubic developement
        Source_prr->GetXaxis()->SetTitle("#rho (fm)");
        Source_prr->GetYaxis()->SetTitle("#phi (rad)");


        TF2 *Source_ppr = new TF2(Form("Source_ppr_%d", index_cut), Sppr_func, rho_min, rho_max, 0., 0.5*TMath::Pi(), 3);
        Source_ppr->SetParameters(Rr, Rp, 3.*p_val*p_val*(1.-p_val)); //cubic developement
        Source_ppr->GetXaxis()->SetTitle("#rho (fm)");
        Source_ppr->GetYaxis()->SetTitle("#phi (rad)");

    
        // ***********************************************************************************************
        // ******************. integration on phi ********************************

        double other_integration_angles = std::pow(4.*TMath::Pi(), 2); 

        TF1 *Source_ppp_integrated = new TF1(
            Form("Source_ppp_integrated_%d", index_cut),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * Source_ppp->Eval(x[0]); //integral on phi = TMath::Pi()/2
            },
            rho_min, rho_max,
            0
        ); //integral on phi is 8*pi^3 integral on phi between 0 and pi/2, the factor is 8*pi^3
        SetTF1info(Source_ppp_integrated, colors[index_cut], 20, 1.0, Form("Source ppp integrated (Rp=%.2f)", Rp), "#rho (fm)", "S(#rho)", 5, 500);
        double integral_Source_ppp = Source_ppp_integrated->Integral(rho_min, rho_max);
        std::cout << "Integral of Source ppp (Rp=%.2f): " << integral_Source_ppp/(p_val*p_val*p_val) << std::endl;

        TF1 *Source_rrr_integrated = new TF1(
            Form("Source_rrr_integrated_%d", index_cut),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * Source_rrr->Eval(x[0]);  //integral on phi of cos^2(phi)sin^2(phi) = TMath::Pi()/16
            },
            rho_min, rho_max,
            0
        ); //integral on phi is 8*pi^3 integral on phi between 0 and pi/2, the factor is 8*pi^3
        SetTF1info(Source_rrr_integrated, colors[index_cut]-8, 20, 1.0, Form("Source rrr integrated (Rr=%.2f)", Rr), "#rho (fm)", "S(#rho)", 4, 500);
        
        TF1 *Source_prr_integrated = new TF1(Form("Source_prr_integrated_%d", index_cut), I_func_prr, rho_min, rho_max, 3);
        Source_prr_integrated->SetParameters(Rr, Rp, other_integration_angles * 3.*p_val*(1.-p_val)*(1.-p_val)); //cubic developement
        std::cout<<"Integral of Source prr (Rr=" << Rr << ", Rp=" << Rp << "): " << Source_prr_integrated->Integral(rho_min, rho_max)/(3.*p_val*(1.-p_val)*(1.-p_val)) << std::endl;
        Source_prr_integrated->SetParNames(Form("Rr_%d", index_cut), Form("Rp_%d", index_cut), Form("3p(1-p)^2_%d", index_cut));
        SetTF1info(Source_prr_integrated, colors[index_cut]+1, 20, 1.0, Form("Source prr integrated (Rr=%.2f)", Rr), "#rho (fm)", "S(#rho)", 3, 500);

        TF1 *Source_ppr_integrated = new TF1(Form("Source_ppr_integrated_%d", index_cut), I_func_ppr, rho_min, rho_max, 3);
        Source_ppr_integrated->SetParameters(Rr, Rp, other_integration_angles * 3.*p_val*p_val*(1.-p_val)); //cubic developement
        Source_ppr_integrated->SetParNames(Form("Rr_%d", index_cut), Form("Rp_%d", index_cut), Form("3p^2(1-p)_%d", index_cut));
        std::cout<<"Integral of Source ppr (Rr=" << Rr << ", Rp=" << Rp << "): " << Source_ppr_integrated->Integral(rho_min, rho_max)/(3.*p_val*p_val*(1.-p_val)) << std::endl;
        SetTF1info(Source_ppr_integrated, colors[index_cut]+3, 20, 1.0, Form("Source ppr integrated (Rp=%.2f)", Rp), "#rho (fm)", "S(#rho)", 2, 500);

        TF1 *TotalSource = new TF1(Form("TotalSource_%d", index_cut), [=](double* x, double* par) {
            double rho = x[0];
            return Source_ppp_integrated->Eval(rho) + Source_prr_integrated->Eval(rho) + Source_ppr_integrated->Eval(rho) + Source_rrr_integrated->Eval(rho);
        }, rho_min, rho_max, 0);
        SetTF1info(TotalSource, color_sum[index_cut], 20, 1.0, Form("Total Source (Rp=%.2f, Rr=%.2f)", Rp, Rr), "#rho (fm)", "S(#rho)", 1, 500);    

        TotalSource_vector.push_back(TotalSource);
        double integral_TotalSource = TotalSource->Integral(rho_min, rho_max);
        std::cout << "Integral of Total Source (Rp=%.2f, Rr=%.2f): " << integral_TotalSource << std::endl;

        // **************************************************************************************************************************
        // **************************************************** Save to file.dat ****************************************************
        writeGridToFile(Source_ppp_integrated, Source_prr_integrated, Source_ppr_integrated, Source_rrr_integrated, TotalSource,
                           0.0, 100.0,
                           0.01,
                          Form("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/grid_3B_source_cut_%s.dat", labels[index_cut].c_str()));


        // **********************************************************************************************************
        // *************************************************** plot *************************************************

        // ****** plot source individually before integration ************
        fout->cd();
        Source_ppp->Write();
        Source_rrr->Write();

        TCanvas *cSource_prr = new TCanvas(Form("cSource_prr_%d", index_cut), Form("cSource_prr_%d", index_cut), 800, 600);
        cSource_prr->cd();
        Source_prr->Draw("colz");
        cSource_prr->Write();

        TCanvas *cSource_ppr = new TCanvas(Form("cSource_ppr_%d", index_cut), Form("cSource_ppr_%d", index_cut), 800, 600);
        cSource_ppr->cd();
        Source_ppr->Draw("colz");
        cSource_ppr->Write();

        // ****** plot source after integration ************
        TCanvas *cTotalSource_rho = new TCanvas(Form("cTotalSource_rho_%d", index_cut), Form("cTotalSource_rho_%d", index_cut), 800, 600);
        cTotalSource_rho->cd();
        cTotalSource_rho->DrawFrame(0., 0., 100., 0.35, Form("Total Source functions for #pi^{+}#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}#pi^{-}; #rho (fm); S(#rho)"));
        Source_ppp_integrated->Draw("L same");
        Source_prr_integrated->Draw("L same");
        Source_ppr_integrated->Draw("L same");
        Source_rrr_integrated->Draw("L same");
        TotalSource->Draw("L same");

        TLegend *legendSource = new TLegend(0.6, 0.7, 0.9, 0.9);
        legendSource->AddEntry(TotalSource, "Total Source", "l");
        legendSource->AddEntry(Source_ppp_integrated, "Primary-Primary-Primary", "l");
        legendSource->AddEntry(Source_prr_integrated, "Primary-Resonance-Resonance", "l");
        legendSource->AddEntry(Source_ppr_integrated, "Primary-Primary-Resonance", "l");
        legendSource->AddEntry(Source_rrr_integrated, "Resonance-Resonance-Resonance", "l");
        legendSource->SetBorderSize(0);
        legendSource->Draw();
        cTotalSource_rho->Write();
    }

    TCanvas *cTotalSourceComparison = new TCanvas("cTotalSourceComparison", "cTotalSourceComparison", 800, 600);
    cTotalSourceComparison->cd();
    cTotalSourceComparison->DrawFrame(0., 0., 100., 0.35, "Total Source functions comparison; #rho (fm); S(#rho)");
    TLegend *legendTotalSource = new TLegend(0.6, 0.7, 0.9, 0.9);
    legendTotalSource->SetBorderSize(0);
    for (int index_cut = 0; index_cut < TotalSource_vector.size(); index_cut++)
    {
        TotalSource_vector[index_cut]->Draw("L same");
        legendTotalSource->AddEntry(TotalSource_vector[index_cut], Form("Total Source (Rp=%.2f, Rr=%.2f)", Rp_values[index_cut], Rr_values[index_cut]), "l");
    }
    legendTotalSource->Draw();
    cTotalSourceComparison->Write();

    fout->Write();
    fout->Close();

    //*****************************************************************************************************************************
    // ******************************************** grid of values for sources vs rho **********************************************
    

    std::cout << "Done" << std::endl;
}