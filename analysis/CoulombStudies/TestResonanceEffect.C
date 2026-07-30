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
#include <cmath>

TH2F* hWF_SC = nullptr;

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
        if(!std::isfinite(WF_val)){
            std::cerr << "WF non finita a r=" << r << " ik=" << ik << std::endl;
            continue;
        }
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


void TestResonanceEffect()
{
    double purity_fracDCA_2 = 0.8;

    double frac_prim= 0.3553;
    double c_prim=frac_prim*frac_prim*purity_fracDCA_2;
    double R_prim=6.5; //fm

    std::vector<std::string> first_res_cut = {"#eta (958)","#omega (782)","k* (892)0"};
    std::vector<double> ctau_cut = {100.,22.,4.};
    std::vector<double> ave_ctau = {4.5303,1.91992,1.51772};
    std::vector<double> frac_res_sum = {0.61393,0.5409,0.49275};

    std::vector<int> colors = {861,632,800,616,417};

    std::vector<TF1*> f_Tot_CF_vec;
    std::vector<TF1*> f_prim_CF_vec;
    std::vector<TF1*> f_res_CF_vec;
    std::vector<TF1*> f_mixed_CF_vec;
    std::vector<TF1*> fTotalSource_vec;
    std::vector<TF1*> fPrimSource_vec;
    std::vector<TF1*> fResSource_vec;
    std::vector<TF1*> fMixedSource_vec;

    TFile *InputFileWF_SC = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/WFpipi_SC.root","read");
    TH2F *h_WF_sc = (TH2F*)InputFileWF_SC -> Get("hWFpipi"); //WF histogram for pp
    hWF_SC = h_WF_sc; // assign to global variable for use in the fit function

    TFile *InputDataFile = new TFile("/home/feriorob/data/CoulombStudies/pipiRun1data.root","read");
    TH1F *hSystErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e2");
    TH1F *hStatErrData_SC = (TH1F*)InputDataFile -> Get("Table 1/Hist1D_y1_e1");

    TH1F *hDataTotErr =new TH1F("hDataTotErr","hDataTotErr",hSystErrData_SC->GetNbinsX(),hSystErrData_SC->GetXaxis()->GetXmin()*1000./2.,hSystErrData_SC->GetXaxis()->GetXmax()*1000./2.);

    for( int i=1; i<=hSystErrData_SC->GetNbinsX(); ++i)
    {
        double syst_err = hSystErrData_SC->GetBinContent(i);
        double stat_err = hStatErrData_SC->GetBinContent(i);
        double total_err = sqrt(syst_err*syst_err + stat_err*stat_err);
        hDataTotErr->SetBinContent(i,total_err);
    }

    

    for (int i=0; i<first_res_cut.size(); ++i)
    {
        std::cout << "Cut: " << first_res_cut[i] << std::endl;
        std::cout << "ctau cut: " << ctau_cut[i] << std::endl;
        std::cout << "average ctau: " << ave_ctau[i] << std::endl;
        std::cout << "fraction sum: " << frac_res_sum[i] << std::endl;

        double R_res = sqrt(R_prim*R_prim + (4./3.)*sqrt(2/TMath::Pi())*R_prim*ave_ctau[i] + 2.*ave_ctau[i]*ave_ctau[i]/3.); // fm, effective source size for the resonance contribution
        std::cout << "Effective source size for resonance contribution: " << R_res << " fm" << std::endl;

        double c_prim_res = 2*purity_fracDCA_2*frac_prim*frac_res_sum[i]; 
        double c_res = purity_fracDCA_2*frac_res_sum[i]*frac_res_sum[i]; 
        double tot_frac_2 = std::pow(frac_prim + frac_res_sum[i],2);

        TF1* f_Tot_CF = new TF1(
            Form("f_Tot_CF_%s",first_res_cut[i].c_str()),
            [=](double *x, double *par) {
                double k = x[0];
                double baseline = par[0];
                double prim_coeff = par[1];
                double res_coeff = par[2];
                double mixed_coeff = par[3];
                double prim_radius = par[4];
                double res_radius = par[5];
                double mixed_radius = sqrt((prim_radius*prim_radius + res_radius*res_radius)/2); // geometric mean of the two radii

                double CF_prim = GetCorrFunc(k,prim_radius,hWF_SC);
                double CF_res = GetCorrFunc(k,res_radius,hWF_SC);
                double CF_mixed = GetCorrFunc(k,mixed_radius,hWF_SC);

                return baseline*(prim_coeff*CF_prim + res_coeff*CF_res + mixed_coeff*CF_mixed +1 -purity_fracDCA_2*tot_frac_2);
            },
            0.,35.,6);


        f_Tot_CF->SetParameters(1.,c_prim,c_res,c_prim_res,R_prim,R_res);
        f_Tot_CF_vec.push_back(f_Tot_CF);


        TF1* f_prim_CF = new TF1(
            Form("f_prim_CF_%s",first_res_cut[i].c_str()),
            [=](double *x, double *par) {
                double k = x[0];
                double baseline = par[0];
                double prim_radius = par[1];

                double CF_prim = GetCorrFunc(k,prim_radius,hWF_SC);

                return baseline*(CF_prim);
            },
            0.,35.,2);

        f_prim_CF->SetParameters(1.,R_prim);
        f_prim_CF_vec.push_back(f_prim_CF);

        TF1* f_res_CF = new TF1(
            Form("f_res_CF_%s",first_res_cut[i].c_str()),
            [=](double *x, double *par) {
                double k = x[0];
                double baseline = par[0];
                double res_radius = par[1];
                double CF_res = GetCorrFunc(k,res_radius,hWF_SC);
                return baseline*(CF_res);
            },
            0.,35.,2);

        f_res_CF->SetParameters(1.,R_res);
        f_res_CF_vec.push_back(f_res_CF);

        TF1* f_mixed_CF = new TF1(
            Form("f_mixed_CF_%s",first_res_cut[i].c_str()),
            [=](double *x, double *par) {
                double k = x[0];
                double baseline = par[0];
                double prim_radius = par[1];
                double res_radius = par[2];
                double mixed_radius = sqrt((prim_radius*prim_radius + res_radius*res_radius)/2); // geometric mean of the two radii
                double CF_mixed = GetCorrFunc(k,mixed_radius,hWF_SC);
                return baseline*(CF_mixed);
            },
            0.,35.,3);
        f_mixed_CF->SetParameters(1.,R_prim,R_res);
        f_mixed_CF_vec.push_back(f_mixed_CF);
    

        TF1* fTotalSource = new TF1(
                Form("TotalSource_%s",first_res_cut[0].c_str()),
                [=](double* x, double*)
                {
                    return frac_prim*frac_prim*GaussSource(x[0],R_prim) + 2*frac_prim*frac_res_sum[i]*GaussSource(x[0],sqrt((R_prim*R_prim + R_res*R_res)/2.)) + frac_res_sum[i]*frac_res_sum[i]*GaussSource(x[0],R_res);
                },
                0.,100.,
                0
        );  
        fTotalSource_vec.push_back(fTotalSource);

        TF1 *fPrimSource = new TF1(
                Form("PrimSource_%s",first_res_cut[i].c_str()),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],R_prim);
                },
                0.,100.,
                0
        );
        fPrimSource_vec.push_back(fPrimSource);

        TF1 *fResSource = new TF1(
                Form("ResSource_%s",first_res_cut[i].c_str()),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],R_res);
                },
                0.,100.,
                0
        );
        fResSource_vec.push_back(fResSource);

        TF1 *fMixedSource = new TF1(
                Form("MixedSource_%s",first_res_cut[i].c_str()),
                [=](double* x, double*)
                {
                    return GaussSource(x[0],sqrt((R_prim*R_prim + R_res*R_res)/2.));
                },
                0.,100.,
                0
        );
        fMixedSource_vec.push_back(fMixedSource);
    }
    
    

    // **************************************************************************++
    // ************************************ Draw **********************************
    TFile *OutputFile = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/resonanceStudy/testResonanceEffect.root","recreate");


    TCanvas *cPrimCF = new TCanvas("cPrimCF","cPrimCF",800,600);
    cPrimCF->cd();
    TLegend *legPrimCF = new TLegend(0.6,0.6,0.9,0.9);
    gPad->DrawFrame(0., 0., 38., 2., "Primary CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        f_prim_CF_vec[i]->SetLineColor(colors[i]);
        f_prim_CF_vec[i]->SetLineWidth(2);
        f_prim_CF_vec[i]->SetLineStyle(4);
        f_prim_CF_vec[i]->Draw("L same");
        legPrimCF->AddEntry(f_prim_CF_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legPrimCF->Draw("same");
    cPrimCF->Write();

    TCanvas *cResCF = new TCanvas("cResCF","cResCF",800,600);
    cResCF->cd();
    TLegend *legResCF = new TLegend(0.6,0.6,0.9,0.9);
    gPad->DrawFrame(0., 0., 38., 2., "Resonance CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        f_res_CF_vec[i]->SetLineColor(colors[i]);
        f_res_CF_vec[i]->SetLineWidth(2);
        f_res_CF_vec[i]->SetLineStyle(3);
        f_res_CF_vec[i]->Draw("L same");
        legResCF->AddEntry(f_res_CF_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legResCF->Draw("same");
    cResCF->Write();

    TCanvas *cMixedCF = new TCanvas("cMixedCF","cMixedCF",800,600);
    cMixedCF->cd();
    TLegend *legMixedCF = new TLegend(0.6,0.6,0.9,0.9);
    gPad->DrawFrame(0., 0., 38., 2., "Mixed CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        f_mixed_CF_vec[i]->SetLineColor(colors[i]);
        f_mixed_CF_vec[i]->SetLineWidth(2);
        f_mixed_CF_vec[i]->SetLineStyle(2);
        f_mixed_CF_vec[i]->Draw("L same");
        legMixedCF->AddEntry(f_mixed_CF_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legMixedCF->Draw("same");
    cMixedCF->Write();

    TCanvas cComponents("cComponents","cComponents",800,600);
    cComponents.Divide(2,2);

    cComponents.cd(1);
    gPad->DrawFrame(0., 0., 38., 2., "Decomposition of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    f_Tot_CF_vec[0]->Draw("L same");
    f_prim_CF_vec[0]->SetLineColor(colors[0]+1);
    f_prim_CF_vec[0]->Draw("L same");
    f_res_CF_vec[0]->SetLineColor(colors[0]+2);
    f_res_CF_vec[0]->Draw("L same");
    f_mixed_CF_vec[0]->SetLineColor(colors[0]+3);
    f_mixed_CF_vec[0]->Draw("L same");
    TLegend *legComponents1 = new TLegend(0.6,0.6,0.9,0.9);
    legComponents1->AddEntry(f_Tot_CF_vec[0],"Total CF","l");
    legComponents1->AddEntry(f_prim_CF_vec[0],"Primary_Primary CF","l");
    legComponents1->AddEntry(f_res_CF_vec[0],"Resonance_Resonance CF","l");
    legComponents1->AddEntry(f_mixed_CF_vec[0],"Primary-Resonance CF","l");
    legComponents1->Draw("same");   
    TLatex *label1 = new TLatex(0.2,0.8,"Only eta exluded");
    label1->Draw("same");

    cComponents.cd(2);
    gPad->DrawFrame(0., 0., 38., 2., "Decomposition of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    f_Tot_CF_vec[1]->Draw("L same");
    f_prim_CF_vec[1]->SetLineColor(colors[1]+1);
    f_prim_CF_vec[1]->Draw("L same");
    f_res_CF_vec[1]->SetLineColor(colors[1]+2);
    f_res_CF_vec[1]->Draw("L same");
    f_mixed_CF_vec[1]->SetLineColor(colors[1]+3);
    f_mixed_CF_vec[1]->Draw("L same");
    TLegend *legComponents2 = new TLegend(0.6,0.6,0.9,0.9);
    legComponents2->AddEntry(f_Tot_CF_vec[1],"Total CF","l");
    legComponents2->AddEntry(f_prim_CF_vec[1],"Primary_Primary CF","l");
    legComponents2->AddEntry(f_res_CF_vec[1],"Resonance_Resonance CF","l");
    legComponents2->AddEntry(f_mixed_CF_vec[1],"Primary-Resonance CF","l");

    legComponents2->Draw("same");
    TLatex *label2 = new TLatex(0.2,0.8,"from #omega (782) - c#tau = 22.7 fm excluded");
    label2->Draw("same");

    cComponents.cd(3);
    gPad->DrawFrame(0., 0., 38., 2., "Decomposition of CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");
    f_Tot_CF_vec[2]->Draw("L same");
    f_prim_CF_vec[2]->SetLineColor(colors[2]+1);
    f_prim_CF_vec[2]->Draw("L same");
    f_res_CF_vec[2]->SetLineColor(colors[2]+2);
    f_res_CF_vec[2]->Draw("L same");
    f_mixed_CF_vec[2]->SetLineColor(colors[2]+3);
    f_mixed_CF_vec[2]->Draw("L same");
    TLegend *legComponents3 = new TLegend(0.6,0.6,0.9,0.9);
    legComponents3->AddEntry(f_Tot_CF_vec[2],"Total CF","l");
    legComponents3->AddEntry(f_prim_CF_vec[2],"Primary_Primary CF","l");
    legComponents3->AddEntry(f_res_CF_vec[2],"Resonance_Resonance CF","l");
    legComponents3->AddEntry(f_mixed_CF_vec[2],"Primary-Resonance CF","l");

    legComponents3->Draw("same");
    TLatex*label3 = new TLatex(0.2,0.8,"from k* (892) - c#tau = 4.17 fm excluded");
    label3->Draw("same");

    cComponents.Write();

    TCanvas cSourceDecomposition("cSourceDecomposition","cSourceDecomposition",800,600);
    cSourceDecomposition.Divide(2,2);
    
    cSourceDecomposition.cd(1);
    gPad->DrawFrame(0., 0., 100., 0.1, "Decomposition of source for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    fTotalSource_vec[0]->SetLineColor(colors[0]);
    fTotalSource_vec[0]->SetLineWidth(2);
    fTotalSource_vec[0]->Draw("L same");
    fPrimSource_vec[0]->SetLineColor(colors[0]+1);
    fPrimSource_vec[0]->SetLineStyle(2);
    fPrimSource_vec[0]->SetLineWidth(2);
    fPrimSource_vec[0]->Draw("L same");
    fResSource_vec[0]->SetLineColor(colors[0]+2);
    fResSource_vec[0]->SetLineStyle(3);
    fResSource_vec[0]->SetLineWidth(2);
    fResSource_vec[0]->Draw("L same");
    fMixedSource_vec[0]->SetLineStyle(4);
    fMixedSource_vec[0]->SetLineColor(colors[0]+3);
    fMixedSource_vec[0]->SetLineWidth(2);
    fMixedSource_vec[0]->Draw("L same");
    TLegend *legSource1 = new TLegend(0.6,0.6,0.9,0.9);
    legSource1->AddEntry(fTotalSource_vec[0],"Total source","l");
    legSource1->AddEntry(fPrimSource_vec[0],"Primary_Primary source","l");
    legSource1->AddEntry(fResSource_vec[0],"Resonance_Resonance source","l");
    legSource1->AddEntry(fMixedSource_vec[0],"Primary-Resonance source","l");
    legSource1->Draw("same");
    TLatex *labelSource1 = new TLatex(0.2,0.08,"Only #eta excluded");
    labelSource1->Draw("same");

    cSourceDecomposition.cd(2);
    gPad->DrawFrame(0., 0., 100., 0.1, "Decomposition of source for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    fTotalSource_vec[1]->SetLineColor(colors[1]);
    fTotalSource_vec[1]->SetLineWidth(2);
    fTotalSource_vec[1]->Draw("L same");
    fPrimSource_vec[1]->SetLineColor(colors[1]+1);
    fPrimSource_vec[1]->SetLineStyle(2);
    fPrimSource_vec[1]->SetLineWidth(2);
    fPrimSource_vec[1]->Draw("L same");
    fResSource_vec[1]->SetLineColor(colors[1]+2);
    fResSource_vec[1]->SetLineStyle(3);
    fResSource_vec[1]->SetLineWidth(2);
    fResSource_vec[1]->Draw("L same");
    fMixedSource_vec[1]->SetLineColor(colors[1]+3);
    fMixedSource_vec[1]->SetLineStyle(4);
    fMixedSource_vec[1]->SetLineWidth(2);
    fMixedSource_vec[1]->Draw("L same");
    TLegend *legSource2 = new TLegend(0.6,0.6,0.9,0.9);
    legSource2->AddEntry(fTotalSource_vec[1],"Total source","l");
    legSource2->AddEntry(fPrimSource_vec[1],"Primary_Primary source","l");
    legSource2->AddEntry(fResSource_vec[1],"Resonance_Resonance source","l");
    legSource2->AddEntry(fMixedSource_vec[1],"Primary-Resonance source","l");
    legSource2->Draw("same");
    TLatex *labelSource2 = new TLatex(0.2,0.08,"from #omega (782) - c#tau = 22.7 fm excluded");
    labelSource2->Draw("same");

    cSourceDecomposition.cd(3);
    gPad->DrawFrame(0., 0., 100., 0.1, "Decomposition of source for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    fTotalSource_vec[2]->SetLineColor(colors[2]);
    fTotalSource_vec[2]->SetLineWidth(2);
    fTotalSource_vec[2]->Draw("L same");
    fPrimSource_vec[2]->SetLineColor(colors[2]+1);
    fPrimSource_vec[2]->SetLineStyle(2);
    fPrimSource_vec[2]->SetLineWidth(2);
    fPrimSource_vec[2]->Draw("L same");
    fResSource_vec[2]->SetLineColor(colors[2]+2);
    fResSource_vec[2]->SetLineStyle(3);
    fResSource_vec[2]->SetLineWidth(2);
    fResSource_vec[2]->Draw("L same");
    fMixedSource_vec[2]->SetLineColor(colors[2]+3);
    fMixedSource_vec[2]->SetLineStyle(4);
    fMixedSource_vec[2]->SetLineWidth(2);
    fMixedSource_vec[2]->Draw("L same");
    TLegend *legSource3 = new TLegend(0.6,0.6,0.9,0.9);
    legSource3->AddEntry(fTotalSource_vec[2],"Total source","l");
    legSource3->AddEntry(fPrimSource_vec[2],"Primary_Primary source","l");
    legSource3->AddEntry(fResSource_vec[2],"Resonance_Resonance source","l");
    legSource3->AddEntry(fMixedSource_vec[2],"Primary-Resonance source","l");
    legSource3->Draw("same");
    TLatex *labelSource3 = new TLatex(0.2,0.08,"from k* (892) - c#tau = 4.17 fm excluded");
    labelSource3->Draw("same");
    cSourceDecomposition.Write();

    TCanvas *cSourceComponentsComparison = new TCanvas("cSourceComponentsComparison","cSourceComponentsComparison",800,600);
    cSourceComponentsComparison->Divide(2,2);

    cSourceComponentsComparison->cd(1);
    gPad->DrawFrame(0., 0., 100., 0.1, "Comparison of primary sources for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    TLegend *legPrimSource = new TLegend(0.6,0.6,0.9,0.9);
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        fPrimSource_vec[i]->SetLineColor(colors[i]);
        fPrimSource_vec[i]->SetLineWidth(2);
        fPrimSource_vec[i]->Draw("L same");
        legPrimSource->AddEntry(fPrimSource_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    
    legPrimSource->Draw("same");

    cSourceComponentsComparison->cd(2);
    gPad->DrawFrame(0., 0., 100., 0.1, "Comparison of resonance sources for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    TLegend *legResSource = new TLegend(0.6,0.6,0.9,0.9);
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        fResSource_vec[i]->SetLineColor(colors[i]);
        fResSource_vec[i]->SetLineWidth(2);
        fResSource_vec[i]->Draw("L same");
        legResSource->AddEntry(fResSource_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legResSource->Draw("same");

    cSourceComponentsComparison->cd(3);
    gPad->DrawFrame(0., 0., 100., 0.1, "Comparison of mixed sources for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; r (fm); S(r)");
    TLegend *legMixedSource = new TLegend(0.6,0.6,0.9,0.9);
    for(int i=0; i<first_res_cut.size(); ++i)
    {
        fMixedSource_vec[i]->SetLineColor(colors[i]);
        fMixedSource_vec[i]->SetLineWidth(2);
        fMixedSource_vec[i]->Draw("L same");
        legMixedSource->AddEntry(fMixedSource_vec[i],Form("cut = %f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legMixedSource->Draw("same");
    cSourceComponentsComparison->Write();

    TGraph *cutEtaGraph = new TGraph();
    cutEtaGraph->SetName("cutEtaGraph");
    cutEtaGraph->SetTitle("with vs without #eta (958)");

    TGraph *cutOmegaGraph = new TGraph();
    cutOmegaGraph->SetName("cutOmegaGraph");
    cutOmegaGraph->SetTitle("with vs without #omega (782)");

    for(int i=0; i<3500; i++)
    {
        double k = i*0.01;
        double cutKstar = f_Tot_CF_vec[2]->Eval(k);
        double cutOmega = f_Tot_CF_vec[1]->Eval(k);
        double cutEta = f_Tot_CF_vec[0]->Eval(k);

        cutEtaGraph->SetPoint(i,k,cutEta - cutOmega);
        cutOmegaGraph->SetPoint(i,k,cutOmega - cutKstar);
    }

    TCanvas *cComparisonFinal = new TCanvas("cComparisonWithDataError","cComparisonWithDataError",800,800);

    TPad *padUpper = new TPad("padUpper","padUpper",0,0.3,1,1);
    padUpper->SetBottomMargin(0.02);
    padUpper->SetTopMargin(0.08);
    padUpper->Draw();

    cComparisonFinal->cd();
    TPad *padLower = new TPad("padLower","padLower",0,0.05,1,0.3);
    padLower->SetTopMargin(0.02);
    padLower->SetBottomMargin(0.3);
    padLower->Draw();

    padUpper->cd();
    TLegend *legTotCF = new TLegend(0.6,0.6,0.9,0.9);
    gPad->DrawFrame(0., 0., 38., 2., "Total CF for #pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}; k* (MeV/c); C(k*)");

    for(int i=0; i<first_res_cut.size(); ++i)
    {
        f_Tot_CF_vec[i]->SetLineColor(colors[i]);
        f_Tot_CF_vec[i]->SetLineWidth(2);
        f_Tot_CF_vec[i]->Draw("L same");
        legTotCF->AddEntry(f_Tot_CF_vec[i],Form("cut = %.1f, first res cut = %s",ctau_cut[i],first_res_cut[i].c_str()),"l");
    }
    legTotCF->Draw("same");

    padLower->cd();
    gPad->DrawFrame(0., -0.2, 38., 0.2, "Difference of CFs for #pi^{+}#pi^{+} #pi^{-}#pi^{-}; k* (MeV/c); Difference");
    cutEtaGraph->SetLineColor(colors[3]);
    cutEtaGraph->SetLineWidth(2);
    cutEtaGraph->Draw("L same");
    cutOmegaGraph->SetLineColor(colors[4]);
    cutOmegaGraph->SetLineWidth(2);
    cutOmegaGraph->Draw("L same");

    hDataTotErr->SetLineColor(kBlack);
    hDataTotErr->SetLineWidth(2);
    hDataTotErr->SetMarkerStyle(20);
    hDataTotErr->SetMarkerSize(1);

    hDataTotErr->Draw("E same");

    TLegend *legDiffCF = new TLegend(0.6,0.6,0.9,0.9);
    legDiffCF->AddEntry(cutEtaGraph,"with vs without #omega (782)","l");
    legDiffCF->AddEntry(cutOmegaGraph,"with vs without k* (892)/0","l");
    legDiffCF->AddEntry(hDataTotErr,"Data uncertainty","pl");
    legDiffCF->Draw("same");

    cComparisonFinal->Write();

    OutputFile->Close();

}