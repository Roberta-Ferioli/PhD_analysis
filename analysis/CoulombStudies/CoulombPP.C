R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path

#include "/home/feriorob/DLM/install/include/CATS.h"
#include "/home/feriorob/DLM/install/include/DLM_Histo.h"
#include "/home/feriorob/DLM/install/include/DLM_Ck.h"
#include "/home/feriorob/DLM/install/include/DLM_CkDecomposition.h"
#include "/home/feriorob/DLM/install/include/DLM_CkDecomp.h"
#include "/home/feriorob/DLM/install/include/DLM_CkModels.h"
#include "/home/feriorob/DLM/install/include/DLM_Fitters.h"
#include "/home/feriorob/DLM/install/include/DLM_Potentials.h"
#include "/home/feriorob/DLM/install/include/DLM_Source.h"
#include "/home/feriorob/DLM/install/include/DLM_RootFit.h"
#include "/home/feriorob/DLM/install/include/DLM_ResponseMatrix.h"
#include "/home/feriorob/DLM/install/include/DLM_RootWrapper.h"
#include "/home/feriorob/DLM/install/include/CommonAnaFunctions.h"

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"
#include "/home/feriorob/PhD_analysis/analysis/utils_physics.cpp"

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

void CoulombPP()
{
    const double massProton = ParticleMass::MassProton;
    const double mu12=massProton/2.; // m1*m2/(m1+m2)
    const int nBins=800;
    const double kMin=0.;
    const double kMax=100.;
    std::vector<double> r0_values={1.25,2.,5.0,8.0,10.}; //fm
    //std::vector<double> rScreen_values={10.,20.,50.,75.,100.,150.,200.}; //fm
    std::vector<double> rScreen_values={20.,50.,100.}; //fm
    double nExpoSceen=1.;
    int nR0=r0_values.size();
    int nRScreen=rScreen_values.size();

    std::vector<TGraph*> CFGraph_stdCoulomb;
    std::vector<TGraph*> g_stdCoulomb;
    std::vector<TGraph*> g_Coulomb_r;
    std::vector<std::vector<TGraph*>> g_Coulomb_r_screened;
    std::vector<std::vector<TGraph*>> CFGraph_screenedCoulomb;
    std::vector<std::vector<TGraph*>> g_screenedCoulomb;
    CFGraph_screenedCoulomb.resize(nR0);
    g_screenedCoulomb.resize(nR0);
    g_Coulomb_r_screened.resize(nR0);

    for (int iR0=0; iR0<nR0; iR0++)
    {
        double r0=r0_values[iR0];
        CATS Kitty_Std; //standard coulomb
        Kitty_Std.SetMomBins(nBins, kMin, kMax);

        Kitty_Std.SetQ1Q2(1);
        Kitty_Std.SetQuantumStatistics(true);
        DLM_CommonAnaFunctions AnalysisObject;
        AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
        AnalysisObject.SetUpCats_pp(Kitty_Std,"AV18","Gauss",0,0);
        Kitty_Std.SetAnaSource(0, r0);
        Kitty_Std.KillTheCat();

        TGraph* graphColStd = new TGraph(nBins);
        for (int iBin=0; iBin<nBins; iBin++)
        {
            double k=Kitty_Std.GetMomentum(iBin);
            double CF_val=Kitty_Std.GetCorrFun(iBin);
            if (iBin==4) std::cout<<" standard: r0: "<<r0<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
            graphColStd->SetPoint(iBin, k, CF_val);
        }
        CFGraph_stdCoulomb.push_back(graphColStd);

        TGraph* graphColStd_r = new TGraph(150);
        for (int indexR=0; indexR<150; indexR++)
        {
            double rad=0.1*indexR;
            graphColStd_r->SetPoint(indexR, rad, Kitty_Std.EvaluateCoulombPotential(rad));
        }
        g_Coulomb_r.push_back(graphColStd_r);


        /*CATS Kitty_std_onlyCoulomb; //standard coulomb only
        CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
        cParSource->SetParameter(0, r0); 
        Kitty_std_onlyCoulomb.SetMomBins(nBins, kMin, kMax);
        Kitty_std_onlyCoulomb.SetAnaSource(GaussSource, *cParSource); 
        Kitty_std_onlyCoulomb.SetUseAnalyticSource(true); 
        Kitty_std_onlyCoulomb.SetQ1Q2(1);
        Kitty_std_onlyCoulomb.SetQuantumStatistics(false);
        Kitty_std_onlyCoulomb.SetRedMass(mu12);

        Kitty_std_onlyCoulomb.SetNumChannels(4);
        Kitty_std_onlyCoulomb.SetNumPW(0, 3);
        Kitty_std_onlyCoulomb.SetNumPW(1, 2);
        Kitty_std_onlyCoulomb.SetNumPW(2, 2);
        Kitty_std_onlyCoulomb.SetNumPW(3, 2);
        Kitty_std_onlyCoulomb.SetSpin(0, 0);
        Kitty_std_onlyCoulomb.SetSpin(1, 1);
        Kitty_std_onlyCoulomb.SetSpin(2, 1);
        Kitty_std_onlyCoulomb.SetSpin(3, 1);
        Kitty_std_onlyCoulomb.SetChannelWeight(0, 3. / 12.);
        Kitty_std_onlyCoulomb.SetChannelWeight(1, 1. / 12.);
        Kitty_std_onlyCoulomb.SetChannelWeight(2, 3. / 12.);
        Kitty_std_onlyCoulomb.SetChannelWeight(3, 5. / 12.);

        Kitty_std_onlyCoulomb.KillTheCat();

        TGraph* graphColStd_only = new TGraph(nBins);
        for (int iBin=0; iBin<nBins; iBin++)
        {
            double k=Kitty_std_onlyCoulomb.GetMomentum(iBin);
            double CF_val=Kitty_std_onlyCoulomb.GetCorrFun(iBin);
            if (iBin==4) std::cout<<" standard only: r0: "<<r0<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
            graphColStd_only->SetPoint(iBin, k, CF_val);
        }
        g_stdCoulomb.push_back(graphColStd_only);*/

        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            CATS Kitty_Screened; //screened coulomb
            Kitty_Screened.SetMomBins(nBins, kMin, kMax);
            Kitty_Screened.SetQ1Q2(0);
            Kitty_Screened.SetCoulombScreening(true, rScreen, nExpoSceen);
            Kitty_Screened.SetQuantumStatistics(true);
            AnalysisObject.SetUpCats_pp(Kitty_Screened,"AV18","Gauss",0,0);
            Kitty_Screened.SetAnaSource(0, r0);
            Kitty_Screened.KillTheCat();
            TGraph* graphColScreened = new TGraph(nBins);
            for (int iBin=0; iBin<nBins; iBin++)
            {
                double k=Kitty_Screened.GetMomentum(iBin);
                double CF_val=Kitty_Screened.GetCorrFun(iBin);
                if (iBin==4) std::cout<<" screened: r0: "<<r0<<" rScreen: "<<rScreen<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
                graphColScreened->SetPoint(iBin, k, CF_val);
            }
            CFGraph_screenedCoulomb[iR0].push_back(graphColScreened);

            TGraph* graphColScreened_r = new TGraph(150);
            for(int indexR=0; indexR<150; indexR++)
            {
                double rad=0.1*indexR;
                graphColScreened_r->SetPoint(indexR, rad, Kitty_Screened.EvaluateCoulombPotential(rad));
            }
            g_Coulomb_r_screened[iR0].push_back(graphColScreened_r);

            //screened coulomb only
            /*CATSparameters* cParSource1 = new CATSparameters(CATSparameters::tSource, 1, true);
            cParSource1->SetParameter(0, r0); 

            CATS Kitty_screened_onlyCoulomb;
            Kitty_screened_onlyCoulomb.SetMomBins(nBins, kMin, kMax);
            Kitty_screened_onlyCoulomb.SetAnaSource(GaussSource, *cParSource1);
            Kitty_screened_onlyCoulomb.SetUseAnalyticSource(true);
            //Kitty_screened_onlyCoulomb.SetQ1Q2(1);
            Kitty_screened_onlyCoulomb.SetCoulombScreening(true, rScreen, nExpoSceen);
            Kitty_screened_onlyCoulomb.SetQuantumStatistics(false);
            Kitty_screened_onlyCoulomb.SetRedMass(mu12);

            Kitty_screened_onlyCoulomb.SetNumChannels(4);
            Kitty_screened_onlyCoulomb.SetNumPW(0, 3);
            Kitty_screened_onlyCoulomb.SetNumPW(1, 2);
            Kitty_screened_onlyCoulomb.SetNumPW(2, 2);
            Kitty_screened_onlyCoulomb.SetNumPW(3, 2);
            Kitty_screened_onlyCoulomb.SetSpin(0, 0);
            Kitty_screened_onlyCoulomb.SetSpin(1, 1);
            Kitty_screened_onlyCoulomb.SetSpin(2, 1);
            Kitty_screened_onlyCoulomb.SetSpin(3, 1);
            Kitty_screened_onlyCoulomb.SetChannelWeight(0, 3. / 12.);
            Kitty_screened_onlyCoulomb.SetChannelWeight(1, 1. / 12.);
            Kitty_screened_onlyCoulomb.SetChannelWeight(2, 3. / 12.);
            Kitty_screened_onlyCoulomb.SetChannelWeight(3, 5. / 12.);

            Kitty_screened_onlyCoulomb.KillTheCat();

            TGraph* graphColScreened_only = new TGraph(nBins);
            for (int iBin=0; iBin<nBins; iBin++)            {
                double k=Kitty_screened_onlyCoulomb.GetMomentum(iBin);
                double CF_val=Kitty_screened_onlyCoulomb.GetCorrFun(iBin);
                if (iBin==4) std::cout<<" screened only: r0: "<<r0<<" rScreen: "<<rScreen<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
                graphColScreened_only->SetPoint(iBin, k, CF_val);
            }
            g_screenedCoulomb[iR0].push_back(graphColScreened_only);*/
            
        }

    }
    // comparison
    std::vector<TCanvas*> canvases;
    std::vector<TCanvas*> canvases_onlyCoulomb;
    int ColorArray[] = {632,800,861,840,616,600,418};
    int markerArray[] = {21,20,33,23,33,34,29};

    for (int iR0=0; iR0<nR0; iR0++)
    {
        double r0=r0_values[iR0];
        TCanvas* canvas = new TCanvas(Form("canvas_r0_%.2f", r0), Form("Comparison of CF for r0=%.2f fm", r0), 800, 600);
        canvas->cd();
        CFGraph_stdCoulomb[iR0]->SetLineColor(1);
        CFGraph_stdCoulomb[iR0]->SetLineWidth(3);
        CFGraph_stdCoulomb[iR0]->SetTitle(Form("CF for r0=%.2f fm; k (MeV/c); C(k)", r0));
        CFGraph_stdCoulomb[iR0]->Draw("AL");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            CFGraph_screenedCoulomb[iR0][iRScreen]->SetLineColor(ColorArray[iRScreen]);
            CFGraph_screenedCoulomb[iR0][iRScreen]->SetLineWidth(2);
            CFGraph_screenedCoulomb[iR0][iRScreen]->SetLineStyle(7);
            CFGraph_screenedCoulomb[iR0][iRScreen]->SetMarkerStyle(markerArray[iRScreen]);
            CFGraph_screenedCoulomb[iR0][iRScreen]->SetMarkerColor(ColorArray[iRScreen]);
            CFGraph_screenedCoulomb[iR0][iRScreen]->Draw("P SAME");
        }
        TLegend* legend = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend->AddEntry(CFGraph_stdCoulomb[iR0], "Standard Coulomb", "l");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            legend->AddEntry(CFGraph_screenedCoulomb[iR0][iRScreen], Form("Screened Coulomb (rScreen=%.1f fm)", rScreen), "p");
        }
        legend->Draw();
        canvases.push_back(canvas);
    }

    /*for (int iR0=0; iR0<nR0; iR0++)
    {
        double r0=r0_values[iR0];
        TCanvas* canvas_only = new TCanvas(Form("canvas_onlyCoulomb_r0_%.2f", r0), Form("Comparison of CF only Coulomb for r0=%.2f fm", r0), 800, 600);
        canvas_only->cd();
        g_stdCoulomb[iR0]->SetLineColor(1);
        g_stdCoulomb[iR0]->SetLineWidth(3);
        g_stdCoulomb[iR0]->SetTitle(Form("CF only Coulomb for r0=%.2f fm; k (MeV/c); C(k)", r0));
        g_stdCoulomb[iR0]->Draw("AL");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            g_screenedCoulomb[iR0][iRScreen]->SetLineColor(ColorArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetMarkerColor(ColorArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetMarkerStyle(markerArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetLineWidth(2);
            g_screenedCoulomb[iR0][iRScreen]->SetLineStyle(7);
            g_screenedCoulomb[iR0][iRScreen]->Draw("P SAME");
        }
        TLegend* legend_only = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend_only->AddEntry(g_stdCoulomb[iR0], "Standard Coulomb Only", "l");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            legend_only->AddEntry(g_screenedCoulomb[iR0][iRScreen], Form("Screened Coulomb Only (rScreen=%.1f fm)", rScreen), "p");
        }
        legend_only->Draw();
        canvases_onlyCoulomb.push_back(canvas_only);
    }*/

    std::vector<TCanvas*> canvases_onlyCoulomb_r;
    for (int iR0=0; iR0<nR0; iR0++)
    {
        double r0=r0_values[iR0];
        TCanvas* canvas_only_r = new TCanvas(Form("canvas_onlyCoulomb_r0_%.2f", r0), Form("Comparison of Coulomb Potential for r0=%.2f fm", r0), 800, 600);
        canvas_only_r->cd();
        g_Coulomb_r[iR0]->SetLineColor(1);
        g_Coulomb_r[iR0]->SetLineWidth(3);
        g_Coulomb_r[iR0]->SetTitle(Form("Coulomb Potential for r0=%.2f fm; r (fm); V_{Coul}(r) (MeV)", r0));
        g_Coulomb_r[iR0]->Draw("AL");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            g_Coulomb_r_screened[iR0][iRScreen]->SetLineColor(ColorArray[iRScreen]);
            g_Coulomb_r_screened[iR0][iRScreen]->SetLineWidth(2);
            g_Coulomb_r_screened[iR0][iRScreen]->SetLineStyle(7);
            g_Coulomb_r_screened[iR0][iRScreen]->SetMarkerStyle(markerArray[iRScreen]);
            g_Coulomb_r_screened[iR0][iRScreen]->SetMarkerColor(ColorArray[iRScreen]);      
            g_Coulomb_r_screened[iR0][iRScreen]->Draw("P SAME");
        }
        TLegend* legend_r = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend_r->AddEntry(g_Coulomb_r[iR0], "Standard Coulomb Potential", "l");
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            legend_r->AddEntry(g_Coulomb_r_screened[iR0][iRScreen], Form("Screened Coulomb Potential (rScreen=%.1f fm)", rScreen), "p");
        }
        legend_r->Draw();
        canvases_onlyCoulomb_r.push_back(canvas_only_r);
    }


    TFile* outputFile = new TFile("CoulombComparisonTest2.root", "RECREATE");
    outputFile->cd();
    for (size_t i = 0; i < canvases.size(); ++i)
    {        
        canvases[i]->Write();
        //canvases_onlyCoulomb[i]->Write();
        canvases_onlyCoulomb_r[i]->Write();
    }
    outputFile->Close();
}