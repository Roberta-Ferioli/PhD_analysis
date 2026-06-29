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

void CoulombPiPi()
{
    const double massPion = ParticleMass::MassPionPlusMinus;
    const double mu12=massPion/2.; // m1*m2/(m1+m2)
    const int nBins=240;
    const double kMin=3.;
    const double kMax=82.;
    std::vector<double> r0_values= {1.25,2.0,5.0,8.0,10.0};//,2.,5.0,8.0,10.}; //fm
    std::vector<double> rScreen_values={15.,20.,50.,100.,130.,160.,200.};//15.,50.,100.}; //fm
    double nExpoSceen=4.;
    int nR0=r0_values.size();
    int nRScreen=rScreen_values.size();

    std::vector<TGraph*> CFGraph_stdCoulomb;
    std::vector<TGraph*> g_stdCoulomb;
    std::vector<TGraph*> g_stdCoulomb_noSI;
    std::vector<TGraph*> g_stdCoulomb_noSI_noQS;
    std::vector<TGraph*> g_stdCoulomb_noSI_noCO;
    std::vector<TGraph*> g_Coulomb_r;
    std::vector<std::vector<TGraph*>> g_Coulomb_r_screened;
    std::vector<std::vector<TGraph*>> CFGraph_screenedCoulomb;
    std::vector<std::vector<TGraph*>> g_screenedCoulomb;
    std::vector<std::vector<TGraph*>> g_Pull_screenedCoulomb;

    CFGraph_screenedCoulomb.resize(nR0);
    g_screenedCoulomb.resize(nR0);
    g_Coulomb_r_screened.resize(nR0);
    g_Pull_screenedCoulomb.resize(nR0);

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
        Kitty_Std.SetRedMass(mu12);
        Kitty_Std.RemoveShortRangePotential(); 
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
            double rad=0.1*indexR+0.1;
            graphColStd_r->SetPoint(indexR, rad, Kitty_Std.EvaluateCoulombPotential(rad));
        }
        g_Coulomb_r.push_back(graphColStd_r);


        CATS Kitty_std_noSI; //standard coulomb + qs only
        CATSparameters* cParSource1 = new CATSparameters(CATSparameters::tSource, 1, true);
        cParSource1->SetParameter(0, r0); 
        Kitty_std_noSI.SetMomBins(nBins, kMin, kMax);
        Kitty_std_noSI.SetAnaSource(GaussSource, *cParSource1); 
        Kitty_std_noSI.SetUseAnalyticSource(true); 
        Kitty_std_noSI.SetQ1Q2(1);
        Kitty_std_noSI.SetQuantumStatistics(true);
        Kitty_std_noSI.SetRedMass(mu12);

        Kitty_std_noSI.SetNumChannels(4);
        Kitty_std_noSI.SetNumPW(0, 3);
        Kitty_std_noSI.SetNumPW(1, 2);
        Kitty_std_noSI.SetNumPW(2, 2);
        Kitty_std_noSI.SetNumPW(3, 2);
        Kitty_std_noSI.SetSpin(0, 0);
        Kitty_std_noSI.SetSpin(1, 1);
        Kitty_std_noSI.SetSpin(2, 1);
        Kitty_std_noSI.SetSpin(3, 1);
        Kitty_std_noSI.SetChannelWeight(0, 3. / 12.);
        Kitty_std_noSI.SetChannelWeight(1, 1. / 12.);
        Kitty_std_noSI.SetChannelWeight(2, 3. / 12.);
        Kitty_std_noSI.SetChannelWeight(3, 5. / 12.);

        Kitty_std_noSI.RemoveShortRangePotential(); // remove the strong interaction potential, to have only the coulomb interaction and quantum statistics effects

        Kitty_std_noSI.KillTheCat();

        TGraph* graphColStd_noSI = new TGraph(nBins);
        for (int iBin=0; iBin<nBins; iBin++)
        {
            double k=Kitty_std_noSI.GetMomentum(iBin);
            double CF_val=Kitty_std_noSI.GetCorrFun(iBin);
            if (iBin==4) std::cout<<" standard no SI: r0: "<<r0<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
            graphColStd_noSI->SetPoint(iBin, k, CF_val);
        }
        g_stdCoulomb_noSI.push_back(graphColStd_noSI);

        CATS Kitty_std_noSI_noQS; //standard coulomb + qs only
        CATSparameters* cParSource2 = new CATSparameters(CATSparameters::tSource, 1, true);
        cParSource2->SetParameter(0, r0); 
        Kitty_std_noSI_noQS.SetMomBins(nBins, kMin, kMax);
        Kitty_std_noSI_noQS.SetAnaSource(GaussSource, *cParSource2); 
        Kitty_std_noSI_noQS.SetUseAnalyticSource(true); 
        Kitty_std_noSI_noQS.SetQ1Q2(1);
        Kitty_std_noSI_noQS.SetQuantumStatistics(false);
        Kitty_std_noSI_noQS.SetRedMass(mu12);

        Kitty_std_noSI_noQS.SetNumChannels(4);
        Kitty_std_noSI_noQS.SetNumPW(0, 3);
        Kitty_std_noSI_noQS.SetNumPW(1, 2);
        Kitty_std_noSI_noQS.SetNumPW(2, 2);
        Kitty_std_noSI_noQS.SetNumPW(3, 2);
        Kitty_std_noSI_noQS.SetSpin(0, 0);
        Kitty_std_noSI_noQS.SetSpin(1, 1);
        Kitty_std_noSI_noQS.SetSpin(2, 1);
        Kitty_std_noSI_noQS.SetSpin(3, 1);
        Kitty_std_noSI_noQS.SetChannelWeight(0, 3. / 12.);
        Kitty_std_noSI_noQS.SetChannelWeight(1, 1. / 12.);
        Kitty_std_noSI_noQS.SetChannelWeight(2, 3. / 12.);
        Kitty_std_noSI_noQS.SetChannelWeight(3, 5. / 12.);

        Kitty_std_noSI_noQS.RemoveShortRangePotential(); // remove the strong interaction potential, to have only the coulomb interaction and quantum statistics effects

        Kitty_std_noSI_noQS.KillTheCat();

        TGraph* graphColStd_noSI_noQS = new TGraph(nBins);
        for (int iBin=0; iBin<nBins; iBin++)
        {
            double k=Kitty_std_noSI_noQS.GetMomentum(iBin);
            double CF_val=Kitty_std_noSI_noQS.GetCorrFun(iBin);
            if (iBin==4) std::cout<<" standard no SI: r0: "<<r0<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
            graphColStd_noSI_noQS->SetPoint(iBin, k, CF_val);
        }
        g_stdCoulomb_noSI_noQS.push_back(graphColStd_noSI_noQS);

        CATS Kitty_std_noSI_noCO; //standard coulomb + qs only
        CATSparameters* cParSource4 = new CATSparameters(CATSparameters::tSource, 1, true);
        cParSource4->SetParameter(0, r0); 
        Kitty_std_noSI_noCO.SetMomBins(nBins, kMin, kMax);
        Kitty_std_noSI_noCO.SetAnaSource(GaussSource, *cParSource4); 
        Kitty_std_noSI_noCO.SetUseAnalyticSource(true); 
        Kitty_std_noSI_noCO.SetQ1Q2(0);
        Kitty_std_noSI_noCO.SetQuantumStatistics(true);
        Kitty_std_noSI_noCO.SetRedMass(mu12);

        Kitty_std_noSI_noCO.SetNumChannels(4);
        Kitty_std_noSI_noCO.SetNumPW(0, 3);
        Kitty_std_noSI_noCO.SetNumPW(1, 2);
        Kitty_std_noSI_noCO.SetNumPW(2, 2);
        Kitty_std_noSI_noCO.SetNumPW(3, 2);
        Kitty_std_noSI_noCO.SetSpin(0, 0);
        Kitty_std_noSI_noCO.SetSpin(1, 1);
        Kitty_std_noSI_noCO.SetSpin(2, 1);
        Kitty_std_noSI_noCO.SetSpin(3, 1);
        Kitty_std_noSI_noCO.SetChannelWeight(0, 3. / 12.);
        Kitty_std_noSI_noCO.SetChannelWeight(1, 1. / 12.);
        Kitty_std_noSI_noCO.SetChannelWeight(2, 3. / 12.);
        Kitty_std_noSI_noCO.SetChannelWeight(3, 5. / 12.);

        Kitty_std_noSI_noCO.RemoveShortRangePotential(); // remove the strong interaction potential, to have only the coulomb interaction and quantum statistics effects

        Kitty_std_noSI_noCO.KillTheCat();

        TGraph* graphColStd_noSI_noCO = new TGraph(nBins);
        for (int iBin=0; iBin<nBins; iBin++)
        {
            double k=Kitty_std_noSI_noCO.GetMomentum(iBin);
            double CF_val=Kitty_std_noSI_noCO.GetCorrFun(iBin);
            if (iBin==4) std::cout<<" standard no SI no C0: r0: "<<r0<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
            graphColStd_noSI_noCO->SetPoint(iBin, k, CF_val);
        }
        g_stdCoulomb_noSI_noCO.push_back(graphColStd_noSI_noCO);

        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            std::cout<<"Calculating for rScreen: "<<rScreen<<" fm"<<std::endl;
            CATS Kitty_Screened; //screened coulomb
            Kitty_Screened.SetMomBins(nBins, kMin, kMax);
            Kitty_Screened.SetQ1Q2(0);
            Kitty_Screened.SetCoulombScreening(true, rScreen*5.067731237e-3, nExpoSceen);
            Kitty_Screened.SetQuantumStatistics(true);
            DLM_CommonAnaFunctions AnalysisObject1;
            AnalysisObject1.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
            AnalysisObject1.SetUpCats_pipi(Kitty_Screened,"AV18","Gauss",0,0);
            Kitty_Screened.SetAnaSource(0, r0);
            Kitty_Screened.SetRedMass(mu12);
            Kitty_Screened.RemoveShortRangePotential();
            Kitty_Screened.KillTheCat();

            TGraph* graphColScreened = new TGraph(nBins);
            graphColScreened->SetName(Form("graph_CoulombScreened_r0_%.1f_rScreen_%.1f", r0, rScreen));
            for (int iBin=0; iBin<nBins; iBin++)
            {
                double k=Kitty_Screened.GetMomentum(iBin);
                double CF_val=Kitty_Screened.GetCorrFun(iBin);
                if (iBin==4) std::cout<<" screened: r0: "<<r0<<" rScreen: "<<rScreen<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
                graphColScreened->SetPoint(iBin, k, CF_val);
            }
            CFGraph_screenedCoulomb[iR0].push_back(graphColScreened);

            TGraph* graphColScreened_r = new TGraph(150);
            graphColScreened_r->SetName(Form("graph_CoulombScreened_r_rScreen_%.1f", rScreen));
            for(int indexR=0; indexR<150; indexR++)
            {
                double rad=0.1*indexR;
                Kitty_Screened.SetCoulombScreening(true, rScreen*5.067731237e-3, nExpoSceen);
                graphColScreened_r->SetPoint(indexR, rad, Kitty_Screened.EvaluateCoulombPotential(rad));
            }
            g_Coulomb_r_screened[iR0].push_back(graphColScreened_r);

            //screened coulomb + qs only
            CATSparameters* cParSource3 = new CATSparameters(CATSparameters::tSource, 1, true);
            cParSource3->SetParameter(0, r0); 

            CATS Kitty_screened_noSI;
            Kitty_screened_noSI.SetMomBins(nBins, kMin, kMax);
            Kitty_screened_noSI.SetAnaSource(GaussSource, *cParSource3);
            Kitty_screened_noSI.SetUseAnalyticSource(true);
            Kitty_screened_noSI.SetQ1Q2(0);
            Kitty_screened_noSI.SetCoulombScreening(true, rScreen*5.067731237e-3, nExpoSceen);
            Kitty_screened_noSI.SetQuantumStatistics(true);
            Kitty_screened_noSI.SetRedMass(mu12);

            Kitty_screened_noSI.SetNumChannels(4);
            Kitty_screened_noSI.SetNumPW(0, 3);
            Kitty_screened_noSI.SetNumPW(1, 2);
            Kitty_screened_noSI.SetNumPW(2, 2);
            Kitty_screened_noSI.SetNumPW(3, 2);
            Kitty_screened_noSI.SetSpin(0, 0);
            Kitty_screened_noSI.SetSpin(1, 1);
            Kitty_screened_noSI.SetSpin(2, 1);
            Kitty_screened_noSI.SetSpin(3, 1);
            Kitty_screened_noSI.SetChannelWeight(0, 3. / 12.);
            Kitty_screened_noSI.SetChannelWeight(1, 1. / 12.);
            Kitty_screened_noSI.SetChannelWeight(2, 3. / 12.);
            Kitty_screened_noSI.SetChannelWeight(3, 5. / 12.);

            Kitty_screened_noSI.RemoveShortRangePotential(); // remove the strong interaction potential, to have only the coulomb interaction and quantum statistics effects

            Kitty_screened_noSI.KillTheCat();

            TGraph* graphCol_noSI = new TGraph(nBins);
            graphCol_noSI->SetName(Form("graph_screened_noSI_r0_%.1f_rScreen_%.1f", r0, rScreen));
            for (int iBin=0; iBin<nBins; iBin++){
                double k=Kitty_screened_noSI.GetMomentum(iBin);
                double CF_val=Kitty_screened_noSI.GetCorrFun(iBin);
                if (iBin==4) std::cout<<" screened only: r0: "<<r0<<" rScreen: "<<rScreen<<" k: "<<k<<" CF: "<<CF_val<<std::endl;
                graphCol_noSI->SetPoint(iBin, k, CF_val);
            }
            g_screenedCoulomb[iR0].push_back(graphCol_noSI);
            delete cParSource3;
        }

    }
    // comparison
    std::vector<TCanvas*> canvases;
    std::vector<TCanvas*> canvases_onlyCoulomb;
    int ColorArray[] = {800,632,862,418,616,433,801};
    int markerArray[] = {21,20,33,23,25,34,29};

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

    for (int iR0=0; iR0<nR0; iR0++)
    {
        double r0=r0_values[iR0];
        TCanvas* canvas_only = new TCanvas(Form("canvas_Comparison_r0_%.2f", r0), Form("Comparison of CF only Coulomb for r0=%.2f fm", r0), 800, 600);
        canvas_only->cd();
        
        g_stdCoulomb_noSI_noQS[iR0]->SetLineColor(1);
        g_stdCoulomb_noSI_noQS[iR0]->SetLineWidth(2);
        g_stdCoulomb_noSI_noQS[iR0]->SetLineStyle(4);
        g_stdCoulomb_noSI_noQS[iR0]->SetTitle(Form("CF only Coloumb for r0=%.2f fm; k (MeV/c); C(k)", r0));
        g_stdCoulomb_noSI_noQS[iR0]->Draw("AL");
        g_stdCoulomb_noSI[iR0]->SetLineColor(1);
        g_stdCoulomb_noSI[iR0]->SetLineWidth(2);
        g_stdCoulomb_noSI[iR0]->SetLineStyle(1);
        g_stdCoulomb_noSI[iR0]->SetTitle(Form("CF only Coulomb + QS for r0=%.2f fm; k (MeV/c); C(k)", r0));
        g_stdCoulomb_noSI[iR0]->Draw("L SAME");

        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            g_screenedCoulomb[iR0][iRScreen]->SetLineColor(ColorArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetMarkerColor(ColorArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetMarkerStyle(markerArray[iRScreen]);
            g_screenedCoulomb[iR0][iRScreen]->SetMarkerSize(0.8);
            g_screenedCoulomb[iR0][iRScreen]->SetLineWidth(2);
            g_screenedCoulomb[iR0][iRScreen]->SetLineStyle(7);
            g_screenedCoulomb[iR0][iRScreen]->Draw("P SAME");
        }
        g_stdCoulomb_noSI_noCO[iR0]->SetLineColor(1);
        g_stdCoulomb_noSI_noCO[iR0]->SetLineWidth(2);
        g_stdCoulomb_noSI_noCO[iR0]->SetLineStyle(9);
        g_stdCoulomb_noSI_noCO[iR0]->SetTitle(Form("CF only Quantum statistics for r0=%.2f fm; k (MeV/c); C(k)", r0));
        g_stdCoulomb_noSI_noCO[iR0]->Draw("L SAME");
        TLegend* legend_only = new TLegend(0.6, 0.7, 0.9, 0.9);
        legend_only->AddEntry(g_stdCoulomb_noSI_noCO[iR0], "Only quantum statistics", "l");
        legend_only->AddEntry(g_stdCoulomb_noSI_noQS[iR0], "Only standard Coulomb", "l");
        legend_only->AddEntry(g_stdCoulomb_noSI[iR0], "QS + standard Coulomb", "l");
    
        for (int iRScreen=0; iRScreen<nRScreen; iRScreen++)
        {
            double rScreen=rScreen_values[iRScreen];
            legend_only->AddEntry(g_screenedCoulomb[iR0][iRScreen], Form(" QS + Screened Coulomb (rScreen=%.1f fm)", rScreen), "p");
        }
        legend_only->Draw();
        canvases_onlyCoulomb.push_back(canvas_only);
    }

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


    TFile* outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/PiplusPiplus_CoulombComparison.root", "RECREATE");
    outputFile->cd();
    for (size_t i = 0; i < canvases.size(); ++i)
    {        
        canvases[i]->Write();
        canvases_onlyCoulomb[i]->Write();
        canvases_onlyCoulomb_r[i]->Write();
    }
    outputFile->Close();
}