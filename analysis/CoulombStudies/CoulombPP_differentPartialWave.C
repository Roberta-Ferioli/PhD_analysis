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

void CATS_pp_AV181_SwaveOnly(CATS & Kitty, const bool & pwaves, const bool & dwaves) {
  //the 4 channels for pp are:
  //s=0: 1S0 + 3D1
  //s=1: 3P0
  //s=1: 3P1
  //s=1: 3P2
  //note that for s=0 the p-waves are Pauli blocked, for s=1 these are the s and d waves
  if (pwaves) {
    Kitty.SetNumChannels(4);
    if (dwaves) Kitty.SetNumPW(0, 3);
    else Kitty.SetNumPW(0, 1);
    Kitty.SetNumPW(1, 2);
    Kitty.SetNumPW(2, 2);
    Kitty.SetNumPW(3, 2);
    Kitty.SetSpin(0, 0);
    Kitty.SetSpin(1, 1);
    Kitty.SetSpin(2, 1);
    Kitty.SetSpin(3, 1);
    Kitty.SetChannelWeight(0, 3. / 12.);
    Kitty.SetChannelWeight(1, 1. / 12.);
    Kitty.SetChannelWeight(2, 3. / 12.);
    Kitty.SetChannelWeight(3, 5. / 12.);
  } else {
    //important: even with the p-waves switched off, physics wise the spin 1 state still exists and
    //the p-waves are there, just in there asymptotic state (free wave). To include this in the computation,
    //CATS still needs a second channel, even if it is `empty`!
    Kitty.SetNumChannels(2);
    if (dwaves) Kitty.SetNumPW(0, 3);
    else Kitty.SetNumPW(0, 1);
    Kitty.SetNumPW(1, 0);
    Kitty.SetSpin(0, 0);
    Kitty.SetSpin(1, 1);
    Kitty.SetChannelWeight(0, 1.0 / 4.0);
    Kitty.SetChannelWeight(1, 3.0 / 4.0);
//    Kitty.SetChannelWeight(0, 1.0 );
//    Kitty.SetChannelWeight(1, 0.0 );
  }
  //to set up the strong interaction, one can use the predefined functions available in DLM_Potentials.h
  //the main idea is to always pass the function fDlmPot but with different input parameters, based on which the interaction is set up automatically
  //this works not only for pp, but many other systems are included.
  //The fDlmPot is only used as an interface to easily use different potentials, that are hard coded in DLM_Potentials.h
  //Feel free to expand the data base of this file if you think others will benefit from it. For further details contact Dimi
  //The input parameters are by default 9 and are defined as follows:
  //0: potential flag (defines which potential to use, see the enumerators in DLM_Potentials.h for more info)
  //1: a second flag, that can be used if needed (depending on the definition of the potential)
  //2: total isospin
  //3: 2 x isospin of particle 1
  //4: 2 x isospin of particle 2
  //5: total spin
  //6: l quantum number
  //7: j quantum number
  CATSparameters cPars_pp_1S0(CATSparameters::tPotential, 8, true);
  cPars_pp_1S0.SetParameter(0, NN_ReidV8); //choose the AV18
  cPars_pp_1S0.SetParameter(1, v18_Coupled3P2); //default option, which takes the 3P2 channel from a coupled-channel computation, but in CATS only the first diagonal potential elements is used
  cPars_pp_1S0.SetParameter(2, 1);
  cPars_pp_1S0.SetParameter(3, 1);
  cPars_pp_1S0.SetParameter(4, 1);
  cPars_pp_1S0.SetParameter(5, 0);
  cPars_pp_1S0.SetParameter(6, 0);
  cPars_pp_1S0.SetParameter(7, 0);
  //copy all settings from cPars_pp_1S0, and just change quantum numbers s,l,j
  CATSparameters cPars_pp_3P0(cPars_pp_1S0);
  cPars_pp_3P0.SetParameter(5, 1);
  cPars_pp_3P0.SetParameter(6, 1);
  cPars_pp_3P0.SetParameter(7, 0);
  CATSparameters cPars_pp_3P1(cPars_pp_1S0);
  cPars_pp_3P1.SetParameter(5, 1);
  cPars_pp_3P1.SetParameter(6, 1);
  cPars_pp_3P1.SetParameter(7, 1);
  CATSparameters cPars_pp_3P2(cPars_pp_1S0);
  cPars_pp_3P2.SetParameter(5, 1);
  cPars_pp_3P2.SetParameter(6, 1);
  cPars_pp_3P2.SetParameter(7, 2);
  CATSparameters cPars_pp_1D2(cPars_pp_1S0);
  cPars_pp_1D2.SetParameter(5, 0);
  cPars_pp_1D2.SetParameter(6, 2);
  cPars_pp_1D2.SetParameter(7, 2);
  //plug in the strong potential for each channel and partial wave
  //the arguments are: #WhichChannel,#WhichPartialWave,#PotentialFunction,#PotentialParameters
  Kitty.SetShortRangePotential(0, 0, fDlmPot, cPars_pp_1S0);
  if (pwaves) {
    Kitty.SetShortRangePotential(1, 1, fDlmPot, cPars_pp_3P0);
    Kitty.SetShortRangePotential(2, 1, fDlmPot, cPars_pp_3P1);
    Kitty.SetShortRangePotential(3, 1, fDlmPot, cPars_pp_3P2);
  }
  if (dwaves) {
    Kitty.SetShortRangePotential(0, 2, fDlmPot, cPars_pp_1D2);
  }
  //if later on you would like to switch some contribution off, this can be done with:
  //Kitty.RemoveShortRangePotential(#WhichChannel,#WhichPartialWave);
}

void CoulombPP_differentPartialWave()
{
    const double massProton = ParticleMass::MassProton;
    const double mu12=massProton/2.; // m1*m2/(m1+m2)
    const int nBins=800;
    const double kMin=0.;
    const double kMax=100.;
    std::vector<double> r0_values= {1.25};//,2.,5.0,8.0,10.}; //fm
    //std::vector<double> rScreen_values={10.,20.,50.,75.,100.,150.,200.}; //fm
    std::vector<double> rScreen_values={15.,20.,50.,100.}; //fm
    double nExpoSceen=4.;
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
        CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
        cParSource->SetParameter(0, r0); 
        Kitty_Std.SetAnaSource(GaussSource, *cParSource);
        Kitty_Std.SetQ1Q2(1);
        Kitty_Std.SetQuantumStatistics(true);
        Kitty_Std.SetRedMass(mu12);
        CATS_pp_AV181_SwaveOnly(Kitty_Std, false, false); 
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
            CATSparameters* cParSource1 = new CATSparameters(CATSparameters::tSource, 1, true);
            cParSource1->SetParameter(0, r0); 
            Kitty_Screened.SetAnaSource(GaussSource, *cParSource1);
            Kitty_Screened.SetMomBins(nBins, kMin, kMax);
            CATS_pp_AV181_SwaveOnly(Kitty_Screened, false, false); 
            Kitty_Screened.SetCoulombScreening(true, rScreen, nExpoSceen);
            Kitty_Screened.SetQ1Q2(0);
            Kitty_Screened.SetQuantumStatistics(true);
            Kitty_Screened.SetRedMass(mu12);
            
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
            delete cParSource1;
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


    TFile* outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulombStudies/pp_CoulombComparisonOnlyS.root", "RECREATE");
    outputFile->cd();
    for (size_t i = 0; i < canvases.size(); ++i)
    {        
        canvases[i]->Write();
        //canvases_onlyCoulomb[i]->Write();
        canvases_onlyCoulomb_r[i]->Write();
    }
    outputFile->Close();
}