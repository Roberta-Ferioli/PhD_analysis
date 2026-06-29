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

#include "/home/feriorob/PhD_analysis/analysis/constants.h" // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc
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

void CATS_pp_AV181_SwaveOnly(CATS & Kitty, const bool & pwaves, const bool & dwaves);


void CF_proton_proton()
{
    const double massProton = ParticleMass::MassProton;
    const double mu=massProton/2.; // m1*m2/(m1+m2)
    const double SourceRadValue=1.249; //to do: use config file for this
    const double SourceRadValue_pL = 1.2;

    const double lambdaParGen = LambdaParameters_pp::LambdaPar_pp_Gen;
    const double lambdaParpp_lam = LambdaParameters_pp::LambdaPar_pp_lam;

    const int nBins=150;
    const double kMin=0.;
    const double kMax=600.;

    //********************************CF plambda ************************************
    CATS CF_plambda;
    CF_plambda.SetMomBins(nBins,kMin,kMax);
    CF_plambda.SetQ1Q2(0);
    CF_plambda.SetQuantumStatistics(false); 

    DLM_CommonAnaFunctions AnalysisObject_pL;
    AnalysisObject_pL.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
    TFile *InputFileRes_pl = new TFile("inputfiles/ALICE_pp_13TeV_MEpL.root");
    TH2F* hResolution_pl = (TH2F*)InputFileRes_pl -> Get("h_RESO_pL_MeV");
    AnalysisObject_pL.SetUpCats_pL(CF_plambda,"Chiral_Coupled_SPD","Gauss",0,0);//NLO 13 cutoff 600 spd waves
//    AnalysisObject_pL.SetUpCats_pL(CF_proton_proton,"Chiral_Coupled_SPD","Gauss",-11600,0);//LO 13 cutoff 600
    double CuspWeight = 0.33;//0.54 tiene in conto del picchettino 
    CF_plambda.SetChannelWeight(7,1./4.*CuspWeight);//1S0 SN(s) -> LN(s) // 
    CF_plambda.SetChannelWeight(8,3./4.*CuspWeight);//3S1 SN(s) -> LN(s)
    CF_plambda.SetChannelWeight(10,3./4.*CuspWeight);//3S1 SN(d) -> LN(s)
    CF_plambda.SetChannelWeight(13,3./20.*CuspWeight);//3D1 SN(d) -> LN(d)
    CF_plambda.SetChannelWeight(15,3./20.*CuspWeight);//3D1 SN(s) -> LN(d)
    CF_plambda.SetAnaSource(0, SourceRadValue_pL);
    CF_plambda.SetNotifications(CATS::nError);

    CF_plambda.KillTheCat();

    TGraph *gCF_plambda = new TGraph(nBins);
    for (size_t k_index=0; k_index < nBins; k_index++){
        double CFvalue = CF_plambda.GetCorrFun(k_index);
        double kstar_value = CF_plambda.GetMomentum(k_index);
        gCF_plambda->SetPoint(k_index, kstar_value, CFvalue);
    }

    DLM_Ck Ck_pL(1,0, CF_plambda);
    Ck_pL.Update();

    double lam_flat = (15.7+19.0+17.6)/(100-0.6);
    DLM_CkDecomposition CkDec_pL("pL",1,Ck_pL,NULL);
    CkDec_pL.AddContribution(0,lam_flat,DLM_CkDecomposition::cFeedDown);
    CkDec_pL.Update();

    TGraph *genModelGraph_pL = new TGraph(nBins);
    for (size_t k_index=0; k_index < nBins; k_index++){
        genModelGraph_pL->SetPoint(k_index,CkDec_pL.GetCk()->GetBinCenter(0,k_index),CkDec_pL.EvalCk(CkDec_pL.GetCk()->GetBinCenter(0,k_index)));
    }

    //***************************** CF pp *****************************************
    CATS KittyAV18;
    KittyAV18.SetMomBins(nBins,kMin,kMax);
    CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
    cParSource->SetParameter(0, SourceRadValue); 
    KittyAV18.SetAnaSource(GaussSource, *cParSource);

    KittyAV18.SetQ1Q2(1);
    KittyAV18.SetQuantumStatistics(true);
    KittyAV18.SetRedMass(mu);
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

    AnalysisObject.SetUpCats_pp(KittyAV18,"AV18","Gauss",0,0);
    KittyAV18.SetAnaSource(0, SourceRadValue);
    //KittyAV18.SetAnaSource(GaussSource, cParSource);
    //KittyAV18.SetNotifications(CATS::nError);
    CATS_pp_AV181_SwaveOnly(KittyAV18, true, true);

    KittyAV18.KillTheCat();

    //build graphs without decomposition
    TGraph* gCF_Gen = new TGraph(nBins);
    //TGraph* gCF_Gen_lambdaPar = new TGraph(nBins);
    for (size_t k_index=0; k_index < nBins; k_index++){
        double CFvalue = KittyAV18.GetCorrFun(k_index);
        double kstar_value = KittyAV18.GetMomentum(k_index);
        gCF_Gen->SetPoint(k_index, kstar_value, CFvalue);
    }

    //decomposition
    DLM_Ck Ck_pp(1,8, KittyAV18);      /*DLM_Ck Ck_pp_no_res(1,8, KittyAV18);Ck_pp_no_res.Update();DLM_Ck Ck_pp_pL(1,8, KittyAV18)Ck_pp_pL.Update();*/
    Ck_pp.Update();   

    double lambdaParFlat = 1.-lambdaParGen-lambdaParpp_lam- 0.011;

    TFile *InputFileME = new TFile("inputfiles/CFOutput_pp.root"); 

    TH1F *hPhaseSpace = (TH1F*)((TList*)((TList*)InputFileME->Get("PairDist"))
                  ->FindObject("Pair"))
                  ->FindObject("MEDist_Particle0_Particle0_clone");
    if (!hPhaseSpace) {
        std::cerr << "Error: Histogram 'PairDist/Pair/MEDist_Particle0_Particle0_clone' not found in file." << std::endl;
    }
    hPhaseSpace->GetXaxis()->SetLimits(hPhaseSpace->GetXaxis()->GetXmin()*1000.,hPhaseSpace->GetXaxis()->GetXmax()*1000.);

    TFile *InputFileRes = new TFile("inputfiles/ALICE_pp_13TeV_MEpp.root");
    TFile *InputFileResidual_pL = new TFile("inputfiles/Decay_matrices_2020.root");
    TH2F *hResidual_pp_pL = (TH2F*)InputFileResidual_pL -> Get("hRes_pp_pL");
    TH2F* hResolution_pp = (TH2F*)InputFileRes -> Get("h_RESO_pp_MeV");

    DLM_CkDecomposition CkDec_pp_Tot("pp",3,Ck_pp,hResolution_pp);

    DLM_CkDecomposition CkDec_pp_onlyPL_flat("pp",2,Ck_pp,hResolution_pp);
    DLM_CkDecomposition CkDec_pp_noSmering_noResiduals("pp",1,Ck_pp,NULL);
    

    CkDec_pp_Tot.AddContribution(0,lambdaParFlat,DLM_CkDecomposition::cFeedDown);
    CkDec_pp_Tot.AddContribution(1,lambdaParpp_lam,DLM_CkDecomposition::cFeedDown,&CkDec_pL,hResidual_pp_pL);
    CkDec_pp_Tot.AddContribution(2,0.011,DLM_CkDecomposition::cFake);
    CkDec_pp_Tot.Update();
    CkDec_pp_Tot.AddPhaseSpace(0,hPhaseSpace);
    CkDec_pp_Tot.Update();

    CkDec_pp_onlyPL_flat.AddContribution(0,lambdaParFlat,DLM_CkDecomposition::cFeedDown);
    CkDec_pp_onlyPL_flat.AddContribution(1,lambdaParpp_lam,DLM_CkDecomposition::cFeedDown,&CkDec_pL,hResidual_pp_pL);
    CkDec_pp_onlyPL_flat.Update();

    CkDec_pp_noSmering_noResiduals.AddContribution(0,lambdaParFlat,DLM_CkDecomposition::cFeedDown);
    CkDec_pp_noSmering_noResiduals.Update();

    CkDec_pp_onlyPL_flat.AddPhaseSpace(0,hPhaseSpace);
    CkDec_pp_noSmering_noResiduals.AddPhaseSpace(0,hPhaseSpace);
    CkDec_pp_onlyPL_flat.Update();
    CkDec_pp_noSmering_noResiduals.Update();

    std::string fitType = "all"; //pol0, pol1, pol2, pol3, all
    const int n_fit = (fitType == "all") ? 4 : 1;
    auto FitArray = new TF1*[n_fit];
    auto baseFitArray = new TF1*[n_fit];
    

    //building the graph with decomposition
    TGraph* gCF_feeddown = new TGraph(nBins);
    TGraph* gCF_feeddown_no_res = new TGraph(nBins);
    TGraph* gCF_feeddown_pL = new TGraph(nBins);
    
    for (size_t k_index=0; k_index < nBins; k_index++){
        gCF_feeddown->SetPoint(k_index,CkDec_pp_onlyPL_flat.GetCk()->GetBinCenter(0,k_index),CkDec_pp_onlyPL_flat.EvalCk(CkDec_pp_onlyPL_flat.GetCk()->GetBinCenter(0,k_index)));
        gCF_feeddown_no_res->SetPoint(k_index,CkDec_pp_noSmering_noResiduals.GetCk()->GetBinCenter(0,k_index),CkDec_pp_noSmering_noResiduals.EvalCk(CkDec_pp_noSmering_noResiduals.GetCk()->GetBinCenter(0,k_index)));
        gCF_feeddown_pL->SetPoint(k_index,CkDec_pp_Tot.GetCk()->GetBinCenter(0,k_index),CkDec_pp_Tot.EvalCk(CkDec_pp_Tot.GetCk()->GetBinCenter(0,k_index)));
    }
    
    //Add baseline to fit
    TH1F *hData = (TH1F*)InputFileME -> Get("hCk_ReweightedMeV_0");
    TGraphErrors *gData = HistToGraph(hData, kMin, kMax, nBins);
    SetGraphInfo(gData, kBlack, 20, 1.0,0.,600.,"Data", "k* (MeV/c)", "C(k*)");
    double kfitMin = 4.01;
    double kfitMax = 375; // from Mathis PhD thesis
    int colorArray[4] = {632,616,600,851}; // red, magenta, blue, cyan
    std::vector<TGraph*> GraphArray(n_fit, nullptr);

    DLM_CkDecomposition* GraphForFit; 
    GraphForFit = &CkDec_pp_Tot; 

    //************fit with different polynomials
    int fit_index = 0; 
    TF1* fit_pol0 = nullptr;

    if (fitType == "pol0" || fitType == "all") {
        TF1* pol0_fit_nosignal = new TF1("pol0_fit_nosignal","[0]", 300, kMax);
        pol0_fit_nosignal->SetParameter(0,1.);
        //gData->Fit(pol0_fit_nosignal,"Q, S, N, R, M");
        double baseline = pol0_fit_nosignal->GetParameter(0);
        baseFitArray[fit_index] = pol0_fit_nosignal;

        pol0_fit_nosignal->GetChisquare();
        pol0_fit_nosignal->GetNDF();
        cout<<"Chi2/NDF for fit with pol0 in signal-free region: "<<pol0_fit_nosignal->GetChisquare()<<"/"<<pol0_fit_nosignal->GetNDF()<<std::endl;
        //delete pol0_fit_nosignal;
        fit_pol0 = new TF1(
            "pol0",
            [GraphForFit](double* y, double* par) {
                double Mom = *y;
                return par[0]*GraphForFit->EvalCk(Mom);
                },
            kfitMin, kfitMax, 1
        );
        //fit_pol0->FixParameter(0,baseline);
        gData->Fit(fit_pol0,"Q, S, N, R, M");

        double chi2= fit_pol0->GetChisquare();
        int ndf = fit_pol0->GetNDF();
        std::cout<<"Chi2/NDF for fit with pol0 baseline: "<<chi2<<"/"<<ndf<<" = "<<chi2/ndf<<std::endl;

        FitArray[fit_index] = fit_pol0;
        GraphArray[fit_index] = FitToGraph(fit_pol0, kfitMin, kfitMax, nBins);
        SetGraphInfo(GraphArray[fit_index], 600, 20, 1.0,0.,600.,"Fit with pol0 baseline", "k* (MeV/c)", "C(k*)");
        fit_index++;
    }

    TF1* fit_pol1 = nullptr;
    if (fitType == "pol1" || fitType == "all") {
        TF1* pol1_fit_nosignal = new TF1("pol1_fit_nosignal","[0]+[1]*x", 300, kMax);
        //gData->Fit(pol1_fit_nosignal,"Q, S, N, R, M");
        //pol1_fit_nosignal->SetParameter(0,1.);
        double baseline = pol1_fit_nosignal->GetParameter(0);
        double slope = pol1_fit_nosignal->GetParameter(1);
        std::cout<<"Baseline from fit with pol1 in signal-free region: "<<baseline<<std::endl;
        std::cout<<"Slope from fit with pol1 in signal-free region: "<<slope<<std::endl;
        baseFitArray[fit_index] = pol1_fit_nosignal;
        //delete pol1_fit_nosignal;
        fit_pol1 = new TF1(
            "pol1",
            [GraphForFit](double* x, double* par) {
                double Mom = x[0];
                return (par[0]+par[1]*Mom)*GraphForFit->EvalCk(Mom);
                },
            kfitMin, kfitMax, 2
        );
        
        //fit_pol1->FixParameter(0,baseline);
        //fit_pol1->FixParameter(1,slope);

        gData->Fit(fit_pol1,"Q, S, N, R, M");  
        double chi2= fit_pol1->GetChisquare();
        int ndf = fit_pol1->GetNDF();
        std::cout<<"Chi2/NDF for fit with pol1 baseline: "<<chi2<<"/"<<ndf<<" = "<<chi2/ndf<<std::endl;

        FitArray[fit_index] = fit_pol1;    
        GraphArray[fit_index] = FitToGraph(fit_pol1, kfitMin, kfitMax, nBins);
        SetGraphInfo(GraphArray[fit_index], 600, 20, 1.0,0.,600.,"Fit with pol1 baseline", "k* (MeV/c)", "C(k*)");
        fit_index++;
    }

    TF1* fit_pol2 = nullptr;
    if (fitType == "pol2" || fitType == "all") {
        TF1* pol2_fit_nosignal = new TF1("pol2_fit_nosignal","[0]+[1]*x+[2]*x*x", 300, kMax);
        pol2_fit_nosignal->SetParameter(0,1.);
        gData->Fit(pol2_fit_nosignal,"Q, S, N, R, M");
        baseFitArray[fit_index] = pol2_fit_nosignal;
        double baseline = pol2_fit_nosignal->GetParameter(0);
        double slope = pol2_fit_nosignal->GetParameter(1);
        double quad = pol2_fit_nosignal->GetParameter(2);

        double baseline_err = pol2_fit_nosignal->GetParError(0);
        double slope_err = pol2_fit_nosignal->GetParError(1);
        double quad_err = pol2_fit_nosignal->GetParError(2);
        std::cout<<"Baseline from fit with pol2 in signal-free region: "<<baseline<<std::endl;
        std::cout<<"Slope from fit with pol2 in signal-free region: "<<slope<<std::endl;
        std::cout<<"Quadratic term from fit with pol2 in signal-free region: "<<quad<<std::endl;
        //delete pol2_fit_nosignal;
        fit_pol2 = new TF1(
            "pol2",
            [GraphForFit](double* x, double* par) {
                double Mom = x[0];
                return (par[0]+par[1]*Mom+par[2]*Mom*Mom)*GraphForFit->EvalCk(Mom);
                },
            kfitMin, kfitMax, 3
        );
        fit_pol2->FixParameter(0,baseline);
        fit_pol2->FixParameter(1,slope);
        fit_pol2->FixParameter(2,quad);
        fit_pol2->SetParLimits(0,baseline-2*baseline_err, baseline+2*baseline_err);
        fit_pol2->SetParLimits(1,slope-2*slope_err, slope+2*slope_err);
        fit_pol2->SetParLimits(2,quad-2*quad_err, quad+2*quad_err);

        gData->Fit(fit_pol2,"Q, S, N, R, M");
        double chi2= fit_pol2->GetChisquare();
        int ndf = fit_pol2->GetNDF();
        std::cout<<"Chi2/NDF for fit with pol2 baseline: "<<chi2<<"/"<<ndf<<" = "<<chi2/ndf<<std::endl;
        GraphArray[fit_index] = FitToGraph(fit_pol2, kfitMin, kfitMax, nBins);
        FitArray[fit_index] = fit_pol2;
        SetGraphInfo(GraphArray[fit_index], 600, 20, 1.0,0.,600.,"Fit with pol2 baseline", "k* (MeV/c)", "C(k*)");
        fit_index++;
    }

    TF1* fit_pol3 = nullptr;
    if (fitType == "pol3" || fitType == "all") {
        TF1* pol3_fit_nosignal = new TF1("pol3_fit_nosignal","[0]+[1]*x+[2]*x*x+[3]*x*x*x", 300, kMax);
        //TF1* pol3_fit_nosignal = new TF1("pol3_fit_nosignal","[0]+[1]*x*x+[2]*x*x*x", 300, kMax);
        //pol3_fit_nosignal->FixParameter(1, 0.);
        gData->Fit(pol3_fit_nosignal,"Q, S, N, R, M");
        double chi2plo3_fit_nosignal = pol3_fit_nosignal->GetChisquare();
        int ndffit_pol3_nosignal = pol3_fit_nosignal->GetNDF();
        cout<<"Chi2/NDF for fit with pol3 in signal-free region: "<<chi2plo3_fit_nosignal<<"/"<<ndffit_pol3_nosignal<<" = "<<chi2plo3_fit_nosignal/ndffit_pol3_nosignal<<std::endl;
        baseFitArray[fit_index] = pol3_fit_nosignal;
        double baseline = pol3_fit_nosignal->GetParameter(0);
        double baseline_err = pol3_fit_nosignal->GetParError(0);
        double slope = pol3_fit_nosignal->GetParameter(1);
        double slope_err = pol3_fit_nosignal->GetParError(1);
        double quad = pol3_fit_nosignal->GetParameter(2);
        double quad_err = pol3_fit_nosignal->GetParError(2);
        double cubic = pol3_fit_nosignal->GetParameter(3);
        double cubic_err = pol3_fit_nosignal->GetParError(3);
        std::cout<<"Baseline from fit with pol3 in signal-free region: "<<baseline<<std::endl;
        std::cout<<"Slope from fit with pol3 in signal-free region: "<<slope<<std::endl;
        std::cout<<"Quadratic term from fit with pol3 in signal-free region: "<<quad<<std::endl;
        std::cout<<"Cubic term from fit with pol3 in signal-free region: "<<cubic<<std::endl;
        //delete pol3_fit_nosignal;
        fit_pol3 = new TF1(
            "pol3",
            [GraphForFit](double* x, double* par) {
                double Mom = x[0];
                return (par[0]+par[1]*Mom+par[2]*Mom*Mom+par[3]*Mom*Mom*Mom)*GraphForFit->EvalCk(Mom);
                //return (par[0]+par[1]*Mom*Mom+par[2]*Mom*Mom*Mom)*GraphForFit->EvalCk(Mom);
                },
            kfitMin, kfitMax, 4
        );
        fit_pol3->FixParameter(0,baseline);
        //fit_pol3->FixParameter(1,slope);
        fit_pol3->FixParameter(1,quad);
        //fit_pol3->FixParameter(2,quad);
        //fit_pol3->FixParameter(3,cubic);
        fit_pol3->FixParameter(2,cubic);
        fit_pol3->SetParLimits(0,baseline-2*baseline_err, baseline+2*baseline_err);
        fit_pol3->SetParLimits(1,slope-2*slope_err, slope+2*slope_err);
        fit_pol3->SetParLimits(2,quad-2*quad_err, quad+2*quad_err);
        fit_pol3->SetParLimits(3,cubic-2*cubic_err, cubic+2*cubic_err);
        gData->Fit(fit_pol3,"Q, S, N, R, M");
        double chi2= fit_pol3->GetChisquare();
        int ndf = fit_pol3->GetNDF();
        std::cout<<"Chi2/NDF for fit with pol3 baseline: "<<chi2<<"/"<<ndf<<" = "<<chi2/ndf<<std::endl;
        GraphArray[fit_index] = FitToGraph(fit_pol3, kfitMin, kfitMax, nBins);
        FitArray[fit_index] = fit_pol3;
        SetGraphInfo(GraphArray[fit_index], 600, 20, 1.0,0.,600.,"Fit with pol3 baseline", "k* (MeV/c)", "C(k*)");
        fit_index++;
    }
    

    // Plotting and set graphs configurations
    SetGraphInfo(gCF_Gen, kBlack, 20, 1.0,0.,600.,"Genuine CF", "k* (MeV/c)", "C(k*)",9);
    //SetGraphInfo(gCF_Gen_lambdaPar, kOrange, 20, 1.0,0.,600.,"Genuine CF with lambda parameter", "k* (MeV/c)", "C(k*)");
    SetGraphInfo(gCF_feeddown, kBlue, 20, 1.0,0.,600.,"CF with feed-down and smearing", "k* (MeV/c)", "C(k*)",9);
    SetGraphInfo(gCF_feeddown_no_res, kViolet, 20, 1.0,0.,600.,"CF with feed-down and no smearing", "k* (MeV/c)", "C(k*)", 9);
    SetGraphInfo(gCF_feeddown_pL, kSpring-1, 20, 0.5,0.,600.,"CF with feed-down from p#Lambda and smearing", "k* (MeV/c)", "C(k*)");

    
    TFile* outFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/proton_proton_CF_noFixPar.root","recreate");
    outFile->cd();
    TCanvas* cCF = new TCanvas("cCF","cCF",800,600);
    gCF_Gen->SetLineColor(kBlue);
    gCF_Gen->Draw("AL");
    
    //gCF_Gen_lambdaPar->Draw("P same");
    gCF_feeddown_no_res->SetLineColor(kViolet);
    gCF_feeddown_no_res->Draw("L same");
    gCF_feeddown->SetLineColor(kRed);
    gCF_feeddown->Draw("L same");
    gCF_feeddown_pL->SetLineColor(kSpring-1);
    gCF_feeddown_pL->Draw("L same");
    cCF->BuildLegend();
    cCF->Write("cCF");
    TCanvas* cFit = new TCanvas("cFit","cFit",800,600);
    for (int i=0; i<fit_index; i++){
        FitArray[i]->SetLineColor(632);
        FitArray[i]->SetLineStyle(9);
        FitArray[i]->SetLineWidth(3);

        baseFitArray[i]->SetLineColor(797);
        baseFitArray[i]->SetLineStyle(2);
        baseFitArray[i]->SetLineWidth(3);
    }
    if(fitType != "all"){
        cFit->cd();
        gData->Draw("AP");
        GraphArray[0]->Draw("P same");
        TLegend* legendFit = new TLegend(0.6,0.7,0.9,0.9);
        legendFit->AddEntry(gData,"Data","P");
        legendFit->AddEntry(GraphArray[0],Form("Fit with %s baseline",fitType.c_str()),"P");
        legendFit->Draw();
    }
    else{
        cFit->Divide(2,2);
        for(int i=0; i<n_fit; i++){
            cFit->cd(i+1);
            gData->Draw("AP");
            GraphArray[i]->Draw("L same");
            FitArray[i]->Draw("L same");
            baseFitArray[i]->Draw("L same");
            gCF_feeddown_pL->SetLineStyle(1);
            gCF_feeddown_pL->Draw("L same");
            TLegend* legendFit = new TLegend(0.6,0.7,0.9,0.9);
            legendFit->AddEntry(gData,"Data","P");
            legendFit->AddEntry(GraphArray[i],Form("CF model * baseline", (fitType == "all") ? Form("pol%d",i) : fitType.c_str()),"L");
            legendFit->AddEntry(gCF_feeddown_pL,"CF Model","L");
       
            legendFit->AddEntry(baseFitArray[i],Form("Baseline prefit %s", (fitType == "all") ? Form("pol%d",i) : fitType.c_str()),"L");
            legendFit->AddEntry(FitArray[i],Form("%s baseline function", (fitType == "all") ? Form("pol%d",i) : fitType.c_str()),"L");
            legendFit->Draw();
        }   
    }
    cFit->Write("cFit");
 
    gCF_plambda->Write("gCFPL");
    gData->Write("gData");
    genModelGraph_pL->Write("gGenModel_pL");
    //GraphArray[3]->SetName("gFit_pol3");
    //GraphArray[3]->Write("gFit_pol3");
    outFile->Close();

    cout<<"done"<<endl;
}




void CATS_pp_AV181_SwaveOnly(CATS & Kitty, const bool & pwaves, const bool & dwaves) {
  //the 4 channels for pp are:
  //s=0: 1S0 + 1D2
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



