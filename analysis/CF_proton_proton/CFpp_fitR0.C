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



/*void SetParValues(TRandom &rand, std::vector<double> &lambda_variations, double &lGenCoeff, double &lppLamCoeff, double &lFlatCoeff, double &lFakeCoeff, double &r0_val, bool indip_var=true){
    int size = lambda_variations.size();
    if(indip_var){
        lGenCoeff=lambda_variations[rand.Integer(size)];
        lppLamCoeff=lambda_variations[rand.Integer(size)];
        lFlatCoeff=lambda_variations[rand.Integer(size)];
        lFakeCoeff=lambda_variations[rand.Integer(size)];
        r0_val = r0_variations[rand.Integer(43)];
    }
    else{
        lGenCoeff=lambda_variations[rand.Integer(size)];
        lppLamCoeff=lGenCoeff;
        lFlatCoeff=lGenCoeff;
        lFakeCoeff=lGenCoeff;
        r0_val = r0_variations[rand.Integer(43)];
    }
}*/



void CFpp_fitR0() // "main" function
{
    const double massProton = ParticleMass::MassProton;
    const double mu12=massProton/2.; // m1*m2/(m1+m2)
    const double SourceRadValue_pL = 1.2;

    const double lParGen = LambdaParameters_pp::LambdaPar_pp_Gen;
    const double lParpp_lam = LambdaParameters_pp::LambdaPar_pp_lam;
    const double lParFlat = LambdaParameters_pp::LambdaPar_pp_Flat;
    const double lParFake = LambdaParameters_pp::LambdaPar_pp_Fake;

    const int nBins=250;
    const double kMin=0.;
    const double kMax=1000.;

    //******************* input files *************************
    //plambda
    DLM_CommonAnaFunctions AnalysisObject_pL;
    AnalysisObject_pL.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
    TFile *InputFileRes_pl = new TFile("inputfiles/ALICE_pp_13TeV_MEpL.root");
    TH2F* hResolution_pl = (TH2F*)InputFileRes_pl -> Get("h_RESO_pL_MeV"); //resolution matrix for pL

    //pp
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
    TFile *InputFileME = new TFile("inputfiles/CFOutput_pp.root"); 
    TH1F *hPhaseSpace = (TH1F*)((TList*)((TList*)InputFileME->Get("PairDist"))
                  ->FindObject("Pair"))
                  ->FindObject("MEDist_Particle0_Particle0_clone");
    if (!hPhaseSpace) {
        std::cerr << "Error: Histogram 'PairDist/Pair/MEDist_Particle0_Particle0_clone' not found in file." << std::endl;
    }
    hPhaseSpace->GetXaxis()->SetLimits(hPhaseSpace->GetXaxis()->GetXmin()*1000.,hPhaseSpace->GetXaxis()->GetXmax()*1000.);

    TFile *InputFileRes = new TFile("inputfiles/ALICE_pp_13TeV_MEpp.root");
    TFile *InputFileResidual_pL = new TFile("inputfiles/Decay_matrices_2020.root"); //residual matrix for feed-down from pL to pp
    TH2F *hResidual_pp_pL = (TH2F*)InputFileResidual_pL -> Get("hRes_pp_pL");
    TH2F* hResolution_pp = (TH2F*)InputFileRes -> Get("h_RESO_pp_MeV"); //resolution matrix for pp

    TH1F *hData = (TH1F*)InputFileME -> Get("hCk_ReweightedMeV_0"); //data histogram for pp
    hData->SetName("hData");
    TGraphErrors *gData = HistToGraph(hData, kMin, kMax, nBins);
    gData->SetName("gData");

    //***************************** CF plambda *****************************************
    CATS CF_plambda;
    CF_plambda.SetMomBins(nBins,kMin,kMax);
    CF_plambda.SetQ1Q2(0);
    CF_plambda.SetQuantumStatistics(false);
    AnalysisObject_pL.SetUpCats_pL(CF_plambda,"Chiral_Coupled_SPD","Gauss",0,0);

    double CuspWeight = 0.33;//0.54 to take account of peak
    CF_plambda.SetChannelWeight(7,1./4.*CuspWeight);//1S0 SN(s) -> LN(s) // 
    CF_plambda.SetChannelWeight(8,3./4.*CuspWeight);//3S1 SN(s) -> LN(s)
    CF_plambda.SetChannelWeight(10,3./4.*CuspWeight);//3S1 SN(d) -> LN(s)
    CF_plambda.SetChannelWeight(13,3./20.*CuspWeight);//3D1 SN(d) -> LN(d)
    CF_plambda.SetChannelWeight(15,3./20.*CuspWeight);//3D1 SN(s) -> LN(d)
    CF_plambda.SetAnaSource(0, SourceRadValue_pL);
    CF_plambda.SetNotifications(CATS::nError);

    CF_plambda.KillTheCat();
    DLM_Ck Ck_pL(1,0, CF_plambda);
    Ck_pL.Update();

    double lam_flat = (15.7+19.0+17.6)/(100-0.6);
    DLM_CkDecomposition CkDec_pL("pL",1,Ck_pL,NULL);
    CkDec_pL.AddContribution(0,lam_flat,DLM_CkDecomposition::cFeedDown);
    CkDec_pL.Update();

    //***************************** CF pp with variations on lPars and r0 *****************************************
    //std::vector<double> lambda_variations = {0.9, 1.0, 1.1}; //10% variations on lambda parameters
    const int n_r0var=34; // for start evaluation
    //const int n_r0var=16; // after posterior results
    //double r0_variations[n_r0var] = {1.19, 1.20, 1.21, 1.215, 1.22, 1.225, 1.23,1.232, 1.234, 1.236, 1.238, 1.24, 1.242, 1.244, 1.246, 1.248, 1.25, 1.252, 1.254, 1.256, 1.258, 1.26, 1.262, 1.264, 1.266, 1.268, 1.27, 1.275, 1.28, 1.285, 1.29, 1.295, 1.3, 1.31, 1.32, 1.33, 1.34, 1.35, 1.36,1.37, 1.38,1.39, 1.40}; //
    //double r0_variations[n_r0var] ={1.23,1.232, 1.234, 1.236, １.
    //const int n_r0var=1;
    //double r0_variations[n_r0var] ={1.23};  
    double r0_variations[n_r0var] ={1.20,1.205,1.21,1.215,1.22,1.225,1.23,1.235,1.24,1.245,1.25,1.255,1.26,1.265,1.27,1.275,1.28,1.285,1.29,1.295,1.3,1.305,1.31,1.315,1.32,1.325,1.33,1.335,1.34,1.345,1.35, 1.355, 1.36, 1.365}; // variations of r0 to test in the fit
    std::vector<double> lambda_variations = {0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1.0,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1}; //10% variations on lambda parameters
    int nRep=lambda_variations.size();
    TH2F* hChi2Map = new TH2F("hChi2Map","Chi2 map for variations of r0 and lambda parameters; r0 (fm); lambda variation", n_r0var, 1.1975, 1.3675, nRep, 0.895, 1.105); // to store the chi2 values for each variation of r0 and lambda parameters, for the posterior evaluation
    
    //TRandom3 rand(2); //fixed seed for reproducibility
     //3;// or -+1 or 0 for lambdaPar
     // to store the chi2 values for each variation of r0 and lambda parameters


    double r0_val=0;
    /*double lGenCoeff=0;
    double lppLamCoeff=0;
    double lFlatCoeff=0;
    double lFakeCoeff=0;*/
    double lCoeff=0.;
    
    double LGenVal=0;
    double LppLVal=0;
    double LFlatVal=0;
    double LFakeVal=0;

    double kfitMin = 0;
    double kfitMax = 375.;
    TFile *outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2Map.root", "RECREATE");
    outputFile->cd();

    TF1 * pol3_nolinear = new TF1("pol3_nolinear", "[0]+[1]*x*x/1000000.+[2]*x*x*x/1000000000.+[3]*x/1000.", 300., 800.);  // baseline fit
    pol3_nolinear->SetParameter(0,1.);
    gData->Fit(pol3_nolinear,"R, M,Q,N");
    double bkg_baseline = pol3_nolinear->GetParameter(0);
    double bkg_quad = pol3_nolinear->GetParameter(1);
    double bkg_cubic = pol3_nolinear->GetParameter(2);
    double bkg_linear = pol3_nolinear->GetParameter(3);

    double bkg_baseline_err = pol3_nolinear->GetParError(0);
    double bkg_quad_err = pol3_nolinear->GetParError(1);
    double bkg_cubic_err = pol3_nolinear->GetParError(2);
    double bkg_linear_err = pol3_nolinear->GetParError(3); // refit to get the correct chi2 for the baseline fit, which will be used in the posterior evaluation
    gData->Write("gPrefitData");
    std::cout<<"Baseline fit parameters: "<<std::endl;
    std::cout<<"Baseline: "<<bkg_baseline<<" +/- "<<bkg_baseline_err<<std::endl;
    std::cout<<"Quadratic: "<<bkg_quad<<" +/- "<<bkg_quad_err<<std::endl;
    std::cout<<"Cubic: "<<bkg_cubic<<" +/- "<<bkg_cubic_err<<std::endl;
    std::cout<<"Linear: "<<bkg_linear<<" +/- "<<bkg_linear_err<<std::endl;
    //pol3_nolinear->SetLineColor(kRed);
    //fitFunctions.push_back(pol3_nolinear); // store the baseline fit function for later use in plotting

    /*vector<TGraph*> fitGraphs; // to store the fit graphs for each variation, if needed for later analysis
    vector<TGraph*> modelGraphs; // to store the generated CF graphs for each variation, if needed for later analysis
    vector<TF1*> fitFunctions; // to store the fit functions for each variation, if needed for later analysis */
    bool indip_var=false; // if true, vary lambda parameters and r0 independently, otherwise vary them together in a correlated way (for example, by varying the lambda parameters and r0 together according to a flat distribution of the lambda parameters, as done in the current implementation)
    
    TGraph *gPosterior_r0 = new TGraph(); // to store the posterior distribution of r0 values after the variations

    TGraphErrors *Par0prefit = new TGraphErrors(); 
    TGraphErrors *Par1prefit = new TGraphErrors(); 
    TGraphErrors *Par2prefit = new TGraphErrors(); 
    TGraphErrors *Par3prefit = new TGraphErrors(); 

    TGraphErrors *par0FitLam0 = new TGraphErrors();
    TGraphErrors *par0FitLamm = new TGraphErrors();
    TGraphErrors *par0FitLamp = new TGraphErrors();
    TGraphErrors *par1FitLam0 = new TGraphErrors();
    TGraphErrors *par1FitLamm = new TGraphErrors();
    TGraphErrors *par1FitLamp = new TGraphErrors();
    TGraphErrors *par2FitLam0 = new TGraphErrors();
    TGraphErrors *par2FitLamm = new TGraphErrors();
    TGraphErrors *par2FitLamp = new TGraphErrors();
    TGraphErrors *par3FitLam0 = new TGraphErrors();
    TGraphErrors *par3FitLamm = new TGraphErrors();
    TGraphErrors *par3FitLamp = new TGraphErrors();

    // loop over variations of r0 and lambda parameters, compute the CF for each variation,

    for(int index_r=0; index_r<n_r0var; index_r++){
        r0_val = r0_variations[index_r];
        double posterior_sum = 0;
        CATS CF_pp_gen;
        CF_pp_gen.SetMomBins(nBins, kMin, kMax);
        CF_pp_gen.SetQ1Q2(1);
        CF_pp_gen.SetQuantumStatistics(true);
        DLM_CommonAnaFunctions AnalysisObject;
        AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
        Use_P_D_waves(CF_pp_gen, true, true);// true true means p- and d-wabes included
        AnalysisObject.SetUpCats_pp(CF_pp_gen,"AV18","Gauss",0,0);
        CF_pp_gen.SetAnaSource(0, r0_val);
        CF_pp_gen.KillTheCat();
        DLM_Ck Ck_pp(1,8, CF_pp_gen);
        Ck_pp.Update();
        for(int index_rep=0; index_rep<nRep; index_rep++){
            std::cout<<"Starting repetition "<<index_rep+1<<" out of "<<nRep<<"for r0 = "<<r0_val<<std::endl;
            //SetParValues(rand, lambda_variations, lGenCoeff, lppLamCoeff, lFlatCoeff, lFakeCoeff,r0_val, indip_var);
            lCoeff = lambda_variations[index_rep];
            LppLVal=lCoeff*lParpp_lam;
            LFlatVal=lCoeff*lParFlat;
            LFakeVal=lCoeff*lParFake;
            if(LFakeVal+LppLVal+LFlatVal>1) { // no physics case
                LFakeVal = lParFake;
                LppLVal = lParpp_lam;
                LFlatVal = lParFlat;
            }
            LGenVal = 1. - LFakeVal - LppLVal - LFlatVal; // to ensure that the sum of the lambda parameters is 1, we fix the fake lambda to be the complement of the others, to high variation of 10% on lGen
           
          

            DLM_CkDecomposition CkDec_pp("pp",3,Ck_pp,hResolution_pp);

            CkDec_pp.AddContribution(0,LppLVal,DLM_CkDecomposition::cFeedDown,&CkDec_pL,hResidual_pp_pL);//this is how you add the pL feed-down
            CkDec_pp.AddContribution(1,LFlatVal,DLM_CkDecomposition::cFeedDown);
            CkDec_pp.AddContribution(2,LFakeVal,DLM_CkDecomposition::cFake);

            CkDec_pp.AddPhaseSpace(0,hPhaseSpace);
            CkDec_pp.Update();
            //DLM_CkDecomposition CkDec_pp = ComputeTot_ppCF(hResolution_pp,hResidual_pp_pL,hPhaseSpace, CkDec_PL, LppLVal, LFlatVal, LFakeVal, r0_val, nBins, kMin, kMax);

            TF1* fit_pp = new TF1("fit_pp", // fit with a neutered pol3, no linear term
                [&](double* x, double* par) {
                    double MOM = x[0];
                    return (par[0] + par[1]*MOM*MOM/1000000. + par[2]*MOM*MOM*MOM/1000000000. + par[3]*MOM/1000.) *CkDec_pp.EvalCk(MOM);
                }, 
                kfitMin, kfitMax, 4);
            fit_pp->SetNpx(1024);
            if(bkg_baseline>=0.) fit_pp->SetParLimits(0, 0.1*bkg_baseline, 10.*bkg_baseline);
            if(bkg_baseline<0.) fit_pp->SetParLimits(0, 10*bkg_baseline, 0.1*bkg_baseline);
            if(bkg_quad>=0.) fit_pp->SetParLimits(1, 0.1*bkg_quad, 10.*bkg_quad);
            if(bkg_quad<0.) fit_pp->SetParLimits(1, 10*bkg_quad, 0.1*bkg_quad);
            if(bkg_cubic>=0.) fit_pp->SetParLimits(2, 0.1*bkg_cubic, 10.*bkg_cubic);
            if(bkg_cubic<0.) fit_pp->SetParLimits(2, 10*bkg_cubic, 0.1*bkg_cubic);
            if(bkg_linear>=0.) fit_pp->SetParLimits(3, 0.1*bkg_linear, 10.*bkg_linear);
            if(bkg_linear<0.) fit_pp->SetParLimits(3, 10*bkg_linear, 0.1*bkg_linear);

            fit_pp->SetParameter(0, bkg_baseline);
            fit_pp->SetParameter(1, bkg_quad);
            fit_pp->SetParameter(2, bkg_cubic);
            fit_pp->SetParameter(3, bkg_linear);
            

            std::cout<<"parameters of fit: "<<std::endl;
            std::cout<<"Parameter 0: "<<fit_pp->GetParameter(0)<<std::endl;
            std::cout<<"Parameter 1: "<<fit_pp->GetParameter(1)<<std::endl;
            std::cout<<"Parameter 2: "<<fit_pp->GetParameter(2)<<std::endl;
            std::cout<<"Parameter 3: "<<fit_pp->GetParameter(3)<<std::endl;

            hData->Fit(fit_pp,"MRNQ");
            std::cout<<"parameters of fit: "<<std::endl;
            std::cout<<"Parameter 0: "<<fit_pp->GetParameter(0)<<std::endl;
            std::cout<<"Parameter 1: "<<fit_pp->GetParameter(1)<<std::endl;
            std::cout<<"Parameter 2: "<<fit_pp->GetParameter(2)<<std::endl;
            std::cout<<"Parameter 3: "<<fit_pp->GetParameter(3)<<std::endl;

            std::cout<<"par fit errors: "<<std::endl;
            std::cout<<"Parameter 0 error: "<<fit_pp->GetParError(0)<<std::endl;
            std::cout<<"Parameter 1 error: "<<fit_pp->GetParError(1)<<std::endl;
            std::cout<<"Parameter 2 error: "<<fit_pp->GetParError(2)<<std::endl;
            std::cout<<"Parameter 3 error: "<<fit_pp->GetParError(3)<<std::endl;
            if(index_rep==0){
                par0FitLamm->SetPoint(index_r, r0_val, fit_pp->GetParameter(0));
                par0FitLamm->SetPointError(index_r, 0, fit_pp->GetParError(0));
                par1FitLamm->SetPoint(index_r, r0_val, fit_pp->GetParameter(1));
                par1FitLamm->SetPointError(index_r, 0, fit_pp->GetParError(1));
                par2FitLamm->SetPoint(index_r, r0_val, fit_pp->GetParameter(2));
                par2FitLamm->SetPointError(index_r, 0, fit_pp->GetParError(2));
                par3FitLamm->SetPoint(index_r, r0_val, fit_pp->GetParameter(3));
                par3FitLamm->SetPointError(index_r, 0, fit_pp->GetParError(3));
            }   
            if(index_rep==1){
                par0FitLam0->SetPoint(index_r, r0_val, fit_pp->GetParameter(0));
                par0FitLam0->SetPointError(index_r, 0, fit_pp->GetParError(0));
                par1FitLam0->SetPoint(index_r, r0_val, fit_pp->GetParameter(1));
                par1FitLam0->SetPointError(index_r, 0, fit_pp->GetParError(1));
                par2FitLam0->SetPoint(index_r, r0_val, fit_pp->GetParameter(2));
                par2FitLam0->SetPointError(index_r, 0, fit_pp->GetParError(2));
                par3FitLam0->SetPoint(index_r, r0_val, fit_pp->GetParameter(3));
                par3FitLam0->SetPointError(index_r, 0, fit_pp->GetParError(3));
            }
            if(index_rep==2){
                par0FitLamp->SetPoint(index_r, r0_val, fit_pp->GetParameter(0));
                par0FitLamp->SetPointError(index_r, 0, fit_pp->GetParError(0));
                par1FitLamp->SetPoint(index_r, r0_val, fit_pp->GetParameter(1));
                par1FitLamp->SetPointError(index_r, 0, fit_pp->GetParError(1));
                par2FitLamp->SetPoint(index_r, r0_val, fit_pp->GetParameter(2));
                par2FitLamp->SetPointError(index_r, 0, fit_pp->GetParError(2));
                par3FitLamp->SetPoint(index_r, r0_val, fit_pp->GetParameter(3));
                par3FitLamp->SetPointError(index_r, 0, fit_pp->GetParError(3));
            }
            /*TGraph* fitGraph = FitToGraph(fit_pp, kfitMin, kfitMax, nBins);
            fitGraph->SetLineColor(kBlue);
            fitGraph->SetLineWidth(2);
            fitGraphs.push_back(fitGraph);
            TGraph* genModelGraph = new TGraph(nBins);
            for (size_t k_index=0; k_index < nBins; k_index++){
                genModelGraph->SetPoint(k_index,CkDec_pp.GetCk()->GetBinCenter(0,k_index),CkDec_pp.EvalCk(CkDec_pp.GetCk()->GetBinCenter(0,k_index)));
            }
            genModelGraph->SetLineColor(kGreen+2);
            genModelGraph->SetLineWidth(2);
            modelGraphs.push_back(genModelGraph);*/


            std::cout<<"Fit results for repetition "<<index_rep+1<<": "<<std::endl;
            double chi2 = fit_pp->GetChisquare();
            cout<<"Chi2 = "<<chi2<<std::endl;
            double ndf = fit_pp->GetNDF();
            hChi2Map->Fill(r0_val, lCoeff, chi2);
            posterior_sum +=TMath::Exp(-0.5*chi2);
            std::cout<<"posterior value for r0 = "<<r0_val<<" is "<<posterior_sum<<std::endl;
        }
        Par0prefit->SetPoint(index_r, r0_val, bkg_baseline);
        Par0prefit->SetPointError(index_r, 0, bkg_baseline_err);
        Par1prefit->SetPoint(index_r, r0_val, bkg_quad);
        Par1prefit->SetPointError(index_r, 0, bkg_quad_err);
        Par2prefit->SetPoint(index_r, r0_val, bkg_cubic);
        Par2prefit->SetPointError(index_r, 0, bkg_cubic_err);
        Par3prefit->SetPoint(index_r, r0_val, bkg_linear);
        Par3prefit->SetPointError(index_r, 0, bkg_linear_err);

        gPosterior_r0->SetPoint(index_r, r0_val, posterior_sum/nRep);
    }

    gPosterior_r0->SetName("gPosterior_r0");
    gPosterior_r0->Write();
    SetGraphInfo(Par0prefit, kOrange-3, kFullCircle, 1.0, 1.22, 1.27, "Baseline vs r0", "r0 (fm)", "Baseline");
    SetGraphInfo(Par1prefit, kOrange-3, kFullCircle, 1.0, 1.22, 1.27, "Quadratic vs r0", "r0 (fm)", "Quadratic");
    SetGraphInfo(Par2prefit, kOrange-3, kFullCircle, 1.0, 1.22, 1.27, "Cubic vs r0", "r0 (fm)", "Cubic");
    SetGraphInfo(Par3prefit, kOrange-3, kFullCircle, 1.0, 1.22, 1.27, "Linear vs r0", "r0 (fm)", "Linear");
    SetGraphInfo(par0FitLamm, kMagenta, kFullCircle, 1.0, 1.22, 1.27, "Baseline vs r0 lamm", "r0 (fm)", "Baseline");
    SetGraphInfo(par1FitLamm, kMagenta, kFullCircle, 1.0, 1.22, 1.27, "Quadratic vs r0 lamm", "r0 (fm)", "Quadratic");
    SetGraphInfo(par2FitLamm, kMagenta, kFullCircle, 1.0, 1.22, 1.27, "Cubic vs r0 lamm", "r0 (fm)", "Cubic");
    SetGraphInfo(par3FitLamm, kMagenta, kFullCircle, 1.0, 1.22, 1.27, "Linear vs r0 lamm", "r0 (fm)", "Linear");
    SetGraphInfo(par0FitLam0, kViolet+1, kFullCircle, 1.0, 1.22, 1.27, "Baseline vs r0 lam0", "r0 (fm)", "Baseline");
    SetGraphInfo(par1FitLam0, kViolet+1, kFullCircle, 1.0, 1.22, 1.27, "Quadratic vs r0 lam0", "r0 (fm)", "Quadratic");
    SetGraphInfo(par2FitLam0, kViolet+1, kFullCircle, 1.0, 1.22, 1.27, "Cubic vs r0 lam0", "r0 (fm)", "Cubic");
    SetGraphInfo(par3FitLam0, kViolet+1, kFullCircle, 1.0, 1.22, 1.27, "Linear vs r0 lam0", "r0 (fm)", "Linear");
    SetGraphInfo(par0FitLamp, kBlack, kFullCircle, 1.0, 1.22, 1.27, "Baseline vs r0 lamp", "r0 (fm)", "Baseline");
    SetGraphInfo(par1FitLamp, kBlack, kFullCircle, 1.0, 1.22, 1.27, "Quadratic vs r0 lamp", "r0 (fm)", "Quadratic");
    SetGraphInfo(par2FitLamp, kBlack, kFullCircle, 1.0, 1.22, 1.27, "Cubic vs r0 lamp", "r0 (fm)", "Cubic");
    SetGraphInfo(par3FitLamp, kBlack, kFullCircle, 1.0, 1.22, 1.27, "Linear vs r0 lamp", "r0 (fm)", "Linear");

    Par0prefit->Write();
    Par1prefit->Write();
    Par2prefit->Write();
    Par3prefit->Write();
    par0FitLamm->Write();
    par1FitLamm->Write();
    par2FitLamm->Write();
    par3FitLamm->Write();
    par0FitLam0->Write();
    par1FitLam0->Write();
    par2FitLam0->Write();
    par3FitLam0->Write();
    par0FitLamp->Write();
    par1FitLamp->Write();
    par2FitLamp->Write();
    par3FitLamp->Write();   
    hChi2Map->Write();
    


    /*for(int i=0; i<fitGraphs.size(); i++){
        TCanvas *cFit = new TCanvas(Form("cFit_%d", i), Form("cFit_%d", i), 800, 600);
        fitGraphs[i]->SetTitle(Form("Fit for repetition %d", i+1));
        fitGraphs[i]->GetXaxis()->SetTitle("k* (MeV/c)");
        fitGraphs[i]->GetYaxis()->SetTitle("C(k*)");
        hData->SetMarkerStyle(20);
        hData->SetMarkerColor(kBlack);
        hData->SetLineColor(kBlack);
        hData->Draw("E");
        fitGraphs[i]->Draw("L");
        modelGraphs[i]->Draw("L same");
        fitFunctions[i]->Draw("L same");
        cFit->Write();
    }*/
    outputFile->Close();
}