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

#include "/home/feriorob/PhD_analysis/analysis/constants.h"  // contains the constants used in the analysis, such as the mass of the proton, lambdapar etc.
//#include "/home/feriorob/analysis/utils.h" // contains some utility functions, such as SetGraphStyle, GetColor etc.
#include "/home/feriorob/PhD_analysis/analysis/utils.cpp"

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
#include <vector>
#include <TRandom3.h>

struct AnalysisObjects {
    DLM_CommonAnaFunctions AnalysisObject_pL;
    DLM_CommonAnaFunctions AnalysisObject;

    TFile *InputFileRes_pl;
    TFile *InputFileME;
    TFile *InputFileRes;
    TFile *InputFileResidual_pL;

    TH2F* hResolution_pl;
    TH1F* hPhaseSpace;
    TH2F* hResidual_pp_pL;
    TH2F* hResolution_pp;
};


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

double GetRandomElement(const std::vector<double>& vec, TRandom3& rand) {
    int index = rand.Integer(vec.size());
    return vec[index];
}



AnalysisObjects InitObjects() {

    AnalysisObjects obj;

    obj.AnalysisObject_pL.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

    obj.InputFileRes_pl = new TFile("inputfiles/ALICE_pp_13TeV_MEpL.root");
    obj.hResolution_pl = (TH2F*)obj.InputFileRes_pl->Get("h_RESO_pL_MeV");

    obj.AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

    obj.InputFileME = new TFile("inputfiles/CFOutput_pp.root");

    TList* list1 = (TList*)obj.InputFileME->Get("PairDist");
    TList* list2 = (TList*)list1->FindObject("Pair");
    obj.hPhaseSpace = (TH1F*)list2->FindObject("MEDist_Particle0_Particle0_clone");

    if (!obj.hPhaseSpace) {
        std::cerr << "Error: Histogram 'PairDist/Pair/MEDist_Particle0_Particle0_clone' not found in file." << std::endl;
    } else {
        obj.hPhaseSpace->GetXaxis()->SetLimits(
            obj.hPhaseSpace->GetXaxis()->GetXmin()*1000.,
            obj.hPhaseSpace->GetXaxis()->GetXmax()*1000.
        );
    }

    obj.InputFileRes = new TFile("inputfiles/ALICE_pp_13TeV_MEpp.root");
    obj.InputFileResidual_pL = new TFile("inputfiles/Decay_matrices_2020.root");

    obj.hResidual_pp_pL = (TH2F*)obj.InputFileResidual_pL->Get("hRes_pp_pL");
    obj.hResolution_pp = (TH2F*)obj.InputFileRes->Get("h_RESO_pp_MeV");

    return obj;
}




void CF_pp_variations(){

    // *******************input files******************
    //AnalysisObjects obj = InitObjects(); // use like : obj.hResolution_pp->GetEntries()
    /*
    obj.hResidual_pp_pL = residual matrix for feed-down from pL to pp,
    obj.hResolution_pp = resolution matrix for pp,
    obj.hPhaseSpace = phase space histogram for pp,
    obj.hResolution_pl = resolution matrix for pL,
    obj.AnalysisObject_pL = Analysis object for pL, used to set up the CATS object for pL,
    obj.AnalysisObject = Analysis object for pp, used to set up the CATS object for pp.
    */

    DLM_CommonAnaFunctions AnalysisObject_pL;
    AnalysisObject_pL.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");
    TFile *InputFileRes_pl = new TFile("inputfiles/ALICE_pp_13TeV_MEpL.root");
    TH2F* hResolution_pl = (TH2F*)InputFileRes_pl -> Get("h_RESO_pL_MeV");

    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

    const double massProton = ParticleMass::MassProton;
    const double mu=massProton/2.; // m1*m2/(m1+m2)
    const double SourceRadValue_pL = 1.2;

    const int nBins=150;
    const double kMin=0.;
    const double kMax=600.;

    const double lambdaParGen = LambdaParameters_pp::LambdaPar_pp_Gen;
    const double lambdaParpp_lam = LambdaParameters_pp::LambdaPar_pp_lam;
    const double lambdaParpp_Flat = LambdaParameters_pp::LambdaPar_pp_Flat;
    const double lambdaParpp_Fake = LambdaParameters_pp::LambdaPar_pp_Fake;

    std::vector<std::unique_ptr<CATS>> CatColony;

    std::vector<DLM_Ck> Ck_pp_vector;
    //std::vector<double> SourceRadii = {1.2, 1.21, 1.22, 1.23, 1.24, 1.25, 1.26, 1.27, 1.28, 1.29, 1.3}; // fm
    std::vector<double> LambdaParsCoeff = {0.8, 0.84, 0.88, 0.92, 0.96, 1.00, 1.04, 1.08, 1.12, 1.16, 1.20};
    std::vector<double> SourceRadii = {1.249, 1.3, 1.5}; // fm, to test

    // build CATS objects for different source radii. Only once for each value
    for (int index_rad=0; index_rad<SourceRadii.size(); index_rad++){
        cout<<"cout11"<<endl;
        auto KittyAV18 = std::make_unique<CATS>();
        cout<<"cout12"<<endl;
        KittyAV18->SetMomBins(nBins,kMin,kMax);
        cout<<"cout13"<<endl;
        CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
        cout<<"cout14"<<endl;
        cParSource->SetParameter(0, SourceRadii[index_rad]);
        cout<<"cout15"<<endl;
        KittyAV18->SetAnaSource(GaussSource, *cParSource);
        cout<<"cout16"<<endl;
        KittyAV18->SetQ1Q2(1);
        KittyAV18->SetQuantumStatistics(true);
        KittyAV18->SetRedMass(mu);
        cout<<"cout17"<<endl;
        obj.AnalysisObject.SetUpCats_pp(KittyAV18,"AV18","Gauss",0,0);
        cout<<"cout18"<<endl;
        CATS_pp_AV181_SwaveOnly(KittyAV18, true, true);
        cout<<"cout19"<<endl;
        KittyAV18->KillTheCat();
        cout<<"cout20"<<endl;
        CatColony.push_back(std::move(KittyAV18));
        cout<<"cout23"<<endl;

        DLM_Ck Ck_pp(1,8,*KittyAV18);
        cout<<"cout21"<<endl;
        Ck_pp.Update();

        cout<<"cout22"<<endl;

        CatColony.push_back(KittyAV18);
        cout<<"cout23"<<endl;
        Ck_pp_vector.push_back(Ck_pp);
        cout<<"cout1"<<endl;

        //delete cParSource;
    }
    cout<<"cout2"<<endl;
    // ************************** PL Corr function **********************
    CATS CF_plambda;
    CF_plambda.SetMomBins(nBins,kMin,kMax);
    CF_plambda.SetQ1Q2(0);
    CF_plambda.SetQuantumStatistics(false);
    AnalysisObject_pL.SetUpCats_pL(CF_plambda,"Chiral_Coupled_SPD","Gauss",0,0);

    double CuspWeight = 0.33;//0.54 tiene in conto del picchettino 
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

    double lam_flat = lambdaParpp_lam*(15.7+19.0+17.6)/(100-0.6);
    DLM_CkDecomposition CkDec_pL("pL",1,Ck_pL,NULL);
    CkDec_pL.AddContribution(0,lam_flat,DLM_CkDecomposition::cFeedDown);
    CkDec_pL.Update();
    cout<<"cout3"<<endl;

    // ************************** pp Corr function variations **********************


    // build CATS object for pp 
    /*CATS KittyAV18;
    KittyAV18.SetMomBins(nBins,kMin,kMax);
    CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
    KittyAV18.SetQ1Q2(1);
    KittyAV18.SetQuantumStatistics(true);
    KittyAv18.SetRedMass(mu);
    obj.AnalysisObject.SetUpCats_pp(KittyAV18,"AV18","Gauss",0,0);*/
  
    TH1F *hData =(TH1F*)obj.InputFileME->Get("hCk_ReweightedMeV_0");
    double kfitMin = 0;
    double kfitMax = 375;
    TF1* pol3_fit_nosignal = new TF1("pol3_fit_nosignal","[0]+[1]*x+[2]*x*x+[3]*x*x*x", 300, kMax);
    hData->Fit(pol3_fit_nosignal,"Q, S, N, R, M");
    double bkg_baseline = pol3_fit_nosignal->GetParameter(0);
    double bkg_slope = pol3_fit_nosignal->GetParameter(1);
    double bkg_quad = pol3_fit_nosignal->GetParameter(2);
    double bkg_cubic = pol3_fit_nosignal->GetParameter(3);
    cout<<"cout4"<<endl;
    // start variation setting
    
    
    int number_rep=3;
    double chi2_min = 0.;
    double best_r0 = 0.;
    double best_LambdatotCoeff = 0.;
    double best_lambdaGenCoeff = 0.;
    double best_lambdapLCoeff = 0.;
    double best_lambdaOtherCoeff = 0.;
    std::vector<std::vector<double>> final_fit_values(number_rep, std::vector<double>(nBins));

    for (int index_rep=0; index_rep<number_rep; index_rep++){
        DLM_CkDecomposition CkDec_pp("pp",3,Ck_pp_vector[index_rep],obj.hResolution_pp);
        CkDec_pp.AddContribution(0,lambdaParpp_Flat,DLM_CkDecomposition::cFeedDown);//this is how you add the pL feed-down
        CkDec_pp.AddContribution(1,lambdaParpp_lam,DLM_CkDecomposition::cFeedDown,&CkDec_pL,obj.hResidual_pp_pL);
        CkDec_pp.AddContribution(2,0.011,DLM_CkDecomposition::cFake);
        CkDec_pp.AddPhaseSpace(0,obj.hPhaseSpace);
        CkDec_pp.Update();
        cout<<"cout5"<<endl;

        //fit
        DLM_CkDecomposition* GraphForFit; 
        GraphForFit = &CkDec_pp; 
        TF1* fit_pol3 = new TF1(
            "pol3",
            [GraphForFit](double* x, double* par) {
                double Mom = x[0];
                return (par[0]+par[1]*Mom+par[2]*Mom*Mom+par[3]*Mom*Mom*Mom)*GraphForFit->EvalCk(Mom);
                //return (par[0]+par[1]*Mom*Mom+par[2]*Mom*Mom*Mom)*GraphForFit->EvalCk(Mom);
                },
            kfitMin, kfitMax, 4
        );
        cout<<"cout6"<<endl;
        fit_pol3->FixParameter(0,bkg_baseline);
        fit_pol3->FixParameter(1,bkg_slope);
        fit_pol3->FixParameter(2,bkg_quad);
        fit_pol3->FixParameter(3,bkg_cubic);
        hData->Fit(fit_pol3,"Q, S, N, R, M");
        double chi2= fit_pol3->GetChisquare();
        if(index_rep==0 || chi2<chi2_min) {
            chi2_min = chi2;
            best_r0 = SourceRadii[index_rep];
        }
        TGraph* fitGraph = FitToGraph(fit_pol3, kfitMin, kfitMax, nBins);
        for (int i=0; i<nBins; i++){
            final_fit_values[index_rep][i] = fitGraph->GetY()[i];
        }
    }
    cout<<"cout7"<<endl;
    TH1F* hSystErrors = new TH1F("hSystErrors", "Systematic Errors", nBins, kMin, kMax);
    for (int point_index=0; point_index<nBins; point_index++){
         TH1F* hPointValues = new TH1F(Form("hPointError_%d", point_index), Form("hPointError_%d", point_index), 400, 0.,10.);
            for (int rep_index=0; rep_index<number_rep; rep_index++){
                hPointValues->Fill(final_fit_values[rep_index][point_index]);
            }
            double sysErr = hPointValues->GetStdDev();
            hSystErrors->SetBinContent(point_index+1, sysErr);
            delete hPointValues;
    }

    TFile* outputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/fit_variations_results.root", "RECREATE");
    hSystErrors->Write("hSystErrors");
    outputFile->Close();

    TRandom3 rand(0); // random seed 

    /*for(int i=0; i<number_rep; i++){

        double SourceRadius=GetRandomElement(SourceRadii, rand);
        double LPCoeffTot=GetRandomElement(LambdaParsCoeff, rand);
        double LPCoeffGen=GetRandomElement(LambdaParsCoeff, rand);
        double LPCoeffppL=GetRandomElement(LambdaParsCoeff, rand);
        double LPCoeffppOther=GetRandomElement(LambdaParsCoeff, rand);

        KittyAV18.SetAnaSource(0, SourceRadius);
        KittyAV18.KillTheCat();






        

    }*/
    






}