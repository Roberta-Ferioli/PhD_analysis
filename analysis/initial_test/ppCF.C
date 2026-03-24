

//TString home = gSystem->Getenv("HOME");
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

/*
TGraph** GetLambdaParam(int Num, TString Name){

  //int Num = 1;
  //if(NumIN>Num) Num = NumIN;

  TString* Label = new TString[Num];//[Num];
  if(Name=="proton"){
      Label[0]="ppp";
      Label[1]="pppL";
      Label[2]="pppS";
  }
  if(Name=="Lambda") Label[0]="Graph";

  TGraph** hOUT = new TGraph*[Num];
  TGraph *hPart[Num],*hAPart[Num];
  TFile *file0 = new TFile(Form("purities_%sFinal_0.root",Name.Data()));
  TFile *file1 = new TFile(Form("purities_%sFinal_0.root",Name.Data()));
  for(int i=0; i<Num; i++){
      hPart[i] = (TGraph*)file0->Get(Label[i].Data());
      hAPart[i] = (TGraph*)file1->Get(Label[i].Data());
      hOUT[i] = new TGraph();
      for(int j=0; j<hPart[i]->GetN(); j++){
          hOUT[i] -> SetPoint(j,  hPart[i]->GetPointX(j), 0.5*(hPart[i]->GetPointY(j)+ hAPart[i]->Eval(hPart[i]->GetPointX(j))));
      }
  }

  return hOUT;
}
*/

DLM_CkDecomposition* GraphForFit;

Double_t FitterH(double* x, double* par){
    double& MOM = *x;
    return par[0]*GraphForFit->EvalCk(MOM);
}

Double_t FitterH2(double* x, double* par){
    double& MOM = *x;
    return par[0]*(1+par[1]*MOM+par[2]*MOM*MOM)*GraphForFit->EvalCk(MOM);

}

Double_t FitterH3(double* x, double* par){
  double& MOM = *x;
  return par[0]*(1+par[1]*MOM*MOM+par[2]*MOM*MOM*MOM)*GraphForFit->EvalCk(MOM);

}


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

void SaveInRootFile(const TString& RootFileName, const TString& GraphName, DLM_Ck CkToPlot){
  TFile* RootFile = new TFile(RootFileName,"update");
  if(!RootFile) RootFile = new TFile(RootFileName,"recreate");
  const unsigned NumBins = CkToPlot.GetNbins();
  TGraph graph;
  graph.SetName(GraphName);
  graph.Set(NumBins);
  for(unsigned uBin=0; uBin<NumBins; uBin++){
      graph.SetPoint(uBin,CkToPlot.GetBinCenter(0,uBin)/1000.,CkToPlot.Eval(CkToPlot.GetBinCenter(0,uBin)));
  }
  graph.Write("",TObject::kOverwrite);
  delete RootFile;
}

void SaveInRootFile(const TString& RootFileName, const TString& GraphName, DLM_CkDecomposition* CkToPlot, bool PlotIndividualContributions){
    TFile* RootFile = new TFile(RootFileName,"update");
    if(!RootFile) RootFile = new TFile(RootFileName,"recreate");
    const unsigned NumBins = CkToPlot->GetCk()->GetNbins();
    TGraph graph;
    graph.SetName(GraphName);
    graph.Set(NumBins);
    for(unsigned uBin=0; uBin<NumBins; uBin++){
        graph.SetPoint(uBin,CkToPlot->GetCk()->GetBinCenter(0,uBin)/1000.,CkToPlot->EvalCk(CkToPlot->GetCk()->GetBinCenter(0,uBin)));
    }
    graph.Write("",TObject::kOverwrite);

    //this bit is to get the individual contributions (associated to lambda pars) to the total correlation function
    if(PlotIndividualContributions){
        TGraph graphSignal;
        graphSignal.SetName(GraphName+"_signal");
        graphSignal.Set(NumBins);
        for(unsigned uBin=0; uBin<NumBins; uBin++){
            double MOMENTUM = CkToPlot->GetCk()->GetBinCenter(0,uBin);
            //the signal is defined as C(k)-1
            graphSignal.SetPoint(uBin,MOMENTUM,CkToPlot->EvalSignalSmeared(MOMENTUM));
        }
        graphSignal.Write("",TObject::kOverwrite);

        TGraph graphMain;
        graphMain.SetName(GraphName+"_main");
        graphMain.Set(NumBins);
        for(unsigned uBin=0; uBin<NumBins; uBin++){
            double MOMENTUM = CkToPlot->GetCk()->GetBinCenter(0,uBin);
            //this is the contribution of the main channel only
            graphMain.SetPoint(uBin,MOMENTUM,CkToPlot->EvalSignalSmearedMain(MOMENTUM));
        }
        graphMain.Write("",TObject::kOverwrite);

        for(unsigned uChild=0; uChild<CkToPlot->GetNumChildren(); uChild++){
            TGraph graphChild;
            graphChild.SetName(GraphName+"_child"+uChild);
            graphChild.Set(NumBins);
            for(unsigned uBin=0; uBin<NumBins; uBin++){
                double MOMENTUM = CkToPlot->GetCk()->GetBinCenter(0,uBin);
                //this is the contribution of each secondary channel, e.g. feed-down or misid
                graphChild.SetPoint(uBin,MOMENTUM,CkToPlot->EvalSignalSmearedChild(uChild,MOMENTUM));
            }
            graphChild.Write("",TGraph::kOverwrite);
        }
    }
    delete RootFile;
}

void SaveErrorsInRootFile(const TString& RootFileName, const TString& GraphName, const TString& GraphNameNominal, const TString& GraphNameLow, const TString& GraphNameHigh, double scaleData){
    TFile* RootFile = new TFile(RootFileName,"update");
    if(!RootFile) cout<<"ERROR"<<endl;
    TGraph* Nominal = (TGraph*) RootFile -> Get(GraphNameNominal); 
    TGraph* Low = (TGraph*) RootFile -> Get(GraphNameLow); 
    TGraph* High = (TGraph*) RootFile -> Get(GraphNameHigh); 

    double scaleCF = scaleData/(Nominal -> Eval(200.));

    const unsigned NumBins = Nominal->GetN();
    TGraphAsymmErrors graph;
    graph.SetName(GraphName);
    graph.Set(NumBins);
    for(unsigned uBin=0; uBin<NumBins; uBin++){
        graph.SetPoint(uBin,Nominal->GetPointX(uBin),Nominal->GetPointY(uBin)*scaleCF);
        graph.SetPointError(uBin, 0., 0., (Nominal->GetPointY(uBin) - Low->GetPointY(uBin))*scaleCF, (High->GetPointY(uBin) - Nominal->GetPointY(uBin))*scaleCF); 
    }
    graph.Write("",TObject::kOverwrite);

    delete RootFile;
}


void ppCF(double r0, double v_lTOT, double v_lGEN,double v_lpL, double v_lpSp, int FitType, int Nvar) {

    TString RootFileName = Form("ppAV18_Run2_NLO13_600_varbis%i.root",Nvar);

    const double lambdapar = 0.67;

    const int nBins = 100;
    const double kmin = 0.;
    const double kmax = 500.;


 // HERE START THE PART OF FEED-DOWN

    DLM_CommonAnaFunctions AnalysisObject_pL;
    AnalysisObject_pL.SetCatsFilesFolder("/home/feriorob/initial_test/CernBox");
    TH2F* hResolution_pL = AnalysisObject_pL.GetResolutionMatrix("pp13TeV_HM_DimiJun21","pLambda");//

    const double SourceRadValue_pL = 1.2; 

    CATS AB_pL;
    AB_pL.SetMomBins(nBins, kmin, kmax);
    AB_pL.SetQ1Q2(0); // 1 same charge; 0 neutral charge; -1
    AB_pL.SetQuantumStatistics(false); // set it to true if you want quantum statistics
//    AnalysisObject_pL.SetUpCats_pL(AB_pL,"Chiral_Coupled_SPD","Gauss",11600,0);//NLO 19 cutoff 600
    AnalysisObject_pL.SetUpCats_pL(AB_pL,"Chiral_Coupled_SPD","Gauss",0,0);//NLO 13 cutoff 600 spd waves
//    AnalysisObject_pL.SetUpCats_pL(AB_pL,"Chiral_Coupled_SPD","Gauss",-11600,0);//LO 13 cutoff 600
    double CuspWeight = 0.33;//0.54
    AB_pL.SetChannelWeight(7,1./4.*CuspWeight);//1S0 SN(s) -> LN(s)
    AB_pL.SetChannelWeight(8,3./4.*CuspWeight);//3S1 SN(s) -> LN(s)
    AB_pL.SetChannelWeight(10,3./4.*CuspWeight);//3S1 SN(d) -> LN(s)
    AB_pL.SetChannelWeight(13,3./20.*CuspWeight);//3D1 SN(d) -> LN(d)
    AB_pL.SetChannelWeight(15,3./20.*CuspWeight);//3D1 SN(s) -> LN(d)
    AB_pL.SetAnaSource(0, SourceRadValue_pL);
    AB_pL.SetNotifications(CATS::nError);

    AB_pL.KillTheCat();
    DLM_Ck Ck_pL(1,0, AB_pL);
    Ck_pL.Update();

    //double lam_pL[] = {0.4,0.8}; // to be checked see paper
    double lam_flat = v_lTOT*(15.7+19.0+17.6)/(100-0.6);
    DLM_CkDecomposition CkDec_pL("pL",1,Ck_pL,NULL);
    CkDec_pL.AddContribution(0,lam_flat,DLM_CkDecomposition::cFeedDown);
    CkDec_pL.Update();




    double m1 = 938.2720813; //mass of the proton in MeV from PDG
    double m2 = 938.2720813; //mass of the proton in MeV from PDG
    double mu12 = m1*m2/(m1+m2);
    double hbarc = 197.3269631;

  
    const double SourceRadValue = r0; // Effective Source


    double lam_pp[] = {v_lGEN*0.67,v_lpL*0.203,v_lpSp*0.116,1.-v_lGEN*0.67-v_lpL*0.203-v_lpSp*0.116}; // FROM MATHIS DEFAULT
    //if(1.-v_lGEN*0.67-v_lpL*0.203-v_lpSp*0.116<0) //return 0;

    //double lam_pp[] = {0.9*0.67,0.203+0.1*0.67,0.116,0.011}; // FROM MATHIS -10% of genuine
    //  double lam_pp[] = {0.74,0.08,0.12,0.06}; // ESTIMATED BY EYE BY LAURA FOR RUN 3 PP IN TRIPLETS
  
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/feriorob/initial_test/CernBox");
      //TH2F* hResolution_pp = AnalysisObject.GetResolutionMatrix("pp13TeV_HM_BernieSource","pp");//pp for proton proton BERNIE DOESN'T EXIST
    TH2F* hResolution_pp = AnalysisObject.GetResolutionMatrix("pp13TeV_HM_DimiJun20","pp");//pp for proton proton ASK DIMITAR
    TH2F* hResidual_pp_pL = AnalysisObject.GetResidualMatrix("pp","pLambda");
  
    CATS KittyAV18;
    KittyAV18.SetMomBins(nBins, kmin, kmax);
    CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
    //cParSource->SetParameter(0, SourceRadValue);
    //KittyAV18.SetAnaSource(GaussSource, *cParSource);
    KittyAV18.SetQ1Q2(1); // 1 same charge; 0 neutral charge; -1
    KittyAV18.SetQuantumStatistics(true); // set it to true if you want quantum statistics
    KittyAV18.SetRedMass(mu12);
    //KittyAV18.SetQ1Q2(1);
    //KittyAV18.SetPdgId(2212, 2212);
    AnalysisObject.SetUpCats_pp(KittyAV18,"AV18","Gauss",0,0);
    KittyAV18.SetAnaSource(0, SourceRadValue);
    KittyAV18.SetNotifications(CATS::nError);

    //CATS_pp_AV181_SwaveOnly(KittyAV18, true, true); // true true means p- and d-wabes included
    KittyAV18.KillTheCat();

    DLM_Ck Ck_pp(1,8, KittyAV18);
    Ck_pp.Update();


    //TFile *InputFile = new TFile("hPS_pp.root"); // correzione in momento?
    TFile *InputFile = new TFile("ALICE_pp_13TeV_MEpp.root"); 
    //TH1F *hPS = (TH1F*)InputFile -> Get("MEDist_Particle0_Particle0");
    TH1F *hPS = (TH1F*)InputFile -> Get("h_RESO_pp_MeV");
    hPS->GetXaxis()->SetLimits(hPS->GetXaxis()->GetXmin()*1000.,hPS->GetXaxis()->GetXmax()*1000.);
    TH1F *hPS1 = new TH1F("hPS1","",1000,0,1000);

    

    DLM_CkDecomposition CkDec_pp("pp",3,Ck_pp,hResolution_pp);

    CkDec_pp.AddContribution(0,lam_pp[1],DLM_CkDecomposition::cFeedDown,&CkDec_pL,hResidual_pp_pL);//this is how you add the pL feed-down
    CkDec_pp.AddContribution(1,lam_pp[2],DLM_CkDecomposition::cFeedDown);
    CkDec_pp.AddContribution(2,lam_pp[3],DLM_CkDecomposition::cFake);

    //CkDec_pp.AddPhaseSpace(hPS);
    CkDec_pp.AddPhaseSpace(0,hPS);
    //CkDec_pp.AddPhaseSpace(1,hPS);
  
    CkDec_pp.Update();


    //SaveInRootFile(RootFileName, "ppCF_1.0", Ck_pp);
    SaveInRootFile(RootFileName, "ppDecCF", &CkDec_pp, 1);

    //TFile *InputData = new TFile("pp_normLower_ReweightFull_23MBInTriplets.root");
    //TGraphErrors *hData = (TGraphErrors*)InputData -> Get("TGRAPHinMeV");

    TFile *InputDataRun2 = new TFile("CFOutput_pp.root");
    TH1F *hData2 = (TH1F*)InputDataRun2 -> Get("hCk_ReweightedMeV_0");



    double kfitMin = 0;
    double kfitMax = 375; // from Mathis PhD thesis

    GraphForFit = &CkDec_pp;
    TF1* fit_pp;
    if(FitType == 0) fit_pp = new TF1("fit_pp",FitterH,kfitMin,kfitMax,1);
    if(FitType == 1) fit_pp = new TF1("fit_pp",FitterH2,kfitMin,kfitMax,3);
    fit_pp->SetNpx(1024);
    fit_pp->SetParameter(0,1.);
    //hData->Fit(fit_pp,"Q, S, N, R, M");
    hData2->Fit(fit_pp,"Q, S, N, R, M");
    double Norm = fit_pp->GetParameter(0);
    cout<<Norm<<endl;
    TGraph *hCk_pp_Fitted = new TGraph();
    for (int i = 0; i < nBins; i++)
    {
        double momCk = kmin + i*(kmax-kmin)/nBins;
        hCk_pp_Fitted -> SetPoint(i,momCk,fit_pp->Eval(momCk)); 
    }


  
    TFile *OutputFit = new TFile(Form("FIT_AV18_Run2_NLO13_600_var%ibis.root",Nvar),"recreate");
    OutputFit->cd();
      hData2->Write();
      hCk_pp_Fitted->Write("Fit");

    TCanvas* cFit = new TCanvas("cFit","cFit",800,600);
    hData2->SetMarkerStyle(20);
    hData2->SetMarkerSize(1);
    hData2->SetTitle("pp CF with AV18 fit; k (MeV/c); C(k)");
    hData2->SetMarkerColor(kBlack);
    hData2->SetLineColor(kBlack);
    hData2->Draw("P");
    fit_pp->SetLineColor(kBlue);
    fit_pp->Draw("same");
    cFit->Write("CanvasFit");
    
    OutputFit->Close();

    //return 1;

}


void Variations(){
  // Initialize the random number generator
  TRandom3 randGen(0); // 0 means it uses a random seed

  double r0;
  double v_lTOT;  // 20% variation in lambda TOT of ppL
  double v_lgen; // 20% variation in lambda genuine
  double v_lpL; // 20% variation in lambda feed-down ppL
  double v_lpSp; // 20% variation in lambda feed-down ppSp
  int FitType[] = {0,1}; // 0 = linear, 1 = quadratic

  int randomIndex = 0;

  int cond = 0;

  for(int i=0; i<500; i++){
      do{
          randomIndex = std::rand() % 2;
          r0 = randGen.Uniform(1.2, 1.3);
          v_lTOT = randGen.Uniform(0.8, 1.2);
          v_lgen = randGen.Uniform(0.8, 1.2);
          v_lpL = randGen.Uniform(0.8, 1.2);
          v_lpSp = randGen.Uniform(0.8, 1.2);
          cond = 1; //ppCF(r0, v_lTOT,v_lgen,v_lpL,v_lpSp, FitType[randomIndex],i);
          gROOT->GetListOfFiles()->Delete();
      }while(cond==0);
      cout<<"rho = "<<r0<<" fm; v_lTOT: "<<v_lTOT<<";  v_lGEN: "<<v_lgen<<";  v_lppL: "<<v_lpL<<";  v_lppSp: "<<v_lpSp<<"; FitType: "<<FitType[randomIndex]<<endl;
  }

}

