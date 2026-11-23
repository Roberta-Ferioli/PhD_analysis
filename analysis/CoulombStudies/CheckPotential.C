R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) 

#include "/home/feriorob/DLM/install/include/CATS.h"
#include "/home/feriorob/DLM/install/include/CommonAnaFunctions.h"

#include "/home/feriorob/DLM/install/include/DLM_Potentials.h"
#include "/home/feriorob/DLM/install/include/DLM_Random.h"
#include "/home/feriorob/DLM/install/include/DLM_CkDecomposition.h"
#include "/home/feriorob/DLM/install/include/DLM_Source.h"
#include "/home/feriorob/DLM/install/include/DLM_Potentials.h"
#include "/home/feriorob/DLM/install/include/DLM_WfModel.h"
#include "/home/feriorob/DLM/install/include/DLM_CkModels.h"
#include "/home/feriorob/DLM/install/include/DLM_ScatteringParameters.h"
#include "/home/feriorob/DLM/install/include/DLM_Histo.h"


#include "/home/feriorob/DLM/install/include/DLM_Integration.h"
#include "/home/feriorob/DLM/install/include/CATSconstants.h"
#include "/home/feriorob/DLM/install/include/DLM_SubPads.h"
#include "/home/feriorob/DLM/install/include/DLM_Bessel.h"
#include "/home/feriorob/DLM/install/include/DLM_Fitters.h"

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

#include "TGraph.h"
#include "TGraphErrors.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TNtuple.h"
#include "TRandom3.h"
#include "TF1.h"
#include "TNtuple.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TPaveText.h"
#include "TFractionFitter.h"
#include "TGenPhaseSpace.h"
#include "TString.h"
#include "TDirectory.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TLatex.h"

#include <iostream>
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

#include <math.h>
#include "TROOT.h"
#include "TSystem.h"
#include "TGaxis.h"
#include <complex>

const double Mass_pion = 139.57061;
const int pion_PDG = 211;

bool GetScattParameters(CATS& Kitty, double& ScatLen, double& EffRan, TH1F*& hFit, TF1*& fitSP,
  const int Nterms, const bool Fixf0, const bool Fixd0, const unsigned short usCh){
  Kitty.KillTheCat();
  double* MomBins = Kitty.CopyMomBin();
  hFit = new TH1F("hFit52351","hFit52351",Kitty.GetNumMomBins(),MomBins);
  double LAST_POINT;
  double CURRENT_POINT;
  for(unsigned uMom=0; uMom<Kitty.GetNumMomBins(); uMom++){
    CURRENT_POINT = Kitty.GetMomentum(uMom)/tan(Kitty.GetPhaseShift(uMom,usCh,0));
    if(uMom){
      if(CURRENT_POINT*LAST_POINT<0&&fabs(CURRENT_POINT-LAST_POINT)>1000&&Kitty.GetMomentum(uMom)<120)
      {fitSP=NULL;delete[]MomBins;return false;}
    }
    hFit->SetBinContent(uMom+1,CURRENT_POINT);
    hFit->SetBinError(uMom+1,1.);
    LAST_POINT = CURRENT_POINT;
  }
  TF1* fitSP2 = new TF1("fitSP2","0.5*[1]/197.327*x*x+197.327*[0]", 0,60);
  TF1* fitSP4 = new TF1("fitSP4","[2]*pow(x,4.)+0.5*[1]/197.327*x*x+197.327*[0]", 0, 60);
  TF1* fitSP6 = new TF1("fitSP6","[3]*pow(x,6.)+[2]*pow(x,4.)+0.5*[1]/197.327*x*x+197.327*[0]", 0,60);
  double inv_f0 = ScatLen==0?0:1./ScatLen;
  if(Fixf0) {fitSP2->FixParameter(0,inv_f0);fitSP4->FixParameter(0,inv_f0);fitSP6->FixParameter(0,inv_f0);}
  else {fitSP2->SetParameter(0,inv_f0);fitSP2->SetParLimits(0,-100,100);
        fitSP4->SetParameter(0,inv_f0);fitSP4->SetParLimits(0,-100,100);
        fitSP6->SetParameter(0,inv_f0);fitSP6->SetParLimits(0,-100,100);}
  if(Fixd0) { fitSP2->FixParameter(1,EffRan);
              fitSP4->FixParameter(1,EffRan);
              fitSP6->FixParameter(1,EffRan);}
  else {fitSP2->SetParameter(1,EffRan);fitSP2->SetParLimits(1,-200,200);
        fitSP4->SetParameter(1,EffRan);fitSP4->SetParLimits(1,-200,200);
        fitSP6->SetParameter(1,EffRan);fitSP6->SetParLimits(1,-200,200);}
  fitSP4->SetParameter(2,0);fitSP6->SetParameter(2,0);
  fitSP6->SetParameter(3,0);
  double Chi2_Old = 1e64;
  //hFit->Fit(fitSP2, "Q, S, N, R, M");
  ROOT::Math::MinimizerOptions MinOpt;
  MinOpt.SetMinimizerType("Minuit2");
  MinOpt.SetPrintLevel(0);
  DLM_FitHisto(hFit, fitSP2, "Q, S, N, R, M", "", &MinOpt);
  //printf("f0 %f\n", 1./fitSP2->GetParameter(0));
  ScatLen = 1./fitSP2->GetParameter(0);
  EffRan = fitSP2->GetParameter(1);
  if(Nterms<=2){delete fitSP4; delete fitSP6; fitSP=fitSP2; delete[]MomBins; return true;}
  hFit->Fit(fitSP4, "S, N, R, M");
  DLM_FitHisto(hFit, fitSP4, "Q, S, N, R, M", "", &MinOpt);
  if(fitSP4->GetChisquare()/fitSP2->GetChisquare()>0.8)
  {delete fitSP4; delete fitSP6; fitSP=fitSP2; delete[]MomBins; return true;}
  ScatLen = 1./fitSP4->GetParameter(0);
  EffRan = fitSP4->GetParameter(1);
  if(Nterms<=3){delete fitSP2; delete fitSP6; fitSP=fitSP4; delete[]MomBins; return true;}
  //hFit->Fit(fitSP6, "Q, S, N, R, M");
  DLM_FitHisto(hFit, fitSP6, "Q, S, N, R, M", "", &MinOpt);
  if(fitSP6->GetChisquare()/fitSP4->GetChisquare()>0.8)
  {delete fitSP2; delete fitSP6; fitSP=fitSP4; delete[]MomBins; return true;}
  ScatLen = 1./fitSP6->GetParameter(0);
  EffRan = fitSP6->GetParameter(1);
  delete fitSP2; delete fitSP4; fitSP=fitSP6; delete[]MomBins; return true;
}



double kstarToInvariantMass(const double kstar) {
  return std::sqrt(Mass_pion * Mass_pion + kstar * kstar) + std::sqrt(Mass_pion * Mass_pion + kstar * kstar);
}

//***************************************************************************
void CheckPotential()
{

  // SET THE GAUSSIAN SOURCE in fm
  CATSparameters SOURCE_PARS(CATSparameters::tSource, 1, true);

  // SET THE BINNING
  double kmin = 0.;
  double kmax = 200.;
  double binwidth = 0.5;
  unsigned NumMomBins = int((kmax - kmin) / binwidth); // 1 MeV binning


  std::vector<TH1F> CFs;


  // only 0-10% and 10-50% for now
  std::vector<double> radii = {1.2};

  const float sqrt2 = std::sqrt(2.0);
  for (const auto& radius : radii) {
  
    // Check if the correlation function has already been computed for this radius value
    
    std::cout << "Computing the correlation function for R = " << radius << " fm\n";

    SOURCE_PARS.SetParameter(0, radius / sqrt2); 

    CATS cats;
    cats.SetMomBins(NumMomBins, kmin, kmax);
    cats.SetAnaSource(GaussSource, SOURCE_PARS);
    cats.SetAnaSource(0, SOURCE_PARS.GetParameter(0));
    cats.SetUseAnalyticSource(true);
    cats.SetMomentumDependentSource(false);
    cats.SetThetaDependentSource(false);
    cats.SetExcludeFailedBins(false);
    cats.SetQ1Q2(0);
    cats.SetPdgId(pion_PDG, pion_PDG);
    cats.SetRedMass((Mass_pion * Mass_pion) / (Mass_pion + Mass_pion));
    cats.SetNumChannels(2);
    cats.SetChannelWeight(0, 0.25);
    cats.SetChannelWeight(1, 0.75);
    cats.SetQuantumStatistics(0);
    
    // set s wave on the singlet
    cats.SetNumPW(0, 1);
    // set s wave on the triplet
    cats.SetNumPW(1, 1);


    // Double Gauss potentia
    
    double doubleGausPars[4] = {419.865,1.15605, -966.667, 0.898793};
    CATSparameters catsDoubleGausPars(CATSparameters::tPotential, 4, true);
    catsDoubleGausPars.SetParameters(doubleGausPars);
    cats.SetShortRangePotential(0, 0, DoubleGaussSum, catsDoubleGausPars);
    

    ////////////////////////////////////

    cats.KillTheCat();

    double CF, kstar, ScatLen, EffRan, delta;
    TF1* fitSP;
    TH1F* hFit;

    cout<<"AV18 potential s-wave: "<<endl;
    GetScattParameters(cats, ScatLen, EffRan, hFit, fitSP,2, false , false , 0);
    cout<<"a0: "<<ScatLen<< "  d0: "<< EffRan<<endl;
    delete hFit;

  }
}
