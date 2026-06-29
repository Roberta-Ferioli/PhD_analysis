R__LOAD_LIBRARY($HOME/DLM/install/lib/libCATS.so) // good for sunrise setting. To change in case of different installation path


#include "/home/feriorob/DLM/install/include/CATS.h"
#include "/home/feriorob/DLM/install/include/CATSconstants.h"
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
//#include "/home/feriorob/PhD_analysis/analysis/utils.h" // contains some utility functions, such as SetGraphStyle, GetColor etc.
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
#include <TGraphErrors.h>
#include <vector>

void CF_pipiCATS()
{
    const double massPion = ParticleMass::MassPionPlusMinus;
    const double mu12=massPion/2.; // m1*m2/(m1+m2)
    const double SourceRadValue=1.25;
    const int nBins = 200;
    const double kmin = 0.;
    const double kmax = 400.;
    const int nRadBins = 400;
    const double rmax = 100; //fm
    bool SameCharge=false; // true for pp, false for pLambda

    CATS Kitty;
    Kitty.SetMomBins(nBins, kmin, kmax);
    CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
    Kitty.SetAnaSource(CauchySource, *cParSource); // Set a Gaussian source with parameters saved in cParSource
    if(SameCharge){
        Kitty.SetQ1Q2(1); // 1 same charge; 0 neutral charge; -1
        Kitty.SetQuantumStatistics(true); // set it to true if you want quantum statistics
    }else{
        Kitty.SetQ1Q2(-1); // 1 same charge; 0 neutral charge; -1
        Kitty.SetQuantumStatistics(false); // set it to true if you want quantum statistics
    }
    Kitty.SetRedMass(mu12);
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/feriorob/PhD_analysis/analysis/initial_test/CernBox");

    AnalysisObject.SetUpCats_pipi(Kitty,"Cauchy",0);

    Kitty.KillTheCat(); 

    TGraph *gCFpp = new TGraph(); //more simple possible ppCF
    for (int i=0; i<nBins; i++){
        double CorrFuncValue=Kitty.GetCorrFun(i);
        double kstar = Kitty.GetMomentum(i);
        gCFpp->SetPoint(i, kstar, CorrFuncValue);
    }

    // obtain the total wave function
    unsigned short NumChannels=Kitty.GetNumChannels();
    double weighList[NumChannels];
    if(NumChannels==1){
        weighList[0] = 1; // weights for the two channels, in case of no p-waves
    }
    if(NumChannels!=1){
        std::cerr << "Error: unexpected number of channels: " << NumChannels << std::endl;
        return;
    }

    TH2D *hWFpp = new TH2D("hWFpp","hWFpp",nRadBins,0.,rmax,nBins,kmin,kmax);
    for (unsigned short iMom=0; iMom<nBins; iMom++){
        for (unsigned short iRad=0; iRad<nRadBins; iRad++){
            double radius=hWFpp->GetXaxis()->GetBinCenter(iRad+1);
            double WFvalue=0.;
            for (unsigned short usCh=0; usCh<NumChannels; usCh++){
                WFvalue+=Kitty.EvalWaveFun2(iMom,radius,usCh)*weighList[usCh];
                }
                hWFpp->SetBinContent(iRad+1,iMom+1,WFvalue);
            }
        }

    TH1D *hSource = new TH1D("hSource","hSource",nRadBins,0.,rmax);
    for (unsigned short iRad=0; iRad<nRadBins; iRad++){
        double radius=hSource->GetXaxis()->GetBinCenter(iRad+1);
        double sourceVal=Kitty.EvaluateTheSource(0.,radius,0.);
        hSource->SetBinContent(iRad+1,sourceVal);
    }

    TFile *OutputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CoulomStudies/pipiCFCATS_differentCharge.root","recreate");
    OutputFile->cd();
    gCFpp->Write("gCFpipi");
    hWFpp->GetXaxis()->SetTitle("r (fm)");
    hWFpp->GetYaxis()->SetTitle("k* (MeV/c)");
    hWFpp->SetTitle("#pi#pi, |#psi|^{2} ");
    hWFpp->Write("hWFpipi");
    hSource->Write();
    OutputFile->Close();
}