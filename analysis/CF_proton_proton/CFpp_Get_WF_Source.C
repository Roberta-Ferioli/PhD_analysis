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
//#include "/home/feriorob/PhD_analysis/analysis/utils.h" // contains some utility functions, such as SetGraphStyle, GetColor etc.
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
#include <TGraphErrors.h>
#include <vector>

void CFpp_Get_WF_Source()
{
    const double massProton = ParticleMass::MassProton;
    const double mu12=massProton/2.; // m1*m2/(m1+m2)
    const double SourceRadValue=1.249;
    const int nBins = 200;
    const double kmin = 0.;
    const double kmax = 400.;

    CATS Kitty;
    Kitty.SetMomBins(nBins, kmin, kmax);
    CATSparameters* cParSource = new CATSparameters(CATSparameters::tSource, 1, true);
    cParSource->SetParameter(0, SourceRadValue); 
    Kitty.SetAnaSource(GaussSource, *cParSource); // Set a Gaussian source with parameters saved in cParSource
    Kitty.SetQ1Q2(1); // 1 same charge; 0 neutral charge; -1
    Kitty.SetQuantumStatistics(true); // set it to true if you want quantum statistics
    Kitty.SetRedMass(mu12);
    Kitty.KillTheCat(); 

    TGraph *gCFpp = new TGraph(); //more simple possible ppCF
    for (int i=0; i<nBins; i++){
        double CorrFuncValue=Kitty.GetCorrFun(i);
        double kstar = Kitty.GetMomentum(i);
        gCFpp->SetPoint(i, kstar, CorrFuncValue);
    }

    // obtain the total wave function
    unsigned numGridPoints = Kitty.NumGridPts;
    unsigned numMomBins = Kitty.NumMomBins;
    unsigned short numChannels = Kitty.NumCh;

    TGraph *gWFpp = new TGraph(); //total wave function
    for (unsigned short iMom=0; iMom<numMomBins; iMom++){
        double WF_value = 0;
        for(unsigned iGrid=0; iGrid<numGridPoints; iGrid++){
            for (unsigned iCh=0; iCh<numChannels; iCh++){
                WF_value += Kitty.WaveFunction2[iMom][iGrid][iCh]*Kitty.ChannelWeight[iCh];
            }
        }
        double kstar = Kitty.GetMomentum(iMom);
        gWFpp->SetPoint(iMom, kstar, WF_value);
    }

    TFile *OutputFile = new TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/ppCF_WF_Source.root","recreate");
    OutputFile->cd();
    gCFpp->Write("gCFpp");
    gWFpp->Write("gWFpp");
}