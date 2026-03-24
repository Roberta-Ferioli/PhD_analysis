#include "CATS.h"
#include "CATSconstants.h"
#include "CommonAnaFunctions.h"
#include "DLM_Potentials.h"
#include "DLM_Source.h"
#include "DLM_Potentials.h"
#include "DLM_WfModel.h"
#include "DLM_CkModels.h"
#include "DLM_Ck.h"

#include <TFile.h>
#include <TCanvas.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TString.h>

const int p_PDG = 2212;
const int d_PDG = 1000010020;

TH1F GamowFactorApproximation(const double kmin, const double kmax, const int nbins, const double mu, const double q1q2)
{
  TH1F hist("hCF_GamowFactor", "Gamow factor; #it{k}* (MeV/#it{c}); C(#it{k}*)", nbins, kmin, kmax);

  for (int ibin = 1; ibin < hist.GetNbinsX()+1;ibin++) {
    const double k = hist.GetBinCenter(ibin);
    const double eta = q1q2 * AlphaFS * mu / k;
    const double Ac = 2. * Pi * eta / (std::exp( 2. * Pi * eta) - 1.);

    hist.SetBinContent(ibin, Ac);
  }

  return hist;
}


void pp_studies()
{
    TFile * OutputFile = TFile::Open("output/pp_studies.root", "recreate");
    auto CFDir = OutputFile->mkdir("CF");
    auto InvariantMassDir = OutputFile->mkdir("CInvariantMass");

    // SET THE GAUSSIAN SOURCE in fm
    CATSparameters SOURCE_PARS(CATSparameters::tSource, 1, true);

    
    std::vector<TH1F> CFs;
    std::vector<double> radii = {1.249, 2., 4.5, 7.};
    
    // SET THE BINNING
    const double kmin = 0.;
    const double kmax = 1000;
    const double binwidth = 1;
    const unsigned NumMomBins = int((kmax - kmin) / binwidth); // 1 MeV binning
    const double mu = (Mass_p * Mass_p) / (Mass_p + Mass_p); // reduced mass
    
    double PotPars1S0[8]={NN_AV18,v18_Coupled3P2,1,1,1,0,0,0};
    double PotPars3P0[8]={NN_AV18,v18_Coupled3P2,1,1,1,1,1,0};
    double PotPars3P1[8]={NN_AV18,v18_Coupled3P2,1,1,1,1,1,1};
    double PotPars3P2[8]={NN_AV18,v18_Coupled3P2,1,1,1,1,1,2};
    double PotPars1D2[8]={NN_AV18,v18_Coupled3P2,1,1,1,0,2,2};

    CATSparameters cPotPars1S0(CATSparameters::tPotential,8,true); cPotPars1S0.SetParameters(PotPars1S0);
    CATSparameters cPotPars3P0(CATSparameters::tPotential,8,true); cPotPars3P0.SetParameters(PotPars3P0);
    CATSparameters cPotPars3P1(CATSparameters::tPotential,8,true); cPotPars3P1.SetParameters(PotPars3P1);
    CATSparameters cPotPars3P2(CATSparameters::tPotential,8,true); cPotPars3P2.SetParameters(PotPars3P2);
    CATSparameters cPotPars1D2(CATSparameters::tPotential,8,true); cPotPars1D2.SetParameters(PotPars1D2);

    for (const auto& radius : radii) {

        std::vector<TH1F> histograms(4);
        SOURCE_PARS.SetParameter(0, radius);
        double Z1Z2 = 1.;

        // ------------------------------------------------- Coulomb only

        if (true) {
            CATS ppCoul;
            ppCoul.SetMomBins(NumMomBins, kmin, kmax);
            ppCoul.SetAnaSource(GaussSource, SOURCE_PARS);
            ppCoul.SetAnaSource(0, SOURCE_PARS.GetParameter(0));
            ppCoul.SetUseAnalyticSource(true);
            ppCoul.SetMomentumDependentSource(false);
            ppCoul.SetThetaDependentSource(false);
            ppCoul.SetExcludeFailedBins(false);
            ppCoul.SetQ1Q2(Z1Z2);
            ppCoul.SetPdgId(p_PDG, p_PDG);
            ppCoul.SetRedMass(mu);
            ppCoul.SetNumChannels(2);
            ppCoul.SetChannelWeight(0, 1./4.);
            ppCoul.SetChannelWeight(1, 3./4.);
            ppCoul.SetQuantumStatistics(0);
            ppCoul.KillTheCat();

            TH1F hPpCoul(Form("hCk_pp_Coulomb_r%.2f", radius), "Coulomb; #it{k}* (MeV/#it{c}); C(#it{k}*)", NumMomBins, kmin, kmax);
            for (unsigned uBin = 0; uBin < NumMomBins; uBin++)
            {
            hPpCoul.SetBinContent(uBin, ppCoul.GetCorrFun(uBin));
            hPpCoul.SetBinError(uBin, ppCoul.GetCorrFunErr(uBin));
            }

            histograms[0] = hPpCoul;
        }


        // ------------------------------------------------- Coulomb and strong
        if (true) {

            //double Z1Z2 = 1.;
            CATS ppCoulStrong;
            ppCoulStrong.SetMomBins(NumMomBins, kmin, kmax);
            ppCoulStrong.SetAnaSource(GaussSource, SOURCE_PARS);
            ppCoulStrong.SetAnaSource(0, SOURCE_PARS.GetParameter(0));
            ppCoulStrong.SetUseAnalyticSource(true);
            ppCoulStrong.SetMomentumDependentSource(false);
            ppCoulStrong.SetThetaDependentSource(false);
            ppCoulStrong.SetExcludeFailedBins(false);
            ppCoulStrong.SetQ1Q2(Z1Z2);
            ppCoulStrong.SetPdgId(p_PDG, p_PDG);
            ppCoulStrong.SetRedMass(mu);
            ppCoulStrong.SetNumChannels(4);
            ppCoulStrong.SetNumPW(0,3);
            ppCoulStrong.SetNumPW(1,2);
            ppCoulStrong.SetNumPW(2,2);
            ppCoulStrong.SetNumPW(3,2);
            ppCoulStrong.SetSpin(0,0);
            ppCoulStrong.SetSpin(1,1);
            ppCoulStrong.SetSpin(2,1);
            ppCoulStrong.SetSpin(3,1);
            ppCoulStrong.SetChannelWeight(0, 3./12.);
            ppCoulStrong.SetChannelWeight(1, 1./12.);
            ppCoulStrong.SetChannelWeight(2, 3./12.);
            ppCoulStrong.SetChannelWeight(3, 5./12.);
            ppCoulStrong.SetQuantumStatistics(0);

            ppCoulStrong.SetShortRangePotential(0,0,fDlmPot,cPotPars1S0);
            ppCoulStrong.SetShortRangePotential(0,2,fDlmPot,cPotPars1D2);
            ppCoulStrong.SetShortRangePotential(1,1,fDlmPot,cPotPars3P0);
            ppCoulStrong.SetShortRangePotential(2,1,fDlmPot,cPotPars3P1);
            ppCoulStrong.SetShortRangePotential(3,1,fDlmPot,cPotPars3P2);
            ppCoulStrong.KillTheCat();

            TH1F hPpCoulStrong(Form("hCk_pp_Coulomb_Strong_r%.2f", radius), "Coulomb + AV18; #it{k}* (MeV/#it{c}); C(#it{k}*)", NumMomBins, kmin, kmax);
            for (unsigned uBin = 0; uBin < NumMomBins; uBin++)
            {
            hPpCoulStrong.SetBinContent(uBin, ppCoulStrong.GetCorrFun(uBin));
            hPpCoulStrong.SetBinError(uBin, ppCoulStrong.GetCorrFunErr(uBin));
            }

            histograms[1] = hPpCoulStrong;

        }

        // ------------------------------------------------- Coulomb and strong s-wave
        if (true) {

            //double Z1Z2 = 1.;
            CATS ppCoulStrongSwave;
            ppCoulStrongSwave.SetMomBins(NumMomBins, kmin, kmax);
            ppCoulStrongSwave.SetAnaSource(GaussSource, SOURCE_PARS);
            ppCoulStrongSwave.SetAnaSource(0, SOURCE_PARS.GetParameter(0));
            ppCoulStrongSwave.SetUseAnalyticSource(true);
            ppCoulStrongSwave.SetMomentumDependentSource(false);
            ppCoulStrongSwave.SetThetaDependentSource(false);
            ppCoulStrongSwave.SetExcludeFailedBins(false);
            ppCoulStrongSwave.SetQ1Q2(Z1Z2);
            ppCoulStrongSwave.SetPdgId(p_PDG, p_PDG);
            ppCoulStrongSwave.SetRedMass(mu);
            ppCoulStrongSwave.SetNumChannels(1);
            ppCoulStrongSwave.SetNumPW(0,1);
            ppCoulStrongSwave.SetSpin(0,0);
            ppCoulStrongSwave.SetChannelWeight(0, 1.);
            ppCoulStrongSwave.SetQuantumStatistics(0);

            ppCoulStrongSwave.SetShortRangePotential(0,0,fDlmPot,cPotPars1S0);
            ppCoulStrongSwave.KillTheCat();

            TH1F hPpCoulStrongSwave(Form("hCk_pp_Coulomb_Strong_swave_r%.2f", radius), "Coulomb + AV18 (s-wave); #it{k}* (MeV/#it{c}); C(#it{k}*)", NumMomBins, kmin, kmax);
            for (unsigned uBin = 0; uBin < NumMomBins; uBin++)
            {
            hPpCoulStrongSwave.SetBinContent(uBin, ppCoulStrongSwave.GetCorrFun(uBin));
            hPpCoulStrongSwave.SetBinError(uBin, ppCoulStrongSwave.GetCorrFunErr(uBin));
            }

            histograms[2] = hPpCoulStrongSwave;

        }

        // ------------------------------------------------- Strong
        
        if (true) {
            CATS ppStrong;
            ppStrong.SetMomBins(NumMomBins, kmin, kmax);
            ppStrong.SetAnaSource(GaussSource, SOURCE_PARS);
            ppStrong.SetAnaSource(0, SOURCE_PARS.GetParameter(0));
            ppStrong.SetUseAnalyticSource(true);
            ppStrong.SetMomentumDependentSource(false);
            ppStrong.SetThetaDependentSource(false);
            ppStrong.SetExcludeFailedBins(false);
            ppStrong.SetQ1Q2(0.);
            ppStrong.SetPdgId(p_PDG, p_PDG);
            ppStrong.SetRedMass(mu);
            ppStrong.SetNumChannels(4);
            ppStrong.SetNumPW(0,3);
            ppStrong.SetNumPW(1,2);
            ppStrong.SetNumPW(2,2);
            ppStrong.SetNumPW(3,2);
            ppStrong.SetSpin(0,0);
            ppStrong.SetSpin(1,1);
            ppStrong.SetSpin(2,1);
            ppStrong.SetSpin(3,1);
            ppStrong.SetChannelWeight(0, 3./12.);
            ppStrong.SetChannelWeight(1, 1./12.);
            ppStrong.SetChannelWeight(2, 3./12.);
            ppStrong.SetChannelWeight(3, 5./12.);
            ppStrong.SetQuantumStatistics(0);

            ppStrong.SetNumPW(0, 1);
            ppStrong.SetShortRangePotential(0,0,fDlmPot,cPotPars1S0);
            ppStrong.SetShortRangePotential(0,2,fDlmPot,cPotPars1D2);
            ppStrong.SetShortRangePotential(1,1,fDlmPot,cPotPars3P0);
            ppStrong.SetShortRangePotential(2,1,fDlmPot,cPotPars3P1);
            ppStrong.SetShortRangePotential(3,1,fDlmPot,cPotPars3P2);
            ppStrong.KillTheCat();

            TH1F hPpStrong(Form("hCk_pp_Strong_r%.2f", radius), "AV18; #it{k}* (MeV/#it{c}); C(#it{k}*)", NumMomBins, kmin, kmax);
            for (unsigned uBin = 0; uBin < NumMomBins; uBin++)
            {
            hPpStrong.SetBinContent(uBin, ppStrong.GetCorrFun(uBin));
            hPpStrong.SetBinError(uBin, ppStrong.GetCorrFunErr(uBin));
            }
        
            histograms[3] = hPpStrong;
        }
        
        OutputFile->cd();
        for (auto& hist : histograms) {
            hist.Write();
        }

        // ----------------------------------------- LL strong only
        DLM_Ck Ck_Lednicky(1, 4, NumMomBins, kmin, kmax, Lednicky_SingletTriplet);
        // parameters taken from https://www.nature.com/articles/s42005-023-01221-0
        Ck_Lednicky.SetSourcePar(0, SOURCE_PARS.GetParameter(0));
        Ck_Lednicky.SetPotPar(0, 18.17);   // scattering length, singlet
        Ck_Lednicky.SetPotPar(1, 2.80);     // effective range, singlet
        Ck_Lednicky.SetPotPar(2, 0.);        // scattering length, triplet
        Ck_Lednicky.SetPotPar(3, 0.);        // effective range, triplet
        Ck_Lednicky.Update();
        RootFile_DlmCk("output/pp_studies_LL.root", Form("gCk_pp_Lednicky_r%.2f", radius), &Ck_Lednicky);

        // ----------------------------------------- LL strong and coulomb
        DLM_Ck Ck_CoulombLednicky(1, 6, NumMomBins, kmin, kmax, LednickyCoulomb_Triplet);
        Ck_CoulombLednicky.SetSourcePar(0, SOURCE_PARS.GetParameter(0));
        Ck_CoulombLednicky.SetPotPar(0, 18.17);       // scattering length, singlet
        Ck_CoulombLednicky.SetPotPar(1, 2.80);        // effective range, singlet
        Ck_CoulombLednicky.SetPotPar(2, 0.);        // scattering length, triplet
        Ck_CoulombLednicky.SetPotPar(3, 0.);        // effective range, triplet
        Ck_CoulombLednicky.SetPotPar(4, mu);          // reduced mass
        Ck_CoulombLednicky.SetPotPar(5, 1);           // Q1Q2
        Ck_CoulombLednicky.Update();
        RootFile_DlmCk("output/pp_studies_LL_Coulomb.root", Form("gCk_pp_CoulombLednicky_r%.2f", radius), &Ck_CoulombLednicky);

        // ----------------------------------------- LL coulomb only
        DLM_Ck Ck_CoulombOnlyLednicky(1, 6, NumMomBins, kmin, kmax, LednickyCoulomb_Triplet);
        Ck_CoulombOnlyLednicky.SetSourcePar(0, SOURCE_PARS.GetParameter(0));
        Ck_CoulombOnlyLednicky.SetPotPar(0, 0.);       // scattering length, singlet
        Ck_CoulombOnlyLednicky.SetPotPar(1, 0.);        // effective range, singlet
        Ck_CoulombOnlyLednicky.SetPotPar(2, 0.);        // scattering length, triplet
        Ck_CoulombOnlyLednicky.SetPotPar(3, 0.);        // effective range, triplet
        Ck_CoulombOnlyLednicky.SetPotPar(4, mu);          // reduced mass
        Ck_CoulombOnlyLednicky.SetPotPar(5, 1);           // Q1Q2
        Ck_CoulombOnlyLednicky.Update();
        RootFile_DlmCk("output/pp_studies_LL_CoulombOnly.root", Form("gCk_pp_CoulombOnlyLednicky_r%.2f", radius), &Ck_CoulombOnlyLednicky);

    }

    OutputFile->Close();

}