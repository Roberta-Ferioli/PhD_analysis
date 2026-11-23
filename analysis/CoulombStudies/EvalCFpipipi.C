#include <iostream>
#include <fstream>
#include <cstring>
#include <vector>
#include <cmath>
#include <TROOT.h>
#include <TChain.h>
#include <TTree.h>
#include <TApplication.h>
#include <TFile.h>
#include <TNtuple.h>
#include <TH2.h>
#include <TF1.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include "gsl/gsl_sf_hyperg.h"
#include "gsl/gsl_sf_gamma.h"
#include <gsl/gsl_math.h>
#include <gsl/gsl_sf_coulomb.h>
//#include <gsl/gsl_eigen.h>
//#include </Users/raffaele/alice/sw/osx_arm64/boost/v1.83.0-alice1-local1/include/boost/math/special_functions/spherical_harmonic.hpp>
//#include </opt/homebrew/lib/python3.9/site-packages/pythran/boost/math/special_functions/bessel.hpp>
//#include </opt/homebrew/Cellar/gsl/2.7.1/include/gsl/gsl_sf.h>
#include <TGraph2D.h>
#include <TGraph.h>
#include <TVector3.h>
#include <TMath.h>
#include <TRandom2.h>
#include <TRandom3.h>
#include <TLorentzVector.h>
#include <TGenPhaseSpace.h>
#include <TParticle.h>
#include <random>
#include <stdio.h>
#include <cstdlib>
#include <ctime>
#include <tgmath.h>
#include <TRandom.h>


using namespace std;

auto RandomGen = new TRandom();
const double Pi = TMath::Pi();

const double fermi = 1./197.3269631;
const double m1 = 139.57061;
const double m2 = 139.57061;
const double m3 = 139.57061;
const double mu12 = m1*m2/(m2 + m1);
const double mu312 = m3*(m2 + m1)/(m1 + m2 + m3);
const double alphaQED = 1/137.035999084;

const double Mass = m1/2.;


const double rhoMin = 950;
const double rhoMax = 1000;


const int Nsteps = 25000;
const double h = 0.04;

int Nstates = 100;

int NumberOfPiPi(int l){

    if(pow(-1,l)==1){
        return 2.*l+1;
    }else if(pow(-1,l)==-1){
        return 0;
    }else{
        cout<<"ERROR in NumberOfPiPi() macro"<<endl;
        return 0;
    }


}

TGraph* PiPiWF(double k){

    int Nspin = 1;
//    double eta = alphaQED*4.*Pi*mu12/k;
    double eta = alphaQED*mu12/k;
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.05+u*0.05;    
        for (int i = 0; i < 100; i++)
        {
            if(NumberOfPiPi(i)==0) continue;
            int status = gsl_sf_coulomb_wave_FG_e(eta, x, i, i, &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 2./Nspin*pow(F.val/x,2)*NumberOfPiPi(i);
        }
        double r = x/(k*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}
TGraph* PiPiOCWF(double k){

    int Nspin = 1;
//    double eta = alphaQED*4.*Pi*mu12/k;
    double eta = -alphaQED*mu12/k;
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.05+u*0.05;    
        for (int i = 0; i < 100; i++)
        {
            int status = gsl_sf_coulomb_wave_FG_e(eta, x, i, i, &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 1./Nspin*pow(F.val/x,2)*(2.*i+1);
        }
        double r = x/(k*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}

TGraph* CauchySource(double rexp){

    TGraph *hSource = new TGraph();
    double lambda = 0.9;
    for (int u = 0; u < 50000; u++)
    {
        double x = u*0.01;    
        double Source = 4.*Pi*pow(x,2)*1./pow(Pi,2)*rexp/pow(pow(rexp,2)+pow(x,2),2);
        //Source = lambda* Source;
        hSource -> SetPoint(u,x,Source);
    }    
    return hSource;
}

TGraph* Source2B(double r0){

    TGraph *hSource = new TGraph();
    for (int u = 0; u < 15000; u++)
    {
        double x = u*0.01;    
        double Source = 4.*Pi*pow(x,2)*1./pow(4.*Pi*r0*r0,3./2.)*exp(-pow(x/(2.*r0),2));
        hSource -> SetPoint(u,x,Source);
    }    
    return hSource;
}

TGraph* SourceEFF(double r0, double rR){


    TGraph *hSourcePP = Source2B(r0);
    TGraph *hSourcePR = Source2B(1/sqrt(2.)*sqrt(r0*r0+rR*rR));
    TGraph *hSourceRR = Source2B(rR);
    TGraph *hSource = new TGraph();
    double Pp = 0.31890661;
    for (int u = 0; u < 15000; u++)
    {
        double x = u*0.01;    
        double Source = Pp*Pp*hSourcePP->Eval(x) + 2.*Pp*(1.-Pp)*hSourcePR->Eval(x) + (1.-Pp)*(1.-Pp)*hSourcePP->Eval(x);
        hSource -> SetPoint(u,x,Source);
    }    
    return hSource;
}


TGraph* CorrelationFunctionPiPi(double rexp, int SourceType, double lambda){

    TGraph *hSource = new TGraph();

    bool Gauss=false, Cauchy=false;
    if(SourceType==0){
        Gauss = true;
        cout<<"Gaussian Source chosen!"<<endl;
        hSource = Source2B(rexp);
    }else if(SourceType==1){
        Cauchy = true;
        cout<<"Cauchy Source chosen!"<<endl;
        hSource = CauchySource(rexp);
    }
    if(!Gauss&&!Cauchy) cout<<"ERROR in source type"<<endl;

    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    //double lambda = 0.4;
    TGraph *hWF[40];
    for (int i = 0; i < 40; i++)
    {
        double kstar = 1.*(1. + i);
        hWF[i] = PiPiWF(kstar);
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            if(r<150) CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>150) CF = CF + hSource->Eval(r)*0.05;
        }
        hCF->SetPoint(i,kstar,CF);
        hCFmodel->SetPoint(i,kstar,lambda*CF+1.-lambda);
    }

    TFile *output = new TFile(Form("Out2B_Source%i_R%.1ffm_l%.2f.root",SourceType,rexp,lambda),"recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();
    
    return hCF;
}

TGraph* CorrelationFunctionPiPiEff(double r0, double r1, double lambda){

    TGraph *hSource = SourceEFF(r0,r1);
    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    //double lambda = 0.4;
    TGraph *hWF[40];
    for (int i = 0; i < 40; i++)
    {
        double kstar = 1.*(1. + i);
        hWF[i] = PiPiWF(kstar);
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            if(r<150) CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>150) continue; //CF = CF + hSource->Eval(r)*0.05;
        }
        hCF->SetPoint(i,kstar,CF);
        hCFmodel->SetPoint(i,kstar,lambda*CF+1.-lambda);
    }

    TFile *output = new TFile(Form("Out2B_R0%.1ffm_R1%.1ffm_l%.2f.root",r0,r1,lambda),"recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();
    
    return hCF;
}

TGraph* CorrelationFunctionPiPiOCEff(double r0, double r1, double lambda){

    TGraph *hSource = SourceEFF(r0,r1);
    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    //double lambda = 0.4;
    TGraph *hWF[40];
    for (int i = 0; i < 40; i++)
    {
        double kstar = 1.*(1. + i);
        hWF[i] = PiPiOCWF(kstar);
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            if(r<150) CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>150) CF = CF + hSource->Eval(r)*0.05;
        }
        hCF->SetPoint(i,kstar,CF);
        hCFmodel->SetPoint(i,kstar,lambda*CF+1.-lambda);
    }

    TFile *output = new TFile(Form("Out2BOC_R0%.1ffm_R1%.1ffm_l%.2f.root",r0,r1,lambda),"recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();
    
    return hCF;
}


void ComputeMany(){

    TGraph *hCFm[70][60];
    for (int i = 0; i < 70; i++)
    {
        double R = 5.0+0.1*i;
        TGraph *hCF = CorrelationFunctionPiPi(R, 0, 0.5);
        for (int j = 0; j < 60; j++)
        {
            hCFm[i][j] = new TGraph();
            double lambda = 0.1 + j*0.01;
            for (int u = 0; u < hCF->GetN(); u++)
            {
                hCFm[i][j] -> SetPoint(u, hCF->GetPointX(u),lambda*hCF->GetPointY(u) + 1. - lambda);
            }
            
        }
        
    }

    TFile *outfile = new TFile("all.root","recreate");
    outfile->cd();
    for (int i = 0; i < 70; i++)
    {
        double R = 5.0+0.1*i;
        for (int j = 0; j < 60; j++)
        {
            double lambda = 0.1 + j*0.01;
            hCFm[i][j] -> Write(Form("hCF_R%.1f_l%.2f",R,lambda));
        }
        
    }
    outfile->Close();
    
}

void ComputeMany2(){

    TGraph *hCFm[70][80];
    double lambda = 0.64;
    for (int i = 0; i < 10; i++)
    {
        double R0 = 8.0+0.1*i;
        for (int j = 60; j < 70; j++)
        {
            hCFm[i][j] = new TGraph();
            double R1 = R0+0.1*j;
            TGraph *hCF = CorrelationFunctionPiPiEff(R0, R1, lambda);
            for (int u = 0; u < hCF->GetN(); u++)
            {
                hCFm[i][j] -> SetPoint(u, hCF->GetPointX(u),lambda*hCF->GetPointY(u) + 1. - lambda);
            }
            
        }
        
    }
/*
    TFile *outfile = new TFile("all2.root","recreate");
    outfile->cd();
    for (int i = 0; i < 14; i++)
    {
        double R0 = 5.0+0.5*i;
        for (int j = 20; j < 30; j++)
        {
            double R1 = R0+0.5*j;
            hCFm[i][j] -> Write(Form("hCF_R%.1f_R%.1f",R0,R1));
        }
        
    }
    outfile->Close();
*/    
}

void ComputeMany3(){

    TGraph *hCFm[70][80];
    double lambda = 0.64;
    for (int i = 0; i < 10; i++)
    {
        double R0 = 8.0+0.1*i;
        for (int j = 60; j < 70; j++)
        {
            hCFm[i][j] = new TGraph();
            double R1 = R0+0.1*j;
            TGraph *hCF = CorrelationFunctionPiPiEff(R0, R1, lambda);
            for (int u = 0; u < hCF->GetN(); u++)
            {
                hCFm[i][j] -> SetPoint(u, hCF->GetPointX(u),lambda*hCF->GetPointY(u) + 1. - lambda);
            }
            
        }
        
    }
/*
    TFile *outfile = new TFile("all2.root","recreate");
    outfile->cd();
    for (int i = 0; i < 14; i++)
    {
        double R0 = 5.0+0.5*i;
        for (int j = 20; j < 30; j++)
        {
            double R1 = R0+0.5*j;
            hCFm[i][j] -> Write(Form("hCF_R%.1f_R%.1f",R0,R1));
        }
        
    }
    outfile->Close();
*/    
}


void ReadAndWrite(){

    TGraph *hCFm[70][150];
    double lambda = 0.6;
    int istart = 0;
    for (int i = 0; i < 70; i++)
    {
        double R0 = 5.0+0.1*i;     
        for (int j = 0; j < 150; j++)
        {
            double R1 = R0+0.1*j;
            if(((!(R0>=8.&&R0<9.)||!(R1>=R0+6&&R1<R0+8))&&int(R0*10) % 5 == 0&&int(R1*10) % 5 == 0)||((R0>=8.&&R0<9.)&&(R1>=R0+6&&R1<R0+8))){
            TFile *inputFile = new TFile(Form("Out2B_R0%.1ffm_R1%.1ffm_l0.64.root",R0,R1),"read");
            hCFm[i][j] = (TGraph*)inputFile->Get("hCF_genuine");
            inputFile->Close();   
            }
        }
    }

    TFile *outfile = new TFile("all_l0.6.root","recreate");
    outfile->cd();
    for (int i = 0; i < 70; i++)
    {
        double R0 = 5.0+0.1*i;
        for (int j = 0; j < 150; j++)
        {
            double R1 = R0+0.1*j;
            if(((!(R0>=8.&&R0<9.)||!(R1>=R0+6&&R1<R0+8))&&int(R0*10) % 5 == 0&&int(R1*10) % 5 == 0)||((R0>=8.&&R0<9.)&&(R1>=R0+6&&R1<R0+8))){
                for (int u = 0; u < hCFm[i][j] -> GetN(); u++)
                {
                    hCFm[i][j] -> SetPointY(u,lambda*(hCFm[i][j] -> GetPointY(u))+1.-lambda);
                }
                
                hCFm[i][j] -> Write(Form("hCF_R%.1f_R%.1f",R0,R1));
            }
        }
    }
    outfile->Close();
    
}
int NumberOfPiPiPi(int K){

    double N = (K+1)*pow(K+2,2)*(K+3)/12.;
    int n = int((K+2)/3.);
    int n3 = 3*n;
    double rn = 0;
    if(K==(n3-2)){
        rn =  3./2.*(n3-1)*(n3+1)/(n3*n3+3.);
    }else{
        rn = 1./2.*(n3+2)*(n3+1)/n3/(n+1);
    }
    double Nmixed = N/rn;
    double Nanti = 0;
    if(pow(-1,K)==-1){
        Nanti = (N - Nmixed)/2.; 
    }else{
        Nanti = (N - Nmixed - K/2 -1)/2.;
    }
    int Nsymm = N - Nmixed - Nanti;

    //cout<<N<<"  "<<Nanti<<" "<<Nmixed<<"    "<<Nsymm<<endl;
    return Nsymm;
}

TGraph* PiPiPiWF(double Q){

    int Nspin = 1;
    double eta = 16.*alphaQED*Mass/(Pi*Q);
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.06+u*0.06;    
        for (int i = 0; i < 100; i++)
        {
            if(NumberOfPiPiPi(i)==0) continue;
            int status = gsl_sf_coulomb_wave_FG_e(eta, x, i+3./2., i+3./2., &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 768./Nspin/Pi/pow(x,5)*pow(F.val,2)*NumberOfPiPiPi(i);
        }
        double r = x/(Q*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}
TGraph* PiPiPiWFModified(double Q){

    int Nspin = 1;
    double eta = 16.*alphaQED*Mass/(Pi*Q)*exp(-pow(Q/12.3,4));
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.06+u*0.06;    
        for (int i = 0; i < 100; i++)
        {
            if(NumberOfPiPiPi(i)==0) continue;
            int status = gsl_sf_coulomb_wave_FG_e(eta, x, i+3./2., i+3./2., &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 768./Nspin/Pi/pow(x,5)*pow(F.val,2)*NumberOfPiPiPi(i);
        }
        double r = x/(Q*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}

TGraph* Pi0Pi0Pi0WF(double Q){

    int Nspin = 1;
    double eta = 16.*alphaQED*Mass/(Pi*Q);
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.06+u*0.06;    
        for (int i = 0; i < 50; i++)
        {
            if(NumberOfPiPiPi(i)==0) continue;
            //int status = gsl_sf_coulomb_wave_FG_e(eta, x, i+3./2., i+3./2., &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 768./Nspin/Pi/pow(x,5)*pow(sqrt(Pi*x/2.)*gsl_sf_bessel_Jn(i+2, x),2)*NumberOfPiPiPi(i);
        }
        double r = x/(Q*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}

int ComputeStatesS(double K){

    int count = 0;
    int countTOT = 0;
    double Stot = 0.;



        int NoS = pow(K+2,2)*(K+1)*(K+3)/12.;
        //cout<<"K = "<<K<<endl;
        int Nnu = int(K/2.) + 1;

        //cout<<"Nst.  l12   l312  Stot   L   S12  |  Jtot    MJ |  PL    PS  | Keep? "<<endl;

        for (int nu = 0; nu < Nnu; nu++)
        {
            int Ltot12 = K - 2*nu;
            for (int j = 0; j < Ltot12+1; j++)
            {
                int l12 = j;
                int l312 = Ltot12 - j;
                for (int L = abs(l12-l312); L <= (l12+l312); L++)
                {
                    for (int Lz = -L; Lz <= L; Lz++)
                    {
                        double ParityL = pow(-1,l12);
                        TString Result = "YES";
                        if(ParityL<0) Result = "NO";
                        if(Result=="YES") count++;
                        countTOT++;
                    }
                                
                }
                
            }
            
        }


    //cout<<"Total expected states: "<<NoS<<endl;
    //cout<<"Total conted states: "<<countTOT<<endl;
    //cout<<"Correct symmetry states: "<<count<<endl;
    
    return count;

}

int NSstates[100];
void CalculateSymmStates(){
    for (int i = 0; i < 100; i++)
    {
        NSstates[i] = ComputeStatesS(i);
    }
}


TGraph* PiPiPiOCWF(double Q){

    int Nspin = 1;
    double eta = -16./3.*alphaQED*Mass/(Pi*Q);
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.06+u*0.06;    
        for (int i = 0; i < 100; i++)
        {
            //if(u==0) Nstates[i] = ComputeStatesS(i);
            int status = gsl_sf_coulomb_wave_FG_e(eta, x, i+3./2., i+3./2., &F, &Fp, &G, &Gp, &exp_F, &exp_G);
            Psi2 = Psi2 + 2./(3.*2.)*768./Nspin/Pi/pow(x,5)*pow(F.val,2)*NSstates[i];
        }
        double r = x/(Q*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}

TGraph* Pi0Pi0AntiPi0WF(double Q){

    int Nspin = 1;
    double eta = -16./3.*alphaQED*Mass/(Pi*Q);
    //cout<<"Eta: "<<eta<<endl;
    gsl_sf_result F, Fp, G, Gp;
    double exp_F, exp_G;
    TGraph *hPsi2 = new TGraph();
    for (int u = 0; u < 4000; u++)
    {
        double Psi2 = 0;
        double x = 0.06+u*0.06;    
        for (int i = 0; i < 80; i++)
        {
            Psi2 = Psi2 + 2./(3.*2.)*768./Nspin/Pi/pow(x,5)*pow(sqrt(Pi*x/2.)*gsl_sf_bessel_Jn(i+2, x),2)*NSstates[i];
        }
        double r = x/(Q*fermi);
        hPsi2 -> SetPoint(u,r,Psi2);
        //cout<<r<<"  "<<Psi2<<endl;
    }    
    return hPsi2;

}


TGraph* SourceHC(double rho0){

    TGraph *hSource = new TGraph();
    for (int u = 0; u < 50000; u++)
    {
        double x = u*0.01;    
        double Source = pow(x,5)*1./(pow(rho0,6))*exp(-pow(x/rho0,2));
        hSource -> SetPoint(u,x,Source);
    }    
    return hSource;
}

//*** Soruce uncorrected  for phi */
double Source_ppp_rrr_func(double *xx, double *par){ // no normalization p*p*p
    double rho  = xx[0];
    double R   = par[0];

    double prefactor = std::pow(rho, 5) / (64.*std::pow(R, 6) * std::pow(TMath::Pi(), 3));


    double expo = -(rho * rho / (4.0 *R * R));

    return prefactor * std::exp(expo);
}


double Source_Mixed_func(double *xx, double *par) //rrp --> R1=Rr R2=Rp ppr --> R1=Rp R2=Rr
{
    double rho  = xx[0];
    double phi  = xx[1];
    double R1   = par[0];
    double R2   = par[1];

    double prefactor = std::pow(rho, 5) *
                        (3.0 * std::sqrt(3.0) / (64.0 * TMath::Pi()*TMath::Pi()*TMath::Pi())) /
                        (std::pow(R1, 3) * std::pow(2.0 * R2 * R2 + R1 * R1, 1.5));

    double c2 = std::cos(phi) * std::cos(phi);
    double s2 = std::sin(phi) * std::sin(phi);

    double expo = -(rho * rho / 4.0) *
                  (c2 / (R1 * R1) + 3.0 * s2 / (2.0 * R2 * R2 + R1 * R1));

    return prefactor * std::exp(expo);
}


/* Source corrected for phi*/
double I_func_Mixed(double *xx, double *par) //function integrated prr -> R1=Rr R2=Rp ppr --> R1=Rp R2=Rr
{
    double rho  = xx[0];
    double R1   = par[0];
    double R2   = par[1];

    double prefactor = 3.0 * std::sqrt(3.0) * std::pow(rho, 5) /(64.*std::pow(TMath::Pi(), 3) * std::pow(R1, 3) * std::pow(2.0 * R2 * R2 + R1 * R1, 1.5));
    double a = 1./(R1*R1);
    double b = 3./(2.*R2*R2 + R1*R1);


    double expo = -(rho * rho / 8.0) * (a+b);

    double hyp = gsl_sf_hyperg_0F1(2.,(1./256.)*std::pow((a-b),2)*std::pow(rho,4)); // 0F1[2, (1/256)*(a-b)^2*rho^4]
    double gamma   = gsl_sf_gamma(2.);
    //std::cout << "hyp = " << hyp << std::endl;
    //std::cout << "gamma = " << gamma << std::endl;

    return  prefactor *  std::exp(expo) * hyp/gamma;
}


//TGraph* CorrelationFunctionPiPiPi(double rho0, double lambda,double Rp, double Rr){
TGraph* CorrelationFunctionPiPiPi(double lambda, double R1, double R2, TDirectory *dir)
{
    TF1 *Source_integrated = nullptr;
    double rho_min = 0.01;
    double rho_max = 100.0;
    //TGraph *hSource = SourceHC(rho0);
    double other_integration_angles = std::pow(4.*TMath::Pi(), 2); 
    if(R1==R2)
    {
        TF1 *Source_ppp = new TF1(Form("Source_ppp_%f", R1), Source_ppp_rrr_func, rho_min, rho_max, 2);
        Source_ppp->SetParameters(R1);

        Source_integrated = new TF1(
            Form("Source_ppp_integrated_%f", R1),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * Source_ppp->Eval(x[0]); //integral on phi = TMath::Pi()/2
            },
            rho_min, rho_max,
            2
        );
    }
    else{
        Source_integrated = new TF1(
            Form("Source_MixedCharge_integrated_2%f_%f", R1, R2),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * (I_func_Mixed(x, par)); //integral on phi = TMath::Pi()/2
            },
            rho_min, rho_max,
            2
        );
        Source_integrated->SetParameters(R1, R2);
    }

    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    double lambda3B = pow(lambda,3./2.);
    TGraph *hWF[100];

    for (int i = 0; i < 40; i++)
    {
        double Q = 2.*(1. + i);
        hWF[i] = PiPiPiWF(Q);
        double CF = 0;
        for (int u = 0; u < 2000; u++)
        {
            double r = 0.05 + u*0.05;
            CF = CF + hWF[i]->Eval(r)*Source_integrated->Eval(r)*0.05;
            if(r>200) CF = CF + Source_integrated->Eval(r)*0.05;
        }
        hCF->SetPoint(i,Q*sqrt(6.)/1000.,CF);
        //cout <<Q<<" "<<CF<<endl;
        hCFmodel->SetPoint(i,Q*sqrt(6.)/1000.,lambda3B*CF+1-lambda3B);
    }
    
    dir->cd();
    hCF->Write(Form("hCF_genuine_R1%.1f_R2%.1f", R1, R2));
    hCFmodel->Write(Form("hCF_model_R1%.1f_R2%.1f", R1, R2));
    Source_integrated->Write(Form("Source_R1%.1f_R2%.1f", R1, R2));
    std::cout << "Correlation function for R1 = " << R1 << " and R2 = " << R2 << " written to output file." << std::endl;

    return hCFmodel;
}


TGraph* CorrelationFunctionPiPiPiOC(double lambda, double R1, double R2, TDirectory *dir)
{
    // CalculateSymmStates();  // rimossa: ora viene chiamata una sola volta in SumCF
    TF1 *Source_integrated = nullptr;
    double rho_min = 0.0;
    double rho_max = 100.0;
    //TGraph *hSource = SourceHC(rho0);
    double other_integration_angles = std::pow(4.*TMath::Pi(), 2); 
    if(R1==R2)
    {
        TF1 *Source_ppp = new TF1(Form("Source_ppp_%f", R1), Source_ppp_rrr_func, rho_min, rho_max, 2);
        Source_ppp->SetParameters(R1);

        Source_integrated = new TF1(
            Form("Source_ppp_integrated_%f", R1),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * Source_ppp->Eval(x[0]); //integral on phi = TMath::Pi()/2
            },
            rho_min, rho_max,
            2
        );
    }
    else{
        Source_integrated = new TF1(
            Form("Source_MixedCharge_integrated_2%f_%f", R1, R2),
            [=](double *x, double *par) {
                return (TMath::Pi()/16.) * other_integration_angles * (I_func_Mixed(x, par)); //integral on phi = TMath::Pi()/2
            },
            rho_min, rho_max,
            2
        );
        Source_integrated->SetParameters(R1, R2);
    }

    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    double lambda3B = pow(lambda,3./2.);
    TGraph *hWF[100];

    for (int i = 0; i < 40; i++)
    {
        double Q = 2.*(1. + i);
        hWF[i] = PiPiPiOCWF(Q);
        double CF = 0;
        for (int u = 0; u < 2000; u++)
        {
            double r = 0.05 + u*0.05;
            CF = CF + hWF[i]->Eval(r)*Source_integrated->Eval(r)*0.05;
            if(r>200) CF = CF + Source_integrated->Eval(r)*0.05;
        }
        hCF->SetPoint(i,Q*sqrt(6.)/1000.,CF);
        //cout <<Q<<" "<<CF<<endl;
        hCFmodel->SetPoint(i,Q*sqrt(6.)/1000.,lambda3B*CF+1-lambda3B);
    }
    
    dir->cd();
    hCF->Write(Form("hCF_genuine_OC_R1%.1f_R2%.1f", R1, R2));
    hCFmodel->Write(Form("hCF_model_OC_R1%.1f_R2%.1f", R1, R2));
    Source_integrated->Write(Form("Source_OC_R1%.1f_R2%.1f", R1, R2));
    std::cout << "Correlation function for R1 = " << R1 << " and R2 = " << R2 << " written to output file." << std::endl;

    return hCFmodel;
}

TGraph* CorrelationFunctionPiPiPiModified(double rho0, double lambda){

    TGraph *hSource = SourceHC(rho0);
    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    double lambda3B = pow(lambda,3./2.);
    TGraph *hWF[100];

    for (int i = 0; i < 40; i++)
    {
        double Q = 2.*(1. + i);
        hWF[i] = PiPiPiWFModified(Q);
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>200) CF = CF + hSource->Eval(r)*0.05;
            //if(i==39) cout<<r<<"    "<<hSource->Eval(r)<<"  "<<hWF[i]->Eval(r)<<"   "<<CF<<endl;
        }
        hCF->SetPoint(i,Q*sqrt(6.)/1000.,CF);
        //cout <<Q<<" "<<CF<<endl;
        hCFmodel->SetPoint(i,Q*sqrt(6.)/1000.,lambda3B*CF+1-lambda3B);
    }
    
    TFile *output = new TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/3bodyKt1RaffaCode.root","recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();


    return hCFmodel;
}


TGraph* CorrelationFunctionPi0Pi0Pi0(double rho0, double lambda){

    TGraph *hSource = SourceHC(rho0);
    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    double lambda3B = pow(lambda,3./2.);
    TGraph *hWF[100];

    for (int i = 0; i < 40; i++)
    {
        double Q = 2.*(1. + i);
        hWF[i] = Pi0Pi0Pi0WF(Q);
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>200) CF = CF + hSource->Eval(r)*0.05;
            //if(i==39) cout<<r<<"    "<<hSource->Eval(r)<<"  "<<hWF[i]->Eval(r)<<"   "<<CF<<endl;
        }
        hCF->SetPoint(i,Q*sqrt(6.)/1000.,CF);
        //cout <<Q<<" "<<CF<<endl;
        hCFmodel->SetPoint(i,Q*sqrt(6.)/1000.,lambda3B*CF+1-lambda3B);
    }
    
    TFile *output = new TFile(Form("Out3B0_rho%.1ffm_l%.2f.root",rho0,lambda),"recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();


    return hCFmodel;
}


TGraph* CorrelationFunctionPi0Pi0AntiPi0(double rho0, double lambda){

    CalculateSymmStates();
    TGraph *hSource = SourceHC(rho0);
    TGraph *hCF = new TGraph();
    TGraph *hCFmodel = new TGraph();
    double lambda3B = pow(lambda,3./2.);
    TGraph *hWF[100];

    for (int i = 0; i < 40; i++)
    {
        double Q = 2.*(1. + i); 
        hWF[i] = Pi0Pi0AntiPi0WF(Q);
        //cout<<"OK"<<endl;
        double CF = 0;
        for (int u = 0; u < 10000; u++)
        {
            double r = 0.05 + u*0.05;
            CF = CF + hWF[i]->Eval(r)*hSource->Eval(r)*0.05;
            if(r>200) CF = CF + hSource->Eval(r)*0.05;
            //if(i==39) cout<<r<<"    "<<hSource->Eval(r)<<"  "<<hWF[i]->Eval(r)<<"   "<<CF<<endl;
        }
        hCF->SetPoint(i,Q*sqrt(6.)/1000.,CF);
        //cout <<Q<<" "<<CF<<endl;
        hCFmodel->SetPoint(i,Q*sqrt(6.)/1000.,lambda3B*CF+1-lambda3B);
    }
    
    TFile *output = new TFile(Form("Out3BOC_rho%.1ffm_l%.2f.root",rho0,lambda),"recreate");
    output->cd();
        hCF->Write("hCF_genuine");
        hCFmodel->Write("hCF_model");
        hWF[0]->Write("WF0");
        hWF[39]->Write("WF39");
        hSource->Write("Source");
    output->Close();


    return hCFmodel;
}


// Calcola le 4 componenti + il totale per una riga e li salva in topDir
static void ProcessRow(TDirectory *topDir, TDirectory *summaryDir,
                       const std::string &name, int idx,
                       double Rp, double Rr, double Pp, double lambdaFlat,
                       bool OC, double lambda)
{
    TDirectory *rowDir = topDir->mkdir(Form("%03d_%s", idx, name.c_str()));
    TDirectory *dPPP = rowDir->mkdir("PPP");
    TDirectory *dPPR = rowDir->mkdir("PPR");
    TDirectory *dPRR = rowDir->mkdir("PRR");
    TDirectory *dRRR = rowDir->mkdir("RRR");
    TDirectory *dW   = rowDir->mkdir("weighted");

    TGraph *gPPP, *gRRR, *gPPR, *gPRR;
    if (!OC) {
        gPPP = CorrelationFunctionPiPiPi(lambda, Rp, Rp, dPPP);
        gRRR = CorrelationFunctionPiPiPi(lambda, Rr, Rr, dRRR);
        gPPR = CorrelationFunctionPiPiPi(lambda, Rp, Rr, dPPR);
        gPRR = CorrelationFunctionPiPiPi(lambda, Rr, Rp, dPRR);
    } else {
        gPPP = CorrelationFunctionPiPiPiOC(lambda, Rp, Rp, dPPP);
        gRRR = CorrelationFunctionPiPiPiOC(lambda, Rr, Rr, dRRR);
        gPPR = CorrelationFunctionPiPiPiOC(lambda, Rp, Rr, dPPR);
        gPRR = CorrelationFunctionPiPiPiOC(lambda, Rr, Rp, dPRR);
    }

    const double wPPP = pow(Pp,3);
    const double wPRR = 3.*Pp*pow(1-Pp,2);
    const double wPPR = 3.*pow(Pp,2)*(1-Pp);
    const double wRRR = pow(1-Pp,3);

    TGraph *hCFtotal = new TGraph();
    TGraph *wgPPP = new TGraph(), *wgPPR = new TGraph(), *wgPRR = new TGraph(), *wgRRR = new TGraph();
    for (int i = 0; i < gPPP->GetN(); i++)
    {
        double Q3 = gPPP->GetPointX(i);
        double cPPP = wPPP*gPPP->Eval(Q3);
        double cPRR = wPRR*gPRR->Eval(Q3);
        double cPPR = wPPR*gPPR->Eval(Q3);
        double cRRR = wRRR*gRRR->Eval(Q3);
        wgPPP->SetPoint(i, Q3*1000., cPPP);
        wgPPR->SetPoint(i, Q3*1000., cPPR);
        wgPRR->SetPoint(i, Q3*1000., cPRR);
        wgRRR->SetPoint(i, Q3*1000., cRRR);
        hCFtotal->SetPoint(i, Q3*1000., cPPP + cPRR + cPPR + cRRR);
    }

    // componenti pesate
    dW->cd();
    wgPPP->Write("hCF_PPP");
    wgPPR->Write("hCF_PPR");
    wgPRR->Write("hCF_PRR");
    wgRRR->Write("hCF_RRR");

    // totale + parametri nella cartella della riga
    rowDir->cd();
    hCFtotal->Write("hCFtotal");
    TNamed params("params", Form("name=%s Rp=%.5f Rr=%.5f Pp=%.5f lambdaFlat=%.5f",
                                 name.c_str(), Rp, Rr, Pp, lambdaFlat));
    params.Write();

    // totale numerato nella cartella riassuntiva
    summaryDir->cd();
    hCFtotal->Write(Form("hCFtotal_%03d_%s", idx, name.c_str()));

    delete gPPP; delete gRRR; delete gPPR; delete gPRR;
    delete wgPPP; delete wgPPR; delete wgPRR; delete wgRRR; delete hCFtotal;
}

void SumCF(const char* inputTxt = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_Extrapolated_StrongInt.txt",
           const char* outFile  = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/all3bodyStrongInt.root",
            int maxRows = -1) //to put to -1
{
    std::ifstream fin(inputTxt);
    if (!fin.is_open()) {
        std::cout << "ERROR: cannot open " << inputTxt << std::endl;
        return;
    }

    const double lambda = 1.;   // come nella versione originale

    CalculateSymmStates();      // una sola volta, serve a PiPiPiOCWF

    TFile *output = new TFile(outFile, "recreate");
    TDirectory *dPiPiPi   = output->mkdir("PiPiPi");
    TDirectory *dPiPiPiOC = output->mkdir("PiPiPiOC");
    TDirectory *sumPiPiPi   = dPiPiPi->mkdir("AllCFtotal");
    TDirectory *sumPiPiPiOC = dPiPiPiOC->mkdir("AllCFtotal");

    std::string line;
    int idx = 0;
    while (std::getline(fin, line))
    {
        if (maxRows >= 0 && idx >= maxRows) break;
        size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') continue;

        std::istringstream iss(line);
        std::string name;
        double Rp, Rr, Pp, lambdaFlat;
        if (!(iss >> name >> Rp >> Rr >> Pp >> lambdaFlat)) {
            std::cout << "WARNING: riga non valida, saltata: " << line << std::endl;
            continue;
        }

        std::cout << "=== [" << idx << "] " << name << ":  Rp = " << Rp
                  << "  Rr = " << Rr << "  Pp = " << Pp << std::endl;

        ProcessRow(dPiPiPi,   sumPiPiPi,   name, idx, Rp, Rr, Pp, lambdaFlat, false, lambda);
        ProcessRow(dPiPiPiOC, sumPiPiPiOC, name, idx, Rp, Rr, Pp, lambdaFlat, true,  lambda);

        output->Write("", TObject::kOverwrite);   // salvataggio intermedio per sicurezza
        idx++;
    }

    fin.close();
    output->Close();
    std::cout << "Done: " << idx << " righe processate" << std::endl;
}



TGraph* SumCFModified(double R0, double R1){

    double rho0PPP = 2*R0;
    double rho0PPR = 2*sqrt(1./3.*R0*R0 + 2./3.*R1*R1);
    double rho0PRR = 2*sqrt(1./3.*R1*R1 + 2./3.*R0*R0);
    double rho0RRR = 2*R1;
    double lambda = 0.6;

    TGraph *hCFPPP = CorrelationFunctionPiPiPiModified(rho0PPP, lambda);
    TGraph *hCFPPR = CorrelationFunctionPiPiPiModified(rho0PPR, lambda);
    TGraph *hCFPRR = CorrelationFunctionPiPiPiModified(rho0PRR, lambda);
    TGraph *hCFRRR = CorrelationFunctionPiPiPiModified(rho0RRR, lambda);

    double Pp = 0.31890661;


    TGraph *hCFtotal = new TGraph();
    for (int i = 0; i < hCFPPP->GetN(); i++)
    {
        double Q3 = hCFPPP->GetPointX(i);
        double CF = pow(Pp,3)*hCFPPP->Eval(Q3) + 3.*Pp*pow(1-Pp,2)*hCFPRR->Eval(Q3)+ 3.*pow(Pp,2)*(1-Pp)*hCFPPR->Eval(Q3) + pow(1-Pp,3)*hCFRRR->Eval(Q3);
        hCFtotal->SetPoint(i,Q3,CF);
    }
    
    return hCFtotal;
}

TGraph* SumCF0(double R0, double R1){

    double rho0PPP = 2*R0;
    double rho0PPR = 2*sqrt(1./3.*R0*R0 + 2./3.*R1*R1);
    double rho0PRR = 2*sqrt(1./3.*R1*R1 + 2./3.*R0*R0);
    double rho0RRR = 2*R1;
    double lambda = 0.62;

    TGraph *hCFPPP = CorrelationFunctionPi0Pi0Pi0(rho0PPP, lambda);
    TGraph *hCFPPR = CorrelationFunctionPi0Pi0Pi0(rho0PPR, lambda);
    TGraph *hCFPRR = CorrelationFunctionPi0Pi0Pi0(rho0PRR, lambda);
    TGraph *hCFRRR = CorrelationFunctionPi0Pi0Pi0(rho0RRR, lambda);

    double Pp = 0.31890661;


    TGraph *hCFtotal = new TGraph();
    for (int i = 0; i < hCFPPP->GetN(); i++)
    {
        double Q3 = hCFPPP->GetPointX(i);
        double CF = pow(Pp,3)*hCFPPP->Eval(Q3) + 3.*Pp*pow(1-Pp,2)*hCFPRR->Eval(Q3)+ 3.*pow(Pp,2)*(1-Pp)*hCFPPR->Eval(Q3) + pow(1-Pp,3)*hCFRRR->Eval(Q3);
        hCFtotal->SetPoint(i,Q3,CF);
    }
    
    return hCFtotal;
}

/*TGraph* SumCFOC(double R0, double R1){

    double rho0PPP = 2*R0;
    double rho0PPR = 2*sqrt(1./3.*R0*R0 + 2./3.*R1*R1);
    double rho0PRR = 2*sqrt(1./3.*R1*R1 + 2./3.*R0*R0);
    double rho0RRR = 2*R1;
    double lambda = 0.62;

    TGraph *hCFPPP = CorrelationFunctionPiPiPiOC(rho0PPP, lambda);
    TGraph *hCFPPR = CorrelationFunctionPiPiPiOC(rho0PPR, lambda);
    TGraph *hCFPRR = CorrelationFunctionPiPiPiOC(rho0PRR, lambda);
    TGraph *hCFRRR = CorrelationFunctionPiPiPiOC(rho0RRR, lambda);

    double Pp = 0.31890661;


    TGraph *hCFtotal = new TGraph();
    for (int i = 0; i < hCFPPP->GetN(); i++)
    {
        double Q3 = hCFPPP->GetPointX(i);
        double CF = pow(Pp,3)*hCFPPP->Eval(Q3) + 3.*Pp*pow(1-Pp,2)*hCFPRR->Eval(Q3)+ 3.*pow(Pp,2)*(1-Pp)*hCFPPR->Eval(Q3) + pow(1-Pp,3)*hCFRRR->Eval(Q3);
        hCFtotal->SetPoint(i,Q3,CF);
    }
    
    return hCFtotal;
}*/

TGraph* SumCFAnti0(double R0, double R1){

    double rho0PPP = 2*R0;
    double rho0PPR = 2*sqrt(1./3.*R0*R0 + 2./3.*R1*R1);
    double rho0PRR = 2*sqrt(1./3.*R1*R1 + 2./3.*R0*R0);
    double rho0RRR = 2*R1;
    double lambda = 0.62;

    TGraph *hCFPPP = CorrelationFunctionPi0Pi0AntiPi0(rho0PPP, lambda);
    TGraph *hCFPPR = CorrelationFunctionPi0Pi0AntiPi0(rho0PPR, lambda);
    TGraph *hCFPRR = CorrelationFunctionPi0Pi0AntiPi0(rho0PRR, lambda);
    TGraph *hCFRRR = CorrelationFunctionPi0Pi0AntiPi0(rho0RRR, lambda);

    double Pp = 0.31890661;


    TGraph *hCFtotal = new TGraph();
    for (int i = 0; i < hCFPPP->GetN(); i++)
    {
        double Q3 = hCFPPP->GetPointX(i);
        double CF = pow(Pp,3)*hCFPPP->Eval(Q3) + 3.*Pp*pow(1-Pp,2)*hCFPRR->Eval(Q3)+ 3.*pow(Pp,2)*(1-Pp)*hCFPPR->Eval(Q3) + pow(1-Pp,3)*hCFRRR->Eval(Q3);
        hCFtotal->SetPoint(i,Q3,CF);
    }
    
    return hCFtotal;
}


double calculate_coefficient	(	const int 	j_a,
const int 	j_b,
const int 	j_c,
const int 	m_a,
const int 	m_b,
const int 	m_c 
){
   const double wigner_3j = gsl_sf_coupling_3j(j_a, j_b, j_c, m_a, m_b, -m_c);
   assert((j_a - j_b + m_c) % 2 == 0);
   const int j = (j_a - j_b + m_c) / 2;
   double result = std::sqrt(j_c + 1) * wigner_3j;
   result *= pow(-1,j);
  
   //logg[LResonances].debug("CG: ", result, " I1: ", j_a, " I2: ", j_b,
   //                        " IR: ", j_c, " iz1: ", m_a, " iz2: ", m_b,
   //                        " izR: ", m_c);
  //
   return result;
 }



double CoulombScreenedPot(double x, double qq){

	double alphaQED = 1./137.;
	double xScreen = 100.;
	return qq*alphaQED/(x*fermi)*expl(-powl(x/xScreen,4));

}

int ComputeStates(double K){

    int count = 0;
    int countTOT = 0;
    double Stot = 0.;



        int NoS = pow(K+2,2)*(K+1)*(K+3)/12.;
        //cout<<"K = "<<K<<endl;
        int Nnu = int(K/2.) + 1;

        //cout<<"Nst.  l12   l312  Stot   L   S12  |  Jtot    MJ |  PL    PS  | Keep? "<<endl;

        for (int nu = 0; nu < Nnu; nu++)
        {
            int Ltot12 = K - 2*nu;
            for (int j = 0; j < Ltot12+1; j++)
            {
                int l12 = j;
                int l312 = Ltot12 - j;
                for (int L = abs(l12-l312); L <= (l12+l312); L++)
                {
                    for (int Lz = -L; Lz <= L; Lz++)
                    {
                        double ParityL = pow(-1,l12);
                        TString Result = "YES";
                        if(ParityL<0) Result = "NO";
                        if(Result=="YES") count++;
                        countTOT++;
                    }
                                
                }
                
            }
            
        }


    //cout<<"Total expected states: "<<NoS<<endl;
    //cout<<"Total conted states: "<<countTOT<<endl;
    //cout<<"Correct symmetry states: "<<count<<endl;
    
    return count;

}
void RescaleGraph(TGraph*& graph, double xScale, double yScale) {
    int nPoints = graph->GetN();

    for (int i = 0; i < nPoints; ++i) {
        double x, y;
        graph->GetPoint(i, x, y);

        // Rescale x and y coordinates
        x *= xScale;
        y *= yScale;

        // Set the modified point back to the graph
        graph->SetPoint(i, x, y);
    }
}

// Function to perform numerical integration using the trapezoidal rule
long double IntegrateGraph(TGraph* graph, double x_min, double x_max) {
    int nPoints = graph->GetN();
    double* x = graph->GetX();
    double* y = graph->GetY();
    
    // Find the range within the interval [x_min, x_max]
    std::vector<double> x_in_range;
    std::vector<double> y_in_range;
    
    for (int i = 0; i < nPoints; ++i) {
        if (x[i] >= x_min && x[i] <= x_max) {
            x_in_range.push_back(x[i]);
            y_in_range.push_back(y[i]);
        }
    }
    
    // Perform trapezoidal integration
    long double integral = 0.0;
    for (size_t i = 0; i < x_in_range.size() - 1; ++i) {
        double dx = x_in_range[i + 1] - x_in_range[i];
        double avg_y = 0.5 * (y_in_range[i] + y_in_range[i + 1]);
        integral += dx * avg_y;
    }
    
    return integral;
}

TGraph* AntisymmetricFreeWF(){

	TGraph *hPsi2FreeAS;

	hPsi2FreeAS = new TGraph();

	RandomGen->SetSeed(4);

	int Nsteps2 = 20000;

	double thetar1,thetar2;
	double phir1,phir2;
	double phir;
	double thetaq1,thetaq2;
	double phiq1,phiq2;
	double phiq;
	double CosTh,CosAlpha;
	double Test1;
	double Norm;
	double differential,differential1,differential2;

    int Nmax = 5000;
    double xOffset = 0.001;


	for (int j = 0; j < Nmax; j++)
	{
		Test1 = 0.;
		Norm = 0.;
        double x = 0.1*j + xOffset;
		for (int i = 0; i < Nsteps2; i++)
		{
			thetar1  = RandomGen->Uniform(0,Pi);
			thetar2  = RandomGen->Uniform(0,Pi);
			phir = RandomGen->Uniform(0,Pi/2.);
			thetaq1  = RandomGen->Uniform(0,Pi);
			thetaq2  = RandomGen->Uniform(0,Pi);
			phiq = RandomGen->Uniform(0,Pi/2.);


			differential = pow(sin(phir)*cos(phir),2)*sin(thetar1)*sin(thetar2)*pow(sin(phiq)*cos(phiq),2)*sin(thetaq1)*sin(thetaq2);
			Test1 = Test1 - 1./2.*cos(2.*x*fermi*cos(phir)*cos(phiq)*(cos(thetar1)*cos(thetaq1)))*differential;
			
			Norm = Norm + differential;
		}
		Test1 = Test1/Norm;

		hPsi2FreeAS -> SetPoint(j,x,1+Test1);

	}

	return hPsi2FreeAS;
}


TGraph* HigherPW(int K0, int Kmax){

    TGraph *HPW = new TGraph();
    int Nmax = 10000;
    double xOffset = 0.0001;
    double NK[Kmax];

    for (int i = 0; i < Nmax; i++)
    {
        double x = 0.1*i + xOffset;
        double Sum = 0.;
        for (int K = K0; K < Kmax; K++)
        {
            if(i==0) NK[K] = ComputeStates(K);
            Sum = Sum + pow(gsl_sf_bessel_Jn(K+2, x),2)*NK[K];
        }
        Sum = Sum*1./4.*pow(2.,6)/pow(x,4);
        HPW -> SetPoint(i,x,Sum);
    }

    return HPW;    

}

TGraph* WaveFunction2(double Q3, TGraph *HPW, TGraph *hWF0){

    TGraph *hWF = new TGraph();
    TGraph *hWF00 = new TGraph();
    TGraph *hWF0test = new TGraph();
    int Nmax = 100;
    double rhoOffset = 0.0001;

    TGraph *u0,*u[Nstates];
    cout<<"Start solving SEQ"<<endl;
//    SolveCoupledSEQ(0,1./2.,Q3,u0);
//    for (int i = 0; i < Nstates; i++)

    TGraph *hAdS[Nstates];

    TFile *InputPot = new TFile("UnPot.root","READ");
    InputPot->cd();
    for (int i = 0; i < Nstates; i++)
    {
        hAdS[i]=(TGraph*)InputPot->Get(Form("Ch%i_%i",i,i));
    }
    InputPot->Close();

    
    //SolveSEQ(1,Q3,u0);
    //RescaleGraph(u0, 1., 1.e-282);
 
    double WF00 = 0.;
    double WF0 = 0.;
    for (int j = 0; j < Nsteps; j++)
    {
        double rho = j*h + rhoOffset;
        if(rho>rhoMax) continue;
        double Utot = 0.;
        for (int i = 0; i < 1; i++)
        {
            Utot = Utot + pow(u[i]->Eval(rho),2);
        }
        //WF00 = 1./4.*pow(2.,6)/pow(Q3*rho*fermi,4)*2.*pow(u0->Eval(rho),2)/(Q3*rho*fermi);
        WF00 = 1./4.*pow(2.,6)/pow(Q3*rho*fermi,4)*2.*Utot/(Q3*rho*fermi);
        hWF00 -> SetPoint(j,rho,WF00);
        hWF0test -> SetPoint(j,rho,hWF0->Eval(rho*Q3*fermi));
   }

	double MaxFree = IntegrateGraph(hWF0test,rhoMin,rhoMax);
	double MaxNotFree = IntegrateGraph(hWF00,rhoMin,rhoMax);
	RescaleGraph(hWF00, 1., MaxFree/MaxNotFree);
    cout<<"Look here: "<<MaxFree<<" has to be equal to "<<MaxNotFree<<endl;

    double WF = 0.;
    for (int j = 0; j < Nsteps; j++)
    {
        double rho = j*h + rhoOffset;
        if(rho>rhoMax) continue;
//        WF = WF + 1./4.*pow(2.,6)/(pow(Q3,4)*pow(rho0*fermi,6))*rho*h*fermi*fermi*exp(-pow(rho/rho0,2))*
        WF = hWF00->Eval(rho); //+ HPW->Eval(Q3*rho*fermi);
        //WF0 = 1./4.*pow(2.,6)/pow(Q3*rho*fermi,4)*2.*pow(u0[0]->Eval(rho),2)/(Q3*rho*fermi) + HPW->Eval(Q3*rho*fermi);

        hWF -> SetPoint(j,rho,WF);
    }

    return hWF;

}


TGraph* CorrelationFunction(double rho0){

    double Nmax = 50;
    double rhoOffset = 0.001;
    double Qoffset = 0.;

    TGraph *HPW = HigherPW(1, 40);
    TGraph *hWF0 = HigherPW(0, 1);
//    TGraph *hAB = IntegrateAB(0, 0, 0, 1./2.);

    TGraph *hCF = new TGraph();
    TGraph *hCF0 = new TGraph();

    TFile *OutWF = new TFile("WF.root","RECREATE");
    for (int i = 1; i < Nmax; i++)
    {
        double Q3 = i*4+Qoffset;
        double CF = 0.;
        double CF0 = 0.;
        cout<<"Q = "<<Q3<<" MeV/c"<<endl;
        TGraph *WF = WaveFunction2(Q3,HPW,hWF0);
        TGraph *hWF0test = new TGraph();
        OutWF->cd();
        WF->Write(Form("Q3%i",int(Q3)));
        for (int j = 0; j < Nsteps; j++)
        {
            double rho = j*h + rhoOffset;
            if(rho>rhoMax) continue;
            CF = CF + WF->Eval(rho)*pow(rho,5)*h/pow(rho0,6)*exp(-pow(rho/rho0,2));
            hWF0test->SetPoint(j,rho,hWF0->Eval(rho*Q3*fermi));
            CF0 = CF0 + hWF0->Eval(rho*Q3*fermi)*pow(rho,5)*h/pow(rho0,6)*exp(-pow(rho/rho0,2));
        }
        hWF0test->Write(Form("Q300%i",int(Q3)));
        hCF->SetPoint(i,Q3*sqrt(6.35)/1000.,CF);
        hCF0->SetPoint(i,Q3*sqrt(6.35)/1000.,CF0);
    }
    hCF->Write("CF00");
    hCF0->Write("CF0");
    OutWF->Close();
    return hCF;

}
