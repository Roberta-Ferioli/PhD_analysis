#ifndef UTILS_H
#define UTILS_H

#include <TH1.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>


//**************Design of objects***********
void SetGraphInfo(TGraphErrors* graph, const int& color, const int& markerStyle, const double& markerSize, const double& xMin, const double& xMax, const char* name, const char* xTitle, const char* yTitle, const int& linestyle);
void SetGraphInfo(TGraph* graph, const int& color, const int& markerStyle, const double& markerSize, const double& xMin, const double& xMax, const char* name, const char* xTitle, const char* yTitle, const int& linestyle);
void SetHistInfo(TH1F* hist, const int& color, const int& markerStyle, const double& markerSize, const char* name, const char* xTitle, const char* yTitle, const int& linestyle);
void SetTF1info(TF1* fit, const int& color, const int&markerStyle, const double& markerSize, const char* name, const char* xTitle, const char* yTitle,int linestyle,int numberOfPoints);

//**************Change object to graph***********
TGraphErrors* HistToGraph(TH1F* hist, double kmin, double kmax, int nBins);
TGraph* FitToGraph(TF1* fit, double kmin, double kmax, int nPoints);
TH1F* GraphToHist(TGraph* graph, const char* histName);
TH1F* TF1ToHist(TF1* fit, TH1* hRef, const char* histName);
TH1F* TF1ToHist(TF1* fit, int nBins, double xMin, double xMax, const char* histName);

void NormalizeHist(TH1F* hist, double kmin, double kmax);

#endif