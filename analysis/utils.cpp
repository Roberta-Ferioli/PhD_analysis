#include "utils.h"

//**********Set the style of a Object***********
void SetGraphInfo(TGraph* graph, const int& color=kBlack, const int& markerStyle=kFullCircle, const double& markerSize=1.0, const double& xMin=0., const double& xMax=500., const char* name="name", const char* xTitle="x", const char* yTitle="y", const int& linestyle=1) {
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetLineStyle(linestyle);
    graph->SetLineWidth(3);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(markerSize);
    graph->SetTitle(name);
    graph->SetName(name);
    graph->GetXaxis()->SetRangeUser(xMin, xMax);
    graph->GetXaxis()->SetTitle(xTitle);
    graph->GetYaxis()->SetTitle(yTitle);
}

void SetGraphInfo(TGraphErrors* graph, const int& color=kBlack, const int& markerStyle=kFullCircle, const double& markerSize=1.0, const double& xMin=0., const double& xMax=500., const char* name="name", const char* xTitle="x", const char* yTitle="y", const int& linestyle=1) {
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetLineStyle(linestyle);
    graph->SetLineWidth(3);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(markerSize);
    graph->SetTitle(name);
    graph->SetName(name);
    graph->GetXaxis()->SetRangeUser(xMin, xMax);
    graph->GetXaxis()->SetTitle(xTitle);
    graph->GetYaxis()->SetTitle(yTitle);
}

void SetHistInfo(TH1F* hist, const int& color=kBlack, const int& markerStyle=kFullCircle, const double& markerSize=1.0, const char* name="name", const char* xTitle="x", const char* yTitle="y", const int& linestyle=1) {
    hist->SetMarkerColor(color);
    hist->SetLineColor(color);
    hist->SetLineStyle(linestyle);
    hist->SetLineWidth(3);
    hist->SetMarkerStyle(markerStyle);
    hist->SetMarkerSize(markerSize);
    hist->SetTitle(name);
    hist->SetName(name);
    hist->GetXaxis()->SetTitle(xTitle);
    hist->GetYaxis()->SetTitle(yTitle);
}

void SetTF1info(TF1* fit, const int& color=kBlack, const int&markerStyle=20, const double& markerSize=1.0, const char* name="name", const char* xTitle="x", const char* yTitle="y",int linestyle=1,int numberOfPoints=100) {
    fit->SetLineColor(color);
    fit->SetLineStyle(linestyle);
    fit->SetNpx(numberOfPoints);
    fit->SetMarkerStyle(markerStyle);
    fit->SetMarkerSize(markerSize);
    fit->SetMarkerColor(color);
    fit->SetLineWidth(3);
    fit->SetTitle(name);
    fit->SetName(name);
    fit->GetXaxis()->SetTitle(xTitle);
    fit->GetYaxis()->SetTitle(yTitle);
}


// *******************change object to Graph *****************
TGraphErrors* HistToGraph(TH1F* hist, double kmin, double kmax, int nBins) {
    TGraphErrors* g = new TGraphErrors();
    for (int i = 0; i < nBins; i++) {
        double mon= hist->GetBinCenter(i+1);
        if(mon<kmin || mon>kmax) continue;
        g->SetPoint(i, mon, hist->GetBinContent(i+1));
        double xerror= (kmax-kmin)/(2*nBins);
        g->SetPointError(i, xerror, hist->GetBinError(i+1));
    }

    return g;
}

TGraph* FitToGraph(TF1* fit, double kmin, double kmax, int nPoints) {
    TGraph* g = new TGraph();

    for (int i = 0; i < nPoints; i++) {
        double mom = kmin + i*(kmax-kmin)/nPoints;
        g->SetPoint(i, mom, fit->Eval(mom));
    }

    return g;
}

TH1F* GraphToHist(TGraph* g, const char* histName = "hFromGraph")
{
    int n = g->GetN();
    if (n < 2) {
        std::cerr << "Error: graph has fewer than 2 points, cannot build binning." << std::endl;
        return nullptr;
    }
    double* xVals = g->GetX();

    std::vector<double> edges(n + 1);
    edges[0] = xVals[0] - (xVals[1] - xVals[0]) / 2.;
    for (int i = 1; i < n; ++i) {
        edges[i] = (xVals[i-1] + xVals[i]) / 2.;
    }
    edges[n] = xVals[n-1] + (xVals[n-1] - xVals[n-2]) / 2.;

    TH1F* h = new TH1F(histName, "", n, edges.data());

    double x, y;
    TGraphErrors* gErr = dynamic_cast<TGraphErrors*>(g); // non-null solo se g è TGraphErrors

    for (int i = 0; i < n; ++i) {
        g->GetPoint(i, x, y);
        h->SetBinContent(i + 1, y);

        if (gErr) {
            h->SetBinError(i + 1, gErr->GetErrorY(i));
        } else {
            h->SetBinError(i + 1, 0.); // TGraph "nudo" non ha errori
        }
    }
    return h;
}

// Variante 1: binning esplicito (n bin, range fisso)
TH1F* TF1ToHist(TF1* f, int nBins, double xmin, double xmax, const char* histName = "hFromTF1")
{
    TH1F* h = new TH1F(histName, "", nBins, xmin, xmax);

    for (int i = 1; i <= nBins; ++i) {
        double xCenter = h->GetBinCenter(i);
        double val = f->Eval(xCenter);
        h->SetBinContent(i, val);
        h->SetBinError(i, 0.); // TF1 non ha errori statistici propri
    }

    return h;
}

// Variante 2: copia il binning (anche non uniforme) da un istogramma esistente
TH1F* TF1ToHist(TF1* f, TH1* hRef, const char* histName = "hFromTF1")
{
    int nBins = hRef->GetNbinsX();

    // recupero i bin edges dall'istogramma di riferimento, per supportare binning non uniforme
    std::vector<double> edges(nBins + 1);
    for (int i = 1; i <= nBins; ++i) {
        edges[i-1] = hRef->GetBinLowEdge(i);
    }
    edges[nBins] = hRef->GetBinLowEdge(nBins) + hRef->GetBinWidth(nBins);

    TH1F* h = new TH1F(histName, "", nBins, edges.data());

    for (int i = 1; i <= nBins; ++i) {
        double xCenter = h->GetBinCenter(i);
        double val = f->Eval(xCenter);
        h->SetBinContent(i, val);
        h->SetBinError(i, 0.);
    }

    return h;
}

// ***** normalize a histogram to a given range *****
void NormalizeHist(TH1F* hist, double kmin, double kmax) {
    int binMin = hist->FindBin(kmin);
    int binMax = hist->FindBin(kmax);
    double integral = hist->Integral(binMin, binMax);
    if (integral != 0) {
        hist->Scale(1.0 / integral);
    }
}