import ROOT
from ROOT import TGraph, TH1F, TFile
import numpy as np

import ROOT

def shortest_interval_hist(h, alpha=0.68):
    total = h.Integral()
    target = alpha * total

    nbins = h.GetNbinsX()

    min_width = float('inf')
    best_low, best_high = None, None

    for i in range(1, nbins + 1):
        integral = 0.0

        for j in range(i, nbins + 1):
            integral += h.GetBinContent(j)

            if integral >= target:
                excess = integral - target
                bin_content = h.GetBinContent(j)

                if bin_content > 0:
                    frac = excess / bin_content
                else:
                    frac = 0.0

                low = h.GetBinLowEdge(i)
                high = h.GetBinLowEdge(j + 1) - frac * h.GetBinWidth(j)

                width = high - low

                if width < min_width:
                    min_width = width
                    best_low = low
                    best_high = high

                break

    return best_low, best_high



def TGraphToHist(graph):
    n = graph.GetN()

    x = np.array([graph.GetPointX(i) for i in range(n)])
    y = np.array([graph.GetPointY(i) for i in range(n)])

    idx = np.argsort(x)
    x = x[idx]
    y = y[idx]

    xbins = np.zeros(n + 1)

    for i in range(n):
        xbins[i] = x[i]

    xbins[n] = x[n - 1] + (x[n - 1] - x[n - 2]) if n > 1 else x[n - 1] + 1.0

    h = ROOT.TH1F("h_from_graph", "h_from_graph", n, xbins)

    for i in range(1, n + 1):
        h.SetBinContent(i, y[i - 1])
        h.SetBinError(i, 0.0)

    return h



if __name__ == '__main__':
    inputFile = ROOT.TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Fit_r0_325max_BaselineSavedFinal.root", "READ")
    if not inputFile or inputFile.IsZombie():
        raise RuntimeError("File not found or could not be opened")

    graph_name = "gPosterior_r0"  # ← metti qui il nome vero

    gPosterior_r0 = inputFile.Get(graph_name)

    if not gPosterior_r0:   
        raise RuntimeError(f"Object '{graph_name}' not found in file")
    if not gPosterior_r0:
        print("Graph not found in the file")
    print(type(gPosterior_r0))
    hPosterior_r0 = TGraphToHist(gPosterior_r0)
    low, high = shortest_interval_hist(hPosterior_r0, alpha=0.68)
    print(f"68% shortest interval: [{low:.4f}, {high:.4f}]")

    hPosterior_r0.SetTitle("Posterior distribution for r0 histogram")
    probs = np.array([0.16, 0.84], dtype='d')
    quantiles = np.zeros(2, dtype='d')

    hPosterior_r0.GetQuantiles(2, quantiles, probs)
    mean= hPosterior_r0.GetMean()
    mode= hPosterior_r0.GetBinCenter(hPosterior_r0.GetMaximumBin())
    print(f"Mean: {mean:.4f}")
    print(f"Mode: {mode:.4f}")
    

    q16 = quantiles[0]
    q84 = quantiles[1]
    print(f"16th percentile: {q16:.4f}")
    print(f"84th percentile: {q84:.4f}")
    print("done")
    
    outputFile = ROOT.TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/EvalModeUncertanties325bis.root", "RECREATE")
    hPosterior_r0.GetXaxis().SetTitle("r (fm)")
    hPosterior_r0.GetYaxis().SetTitle("P(r0)")
    hPosterior_r0.Write("hPosterior_r0")
    gPosterior_r0.Write("gPosterior_r0")
    canvas=ROOT.TCanvas("c1", "c1", 800, 600)
    hPosterior_r0.Draw("HIST")
    lineq16 = ROOT.TLine(q16, 0, q16, hPosterior_r0.GetMaximum())
    lineq84 = ROOT.TLine(q84, 0, q84, hPosterior_r0.GetMaximum())
    lineq16.SetLineColor(ROOT.kRed)
    lineq84.SetLineColor(ROOT.kRed)
    lineq16.SetLineStyle(2)
    lineq84.SetLineStyle(9)
    lineq16.SetLineWidth(2)
    lineq84.SetLineWidth(2)
    lineq16.Draw("SAME")
    lineq84.Draw("SAME")
    linelow = ROOT.TLine(low, 0, low, hPosterior_r0.GetMaximum())
    linehigh = ROOT.TLine(high, 0, high, hPosterior_r0.GetMaximum())
    linelow.SetLineColor(ROOT.kAzure+1)
    linehigh.SetLineColor(ROOT.kAzure+1)
    linelow.SetLineStyle(2)
    linehigh.SetLineStyle(9)
    linehigh.SetLineWidth(2)
    linelow.SetLineWidth(2)
    linelow.Draw("SAME")
    linehigh.Draw("SAME")
    linemean = ROOT.TLine(mean, 0, mean, hPosterior_r0.GetMaximum())
    linemode = ROOT.TLine(mode, 0, mode, hPosterior_r0.GetMaximum())
    linemean.SetLineColor(ROOT.kGreen+2)
    linemode.SetLineColor(ROOT.kMagenta+2)
    linemean.SetLineStyle(1)
    linemode.SetLineStyle(1)
    linemean.SetLineWidth(2)
    linemode.SetLineWidth(2)
    linemean.Draw("SAME")
    linemode.Draw("SAME")
    
    legend = ROOT.TLegend(0.6, 0.7, 0.9, 0.9)
    legend.AddEntry(lineq16, "16th percentile", "l")
    legend.AddEntry(lineq84, "84th percentile", "l")
    legend.AddEntry(linelow, "0.68 min interval low", "l")
    legend.AddEntry(linehigh, "0.68 min interval high", "l")
    legend.AddEntry(linemean, "Mean", "l")
    legend.AddEntry(linemode, "Mode", "l")
    legend.Draw("SAME")
    canvas.Write("Posterior_with_quantiles")
    outputFile.Close()
    print("done")
    
    