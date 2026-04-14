import ROOT
from ROOT import TGraph, TH1F, TFile
import numpy as np

def shortest_interval(graph, alpha=0.68):
    n_points = graph.GetN()
    x = np.array([g.GetPointX(i) for i in range(n)])
    y = np.array([g.GetPointY(i) for i in range(n)])
    #sort by x
    idx = np.argsort(x)
    x = x[idx]
    y = y[idx]
    #comulate integral 
    cum = np.zeros(n)

    for i in range(1, n):
        dx = x[i] - x[i-1]
        area = 0.5 * (y[i] + y[i-1]) * dx
        cum[i] = cum[i-1] + area

    total = cum[-1]
    target = alpha * total
    
    #scan for shortest interval
    min_width =float('inf')
    best_low, best_high = None, None

    for i in range(n-1):

        for j in range(i+1, n):

            area = cum[j] - cum[i]

            if area >= target:

                # interpolazione sull'ultimo segmento
                excess = area - target

                dx = x[j] - x[j-1]
                avg_height = 0.5 * (y[j] + y[j-1])

                if avg_height > 0:
                    delta_x = excess / avg_height
                else:
                    delta_x = 0.0

                high = x[j] - delta_x
                low = x[i]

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
    inputFile = ROOT.TFile("/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Fit_r0_375max.root", "READ")
    gPosterior_r0 = ROOT.TGraph(inputFile.Get("1"))
    low, high = shortest_interval(gPosterior_r0, alpha=0.68)
    print(f"68% shortest interval: [{low:.2f}, {high:.2f}]")
    hPosterior_r0 = TGraphToHist(gPosterior_r0)
    hPosterior_r0.SetTitle("Posterior distribution for r0 histogram")
    probs = np.array([0.16, 0.84], dtype='d')
    quantiles = np.zeros(2, dtype='d')

    hPosterior_r0.GetQuantiles(2, quantiles, probs)

    q16 = quantiles[0]
    q84 = quantiles[1]
    print(f"16th percentile: {q16:.2f}")
    print(f"84th percentile: {q84:.2f}")
    print("done")
    
    
    