import ROOT
import numpy as np
import os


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

                frac = excess / bin_content if bin_content > 0 else 0.0

                low = h.GetBinLowEdge(i)
                high = h.GetBinLowEdge(j + 1) - frac * h.GetBinWidth(j)

                width = high - low

                if width < min_width:
                    min_width = width
                    best_low = low
                    best_high = high

                break

    return best_low, best_high


def TGraphToHist(graph, hist_name="h_from_graph"):
    n = graph.GetN()

    x = np.array([graph.GetPointX(i) for i in range(n)])
    y = np.array([graph.GetPointY(i) for i in range(n)])

    idx = np.argsort(x)
    x = x[idx]
    y = y[idx]

    xbins = np.zeros(n + 1)

    for i in range(n):
        xbins[i] = x[i]

    # Last bin edge
    if n > 1:
        xbins[n] = x[n - 1] + (x[n - 1] - x[n - 2])
    else:
        xbins[n] = x[n - 1] + 1.0

    h = ROOT.TH1F(hist_name, hist_name, n, xbins)

    for i in range(1, n + 1):
        h.SetBinContent(i, y[i - 1])
        h.SetBinError(i, 0.0)

    return h


def process_graph(input_path, graph_name, output_file):
    print(f"\nProcessing file: {input_path}")

    inputFile = ROOT.TFile(input_path, "READ")

    if not inputFile or inputFile.IsZombie():
        print(f"ERROR: cannot open {input_path}")
        return

    graph = inputFile.Get(graph_name)

    if not graph:
        print(f"ERROR: graph '{graph_name}' not found")
        return

    # Use file name to generate unique object names
    base_name = os.path.splitext(os.path.basename(input_path))[0]

    hist_name = f"hPosterior_{base_name}"
    canvas_name = f"c_{base_name}"

    h = TGraphToHist(graph, hist_name)

    # Statistics
    low, high = shortest_interval_hist(h, alpha=0.68)

    probs = np.array([0.16, 0.84], dtype='d')
    quantiles = np.zeros(2, dtype='d')

    h.GetQuantiles(2, quantiles, probs)

    q16 = quantiles[0]
    q84 = quantiles[1]

    mean = h.GetMean()
    mode = h.GetBinCenter(h.GetMaximumBin())

    print(f"Mean  : {mean:.4f}")
    print(f"Mode  : {mode:.4f}")
    print(f"Q16   : {q16:.4f}")
    print(f"Q84   : {q84:.4f}")
    print(f"68% shortest interval: [{low:.4f}, {high:.4f}]")

    # Histogram style
    h.SetTitle(f"Posterior distribution - {base_name}")
    h.GetXaxis().SetTitle("r (fm)")
    h.GetYaxis().SetTitle("P(r0)")

    # Canvas
    canvas = ROOT.TCanvas(canvas_name, canvas_name, 800, 600)
    h.Draw("HIST")

    ymax = h.GetMaximum()

    # Quantile lines
    lineq16 = ROOT.TLine(q16, 0, q16, ymax)
    lineq84 = ROOT.TLine(q84, 0, q84, ymax)

    lineq16.SetLineColor(ROOT.kRed)
    lineq84.SetLineColor(ROOT.kRed)

    lineq16.SetLineStyle(2)
    lineq84.SetLineStyle(9)

    lineq16.SetLineWidth(2)
    lineq84.SetLineWidth(2)

    lineq16.Draw("SAME")
    lineq84.Draw("SAME")

    # Shortest interval lines
    linelow = ROOT.TLine(low, 0, low, ymax)
    linehigh = ROOT.TLine(high, 0, high, ymax)

    linelow.SetLineColor(ROOT.kAzure + 1)
    linehigh.SetLineColor(ROOT.kAzure + 1)

    linelow.SetLineStyle(2)
    linehigh.SetLineStyle(9)

    linelow.SetLineWidth(2)
    linehigh.SetLineWidth(2)

    linelow.Draw("SAME")
    linehigh.Draw("SAME")

    # Mean and mode
    linemean = ROOT.TLine(mean, 0, mean, ymax)
    linemode = ROOT.TLine(mode, 0, mode, ymax)

    linemean.SetLineColor(ROOT.kGreen + 2)
    linemode.SetLineColor(ROOT.kMagenta + 2)

    linemean.SetLineWidth(2)
    linemode.SetLineWidth(2)

    linemean.Draw("SAME")
    linemode.Draw("SAME")

    # Legend
    legend = ROOT.TLegend(0.58, 0.65, 0.88, 0.88)

    legend.AddEntry(lineq16, "16th percentile", "l")
    legend.AddEntry(lineq84, "84th percentile", "l")
    legend.AddEntry(linelow, "68% interval low", "l")
    legend.AddEntry(linehigh, "68% interval high", "l")
    legend.AddEntry(linemean, "Mean", "l")
    legend.AddEntry(linemode, "Mode", "l")

    legend.Draw()

    # Write everything to output ROOT file
    output_file.cd()

    h.Write()
    graph.Write(f"gPosterior_{base_name}")
    canvas.Write(f"canvas_{base_name}")

    inputFile.Close()


if __name__ == "__main__":

    # ============================================================
    # LIST OF INPUT FILES
    # ============================================================

    input_files = [
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol0_20percent.root",
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol1_20percent.root",
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol2Wolt_20percent.root",
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol2_20percent.root",
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol3Wolt_20percent.root",
        "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Chi2MapPol3_20percent.root",
    ]

    # Graph name inside each file
    graph_name = "gPosterior_r0"

    # Output ROOT file
    output_path = "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/AllPosteriorResults.root"

    outputFile = ROOT.TFile(output_path, "RECREATE")

    # Process all files
    for f in input_files:
        process_graph(f, graph_name, outputFile)

    outputFile.Close()

    print("\nAll done!")
    print(f"Output saved in: {output_path}")