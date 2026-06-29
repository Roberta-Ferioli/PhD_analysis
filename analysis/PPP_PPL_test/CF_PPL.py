#!/usr/bin/env python3

import ROOT
import yaml
import sys

sys.path.append("/home/feriorob/PhD_analysis/analysis/analysis_tools/common_CF")

import utilsCF


def main(config_file):
    #read config file
    with open(config_file, "r") as f:
        config = yaml.safe_load(f)

    input_file = config["input_file"]

    histSE_name = config["histSE"]
    histME_name = config["histME"]

    xmin = config["norm_range"][0]
    xmax = config["norm_range"][1]

    output_file = config["output_file"]

    # ============================================================
    # Open ROOT file
    # ============================================================

    root_file = ROOT.TFile.Open(input_file)

    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open file: {input_file}")

    # ============================================================
    # Get histograms
    # ============================================================

    histSE = root_file.Get(histSE_name)
    histME = root_file.Get(histME_name)

    if not histSE:
        raise RuntimeError(f"Histogram {histSE_name} not found")

    if not histME:
        raise RuntimeError(f"Histogram {histME_name} not found")

    # Detach from file
    histSE.SetDirectory(0)
    histME.SetDirectory(0)

    root_file.Close()

    # ============================================================
    # Compute normalized ratio
    # ============================================================

    hRatio= utilsCF.EvaluateCF(histME,histSE)

    #print(f"\nScale factor applied: {scale_factor}")

    outFile = ROOT.TFile(output_file, "RECREATE")
    histSE.Write("histSE_original")
    histME.Write("histME_original")
    hRatio.Write("hRatio")
    # Canvas
    canvas = ROOT.TCanvas("cCFRaw", "cCFRaw", 800, 600)
    hRatio.SetTitle("Normalized ratio")
    hRatio.GetYaxis().SetTitle("C(Q3)")
    hRatio.Draw("E")

    canvas.Write("C(Q3)_raw")

    outFile.Close()

    print(f"\nOutput written to: {output_file}")


if __name__ == "__main__":

    if len(sys.argv) != 2:
        print("Usage:")
        print("python run_ratio.py config.yml")
        sys.exit(1)

    config_file = sys.argv[1]

    main(config_file)
