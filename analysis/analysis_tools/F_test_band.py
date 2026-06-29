import ROOT
import yaml
import numpy as np
from itertools import combinations

from PhD_analysis.analysis.analysis_tools.drawAndPlot.bands_utilss.analysis.analysis_tools.drawAndPlot.bands_utils import (
    get_obj,
    band_to_graph_errors,
    make_pull_graph
)

# =========================
# YAML LOADER
# =========================
def load_yaml(path):
    with open(path, "r") as f:
        return yaml.safe_load(f)

# =========================
# CHI2 IN RANGE
# =========================
def compute_chi2_range(g_data, g_model, xmin, xmax):

    chi2 = 0.0

    for i in range(g_data.GetN()):

        x = g_data.GetX()[i]

        if x < xmin or x > xmax:
            continue

        y_data = g_data.GetY()[i]
        y_model = g_model.Eval(x)

        # error handling
        try:
            err = g_data.GetEY()[i]
            if err == 0:
                err = 1.0
        except:
            err = 1.0

        chi2 += ((y_data - y_model) / err) ** 2
    print(f"Chi2 in range [{xmin}, {xmax}]: {chi2:.2f}")

    return chi2

# =========================
# COUNT POINTS
# =========================
def count_points(g_data, xmin, xmax):

    n = 0

    for i in range(g_data.GetN()):

        x = g_data.GetX()[i]

        if xmin <= x <= xmax:
            n += 1

    return n

# =========================
# F-TEST
# =========================
def f_test(chi_full, chi_rest, dof_full, dof_rest):
    print("chi_full =", chi_full)
    print("chi_rest =", chi_rest)
    print("delta dof =", dof_rest - dof_full)
    print("delta chi2 =", chi_rest - chi_full)
    print("minimun dof =", dof_full)
    return ((chi_rest - chi_full) / (dof_rest - dof_full))/ (chi_full / dof_full)

# =========================
# MAIN
# =========================
def main():

    cfg = load_yaml("F_test.yaml")

    xmin = cfg["plot"]["xmin"]
    xmax = cfg["plot"]["xmax"]

    # =========================
    # DATA
    # =========================
    f_data = ROOT.TFile.Open(cfg["data"]["file"])

    g_data = get_obj(
        f_data,
        cfg["data"]["graph"]
    )

    results = []
    models_graphs = []
    pull_graphs = []

    # =========================
    # MODELS LOOP
    # =========================
    for model_cfg in cfg["models"]:

        f_model = ROOT.TFile.Open(model_cfg["file"])

        obj_min = get_obj(f_model, model_cfg["min"])
        obj_max = get_obj(f_model, model_cfg["max"])

        # BAND GRAPH
        g_model = band_to_graph_errors(
            obj_min,
            obj_max,
            g_data
        )

        # CHI2
        print(f"\nModel: {model_cfg['name']}")
        chi2 = compute_chi2_range(
            g_data,
            g_model,
            xmin,
            xmax
        )

        # NDOF
        n_points = count_points(g_data, xmin, xmax)
        ndof = n_points - model_cfg["npar"]
        print(f"chi2/ndof = {chi2:.2f} / {ndof} = {chi2/ndof:.2f}")

        # SAVE RESULTS
        results.append({
            "name": model_cfg["name"],
            "chi2": chi2,
            "ndof": ndof
        })

        # STYLE BAND
        color = model_cfg["color"]

        g_model.SetFillColorAlpha(color, 0.35)
        g_model.SetLineColor(color)
        g_model.SetLineWidth(2)

        models_graphs.append({
            "name": model_cfg["name"],
            "graph": g_model,
            "color": color
        })

        # PULL GRAPH
        g_pull = make_pull_graph(
            g_data,
            g_model
        )

        g_pull.SetMarkerStyle(20)
        g_pull.SetMarkerSize(1.0)
        g_pull.SetMarkerColor(color)
        g_pull.SetLineColor(color)

        pull_graphs.append({
            "name": model_cfg["name"],
            "graph": g_pull,
            "color": color
        })

    # =========================
    # F-TEST RESULTS
    # =========================
    print("\n====================")
    print("F-TEST RESULTS")
    print("====================\n")

    for m1, m2 in combinations(results, 2):

        if m1["ndof"] == m2["ndof"]:
            continue

        if m1["ndof"] < m2["ndof"]:

            chi_full = m1["chi2"]
            dof_full = m1["ndof"]
            name_full = m1["name"]

            chi_rest = m2["chi2"]
            dof_rest = m2["ndof"]
            name_rest = m2["name"]

        else:

            chi_full = m2["chi2"]
            dof_full = m2["ndof"]
            name_full = m2["name"]

            chi_rest = m1["chi2"]
            dof_rest = m1["ndof"]
            name_rest = m1["name"]

        F = f_test(
            chi_full,
            chi_rest,
            dof_full,
            dof_rest
        )

        print(f"{name_full} vs {name_rest}")
        print(f"  F = {F:.4f}\n")

    # =========================
    # CANVAS 1
    # DATA + ALL BANDS
    # =========================
    c_all = ROOT.TCanvas(
        "c_all",
        "Data + all bands",
        1000,
        700
    )

    frame_all = ROOT.TH1F(
        "frame_all",
        "",
        100,
        xmin,
        xmax
    )

    frame_all.SetMinimum(0.8)
    frame_all.SetMaximum(5.)

    frame_all.GetXaxis().SetTitle(
        cfg["plot"]["x_title"]
    )

    frame_all.GetYaxis().SetTitle(
        cfg["plot"]["y_title"]
    )

    frame_all.Draw()

    # DRAW BANDS FIRST
    for m in models_graphs:

        g = m["graph"]
        if m["name"] != "baseline:Pol2Wolt":
            g.Draw("3 SAME")

    # DRAW DATA
    g_data.SetMarkerStyle(20)
    g_data.SetMarkerSize(1.0)

    g_data.Draw("P SAME")

    # LEGEND
    leg = ROOT.TLegend(
        0.65,
        0.65,
        0.88,
        0.88
    )

    leg.AddEntry(
        g_data,
        "Data",
        "p"
    )

    for m in models_graphs:
        if m["name"] != "baseline:Pol2Wolt":

            leg.AddEntry(
                m["graph"],
                m["name"],
                "f"
            )

    leg.Draw()

    # =========================
    # CANVAS 2
    # 4 PADS
    # =========================
    c4 = ROOT.TCanvas(
        "c4",
        "4 models",
        1200,
        900
    )

    c4.Divide(2, 2)

    for i, m in enumerate(models_graphs):

        pad = c4.cd(i + 1)

        pad.SetGrid()

        frame = ROOT.TH1F(
            f"frame_{i}",
            "",
            100,
            xmin,
            xmax
        )

        frame.SetMinimum(0.8)
        frame.SetMaximum(5.)

        frame.GetXaxis().SetTitle(
            cfg["plot"]["x_title"]
        )

        frame.GetYaxis().SetTitle(
            cfg["plot"]["y_title"]
        )

        frame.Draw()

        # DRAW BAND
        g = m["graph"]

        g.Draw("3 SAME")

        # DRAW DATA
        g_data.Draw("P SAME")

        # LABEL
        txt = ROOT.TLatex()
        txt.SetNDC()
        txt.SetTextSize(0.04)

        txt.DrawLatex(
            0.18,
            0.85,
            m["name"]
        )

    # =========================
    # CANVAS 3
    # PULL COMPARISON
    # =========================
    c_pull = ROOT.TCanvas(
        "c_pull",
        "Pull comparison",
        1000,
        700
    )

    frame_pull = ROOT.TH1F(
        "frame_pull",
        "",
        100,
        xmin,
        xmax
    )

    frame_pull.SetMinimum(-5)
    frame_pull.SetMaximum(5)

    frame_pull.GetXaxis().SetTitle(
        cfg["plot"]["x_title"]
    )

    frame_pull.GetYaxis().SetTitle(
        "Pull"
    )

    frame_pull.Draw()

    # ZERO LINE
    line = ROOT.TLine(
        xmin,
        0,
        xmax,
        0
    )
    
    line_min = ROOT.TLine(
        xmin,
        -3,
        xmax,
        -3
    )
    
    line_max = ROOT.TLine(
        xmin,
        3,
        xmax,
        3
    )

    line.SetLineStyle(2)
    line.Draw()
    
    line_min.SetLineStyle(2)
    line_min.Draw()
    
    line_max.SetLineStyle(2)
    line_max.Draw()

    # DRAW PULLS
    leg_pull = ROOT.TLegend(
        0.65,
        0.65,
        0.88,
        0.88
    )

    for p in pull_graphs:

        g = p["graph"]

        g.Draw("PL SAME")

        leg_pull.AddEntry(
            g,
            p["name"],
            "p"
        )

    leg_pull.Draw()

    # =========================
    # OUTPUT
    # =========================
    fout = ROOT.TFile(
        cfg["output"]["file"],
        "RECREATE"
    )

    c_all.Write("canvas_all_bands")
    c4.Write("canvas_4pads")
    c_pull.Write("canvas_pull_comparison")

    fout.Close()

    print(
        f"\nSaved ROOT output: "
        f"{cfg['output']['file']}"
    )

# =========================
# RUN
# =========================
if __name__ == "__main__":
    main()