import ROOT
import yaml

ROOT.gROOT.SetBatch(True)  # run in batch mode (no GUI)

# -----------------------
# Load config
# -----------------------
with open("config_multirad.yaml") as f:
    config = yaml.safe_load(f)

canvas_cfg = config["canvas"]
axes = config["axes"]
legend_cfg = config["legend"]

# -----------------------
# Create canvas
# -----------------------
canvas = ROOT.TCanvas(
    canvas_cfg["name"],
    canvas_cfg["title"],
    canvas_cfg["width"],
    canvas_cfg["height"]
)
canvas.Divide(canvas_cfg["nx"], canvas_cfg["ny"])

# -----------------------
# Loop over files
# -----------------------
first_pad = True  # to draw legend only on first pad

for i, fcfg in enumerate(config["files"]):

    canvas.cd(i + 1)

    f = ROOT.TFile.Open(fcfg["path"])
    if not f or f.IsZombie():
        print(f"Cannot open file:", fcfg["path"])
        continue

    base = config["graphs"]["base_name"]
    first_graph = True

    # create legend only for the first pad
    if first_pad:
        legend = ROOT.TLegend(
            legend_cfg["x1"],
            legend_cfg["y1"],
            legend_cfg["x2"],
            legend_cfg["y2"]
        )
        legend.SetBorderSize(0)

    for gcfg in config["graphs"]["values"]:

        # correct graph name: no extra underscore
        gname = f"{base}{gcfg['value']}"
        g = f.Get(gname)

        if not g:
            print("Missing:", gname)
            continue

        # Set style
        g.SetLineColor(gcfg["color"])
        g.SetLineStyle(gcfg["style"])
        g.SetLineWidth(gcfg["width"])

        # Draw first graph with axes
        if first_graph:
            g.SetTitle(fcfg["label"])
            g.GetXaxis().SetTitle(axes["title_x"])
            g.GetYaxis().SetTitle(axes["title_y"])
            g.GetXaxis().SetLimits(axes["xmin"], axes["xmax"])
            g.GetYaxis().SetRangeUser(axes["ymin"], axes["ymax"])
            g.Draw("AL")
            first_graph = False
        else:
            g.Draw("L SAME")

        # Add entry to legend only if first pad
        if first_pad:
            legend.AddEntry(g, gcfg.get("legend", gcfg["value"]), "l")

    # Draw legend only for the first pad
    if first_pad:
        legend.Draw()
        first_pad = False

    # -----------------------1
    # Add text from config
    # -----------------------
    for t in config.get("text", []):
        latex = ROOT.TLatex()
        latex.SetNDC(True)
        latex.SetTextSize(t["size"])
        latex.DrawLatex(
            t["x"],
            t["y"],
            t["content"]
        )

# -----------------------
# Save canvas to ROOT file
# -----------------------
out = ROOT.TFile(config["output"]["root_file"], "RECREATE")
canvas.Write()
out.Close()

print("Saved:", config["output"]["root_file"])