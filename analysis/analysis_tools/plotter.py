import ROOT
import yaml
import os

# -----------------------------
# Load configuration
# -----------------------------

with open("cofig.yaml") as f:
    config = yaml.safe_load(f)

# -----------------------------
# Canvas
# -----------------------------

c_cfg = config["canvas"]

canvas = ROOT.TCanvas(
    c_cfg["name"],
    c_cfg["title"],
    c_cfg["width"],
    c_cfg["height"]
)

# -----------------------------
# Legend
# -----------------------------

leg_pos = config["legend"]["position"]

legend = ROOT.TLegend(
    leg_pos[0],
    leg_pos[1],
    leg_pos[2],
    leg_pos[3]
)

legend.SetBorderSize(0)

# -----------------------------
# Axis settings
# -----------------------------

axes = config["axes"]

first_object = True
objects = []

# -----------------------------
# Loop over ALL plots in config
# -----------------------------

for plot in config["plots"]:

    file_path = plot["file"]
    obj_name = plot["object"]

    f = ROOT.TFile.Open(file_path)

    if not f or f.IsZombie():
        print("ERROR: cannot open", file_path)
        continue

    obj = f.Get(obj_name)

    if not obj:
        print("ERROR: object not found:", obj_name)
        continue

    #obj.SetDirectory(0)

    obj.SetLineColor(plot["color"])
    obj.SetLineWidth(2)
    obj.SetLineStyle(plot["linestyle"])

    if first_object:

        obj.GetXaxis().SetTitle(axes["x_title"])
        obj.GetYaxis().SetTitle(axes["y_title"])

        obj.GetXaxis().SetRangeUser(*axes["x_range"])
        obj.GetYaxis().SetRangeUser(*axes["y_range"])

        obj.Draw("AL")

        first_object = False

    else:
        obj.Draw("L SAME")

    legend.AddEntry(obj, plot["legend"], "l")

    objects.append(obj)

legend.Draw()

# -----------------------------
# Draw text (optional)
# -----------------------------

texts = []

for t in config.get("text", []):

    latex = ROOT.TLatex()

    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextSize(t["size"])

    latex.DrawLatex(
        t["x"],
        t["y"],
        t["content"]
    )

    texts.append(latex)

canvas.Update()

# -----------------------------
# Save output ROOT file
# -----------------------------

output_file = config["output"]["root_file"]

os.makedirs(os.path.dirname(output_file), exist_ok=True)

outfile = ROOT.TFile(output_file, "RECREATE")

canvas.Write()

for obj in objects:
    obj.Write()

outfile.Close()

print("Saved plot to:", output_file)