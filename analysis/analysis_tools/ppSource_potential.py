import ROOT
import yaml
import os

# =========================
# LOAD CONFIG
# =========================
with open("configPad.yaml") as f:
    cfg = yaml.safe_load(f)

# =========================
# INPUT FILE
# =========================
f_in = ROOT.TFile.Open(cfg["input"]["file"])
if not f_in or f_in.IsZombie():
    raise RuntimeError("Error opening ROOT file")

# =========================
# OUTPUT SETUP
# =========================
out_cfg = cfg["output"]
out_dir = out_cfg["directory"]
os.makedirs(out_dir, exist_ok=True)

base_name = os.path.join(out_dir, out_cfg["filename"])

# =========================
# CANVAS
# =========================
ROOT.gStyle.SetOptStat(0)
c = ROOT.TCanvas(
    cfg["plot"]["canvas_name"],
    "",
    cfg["plot"]["width"],
    cfg["plot"]["height"]
)

# =========================
# CONFIG SHORTCUTS
# =========================
x_cfg = cfg["axes"]["x"]
y_top_cfg = cfg["axes"]["y_top"]
y_bot_cfg = cfg["axes"]["y_bottom"]

pad_top_cfg = cfg["pads"]["top"]
pad_bot_cfg = cfg["pads"]["bottom"]

# =========================
# CREATE PADS
# =========================
pad_top = ROOT.TPad("pad_top", "", 0, 0.3, 1, 1.0)
pad_bottom = ROOT.TPad("pad_bottom", "", 0, 0.0, 1, 0.3)

pad_top.SetBottomMargin(0.02)
pad_bottom.SetTopMargin(0.05)
pad_bottom.SetBottomMargin(0.3)

pad_top.Draw()
pad_bottom.Draw()

# =========================
# TOP PAD (Sources)
# =========================
pad_top.cd()

if pad_top_cfg.get("logy", False):
    pad_top.SetLogy()

legend = ROOT.TLegend(
    cfg["legend"]["x1"],
    cfg["legend"]["y1"],
    cfg["legend"]["x2"],
    cfg["legend"]["y2"]
)

first = True
hists = []

pot_cfg = cfg["potential"]
hpot = f_in.Get(pot_cfg["name"])

if not hpot:
    raise RuntimeError(f"{pot_cfg['name']} not found")

for src in cfg["sources"]:
    h = f_in.Get(src["name"])
    if not h:
        print(f"Warning: {src['name']} not found")
        continue

    # Styling
    h.SetLineColor(src["color"])
    h.SetLineStyle(src["linestyle"])
    h.SetLineWidth(src["linewidth"])

    if first:
        h.SetTitle("")

        # X axis (shared)
        h.GetXaxis().SetRangeUser(x_cfg["min"], x_cfg["max"])
        h.GetXaxis().SetLabelSize(0)

        # Y axis (top)
        h.GetYaxis().SetTitle(y_top_cfg["title"])
        h.GetYaxis().SetRangeUser(y_top_cfg["min"], y_top_cfg["max"])

        h.Draw("hist")
        first = False
    else:
        h.Draw("hist same")

    legend.AddEntry(h, src["label"], src.get("draw_opt", "l"))
    
    legend.SetBorderSize(0)
    hists.append(h)
legend.AddEntry(
    hpot,
    pot_cfg["label"],
    pot_cfg.get("draw_opt", "l")
)
legend.Draw()

# =========================
# BOTTOM PAD (Potential)
# =========================
pad_bottom.cd()

if pad_bot_cfg.get("logy", False):
    pad_bottom.SetLogy()




# Styling
hpot.SetLineColor(pot_cfg["color"])
hpot.SetLineStyle(pot_cfg["linestyle"])
hpot.SetLineWidth(pot_cfg["linewidth"])

hpot.SetTitle("")

# X axis
hpot.GetXaxis().SetTitle(x_cfg["title"])
hpot.GetXaxis().SetRangeUser(x_cfg["min"], x_cfg["max"])
hpot.GetXaxis().SetTitleSize(x_cfg["title_size"])
hpot.GetXaxis().SetLabelSize(x_cfg["label_size"])
hpot.GetXaxis().SetTitleOffset(x_cfg["title_offset"])

# Y axis (bottom)
hpot.GetYaxis().SetTitle(y_bot_cfg["title"])
hpot.GetYaxis().SetRangeUser(y_bot_cfg["min"], y_bot_cfg["max"])
hpot.GetYaxis().SetTitleSize(0.08)
hpot.GetYaxis().SetLabelSize(0.07)

hpot.Draw("hist")

# =========================
# LOG X (both pads)
# =========================
if x_cfg.get("log", False):
    pad_top.SetLogx()
    pad_bottom.SetLogx()

# =========================
# FINAL DRAW
# =========================
c.Update()

# =========================
# SAVE OUTPUTS
# =========================
for fmt in out_cfg["formats"]:
    c.SaveAs(f"{base_name}.{fmt}")

# Save ROOT file with canvas + histograms
if out_cfg.get("save_root", False):
    fout = ROOT.TFile(f"{base_name}.root", "RECREATE")

    c.Write("canvas")

    for h in hists:
        h.Write()

    hpot.Write()

    fout.Close()

# =========================
# KEEP WINDOW OPEN
# =========================
input("Press Enter to exit...")