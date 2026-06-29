import ROOT
import yaml
import os

# --- Load YAML configuration ---
with open("plot_configMA.yaml", "r") as f:
    cfg = yaml.safe_load(f)

file = ROOT.TFile.Open(cfg["input"]["file"])


# --- Canvas ---
c = ROOT.TCanvas(cfg["plot"]["canvas_name"], cfg["plot"]["canvas_name"],
                 cfg["plot"]["width"], cfg["plot"]["height"])

ROOT.gStyle.SetOptStat(0)

# --- Draw potential (left axis) ---
h_pot = file.Get(cfg["potential"]["name"])
h_pot.SetLineColor(cfg["potential"]["color"])
h_pot.SetLineStyle(cfg["potential"]["linestyle"])
h_pot.SetLineWidth(cfg["potential"]["linewidth"])
h_pot.Draw("HIST")
h_pot.GetXaxis().SetTitle(cfg["axes"]["x"]["title"])
h_pot.GetXaxis().SetLimits(cfg["axes"]["x"]["min"], cfg["axes"]["x"]["max"])
h_pot.GetYaxis().SetTitle(cfg["axes"]["y_left"]["title"])
h_pot.GetYaxis().SetRangeUser(cfg["axes"]["y_left"]["min"], cfg["axes"]["y_left"]["max"])

left_min = cfg["axes"]["y_left"]["min"]
left_max = cfg["axes"]["y_left"]["max"]
left_zero = 0 - left_min  # distanza dallo zero in unità asse sinistro
right_min = 0.0
right_max = cfg["axes"]["y_right"]["max"]

# --- Function to scale sources to left axis with zero aligned ---
def scale_to_left_axis(val, left_min, left_max, left_zero, right_max):
    val = max(val, 0.0)  # clip negative values
    scale_factor = (left_max - left_min - left_zero) / right_max
    return left_min + left_zero + val * scale_factor

# --- Draw sources (right axis) ---
h_sources_scaled = []
for src in cfg["sources"]:
    h = file.Get(src["name"])
    h_scaled = h.Clone(f"{h.GetName()}_scaled")
    for i in range(1, h.GetNbinsX()+1):
        h_scaled.SetBinContent(i, scale_to_left_axis(
            h.GetBinContent(i), left_min, left_max, left_zero, right_max))
    h_scaled.SetLineColor(src["color"])
    h_scaled.SetLineStyle(src["linestyle"])
    h_scaled.SetLineWidth(src["linewidth"])
    h_scaled.Draw("HIST SAME")
    h_sources_scaled.append(h_scaled)

# --- Right TGaxis with proper values ---
axis = ROOT.TGaxis(
    cfg["axes"]["x"]["max"], left_min + left_zero,  # starting at zero position
    cfg["axes"]["x"]["max"], left_max,
    right_min, right_max, 510, "+L"
)
axis.SetTitle(cfg["axes"]["y_right"]["title"])
axis.SetLineColor(ROOT.kBlack)
axis.SetLabelColor(ROOT.kBlack)
axis.Draw()

# --- Legend ---
leg = ROOT.TLegend(cfg["legend"]["x1"], cfg["legend"]["y1"],
                   cfg["legend"]["x2"], cfg["legend"]["y2"])
leg.AddEntry(h_pot, cfg["potential"]["label"], "l")
for h_scaled, src in zip(h_sources_scaled, cfg["sources"]):
    leg.AddEntry(h_scaled, src["label"], "l")
    leg.SetBorderSize(0)
leg.Draw()

# --- Save ---
c.Update()
out_dir = cfg["output"]["directory"]
os.makedirs(out_dir, exist_ok=True)
for fmt in cfg["output"]["formats"]:
    c.SaveAs(os.path.join(out_dir, f"{cfg['output']['filename']}.{fmt}"))
if cfg["output"]["save_root"]:
    c.SaveAs(os.path.join(out_dir, f"{cfg['output']['filename']}.root"))