import ROOT
import yaml

ROOT.gStyle.SetOptStat(0)

# --- Load config ---
with open("config.yaml", "r") as f:
    config = yaml.safe_load(f)

# --- Open g1 file (canvas diviso 4) ---
f_g1 = ROOT.TFile.Open(config["files"]["g1"])
canvas_in = f_g1.Get(config["objects"]["g1"])
if not canvas_in:
    raise RuntimeError("Canvas g1 non trovato nel file")

# --- Get bottom-left pad (pad 3) ---
pad_in = canvas_in.GetPad(3)  # pad numero 3 = basso-sinistra
if not pad_in:
    raise RuntimeError("Pad 3 non trovato nel canvas")

pad_in.cd()
primitives = pad_in.GetListOfPrimitives()

# Assumiamo che il primo TGraph sia g1
g1 = None
for obj in primitives:
    if isinstance(obj, ROOT.TGraph):
        g1 = obj
        break
if g1 is None:
    raise RuntimeError("g1 non trovato nel pad")

# --- Open g2 and gData files ---
f_g2 = ROOT.TFile.Open(config["files"]["g2"])
g2 = f_g2.Get(config["objects"]["g2"])
if g2 is None:
    raise RuntimeError("g2 non trovato")

f_gData = ROOT.TFile.Open(config["files"]["gData"])
gData = f_gData.Get(config["objects"]["gData"])
if gData is None:
    raise RuntimeError("gData non trovato")

# --- Build g3 (g1 + errors from g2) ---
n = g1.GetN()
g3 = ROOT.TGraphErrors(n)
g3.SetName("g3_bottom_left")
g3.SetTitle("g1 con errori da g2 (pad basso-sinistra)")

x1_arr = g1.GetX()
y1_arr = g1.GetY()
y2_arr = g2.GetY()

for i in range(n):
    g3.SetPoint(i, x1_arr[i], y1_arr[i])
    g3.SetPointError(i, 0, y2_arr[i])

# --- Style g3 ---
g1_style = config["style"]["g1"]
g3.SetMarkerColor(g1_style["color"])
g3.SetLineColor(g1_style["color"])
g3.SetMarkerStyle(g1_style["marker"])
g3.SetMarkerSize(g1_style["size"])
g3.SetLineWidth(g1_style["line_width"])
g3.SetFillColor(g1_style["fill_color"])
g3.SetFillStyle(g1_style["fill_style"])

# --- Style gData ---
gData_style = config["style"]["gData"]
gData.SetMarkerColor(gData_style["color"])
gData.SetLineColor(gData_style["color"])
gData.SetMarkerStyle(gData_style["marker"])
gData.SetMarkerSize(gData_style["size"])
gData.SetLineWidth(gData_style["line_width"])

# --- Output canvas ---
c_out = ROOT.TCanvas(config["output"]["canvas_name"], "Pad basso-sinistra", 800, 600)
g3.SetTitle(config["title"]["main"])
g3.GetXaxis().SetTitle(config["title"]["x"])
g3.GetYaxis().SetTitle(config["title"]["y"])

# Draw
g3.Draw("A3")        # axis + fill
g3.Draw("P SAME")    # markers
gData.Draw("P SAME") # dati

# Legend
x1, y1, x2, y2 = config["legend"]["position"]
leg = ROOT.TLegend(x1, y1, x2, y2)
leg.AddEntry(g3, config["legend"]["g1_label"], "lfp")
leg.AddEntry(gData, config["legend"]["gData_label"], "lep")
leg.Draw()

# Latex
if config["latex"]["draw"]:
    latex = ROOT.TLatex()
    latex.SetNDC()
    latex.DrawLatex(config["latex"]["x"], config["latex"]["y"], config["latex"]["text"])

# --- Save ROOT output ---
outFile = ROOT.TFile(config["output"]["root_file"], "RECREATE")
g3.Write()
gData.Write()
c_out.Write()
outFile.Close()

# --- Optional PDF output ---
if config["output"]["save_pdf"]:
    c_out.SaveAs(config["output"]["pdf_name"])