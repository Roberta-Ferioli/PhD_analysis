import ROOT
import yaml

ROOT.gStyle.SetOptStat(0)

# --- Load config ---
with open("configCF_data.yaml", "r") as f:
    config = yaml.safe_load(f)

# --- Open input ROOT files ---
f1 = ROOT.TFile.Open(config["files"]["g1"])
f2 = ROOT.TFile.Open(config["files"]["g2"])
fData = ROOT.TFile.Open(config["files"]["gData"])

g1 = f1.Get(config["objects"]["g1"])
g2 = f2.Get(config["objects"]["g2"])
gData = fData.Get(config["objects"]["gData"])

if not g1 or not g2 or not gData:
    raise RuntimeError("Errore nel caricamento dei grafici")

n = g1.GetN()

# --- Build g3 (g1 + errors from g2) ---
g3 = ROOT.TGraphErrors(n)
g3.SetName("g3")
g3.SetTitle("g1 con errori da g2")

x1_arr = g1.GetX()
y1_arr = g1.GetY()
y2_arr = g2.GetY()

for i in range(n):
    x1 = x1_arr[i]
    y1 = y1_arr[i]
    y2 = y2_arr[i]

    g3.SetPoint(i, x1, y1)
    g3.SetPointError(i, 0, y2)

# --- Style g3 (fill + marker) ---
g1_style = config["style"]["g1"]

color = g1_style["color"]
fill_color = g1_style["fill_color"]

#g3.SetMarkerColor(color)
##g3.SetLineColor(color)
#g3.SetMarkerStyle(g1_style["marker"])
#g3.SetMarkerSize(g1_style["size"])
g3.SetLineWidth(g1_style["line_width"])
g3.SetFillColor(fill_color)
g3.SetFillStyle(g1_style["fill_style"])
# Optionally, semi-transparent fill:
# g3.SetFillColorAlpha(fill_color, 0.3)

# --- Style gData ---
gData_style = config["style"]["gData"]

gData.SetName("gData")
gData.SetMarkerColor(gData_style["color"])
gData.SetLineColor(gData_style["color"])
gData.SetMarkerStyle(gData_style["marker"])
gData.SetMarkerSize(gData_style["size"])
gData.SetLineWidth(gData_style["line_width"])

# --- Canvas ---
c = ROOT.TCanvas(config["output"]["canvas_name"], "canvas", 800, 600)

g3.SetTitle(config["title"]["main"])
g3.GetXaxis().SetTitle(config["title"]["x"])
g3.GetYaxis().SetTitle(config["title"]["y"])

gData.GetXaxis().SetTitle(config["title"]["x"])
gData.GetYaxis().SetTitle(config["title"]["y"])

# --- Draw ---
     # axis + fill area (banda)
#g3.Draw("P SAME")    # markers on top
g3.Draw("A3")  
gData.Draw("P,same") # data points
 

# --- Legend ---
x1, y1, x2, y2 = config["legend"]["position"]
leg = ROOT.TLegend(x1, y1, x2, y2)
leg.AddEntry(gData, config["legend"]["gData_label"], "lp")
leg.AddEntry(g3, config["legend"]["g1_label"], "fp")  # line + fill + marker

leg.Draw()

# --- Latex ---
if config["latex"]["draw"]:
    latex = ROOT.TLatex()
    latex.SetNDC()
    latex.DrawLatex(
        config["latex"]["x"],
        config["latex"]["y"],
        config["latex"]["text"]
    )

# --- Save ROOT output ---
outFile = ROOT.TFile(config["output"]["root_file"], "RECREATE")
g3.Write()
gData.Write()
c.Write()
outFile.Close()

# --- Optional PDF output ---
if config["output"]["save_pdf"]:
    c.SaveAs(config["output"]["pdf_name"])