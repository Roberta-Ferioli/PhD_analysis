import ROOT
import yaml


ROOT.gROOT.SetBatch(True)


# ==================================================
# Load YAML configuration
# ==================================================

with open("Compare_and_pull.yaml") as f:
    cfg = yaml.safe_load(f)



# ==================================================
# Load histograms
# ==================================================

file1 = ROOT.TFile.Open(
    cfg["input"]["file1"]
)

file2 = ROOT.TFile.Open(
    cfg["input"]["file2"]
)


if not file1 or file1.IsZombie():
    raise RuntimeError("Cannot open " + cfg["input"]["file1"])


if not file2 or file2.IsZombie():
    raise RuntimeError("Cannot open " + cfg["input"]["file2"])



h1 = file1.Get(
    cfg["input"]["hist1"]
).Clone("hist1")


h2 = file2.Get(
    cfg["input"]["hist2"]
).Clone("hist2")

if not h1:
    raise RuntimeError("Histogram not found in file1")
if not h2:
    raise RuntimeError("Histogram not found in file2")

h1.SetDirectory(0)
h2.SetDirectory(0)

if h1.GetNbinsX() != h2.GetNbinsX():
    print("Histograms have different number of bins")
    
    ratio = h1.Clone("ratio")
else:
    ratio = h1.Clone("ratio")

    ratio.SetDirectory(0)

    ratio.SetTitle("")

    ratio.Divide(h2)



# ==================================================
# Canvas
# ==================================================

canvas = ROOT.TCanvas(
    cfg["output"]["canvas_name"],
    "",
    cfg["canvas"]["width"],
    cfg["canvas"]["height"]
)



# ==================================================
# Pads
# ==================================================

main_pad = ROOT.TPad(
    "main_pad",
    "",
    0,
    cfg["pads"]["main"]["y1"],
    1,
    cfg["pads"]["main"]["y2"]
)


ratio_pad = ROOT.TPad(
    "ratio_pad",
    "",
    0,
    cfg["pads"]["ratio"]["y1"],
    1,
    cfg["pads"]["ratio"]["y2"]
)



main_pad.SetBottomMargin(0.02)

ratio_pad.SetTopMargin(0.03)
ratio_pad.SetBottomMargin(0.30)



main_pad.Draw()
ratio_pad.Draw()



# ==================================================
# Main plot
# ==================================================

main_pad.cd()



if cfg["axes"]["main"]["logy"]:
    main_pad.SetLogy()



# ---- histogram 1 style ----

s1 = cfg["style"]["hist1"]


h1.SetLineColor(
    s1["line_color"]
)

h1.SetLineWidth(
    s1["line_width"]
)

h1.SetMarkerColor(
    s1["marker_color"]
)

h1.SetMarkerStyle(
    s1["marker_style"]
)

h1.SetMarkerSize(
    s1["marker_size"]
)



# ---- histogram 2 style ----

s2 = cfg["style"]["hist2"]


h2.SetLineColor(
    s2["line_color"]
)

h2.SetLineWidth(
    s2["line_width"]
)

h2.SetLineStyle(
    s2["line_style"]
)

h2.SetMarkerColor(
    s2["marker_color"]
)

h2.SetMarkerStyle(
    s2["marker_style"]
)

h2.SetMarkerSize(
    s2["marker_size"]
)



# axis

h1.GetYaxis().SetTitle(
    cfg["axes"]["main_y_title"]
)

h1.GetXaxis().SetTitle(
    cfg["axes"]["x_title"]
)



# draw

h1.Draw("E1")

h2.Draw("E1 SAME")



# optional y range

if cfg["axes"]["main"]["ymin"] is not None:

    h1.SetMinimum(
        cfg["axes"]["main"]["ymin"]
    )


if cfg["axes"]["main"]["ymax"] is not None:

    h1.SetMaximum(
        cfg["axes"]["main"]["ymax"]
    )



# ==================================================
# Legend
# ==================================================

if cfg["legend"]["enabled"]:

    legend = ROOT.TLegend(
        cfg["legend"]["x1"],
        cfg["legend"]["y1"],
        cfg["legend"]["x2"],
        cfg["legend"]["y2"]
    )


    legend.SetBorderSize(0)


    legend.AddEntry(
        h1,
        cfg["labels"]["hist1"],
        "lep"
    )


    legend.AddEntry(
        h2,
        cfg["labels"]["hist2"],
        "lep"
    )


    legend.Draw()
    TLine = ROOT.TLine(0.0, 1.0, 6.0, 1.0)
    TLine.SetLineStyle(2)
    TLine.SetLineColor(921)
    TLine.Draw("SAME")
    
# ==================================================
# TLatex label on main plot
# ==================================================

if cfg["latex"]["enabled"]:

    main_pad.cd()


    latex = ROOT.TLatex()


    latex.SetNDC(True)


    latex.SetTextFont(
        cfg["latex"]["font"]
    )


    latex.SetTextSize(
        cfg["latex"]["size"]
    )


    latex.SetTextColor(
        cfg["latex"]["color"]
    )


    latex.SetTextAlign(
        cfg["latex"]["align"]
    )


    latex.DrawLatex(
        cfg["latex"]["x"],
        cfg["latex"]["y"],
        cfg["latex"]["text"]
    )



# ==================================================
# Ratio plot
# ==================================================

ratio_pad.cd()



ratio.SetLineColor(
    cfg["ratio"]["line_color"]
)

ratio.SetLineWidth(
    cfg["ratio"]["line_width"]
)


ratio.SetMarkerStyle(20)


ratio.GetYaxis().SetTitle(
    cfg["axes"]["ratio_y_title"]
)


ratio.GetXaxis().SetTitle(
    cfg["axes"]["x_title"]
)



ratio.GetYaxis().SetRangeUser(
    cfg["ratio"]["ymin"],
    cfg["ratio"]["ymax"]
)



ratio.GetYaxis().SetTitleSize(0.10)

ratio.GetYaxis().SetLabelSize(0.08)

ratio.GetXaxis().SetTitleSize(0.12)

ratio.GetXaxis().SetLabelSize(0.10)



ratio.Draw("E1")



# ==================================================
# Ratio = 1 line
# ==================================================

if cfg["ratio"]["unity_line"]["enabled"]:


    xmin = ratio.GetXaxis().GetXmin()

    xmax = ratio.GetXaxis().GetXmax()


    unity = ROOT.TLine(
        xmin,
        1,
        xmax,
        1
    )


    unity.SetLineColor(
        cfg["ratio"]["unity_line"]["color"]
    )


    unity.SetLineStyle(
        cfg["ratio"]["unity_line"]["style"]
    )


    unity.Draw()



# ==================================================
# Save everything in ROOT file
# ==================================================

output = ROOT.TFile(
    cfg["output"]["file"],
    "RECREATE"
)



canvas.Write()

h1.Write()

h2.Write()

ratio.Write()



output.Close()



print(
    "Output written to:",
    cfg["output"]["file"]
)