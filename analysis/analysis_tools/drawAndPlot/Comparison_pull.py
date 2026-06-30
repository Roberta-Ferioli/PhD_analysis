import ROOT
import yaml

ROOT.gROOT.SetBatch(True)

with open("comaprison_pull_config.yaml") as f:
    cfg = yaml.safe_load(f)
    
f1 = ROOT.TFile.Open(cfg["input"]["file1"])
f2 = ROOT.TFile.Open(cfg["input"]["file2"])

if not f1 or f1.IsZombie():
    raise RuntimeError(f"Cannot open {cfg['input']['file1']}")

if not f2 or f2.IsZombie():
    raise RuntimeError(f"Cannot open {cfg['input']['file2']}")

h1_in = f1.Get(cfg["input"]["hist1"])
h2_in = f2.Get(cfg["input"]["hist2"])

if not h1_in:
    raise RuntimeError(f"Histogram {cfg['input']['hist1']} not found")
if not h2_in:
    raise RuntimeError(f"Histogram {cfg['input']['hist2']} not found")

h1 = h1_in.Clone("hist1")
h2 = h2_in.Clone("hist2")

h1.SetDirectory(0)
h2.SetDirectory(0)

if h1.GetNbinsX() != h2.GetNbinsX():
    print("Different number of bins")


if cfg["normalization"]["enabled"]:

    if cfg["normalization"]["method"] == "integral":

        if h1.Integral() != 0:
            h1.Scale(1.0 / h1.Integral())

        if h2.Integral() != 0:
            h2.Scale(1.0 / h2.Integral())

ratio = h1.Clone("ratio")
ratio.SetDirectory(0)
if h1.GetNbinsX() == h2.GetNbinsX():
    ratio.Divide(h2)

canvas = ROOT.TCanvas(
    cfg["output"]["canvas_name"],
    "",
    cfg["canvas"]["width"],
    cfg["canvas"]["height"]
)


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

main_pad.SetBottomMargin(cfg["pads"]["main"]["bottom_margin"])

ratio_pad.SetTopMargin(cfg["pads"]["ratio"]["top_margin"])
ratio_pad.SetBottomMargin(cfg["pads"]["ratio"]["bottom_margin"])

main_pad.Draw()
ratio_pad.Draw()

main_pad.cd()

if cfg["axes"]["main"]["logy"]:
    main_pad.SetLogy()

if cfg["axes"]["main"]["logx"]:
    main_pad.SetLogx()


s1 = cfg["style"]["hist1"]

h1.SetLineColor(s1["line_color"])
h1.SetLineWidth(s1["line_width"])
h1.SetLineStyle(s1["line_style"])

h1.SetMarkerColor(s1["marker_color"])
h1.SetMarkerStyle(s1["marker_style"])
h1.SetMarkerSize(s1["marker_size"])

h1.SetFillColor(s1["fill_color"])
h1.SetFillStyle(s1["fill_style"])

s2 = cfg["style"]["hist2"]

h2.SetLineColor(s2["line_color"])
h2.SetLineWidth(s2["line_width"])
h2.SetLineStyle(s2["line_style"])

h2.SetMarkerColor(s2["marker_color"])
h2.SetMarkerStyle(s2["marker_style"])
h2.SetMarkerSize(s2["marker_size"])

h2.SetFillColor(s2["fill_color"])
h2.SetFillStyle(s2["fill_style"])

h1.GetYaxis().SetTitle(cfg["axes"]["main_y_title"])
h1.GetXaxis().SetTitle(cfg["axes"]["x_title"])
h1.GetXaxis().SetLabelSize(0.08)

if cfg["axes"]["main"]["xmin"] is not None:
    h1.GetXaxis().SetLimits(
        cfg["axes"]["main"]["xmin"],
        cfg["axes"]["main"]["xmax"]
    )

if cfg["axes"]["main"]["ymin"] is not None:
    h1.SetMinimum(cfg["axes"]["main"]["ymin"])

if cfg["axes"]["main"]["ymax"] is not None:
    h1.SetMaximum(cfg["axes"]["main"]["ymax"])

h1.Draw(cfg["style"]["hist1"]["draw_option"])

h2.Draw(
    cfg["style"]["hist2"]["draw_option"] + " SAME"
)

TLine1 = ROOT.TLine(
    cfg["axes"]["main"]["xmin"],
    1,
    cfg["axes"]["main"]["xmax"],
    1
)
TLine1.SetLineColor(cfg["ratio"]["unity_line"]["color"])
TLine1.SetLineStyle(cfg["ratio"]["unity_line"]["style"])
TLine1.SetLineWidth(cfg["ratio"]["unity_line"]["width"])
TLine1.Draw()

legend = None
if cfg["legend"]["enabled"]:

    legend = ROOT.TLegend(
        cfg["legend"]["x1"],
        cfg["legend"]["y1"],
        cfg["legend"]["x2"],
        cfg["legend"]["y2"]
    )

    legend.SetBorderSize(cfg["legend"]["border_size"])
    legend.SetFillStyle(cfg["legend"]["fill_style"])
    legend.SetTextSize(cfg["legend"]["text_size"])

    legend.AddEntry(h1, cfg["labels"]["hist1"], "lep")
    legend.AddEntry(h2, cfg["labels"]["hist2"], "lep")

    legend.Draw()

if cfg["latex"]["enabled"]:
    main_pad.cd()
    for label in cfg["latex"]["labels"]:
        latex = ROOT.TLatex()
        latex.SetNDC(True)
        latex.SetTextFont(
            label["font"]
        )
        latex.SetTextSize(
            label["size"]
        )
        latex.SetTextColor(
            label["color"]
        )
        latex.SetTextAlign(
            label["align"]
        )
        latex.DrawLatex(
            label["x"],
            label["y"],
            label["text"]
        )

ratio_pad.cd()

if cfg["axes"]["ratio_axis"]["logx"]:
    ratio_pad.SetLogx()


ratio.SetLineColor(
    cfg["ratio"]["line_color"]
)
ratio.SetLineWidth(
    cfg["ratio"]["line_width"]
)
ratio.SetMarkerColor(
    cfg["ratio"]["marker_color"]
)
ratio.SetMarkerStyle(
    cfg["ratio"]["marker_style"]
)
ratio.SetMarkerSize(
    cfg["ratio"]["marker_size"]
)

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


ratio.Draw(
    cfg["ratio"]["draw_option"]
)


unity_line = None

if cfg["ratio"]["unity_line"]["enabled"]:
    xmin = ratio.GetXaxis().GetXmin()
    xmax = ratio.GetXaxis().GetXmax()
    unity_line = ROOT.TLine(
        xmin,
        1,
        xmax,
        1
    )
    unity_line.SetLineColor(
        cfg["ratio"]["unity_line"]["color"]
    )
    unity_line.SetLineStyle(
        cfg["ratio"]["unity_line"]["style"]
    )
    unity_line.SetLineWidth(
        cfg["ratio"]["unity_line"]["width"]
    )
    unity_line.Draw()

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
    "Saved ROOT file:",
    cfg["output"]["file"]
)