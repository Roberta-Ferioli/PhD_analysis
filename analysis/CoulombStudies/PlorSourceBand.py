#!/usr/bin/env python3
"""
Read the source bands written by CF_Fit_pipi_Combined_Syst.C (SourceBands) and
draw, for each channel (SC, MC), ONE canvas with a single pad:

  - total source band (+ nominal line)
  - bands of the 3 weighted Gaussians: Primary-Primary, Primary-Resonance,
    Resonance-Resonance (+ nominal lines)

Expected input (produced by the macro, for tag = SC, MC):
  cSource_<tag>_<i>_band   TGraph, band polygon (2N points)
  cSource_<tag>_<i>_nom    TGraph, nominal curve (N points)
      i = 0 Primary-Primary, 1 Primary-Resonance, 2 Resonance-Resonance, 3 Total source
  (fallback: the same graphs are read from the pads 1..4 of canvas cSource_<tag>)

Usage:
  python PlotSourceBand.py input.root --out /path/to/output.root
  python PlotSourceBand.py --xmax 30 --ymax 0.12
  python PlotSourceBand.py --no-component-lines
"""
import argparse
import copy
import ctypes
import os
import sys
from array import array

import ROOT

ROOT.gROOT.SetBatch(True)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

OUTPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/Bin1_Source_FinalResults.root"
INPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin1ComponentsFinRatio.root"
PDF_DIR = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalPdfFigures"
PDF_SUFFIX = "_bin1"

# The KEYS ("SC", "MC") select the objects in the input file.
CHANNELS = {
    "SC": {
        "title": "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{r} (fm)",
        "ytitle": "#it{S}(#it{r}) (fm^{-1})",
    },
    "MC": {
        "title": "#pi^{+}#pi^{-}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{r} (fm)",
        "ytitle": "#it{S}(#it{r}) (fm^{-1})",
    },
}

# Items in drawing/legend order: (label, colour, index in cSource_<tag>_<i>_*).
# The total goes first so that its (larger) band stays in the background.
# The labels are the ones of the macro (kSrcName).
SOURCE_ITEMS = [
    ("Total source",        ROOT.kAzure + 1,  3),
    ("Primary-Primary",     ROOT.kViolet + 1, 0),
    ("Primary-Resonance",   ROOT.kGreen + 1,  1),
    ("Resonance-Resonance", ROOT.kPink + 1,     2),
]

# Which items to draw. Set False to hide one (band, line and legend entry).
SHOW_ITEMS = {
    "Total source":        True,
    "Primary-Primary":     True,
    "Primary-Resonance":   True,
    "Resonance-Resonance": True,
}

# Colour of the nominal line of the total. None = colour of the item.
TOTAL_LINE_COLOR = ROOT.kAzure + 2

#   show_line : draw the nominal line of the group
#   band_alpha: transparency of the band fill
STYLE = {
    "total":      {"show_line": True, "line_width": 3, "line_style": 1, "band_alpha": 0.65},
    "components": {"show_line": True, "line_width": 2, "line_style": 1, "band_alpha": 0.65},
}

# Text block (TLatex), NDC of the pad. Sizes are the ones of PlotCfBand.py
# multiplied by 0.7, because here the pad is the whole canvas.
INFO_TEXT = [
    "#bf{ALICE, Phys. Rev. C 89, 024911}",
    "#bf{Pb-Pb #sqrt{#it{s}_{NN}} = 2.76 TeV}",
    "0-5% centrality",
    "0.2 < #it{k}_{T} < 0.3 GeV/#it{c}",
]
INFO_TEXT_POS     = (0.505, 0.92)
INFO_TEXT_SIZE    = 0.06 *0.7
INFO_TEXT_SPACING = 0.08 *0.7

# Legend (NDC of the pad)
LEGEND_POS       = (0.49, 0.40, 0.92, 0.66)
LEGEND_TEXT_SIZE = 0.06 *0.7
LEGEND_MARGIN    = 0.25

# ---- layout ----
CANVAS_WIDTH, CANVAS_HEIGHT = 840, 640
LABEL_SIZE   = 0.045
TITLE_SIZE   = 0.05
LEFT_MARGIN, RIGHT_MARGIN = 0.13, 0.03
TOP_MARGIN, BOTTOM_MARGIN = 0.05, 0.13
X_TITLE_OFFSET = 1.0
Y_TITLE_OFFSET = 1.4
X_NDIV = 515

# default axis ranges (None = automatic)
DEFAULT_XMAX = None      # None = max r of the bands
DEFAULT_YMAX = None      # None = 1.25 * max of the total band
YMAX_FACTOR  = 1.25

# =============================================================================
# Helpers
# =============================================================================


def set_style(graypalette=False):
    print("Setting style!")
    st = ROOT.gStyle
    st.Reset("Plain")
    st.SetOptTitle(0)
    st.SetOptStat(0)
    if graypalette:
        st.SetPalette(8, 0)
    else:
        st.SetPalette(1)
    st.SetCanvasColor(10)
    st.SetCanvasBorderMode(0)
    st.SetFrameLineWidth(1)
    st.SetFrameFillColor(ROOT.kWhite)
    st.SetPadColor(10)
    st.SetPadTickX(1)
    st.SetPadTickY(1)
    st.SetHistLineWidth(1)
    st.SetHistLineColor(ROOT.kRed)
    st.SetFuncWidth(2)
    st.SetFuncColor(ROOT.kGreen)
    st.SetLineWidth(2)
    st.SetLabelSize(0.045, "xyz")
    st.SetLabelOffset(0.01, "y")
    st.SetLabelOffset(0.01, "x")
    st.SetLabelColor(ROOT.kBlack, "xyz")
    st.SetTitleSize(0.05, "xyz")
    st.SetTitleOffset(1.25, "y")
    st.SetTitleOffset(1.2, "x")
    st.SetTitleFillColor(ROOT.kWhite)
    st.SetTextSizePixels(26)
    st.SetTextFont(42)
    st.SetLegendBorderSize(0)
    st.SetLegendFillColor(ROOT.kWhite)
    st.SetLegendFont(42)
    st.SetLegendTextSize(0.04)
    st.SetPadBottomMargin(0.08)
    st.SetPadLeftMargin(0.11)
    st.SetPadRightMargin(0.03)
    st.SetPadTopMargin(0.03)
    st.SetEndErrorSize(0)


def get_point(graph, i):
    """Return x, y of point i of a TGraph (old/new PyROOT compatible)."""
    try:
        x = ctypes.c_double(0.0)
        y = ctypes.c_double(0.0)
        graph.GetPoint(i, x, y)
        return x.value, y.value
    except TypeError:
        x, y = ROOT.Double(0.0), ROOT.Double(0.0)
        graph.GetPoint(i, x, y)
        return float(x), float(y)


def graph_xy(graph):
    x, y = [], []
    for i in range(graph.GetN()):
        xi, yi = get_point(graph, i)
        x.append(xi)
        y.append(yi)
    return x, y


def primitives(pad):
    return [obj for obj in pad.GetListOfPrimitives()]


def graphs_in(pad):
    return [obj for obj in primitives(pad) if obj.InheritsFrom("TGraph")]


def decode_polygon(graph):
    """Decode the 2N-point band polygon into x, lower edge, upper edge."""
    x, y = graph_xy(graph)
    n = len(x) // 2
    xs = x[:n]
    hi = y[:n]
    lo = list(reversed(y[n:2 * n]))
    if any(abs(a - b) > 1.e-8 for a, b in zip(reversed(x[n:2 * n]), xs)):
        print("[plot_source] warning: polygon x values are not symmetric",
              file=sys.stderr)
    return xs, lo, hi


def read_item(root_file, ccanvas, tag, idx):
    """Return {"x", "nom", "band"} of source component idx (None if missing)."""
    gband = root_file.Get(f"cSource_{tag}_{idx}_band")
    gnom = root_file.Get(f"cSource_{tag}_{idx}_nom")

    # fallback: graphs drawn in pad idx+1 of the canvas (smallest = nominal,
    # largest = band; a graph drawn twice appears twice, which is harmless)
    if (not gband or not gnom) and ccanvas:
        pad = ccanvas.GetPad(idx + 1)
        graphs = sorted(graphs_in(pad), key=lambda g: g.GetN()) if pad else []
        if graphs:
            gnom = gnom or graphs[0]
            if not gband and graphs[-1].GetN() > graphs[0].GetN():
                gband = graphs[-1]

    if not gnom and not gband:
        print(f"[plot_source] {tag}: component {idx} not found", file=sys.stderr)
        return None
    entry = {"x": None, "nom": None, "band": None}
    if gnom:
        entry["x"], entry["nom"] = graph_xy(gnom)
    if gband:
        entry["band"] = decode_polygon(gband)
    return entry


def make_graph(x, y, name):
    graph = ROOT.TGraph(len(x), array("d", x), array("d", y))
    graph.SetName(name)
    return graph


def make_band_graph(band, name, color, alpha):
    x, low, high = band
    xp = list(x) + list(reversed(x))
    yp = list(high) + list(reversed(low))
    graph = make_graph(xp, yp, name)
    graph.SetFillColorAlpha(color, alpha)
    graph.SetLineColor(color)
    graph.SetLineWidth(1)
    return graph


def make_legend_proxy(name, color, alpha, width, style):
    graph = ROOT.TGraph()
    graph.SetName(name)
    graph.SetFillColorAlpha(color, alpha)
    graph.SetLineColor(color)
    graph.SetLineWidth(width)
    graph.SetLineStyle(style)
    return graph


# =============================================================================
# Plot
# =============================================================================


def plot_channel(root_file, output_file, tag, xmax, ymin, ymax, show_legend, style):
    cname = f"cSource_{tag}_final"
    info = CHANNELS[tag]
    ccanvas = root_file.Get(f"cSource_{tag}")

    # ---- list of everything to draw (order = legend order) ----
    items = []
    for label, color, idx in SOURCE_ITEMS:
        if not SHOW_ITEMS.get(label, True):
            continue
        entry = read_item(root_file, ccanvas, tag, idx)
        if entry is None:
            continue
        is_total = (label == "Total source")
        items.append({
            "label": label, "color": color,
            "style": style["total"] if is_total else style["components"],
            "line_color": TOTAL_LINE_COLOR if is_total else None,
            "band": entry["band"],
            "nominal": (entry["x"], entry["nom"]) if entry["x"] else None,
        })
    items = [it for it in items if it["band"] is not None or it["nominal"] is not None]
    if not items:
        print(f"[plot_source] channel {tag}: nothing to draw", file=sys.stderr)
        return None

    # ---- ranges ----
    if xmax is not None:
        xmax_use = xmax
    else:
        xmax_use = max(max(it["band"][0]) if it["band"] is not None
                       else max(it["nominal"][0]) for it in items)
    if ymax is not None:
        ymax_use = ymax
    else:
        top = max((max(it["band"][2]) if it["band"] is not None
                   else max(it["nominal"][1])) for it in items)
        ymax_use = YMAX_FACTOR * top

    # ---- canvas with one pad ----
    canvas = ROOT.TCanvas(cname, f"Source bands {tag}", CANVAS_WIDTH, CANVAS_HEIGHT)
    pad = ROOT.TPad(f"{cname}_p1", "pad1", 0., 0., 1., 1.)
    pad.SetLeftMargin(LEFT_MARGIN)
    pad.SetRightMargin(RIGHT_MARGIN)
    pad.SetTopMargin(TOP_MARGIN)
    pad.SetBottomMargin(BOTTOM_MARGIN)
    pad.Draw()
    pad.cd()
    keep_alive = [pad]

    frame = pad.DrawFrame(0.0, ymin, xmax_use, ymax_use)
    frame.SetTitle("")
    frame.GetXaxis().SetTitle(info["xtitle"])
    frame.GetYaxis().SetTitle(info["ytitle"])
    frame.GetXaxis().SetLabelSize(LABEL_SIZE)
    frame.GetYaxis().SetLabelSize(LABEL_SIZE)
    frame.GetXaxis().SetTitleSize(TITLE_SIZE)
    frame.GetYaxis().SetTitleSize(TITLE_SIZE)
    frame.GetXaxis().SetTitleOffset(X_TITLE_OFFSET)
    frame.GetYaxis().SetTitleOffset(Y_TITLE_OFFSET)
    frame.GetXaxis().SetNdivisions(X_NDIV)
    frame.SetLineWidth(1)
    keep_alive.append(frame)

    # ---- pass 1: bands (total first = background) ----
    for i, it in enumerate(items):
        if it["band"] is None:
            continue
        g = make_band_graph(it["band"], f"band_{tag}_{i}", it["color"],
                            it["style"]["band_alpha"])
        g.Draw("F SAME")
        keep_alive.append(g)

    # ---- pass 2: nominal lines ----
    for i, it in enumerate(items):
        st = it["style"]
        it["has_line"] = bool(st["show_line"] and it["nominal"] is not None)
        if not it["has_line"]:
            continue
        x, y = it["nominal"]
        g = make_graph(x, y, f"nominal_{tag}_{i}")
        lc = it.get("line_color")
        g.SetLineColor(lc if lc is not None else it["color"])
        g.SetLineWidth(st["line_width"])
        g.SetLineStyle(st["line_style"])
        g.SetFillStyle(0)
        g.Draw("L SAME")
        keep_alive.append(g)

    # ---- legend ----
    if show_legend:
        legend = ROOT.TLegend(*LEGEND_POS)
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)
        legend.SetTextSize(LEGEND_TEXT_SIZE)
        legend.SetMargin(LEGEND_MARGIN)
        for i, it in enumerate(items):
            opt = ("l" if it["has_line"] else "") + ("f" if it["band"] is not None else "")
            if not opt:
                continue
            st = it["style"]
            proxy = make_legend_proxy(f"legend_{tag}_{i}", it["color"],
                                      st["band_alpha"], st["line_width"],
                                      st["line_style"])
            if it.get("line_color") is not None:
                proxy.SetLineColor(it["line_color"])
            legend.AddEntry(proxy, it["label"], opt)
            keep_alive.append(proxy)
        legend.Draw()
        keep_alive.append(legend)

    # ---- info text ----
    if INFO_TEXT:
        latex = ROOT.TLatex()
        latex.SetNDC(True)
        latex.SetTextFont(42)
        latex.SetTextSize(INFO_TEXT_SIZE)
        latex.SetTextAlign(13)
        y_line = INFO_TEXT_POS[1]
        for line in INFO_TEXT:
            latex.DrawLatex(INFO_TEXT_POS[0], y_line, line)
            y_line -= INFO_TEXT_SPACING
        keep_alive.append(latex)

    pad.RedrawAxis()

    canvas.cd()
    canvas.Modified()
    canvas.Update()

    output_file.cd()
    canvas.Write(cname, ROOT.TObject.kOverwrite)

    canvas._keep_alive = keep_alive
    print(f"[plot_source] wrote canvas {cname} to ROOT file")
    return canvas


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Read the source bands from the ROOT file of the macro and "
                    "write one canvas per channel to an output ROOT file."
    )
    parser.add_argument("input", nargs="?", default=INPUT_FILE,
                        help=f"ROOT file written by the macro (default: {INPUT_FILE})")
    parser.add_argument("--out", default=OUTPUT_FILE,
                        help=f"output ROOT file (default: {OUTPUT_FILE})")
    parser.add_argument("--channels", nargs="+", default=["SC", "MC"],
                        choices=["SC", "MC"])
    parser.add_argument("--xmax", type=float, default=100)
    parser.add_argument("--ymin", type=float, default=0.)
    parser.add_argument("--ymax", type=float, default=DEFAULT_YMAX)
    parser.add_argument("--no-legend", action="store_true")

    bo = argparse.BooleanOptionalAction
    parser.add_argument("--total-line", action=bo, default=None,
                        help="nominal line of the total source")
    parser.add_argument("--component-lines", action=bo, default=None,
                        help="nominal lines of the 3 components")
    parser.add_argument("--no-show", action="store_true",
                        help="accepted for compatibility; ROOT runs in batch mode")
    args = parser.parse_args()

    style = copy.deepcopy(STYLE)
    if args.total_line is not None:
        style["total"]["show_line"] = args.total_line
    if args.component_lines is not None:
        style["components"]["show_line"] = args.component_lines

    if os.path.abspath(args.out) == os.path.abspath(args.input):
        sys.exit("Output file and input file must be different")

    input_file = ROOT.TFile.Open(args.input, "READ")
    if not input_file or input_file.IsZombie():
        sys.exit(f"Cannot open input file: {args.input}")
    set_style()

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    output_file = ROOT.TFile.Open(args.out, "RECREATE")
    if not output_file or output_file.IsZombie():
        input_file.Close()
        sys.exit(f"Cannot create output file: {args.out}")

    canvases = []
    for tag in args.channels:
        canvas = plot_channel(input_file, output_file, tag, args.xmax,
                              args.ymin, args.ymax, not args.no_legend, style)
        if canvas:
            canvases.append(canvas)

    output_file.Write()
    output_file.Close()
    input_file.Close()
    for canvas in canvases:
        canvas.SaveAs(f"{PDF_DIR}/{canvas.GetName()}{PDF_SUFFIX}.pdf")

    print(f"[plot_source] output saved in {args.out}")


if __name__ == "__main__":
    main()