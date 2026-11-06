#!/usr/bin/env python3
"""
Read the systematic bands written by CF_Fit_pipi_Combined_Syst.C and draw,
for each channel (SC, MC), ONE canvas split in two pads:

  upper pad : - the data: markers without error, statistical errors as lines,
                systematic errors as grey boxes (read from DATA_FILE)
              - the total band (+ nominal fit line)
              - the bands of the 4 components (+ nominal lines)
              - the 2 baseline bands, pol0 and pol1 (+ nominal lines)
  lower pad : n-sigma pull, read from the second pad of cBand_<tag>, as points

Expected input (produced by the macro):
  cBand_<tag>        pad "cBand_<tag>_p1": total band polygon + data histogram
                     pad "cBand_<tag>_p2": n-sigma pull points
  cComponents_<tag>  pad 1 : baseline pad, drawn in this order:
                             band pol0, nominal pol0, band pol1, nominal pol1
                     pads 2..5 : Primary-Primary, Primary-Resonance,
                                 Resonance-Resonance, Flat (band + nominal)
                     pad 6 : summary pad (used only as fallback for the data)

Usage:
  python PlotCfBand.py input.root --out /path/to/output.root
  python PlotCfBand.py input.root --no-baseline-lines --no-component-lines
  python PlotCfBand.py --pmin -3 --pmax 3
"""
import argparse
import copy
import ctypes
import os
import sys
from array import array
from bisect import bisect_right

import ROOT

ROOT.gROOT.SetBatch(True)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

# Default output file (can be overridden with --out)
OUTPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_FinalResultsBin1_50fmTEST.root"
INPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin1ComponentsTEST.root"

# ---- original data: central values, statistical and systematic errors ----
# Same file / tables read by the fit macro. The points are drawn WITHOUT the
# total error: statistical errors as vertical lines, systematic errors as boxes.
DATA_FILE   = "/home/feriorob/data/CoulombStudies/pipiRun1data.root"
DATA_TABLES = {"SC": "Table 1", "MC": "Table 2"}   # table (directory) of each channel
DATA_HIST_VALUE = "Hist1D_y1"       # central values
DATA_HIST_STAT  = "Hist1D_y1_e1"    # bin content = statistical error
DATA_HIST_SYST  = "Hist1D_y1_e2"    # bin content = systematic error
DATA_X_SCALE    = 1000. / 2.        # k* = qinv/2 and GeV -> MeV (as in the fit macro)

SHOW_STAT = True                    # statistical errors (lines)
SHOW_SYST = True                    # systematic errors (boxes)
SYST_COLOR = ROOT.kGray + 1
SYST_ALPHA = 0.5
SYST_BOX_WIDTH_FRAC = 0.6           # full width of a box as a fraction of the bin width
DATA_LABEL = "Data"
SYST_LABEL = "Syst. unc."

# The KEYS ("SC", "MC") must not be changed: they select the canvases in the
# input file. The text shown in the plot is the "title" field.
CHANNELS = {
    "SC": {
        "title": "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{k}^{*} (GeV/#it{c})",
        "ytitle": "C_{2}(k^{*})",
    },
    "MC": {
        "title": "#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{+}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{k}^{*} (GeV/#it{c})",
        "ytitle": "C_{2}(k^{*})",
    },
}

# Components, in the order of pads 2..5 of cComponents_<tag>: (label, colour)
COMPONENTS = [
    ("Primary-Primary",     ROOT.kViolet + 1),
    ("Primary-Resonance",   ROOT.kGreen + 2),
    ("Resonance-Resonance", ROOT.kOrange +7),
]

# Baselines, in the order they are drawn in pad 1: pol0 first, pol1 second
BASELINES = [
    ("Baseline pol0", ROOT.kGray + 2),
    ("Baseline pol1", ROOT.kYellow - 5),
]

# Style of the three groups, independent from each other.
#   show_line : draw the line of the nominal (default) fit of the group
#   line_width, line_style : style of that line
#   band_alpha : transparency of the band fill (0 = invisible, 1 = opaque)
STYLE = {
    "total":      {"show_line": True,  "line_width": 3, "line_style": 1, "band_alpha": 0.65},
    "components": {"show_line": False, "line_width": 2, "line_style": 1, "band_alpha": 0.65},
    "baselines":  {"show_line": False, "line_width": 2, "line_style": 1, "band_alpha": 0.65},
}

# Text block drawn in the upper pad (one string per line, ROOT TLatex syntax).
# #bf{...} = bold, #it{...} = italic. Set INFO_TEXT = [] to disable.
# Positions are NDC of the UPPER pad.
INFO_TEXT = [
    "#bf{ALICE, Phys. Rev. C 89, 024911}",
    "#bf{Pb-Pb #sqrt{#it{s}_{NN}} = 2.76 TeV}",
    "0-5%",
    "0.2 < #it{k}_{T} < 0.3 GeV/#it{c}",
]
INFO_TEXT_POS     = (0.47, 0.90)   # (x, y) NDC of the first line (top-left of the block)
INFO_TEXT_SIZE    = 0.035
INFO_TEXT_SPACING = 0.05

# ---- layout (measures from the reference macro) ----
CANVAS_WIDTH, CANVAS_HEIGHT = 840, 914
PAD_SPLIT   = 0.3        # lower pad = [0, PAD_SPLIT], upper pad = [PAD_SPLIT, 1]
LABEL_SIZE  = 0.045      # axis label size in the UPPER pad
TITLE_SIZE  = 0.05       # axis title size in the UPPER pad
LEFT_MARGIN, RIGHT_MARGIN = 0.13, 0.05   # same in both pads, so the axes line up
UPPER_TOP_MARGIN    = 0.09               # upper pad: bottom margin is 0
LOWER_BOTTOM_MARGIN = 0.36               # lower pad: top margin is 0
Y_TITLE_OFFSET      = 1.2                # y title offset in the UPPER pad
X_TITLE_OFFSET_LOWER = 1.0               # x title offset in the LOWER pad

# ---- pull pad (n-sigma read from cBand_<tag>, second pad) ----
PULL_YMIN, PULL_YMAX = -5., 5.           # can be overridden with --pmin / --pmax
PULL_YTITLE = "n_{#sigma}"
PULL_LINES = [0.]                        # y values of the dashed reference lines
PULL_MARKER_SIZE = 0.8
PULL_COLOR = None                        # None = colour of the total band

# The lower pad is shorter, so text sizes (fractions of the pad height) are
# scaled to keep the same size in pixels as in the upper pad.
PAD_SCALE = (1. - PAD_SPLIT) / PAD_SPLIT

# =============================================================================
# Reading helpers
# =============================================================================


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
    """TGraphs of a pad, in drawing order."""
    return [obj for obj in primitives(pad) if obj.InheritsFrom("TGraph")]


def decode_polygon(graph):
    """Decode the 2N-point band polygon into x, lower edge, upper edge."""
    x, y = graph_xy(graph)
    n = len(x) // 2
    xs = x[:n]
    hi = y[:n]
    lo = list(reversed(y[n:2 * n]))
    if len(x) % 2:
        print("[plot_bands] warning: polygon has an odd number of points",
              file=sys.stderr)
    if any(abs(a - b) > 1.e-8 for a, b in zip(reversed(x[n:2 * n]), xs)):
        print("[plot_bands] warning: polygon x values are not symmetric; "
              "check the source canvas", file=sys.stderr)
    return xs, lo, hi


def find_data_hist(pad):
    """Find the data histogram, excluding the DrawFrame histogram."""
    for obj in primitives(pad):
        if obj.InheritsFrom("TH1") and obj.GetName() != "hframe":
            return obj
    return None


def interpolate(xp, yp, xs):
    """Linear interpolation of (xp, yp) on the points xs (like numpy.interp)."""
    out = []
    for x in xs:
        if x <= xp[0]:
            out.append(yp[0])
        elif x >= xp[-1]:
            out.append(yp[-1])
        else:
            j = bisect_right(xp, x) - 1
            f = (x - xp[j]) / (xp[j + 1] - xp[j])
            out.append(yp[j] + f * (yp[j + 1] - yp[j]))
    return out


def read_baselines(pad, tag):
    """Baseline pad: N-point graphs = nominals, 2N-point graphs = bands.
    Both are taken in drawing order (pol0 first, pol1 second)."""
    out = [None] * len(BASELINES)
    graphs = graphs_in(pad)
    if not graphs:
        print(f"[plot_bands] {tag}: no graph in the baseline pad",
              file=sys.stderr)
        return out

    n_nom = min(g.GetN() for g in graphs)
    nominals = [g for g in graphs if g.GetN() == n_nom]
    bands = [g for g in graphs if g.GetN() > n_nom]

    if len(nominals) != len(BASELINES):
        print(f"[plot_bands] {tag}: found {len(nominals)} baseline nominal "
              f"line(s), expected {len(BASELINES)} (file made with the old "
              f"macro?)", file=sys.stderr)
    if len(bands) < len(nominals):
        print(f"[plot_bands] {tag}: baseline band polygon(s) missing "
              f"(was the fill drawn in the macro?)", file=sys.stderr)

    for i in range(min(len(BASELINES), len(nominals))):
        x, y = graph_xy(nominals[i])
        band = decode_polygon(bands[i]) if i < len(bands) else None
        out[i] = {"x": x, "nom": y, "band": band}
    return out


def read_channel(root_file, tag):
    """Read total band, component and baseline bands/nominals and data."""
    out = {
        "total": None,
        "nominal_total": None,
        "components": [None] * len(COMPONENTS),
        "baselines": [None] * len(BASELINES),
        "data": None,
        "pull": None,
    }

    # ---- total band and data from cBand_<tag> ----
    cband = root_file.Get(f"cBand_{tag}")
    if cband:
        pad1 = cband.GetPrimitive(f"cBand_{tag}_p1")
        if pad1:
            graphs = graphs_in(pad1)
            if graphs:
                polygon = max(graphs, key=lambda graph: graph.GetN())
                out["total"] = decode_polygon(polygon)
            else:
                print(f"[plot_bands] {tag}: no total band polygon in "
                      f"cBand_{tag} (was the fill drawn in the macro?)",
                      file=sys.stderr)
            out["data"] = find_data_hist(pad1)

        # n-sigma pull: second pad. The pull points are the LAST graph drawn
        # (a connecting line, if present, is drawn before them).
        pad2 = cband.GetPrimitive(f"cBand_{tag}_p2")
        pull_graphs = graphs_in(pad2) if pad2 else []
        if pull_graphs:
            out["pull"] = graph_xy(pull_graphs[-1])
        else:
            print(f"[plot_bands] {tag}: no pull graph in cBand_{tag}_p2",
                  file=sys.stderr)
    else:
        print(f"[plot_bands] canvas cBand_{tag} not found", file=sys.stderr)

    # ---- baselines and components from cComponents_<tag> ----
    ccomp = root_file.Get(f"cComponents_{tag}")
    if not ccomp:
        print(f"[plot_bands] canvas cComponents_{tag} not found",
              file=sys.stderr)
        return out

    pad = ccomp.GetPad(1)
    if pad:
        out["baselines"] = read_baselines(pad, tag)

    for ic in range(len(COMPONENTS)):
        pad = ccomp.GetPad(ic + 2)
        if not pad:
            continue
        graphs = graphs_in(pad)
        if not graphs:
            continue

        graphs = sorted(graphs, key=lambda graph: graph.GetN())
        xn, yn = graph_xy(graphs[0])          # smallest graph = nominal line
        entry = {"x": xn, "nom": yn, "band": None}
        if len(graphs) >= 2:
            entry["band"] = decode_polygon(graphs[-1])
        else:
            print(f"[plot_bands] {tag}: no band polygon for "
                  f"{COMPONENTS[ic][0]} (was the fill drawn in the macro?)",
                  file=sys.stderr)
        out["components"][ic] = entry

    if out["data"] is None:
        pad6 = ccomp.GetPad(len(COMPONENTS) + 2)
        if pad6:
            out["data"] = find_data_hist(pad6)

    # Nominal total. Each component is stored as  base*(1 + w_i*(CF_i - 1)),
    # so it goes to the baseline at large k*, and Flat = base. The fit is then
    #   fit = PP + PR + RR - 2*Flat
    # (pads 2..5 = PP, PR, RR, Flat, in this order).
    comps4 = out["components"][:4]
    if len(comps4) == 4 and all(c is not None for c in comps4):
        x0 = comps4[0]["x"]
        ys = [interpolate(c["x"], c["nom"], x0) for c in comps4]
        total = [a + b + c - 2. * d for a, b, c, d in zip(*ys)]
        out["nominal_total"] = (x0, total)

    return out


# =============================================================================
# Drawing helpers
# =============================================================================


def make_graph(x, y, name):
    graph = ROOT.TGraph(len(x), array("d", x), array("d", y))
    graph.SetName(name)
    return graph


def make_band_graph(band, name, color, alpha):
    """Filled ROOT polygon from (x, lower, upper)."""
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


def read_data_points(tag):
    """Original data from DATA_FILE: central values, statistical and systematic
    errors, with k* in MeV/c. Returns dict(x, y, w, stat, syst) or None."""
    table = DATA_TABLES.get(tag)
    if table is None:
        print(f"[plot_bands] {tag}: no table set in DATA_TABLES",
              file=sys.stderr)
        return None
    f = ROOT.TFile.Open(DATA_FILE, "READ")
    if not f or f.IsZombie():
        print(f"[plot_bands] cannot open data file {DATA_FILE}",
              file=sys.stderr)
        return None
    hv = f.Get(f"{table}/{DATA_HIST_VALUE}")
    hst = f.Get(f"{table}/{DATA_HIST_STAT}")
    hsy = f.Get(f"{table}/{DATA_HIST_SYST}")
    if not hv or not hst or not hsy:
        print(f"[plot_bands] {tag}: histograms {DATA_HIST_VALUE}, "
              f"{DATA_HIST_STAT}, {DATA_HIST_SYST} not all found in "
              f"'{table}'", file=sys.stderr)
        f.Close()
        return None
    pts = {"x": [], "y": [], "w": [], "stat": [], "syst": []}
    for ib in range(1, hv.GetNbinsX() + 1):
        stat = hst.GetBinContent(ib)
        syst = hsy.GetBinContent(ib)
        if stat <= 0. and syst <= 0.:        # empty bin
            continue
        pts["x"].append(hv.GetBinCenter(ib) * DATA_X_SCALE)
        pts["y"].append(hv.GetBinContent(ib))
        pts["w"].append(hv.GetBinWidth(ib) * DATA_X_SCALE)
        pts["stat"].append(stat)
        pts["syst"].append(syst)
    f.Close()
    return pts


def points_from_hist(hist):
    """Fallback: data histogram of cBand_<tag> (total error, no systematics)."""
    pts = {"x": [], "y": [], "w": [], "stat": [], "syst": None}
    for ib in range(1, hist.GetNbinsX() + 1):
        err = hist.GetBinError(ib)
        if err <= 0.:
            continue
        pts["x"].append(hist.GetBinCenter(ib))
        pts["y"].append(hist.GetBinContent(ib))
        pts["w"].append(hist.GetBinWidth(ib))
        pts["stat"].append(err)
    return pts


def select_points(pts, xmax):
    """Keep only the points with x <= xmax."""
    if pts is None:
        return None
    keep = [i for i, x in enumerate(pts["x"]) if x <= xmax]
    return {k: ([v[i] for i in keep] if v is not None else None)
            for k, v in pts.items()}


def draw_data_points(pts, name, keep_alive):
    """Draw the data in the current pad: grey boxes = systematic errors,
    markers (no own error) with vertical lines = statistical errors.
    Returns (graph of the points, graph of the boxes or None)."""
    n = len(pts["x"])
    xs = array("d", pts["x"])
    ys = array("d", pts["y"])

    gsyst = None
    if SHOW_SYST and pts["syst"] is not None:
        hw = array("d", [0.5 * SYST_BOX_WIDTH_FRAC * w for w in pts["w"]])
        es = array("d", pts["syst"])
        gsyst = ROOT.TGraphAsymmErrors(n, xs, ys, hw, hw, es, es)
        gsyst.SetName(f"{name}_syst")
        gsyst.SetFillColorAlpha(SYST_COLOR, SYST_ALPHA)
        gsyst.SetLineColor(SYST_COLOR)
        gsyst.Draw("2 SAME")
        keep_alive.append(gsyst)

    ey = array("d", pts["stat"] if SHOW_STAT else [0.] * n)
    ex = array("d", [0.5 * SYST_BOX_WIDTH_FRAC * w for w in pts["w"]])
    gdata = ROOT.TGraphErrors(n, xs, ys, ex, ey)
    gdata.SetName(f"{name}_data")
    gdata.SetMarkerStyle(20)
    gdata.SetMarkerSize(0.9)
    gdata.SetMarkerColor(ROOT.kBlack)
    gdata.SetLineColor(ROOT.kBlack)
    gdata.SetLineWidth(1)
    gdata.Draw("PZ SAME")
    keep_alive.append(gdata)
    return gdata, gsyst


def plot_channel(root_file, output_file, tag, ymin, ymax, xmax, show_legend,
                 style, pmin, pmax):
    info = CHANNELS[tag]
    data = read_channel(root_file, tag)

    # original data with separate stat / syst errors (fallback: cBand histogram)
    pts = read_data_points(tag)
    if pts is None or not pts["x"]:
        if data["data"] is not None:
            print(f"[plot_bands] {tag}: using the data histogram of "
                  f"cBand_{tag} (total error, no systematic boxes)",
                  file=sys.stderr)
            pts = points_from_hist(data["data"])
        else:
            pts = None

    # ---- list of everything to draw (order = legend order) ----
    items = [{
        "label": "Total fit", "color": info["color"], "style": style["total"],
        "band": data["total"], "nominal": data["nominal_total"],
    }]
    for (label, color), comp in zip(COMPONENTS, data["components"]):
        if comp is None:
            continue
        items.append({
            "label": label, "color": color, "style": style["components"],
            "band": comp["band"], "nominal": (comp["x"], comp["nom"]),
        })
    for (label, color), base in zip(BASELINES, data["baselines"]):
        if base is None:
            continue
        items.append({
            "label": label, "color": color, "style": style["baselines"],
            "band": base["band"], "nominal": (base["x"], base["nom"]),
        })
    items = [it for it in items if it["band"] is not None
             or it["nominal"] is not None]

    if not items:
        print(f"[plot_bands] channel {tag}: nothing to draw", file=sys.stderr)
        return None

    # ---- canvas with two pads ----
    canvas = ROOT.TCanvas(f"cBands_{tag}", f"Systematic bands {tag}",
                          CANVAS_WIDTH, CANVAS_HEIGHT)
    pad1 = ROOT.TPad(f"cBands_{tag}_p1", "pad1", 0., PAD_SPLIT, 1., 1.)
    pad2 = ROOT.TPad(f"cBands_{tag}_p2", "pad2", 0., 0., 1., PAD_SPLIT)
    pad1.SetBottomMargin(0.)
    pad1.SetTopMargin(UPPER_TOP_MARGIN)
    pad2.SetTopMargin(0.)
    pad2.SetBottomMargin(LOWER_BOTTOM_MARGIN)
    for p in (pad1, pad2):
        p.SetLeftMargin(LEFT_MARGIN)
        p.SetRightMargin(RIGHT_MARGIN)
    pad1.Draw()
    pad2.Draw()

    # ---- x range ----
    if xmax is not None:
        xmax_use = xmax
    elif data["data"] is not None:
        xmax_use = data["data"].GetXaxis().GetXmax()
    elif data["total"] is not None:
        xmax_use = max(data["total"][0])
    else:
        xmax_use = max(items[0]["nominal"][0])

    pts = select_points(pts, xmax_use)

    # Keep Python references alive until the canvas has been written.
    keep_alive = [pad1, pad2]

    # =========================================================================
    # Upper pad
    # =========================================================================
    pad1.cd()
    frame = pad1.DrawFrame(0.0, ymin, xmax_use, ymax)
    frame.SetTitle("")
    frame.GetXaxis().SetLabelSize(0.)         # the x axis is shown in the lower pad
    frame.GetXaxis().SetTitleSize(0.)
    frame.GetYaxis().SetTitle(info["ytitle"])
    frame.GetYaxis().SetLabelSize(LABEL_SIZE)
    frame.GetYaxis().SetTitleSize(TITLE_SIZE)
    frame.GetYaxis().SetTitleOffset(Y_TITLE_OFFSET)
    keep_alive.append(frame)

    # ---- pass 1: all the bands (below the lines) ----
    for i, it in enumerate(items):
        if it["band"] is None:
            continue
        g = make_band_graph(it["band"], f"band_{tag}_{i}", it["color"],
                            it["style"]["band_alpha"])
        g.Draw("F SAME")
        keep_alive.append(g)

    # ---- pass 2: nominal lines, only for the groups where they are enabled ----
    for i, it in enumerate(items):
        st = it["style"]
        it["has_line"] = bool(st["show_line"] and it["nominal"] is not None)
        if not it["has_line"]:
            continue
        x, y = it["nominal"]
        g = make_graph(x, y, f"nominal_{tag}_{i}")
        g.SetLineColor(it["color"])
        g.SetLineWidth(st["line_width"])
        g.SetLineStyle(st["line_style"])
        g.SetFillStyle(0)
        g.Draw("L SAME")
        keep_alive.append(g)

    # ---- data on top: systematic boxes, then markers + statistical lines ----
    gdata = gsyst = None
    if pts is not None and pts["x"]:
        gdata, gsyst = draw_data_points(pts, f"data_{tag}", keep_alive)

    # ---- title ----
    title = ROOT.TLatex()
    title.SetNDC(True)
    title.SetTextSize(0.035)
    title.SetTextAlign(22)
    title.DrawLatex(0.55, 0.96, info["title"])
    keep_alive.append(title)

    # ---- legend ----
    if show_legend:
        legend = ROOT.TLegend(0.47, 0.4, 0.8, 0.7)
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)
        legend.SetTextSize(0.035)
        for i, it in enumerate(items):
            opt = ("l" if it["has_line"] else "") + \
                  ("f" if it["band"] is not None else "")
            if not opt:
                continue
            st = it["style"]
            proxy = make_legend_proxy(f"legend_{tag}_{i}", it["color"],
                                      st["band_alpha"], st["line_width"],
                                      st["line_style"])
            legend.AddEntry(proxy, it["label"], opt)
            keep_alive.append(proxy)
        if gdata is not None and gsyst is not None:
            proxy = ROOT.TGraphErrors(1)
            proxy.SetPoint(0, 0., 0.)
            proxy.SetPointError(0, 0., 0.)
            proxy.SetFillColorAlpha(gsyst.GetFillColor(), 0.35)
            proxy.SetLineColor(gdata.GetLineColor())
            proxy.SetMarkerStyle(gdata.GetMarkerStyle())
            proxy.SetMarkerColor(gdata.GetMarkerColor())
            proxy.SetMarkerSize(gdata.GetMarkerSize())
            legend.AddEntry(proxy, DATA_LABEL, "pf")
            keep_alive.append(proxy)
        elif gdata is not None:
            legend.AddEntry(gdata, DATA_LABEL, "pe" if SHOW_STAT else "p")
        legend.Draw()
        keep_alive.append(legend)

    # ---- info text (independent from the legend) ----
    if INFO_TEXT:
        info_latex = ROOT.TLatex()
        info_latex.SetNDC(True)
        info_latex.SetTextFont(42)
        info_latex.SetTextSize(INFO_TEXT_SIZE)
        info_latex.SetTextAlign(13)          # left, top
        y_line = INFO_TEXT_POS[1]
        for line in INFO_TEXT:
            info_latex.DrawLatex(INFO_TEXT_POS[0], y_line, line)
            y_line -= INFO_TEXT_SPACING
        keep_alive.append(info_latex)

    pad1.RedrawAxis()

    # =========================================================================
    # Lower pad: n-sigma pull (points)
    # =========================================================================
    pad2.cd()
    pframe = pad2.DrawFrame(0.0, pmin, xmax_use, pmax)
    pframe.SetTitle("")
    pframe.GetXaxis().SetTitle(info["xtitle"])
    pframe.GetYaxis().SetTitle(PULL_YTITLE)
    pframe.GetXaxis().SetLabelSize(LABEL_SIZE * PAD_SCALE)
    pframe.GetYaxis().SetLabelSize(LABEL_SIZE * PAD_SCALE)
    pframe.GetXaxis().SetTitleSize(TITLE_SIZE * PAD_SCALE)
    pframe.GetYaxis().SetTitleSize(TITLE_SIZE * PAD_SCALE)
    pframe.GetXaxis().SetTitleOffset(X_TITLE_OFFSET_LOWER)
    pframe.GetYaxis().SetTitleOffset(Y_TITLE_OFFSET / PAD_SCALE)
    pframe.GetYaxis().SetNdivisions(504)
    keep_alive.append(pframe)

    for yline in PULL_LINES:
        ln = ROOT.TLine(0., yline, xmax_use, yline)
        ln.SetLineColor(ROOT.kGray + 1)
        ln.SetLineStyle(2)
        ln.SetLineWidth(1)
        ln.Draw("SAME")
        keep_alive.append(ln)

    if data["pull"] is not None and data["pull"][0]:
        xp, yp = data["pull"]
        gpull = make_graph(xp, yp, f"pull_{tag}")
        gpull.SetMarkerStyle(20)
        gpull.SetMarkerSize(PULL_MARKER_SIZE)
        gpull.SetMarkerColor(PULL_COLOR if PULL_COLOR is not None
                             else info["color"])
        gpull.Draw("P SAME")             # points only, no line
        keep_alive.append(gpull)

    pad2.RedrawAxis()

    canvas.cd()
    canvas.Modified()
    canvas.Update()

    output_file.cd()
    canvas.Write(f"cBands_{tag}", ROOT.TObject.kOverwrite)

    canvas._keep_alive = keep_alive
    print(f"[plot_bands] wrote canvas cBands_{tag} to ROOT file")
    return canvas


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Read systematic bands from an input ROOT file and "
                    "write one PyROOT canvas per channel to an output ROOT file."
    )
    parser.add_argument(
        "input", nargs="?", default=INPUT_FILE,
        help=f"ROOT file written by the macro (default: {INPUT_FILE})"
    )
    parser.add_argument(
        "--out", default=OUTPUT_FILE,
        help=f"output ROOT file path (default: {OUTPUT_FILE}); "
             "missing directories are created"
    )
    parser.add_argument(
        "--channels", nargs="+", default=["SC", "MC"], choices=["SC", "MC"]
    )
    parser.add_argument("--ymin", type=float, default=0.8)
    parser.add_argument("--ymax", type=float, default=1.4)
    parser.add_argument("--xmax", type=float, default=None)
    parser.add_argument("--pmin", type=float, default=PULL_YMIN,
                        help="lower y limit of the pull pad")
    parser.add_argument("--pmax", type=float, default=PULL_YMAX,
                        help="upper y limit of the pull pad")
    parser.add_argument("--no-legend", action="store_true")

    # Nominal-line switches; if not given, the value in STYLE is used.
    bo = argparse.BooleanOptionalAction
    parser.add_argument("--total-line", action=bo, default=None,
                        help="nominal line of the total fit")
    parser.add_argument("--component-lines", action=bo, default=None,
                        help="nominal lines of the components")
    parser.add_argument("--baseline-lines", action=bo, default=None,
                        help="nominal lines of the baselines")
    parser.add_argument(
        "--no-show", action="store_true",
        help="accepted for compatibility; ROOT runs in batch mode"
    )
    args = parser.parse_args()

    style = copy.deepcopy(STYLE)
    if args.total_line is not None:
        style["total"]["show_line"] = args.total_line
    if args.component_lines is not None:
        style["components"]["show_line"] = args.component_lines
    if args.baseline_lines is not None:
        style["baselines"]["show_line"] = args.baseline_lines

    if os.path.abspath(args.out) == os.path.abspath(args.input):
        sys.exit("Output file and input file must be different")

    input_file = ROOT.TFile.Open(args.input, "READ")
    if not input_file or input_file.IsZombie():
        sys.exit(f"Cannot open input file: {args.input}")

    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    output_file = ROOT.TFile.Open(args.out, "RECREATE")
    if not output_file or output_file.IsZombie():
        input_file.Close()
        sys.exit(f"Cannot create output file: {args.out}")

    canvases = []
    for tag in args.channels:
        canvas = plot_channel(
            input_file, output_file, tag, args.ymin, args.ymax, args.xmax,
            not args.no_legend, style, args.pmin, args.pmax
        )
        if canvas:
            canvases.append(canvas)

    output_file.Write()
    output_file.Close()
    input_file.Close()

    print(f"[plot_bands] output saved in {args.out}")


if __name__ == "__main__":
    main()