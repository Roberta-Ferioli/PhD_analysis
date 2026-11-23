#!/usr/bin/env python3
"""
Read the systematic bands written by CF_Fit_pipi_Combined_Syst.C and draw,
for each channel (SC, MC), canvases split in two pads:

  upper pad : - the data: markers without error, statistical errors as lines,
                systematic errors as grey boxes (read from DATA_FILE)
              - the total band (+ nominal fit line)
              - the bands of the components (+ nominal lines)
              - the baseline bands (+ nominal lines)
  lower pad : either
              - "pull"  : n-sigma pull, read from the second pad of
                          cBand_<tag>, as points            -> cBands_<tag>
              - "ratio" : data / model. Band = data / (edges of the total
                          band), central line = data / nominal fit
                                                              -> cBandsRatio_<tag>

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
  python PlotCfBand.py input.root --lower ratio --rmin 0.95 --rmax 1.05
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
OUTPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/Bin1_2body_FinalResultsStrongInt.root"
INPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin1Components_strongInt.root"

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
DATA_LABEL = ""
SYST_LABEL = "Syst. unc."

# The KEYS ("SC", "MC") must not be changed: they select the canvases in the
# input file. The text shown in the plot is the "title" field.
CHANNELS = {
    "SC": {
        "title": "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{k}* (MeV/#it{c})",
        "ytitle": "C_{2}(#it{k}*)",
    },
    "MC": {
        "title": "#pi^{+}#pi^{-}",
        "color": ROOT.kAzure + 1,
        "xtitle": "#it{k}* (MeV/#it{c})",
        "ytitle": "C_{2}(#it{k}*)",
    },
}

# Components, in the order of pads 2..5 of cComponents_<tag>: (label, colour)
COMPONENTS = [
    ("Primary-Primary",     ROOT.kViolet + 1),
    ("Primary-Resonance",   ROOT.kGreen + 1),
    ("Resonance-Resonance", ROOT.kOrange),
]

# Pads 2..5 of cComponents_<tag> are ALWAYS read (PP, PR, RR, Flat): the Flat
# one is needed to rebuild the nominal total fit (PP + PR + RR - 2*Flat), even
# if it is not listed in COMPONENTS (i.e. not drawn).
N_COMPONENT_PADS = 4
COMPONENT_PAD_NAMES = ["Primary-Primary", "Primary-Resonance",
                       "Resonance-Resonance", "Flat"]

# Which items to draw. Set False to hide one (band, line and legend entry).
# Do NOT delete/comment lines in COMPONENTS: labels are matched to the pads by
# position. Use these switches instead.
SHOW_ITEMS = {
    "Total Model":           True,
    "Primary-Primary":     False,
    "Primary-Resonance":   False,
    "Resonance-Resonance": False,
    "Baseline pol0":       False,
}

# Colour of the central (default/nominal) lines. None = colour of the channel
# (same as the band). Examples: ROOT.kBlack, ROOT.kBlue + 2, ROOT.kRed.
TOTAL_LINE_COLOR = ROOT.kAzure +2    # nominal fit line in the UPPER pad
RATIO_LINE_COLOR = ROOT.kAzure +2     # central line (data/default) in the RATIO pad

# Nominal fit: TF1 stored in the input file (top level or inside a canvas).
# Name = NOMINAL_FIT_NAME.format(tag=tag). Used for the total line and ratio.
NOMINAL_FIT_NAME = "fit_{tag}_nominal"
NOMINAL_FIT_NPOINTS = 500          # points used to draw the TF1 as a line

# Baselines, in the order they are drawn in pad 1: pol0 first, pol1 second
BASELINES = [
    ("Baseline pol0", ROOT.kGray + 2),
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
    "0-5% centrality",
    "0.2 < #it{k}_{T} < 0.3 GeV/#it{c}",
]
INFO_TEXT_POS     = (0.5, 0.90)   # (x, y) NDC of the first line (top-left of the block)
INFO_TEXT_SIZE    = 0.06
INFO_TEXT_SPACING = 0.08

# ---- layout (measures from the reference macro) ----
CANVAS_WIDTH, CANVAS_HEIGHT = 840, 640
PAD_SPLIT   = 0.3        # lower pad = [0, PAD_SPLIT], upper pad = [PAD_SPLIT, 1]
LABEL_SIZE  = 0.045/0.7     # axis label size in the UPPER pad
TITLE_SIZE  = 0.05/0.7       # axis title size in the UPPER pad
LEFT_MARGIN, RIGHT_MARGIN = 0.13, 0.03
UPPER_TOP_MARGIN    = 0.05
LOWER_BOTTOM_MARGIN = 0.4              # lower pad: top margin is 0
Y_TITLE_OFFSET      = 0.8              # y title offset in the UPPER pad
X_TITLE_OFFSET_LOWER = 1.0               # x title offset in the LOWER pad
X_NDIV = 515
LOWER_LABEL_SIZE     = 0.045/0.3
LOWER_TITLE_SIZE     = 0.05/0.3
LOWER_X_TITLE_OFFSET = 1.0
LOWER_Y_TITLE_OFFSET = 0.4
LOWER_X_TICK = 0.06
LOWER_Y_TICK = 0.025
LOWER_Y_NDIV = 503

# ---- pull pad (n-sigma read from cBand_<tag>, second pad) ----
PULL_YMIN, PULL_YMAX = -5., 5.           # can be overridden with --pmin / --pmax
PULL_YTITLE = "n_{#sigma}"
PULL_LINES = [0.]                        # y values of the dashed reference lines
PULL_MARKER_SIZE = 0.8
PULL_COLOR = None                        # None = colour of the total band

# ---- ratio pad (data / model) ----
RATIO_YMIN, RATIO_YMAX = 0.97, 1.015       # can be overridden with --rmin / --rmax
RATIO_YTITLE = "Data / Model"
RATIO_LINES = [1.]                       # y values of the dashed reference lines
RATIO_LINE_WIDTH = 2                    # width of the central line (data/default)


LOWER_LABEL_SIZE   = 0.045/0.3
LOWER_TITLE_SIZE   = 0.05/0.3
LOWER_X_TITLE_OFFSET = 1.0
LOWER_Y_TITLE_OFFSET = 0.4
LOWER_X_TICK = 0.06
LOWER_Y_TICK = 0.025
LOWER_Y_NDIV = 503
LOWER_BOTTOM_MARGIN = 0.4

# The lower pad is shorter, so text sizes (fractions of the pad height) are
# scaled to keep the same size in pixels as in the upper pad.
PAD_SCALE = (1. - PAD_SPLIT) / PAD_SPLIT

# =============================================================================
# Reading helpers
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
    # i valori finali dei margini sovrascrivono quelli precedenti (0.15)
    st.SetPadBottomMargin(0.08)
    st.SetPadLeftMargin(0.11)
    st.SetPadRightMargin(0.03)
    st.SetPadTopMargin(0.03)
    st.SetEndErrorSize(0)      # come nella macro: barre d'errore senza cappelli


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


def _search_function(pad, name):
    """Recursively look for a TF1 called `name` in the primitives of a pad."""
    for obj in primitives(pad):
        if obj.InheritsFrom("TF1") and obj.GetName() == name:
            return obj
        if obj.InheritsFrom("TPad"):
            found = _search_function(obj, name)
            if found is not None:
                return found
    return None


def find_nominal_function(root_file, tag):
    """Find the nominal fit TF1 (fit_<tag>_nominal): first as a top-level
    object of the file, then inside the canvases of the file."""
    name = NOMINAL_FIT_NAME.format(tag=tag)
    obj = root_file.Get(name)
    if obj and obj.InheritsFrom("TF1"):
        return obj
    for key in root_file.GetListOfKeys():
        if key.GetClassName() != "TCanvas":
            continue
        canvas = key.ReadObj()
        if not canvas:
            continue
        found = _search_function(canvas, name)
        if found is not None:
            return found
    print(f"[plot_bands] {tag}: TF1 '{name}' not found in the input file",
          file=sys.stderr)
    return None


def function_xy(func, npoints=NOMINAL_FIT_NPOINTS):
    """Sample a TF1 on a regular grid over its own range."""
    xmin, xmax = func.GetXmin(), func.GetXmax()
    xs = [xmin + (xmax - xmin) * i / (npoints - 1) for i in range(npoints)]
    return xs, [func.Eval(x) for x in xs]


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
        "components": [None] * N_COMPONENT_PADS,
        "baselines": [None] * len(BASELINES),
        "data": None,
        "pull": None,
        "nominal_func": None,
    }

    # ---- nominal fit: TF1 stored in the input file ----
    func = find_nominal_function(root_file, tag)
    if func is not None:
        out["nominal_func"] = func
        out["nominal_total"] = function_xy(func)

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

    for ic in range(N_COMPONENT_PADS):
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
                  f"{COMPONENT_PAD_NAMES[ic]} (was the fill drawn in the macro?)",
                  file=sys.stderr)
        out["components"][ic] = entry

    if out["data"] is None:
        pad6 = ccomp.GetPad(N_COMPONENT_PADS + 2)
        if pad6:
            out["data"] = find_data_hist(pad6)

    # Nominal total. Each component is stored as  base*(1 + w_i*(CF_i - 1)),
    # so it goes to the baseline at large k*, and Flat = base. The fit is then
    #   fit = PP + PR + RR - 2*Flat
    # (pads 2..5 = PP, PR, RR, Flat, in this order).
    comps4 = out["components"][:4]
    if (out["nominal_total"] is None and len(comps4) == 4
            and all(c is not None for c in comps4)):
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


def compute_ratio_band(pts, total, nominal, func=None):
    """Ratio data/model on the data points.
    Returns (x, low, high, central) or None.
    central = data / nominal fit; band = data / (upper, lower edge of model),
    sorted so that low <= high."""
    if pts is None or not pts["x"] or total is None or nominal is None:
        return None
    xb, lo, hi = total
    xn, yn = nominal
    x = pts["x"]
    lo_i = interpolate(xb, lo, x)
    hi_i = interpolate(xb, hi, x)
    if func is not None:
        nom_i = [func.Eval(xi) for xi in x]      # exact value of the TF1
    else:
        nom_i = interpolate(xn, yn, x)

    xs, rlow, rhigh, rcen = [], [], [], []
    for xi, d, l, h, n in zip(x, pts["y"], lo_i, hi_i, nom_i):
        if l <= 0. or h <= 0. or n <= 0.:
            continue
        a, b = d / h, d / l
        xs.append(xi)
        rlow.append(min(a, b))
        rhigh.append(max(a, b))
        rcen.append(d / n)
    if not xs:
        return None
    return xs, rlow, rhigh, rcen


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
    gdata.SetMarkerSize(2)
    gdata.SetMarkerColor(ROOT.kBlack)
    gdata.SetLineColor(ROOT.kBlack)
    gdata.SetLineWidth(1)
    gdata.Draw("PZ SAME")
    keep_alive.append(gdata)
    return gdata, gsyst


def plot_channel(root_file, output_file, tag, ymin, ymax, xmax, show_legend,
                 style, pmin, pmax, lower="pull", rmin=RATIO_YMIN,
                 rmax=RATIO_YMAX):
    cname = f"cBands_{tag}" if lower == "pull" else f"cBandsRatio_{tag}"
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
        "line_color": TOTAL_LINE_COLOR,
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
    items = [it for it in items
             if SHOW_ITEMS.get(it["label"], True)
             and (it["band"] is not None or it["nominal"] is not None)]

    if not items:
        print(f"[plot_bands] channel {tag}: nothing to draw", file=sys.stderr)
        return None

    # ---- canvas with two pads ----
    canvas = ROOT.TCanvas(cname, f"Systematic bands {tag} ({lower})",
                          CANVAS_WIDTH, CANVAS_HEIGHT)
    pad1 = ROOT.TPad(f"{cname}_p1", "pad1", 0., PAD_SPLIT, 1., 1.)
    pad2 = ROOT.TPad(f"{cname}_p2", "pad2", 0., 0., 1., PAD_SPLIT)
    pad1.SetBottomMargin(0.)
    pad1.SetTopMargin(UPPER_TOP_MARGIN)
    pad2.SetTopMargin(0.06)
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
    frame.GetXaxis().SetNdivisions(505)
    frame.GetYaxis().SetTickSize(0.015)
    frame.GetYaxis().SetTitle(info["ytitle"])
    frame.GetYaxis().SetLabelSize(LABEL_SIZE)
    frame.GetYaxis().SetTitleSize(TITLE_SIZE)
    frame.GetYaxis().SetTitleOffset(Y_TITLE_OFFSET)
    frame.SetLineWidth(1)
    keep_alive.append(frame)
    
    # ---- horizontal reference line at y = 1 ----
    line_y1 = ROOT.TLine(0., 1., xmax_use, 1.)
    line_y1.SetLineColor(ROOT.kGray+1)
    line_y1.SetLineStyle(2)  # dashed
    line_y1.SetLineWidth(2)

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
        lc = it.get("line_color")
        g.SetLineColor(lc if lc is not None else it["color"])
        g.SetLineWidth(st["line_width"])
        g.SetLineStyle(st["line_style"])
        g.SetFillStyle(0)
        g.Draw("L SAME")
        keep_alive.append(g)
        

    # ---- data on top: systematic boxes, then markers + statistical lines ----
    line_y1.Draw("SAME")
    keep_alive.append(line_y1)
    gdata = gsyst = None
    if pts is not None and pts["x"]:
        gdata, gsyst = draw_data_points(pts, f"data_{tag}", keep_alive)

    # ---- title ----
    #title = ROOT.TLatex()
    #title.SetNDC(True)
    #title.SetTextSize(0.035)
    #title.SetTextAlign(22)
    #title.DrawLatex(0.57, 0.96, info["title"])
    #keep_alive.append(title)

    # ---- legend ----
    if show_legend:
        legend = ROOT.TLegend(0.485, 0.38, 0.92, 0.58)
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)
        legend.SetTextSize(0.06)
        legend.SetMargin(0.25)
        for i, it in enumerate(items):
            opt = ("l" if it["has_line"] else "") + \
                  ("f" if it["band"] is not None else "")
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
            
        data_label = "#pi^{+}#pi^{+} #oplus #pi^{-}#pi^{-}" if tag == "SC" else "#pi^{+}#pi^{-}"
        if gdata is not None and gsyst is not None:
            proxy = ROOT.TGraphErrors(1)
            proxy.SetPoint(0, 0., 0.)
            proxy.SetPointError(0, 0., 0.)
            proxy.SetFillColorAlpha(SYST_COLOR, SYST_ALPHA)
            proxy.SetLineColor(SYST_COLOR)
            proxy.SetMarkerStyle(gdata.GetMarkerStyle())
            proxy.SetMarkerColor(gdata.GetMarkerColor())
            proxy.SetMarkerSize(gdata.GetMarkerSize())
            legend.AddEntry(proxy, data_label, "pf")
            keep_alive.append(proxy)
        elif gdata is not None:
            legend.AddEntry(gdata, data_label, "pe" if SHOW_STAT else "p")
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
    # Lower pad: n-sigma pull (points) or data/model ratio (band + line)
    # =========================================================================
    pad2.cd()
    pad2.SetTopMargin(0.)
    pad2.SetBottomMargin(0.4)
    if lower == "pull":
        ylo, yhi, ytit, hlines = pmin, pmax, PULL_YTITLE, PULL_LINES
    else:
        ylo, yhi, ytit, hlines = rmin, rmax, RATIO_YTITLE, RATIO_LINES

    pad2.cd()
    pad2.SetTopMargin(0.)
    pad2.SetBottomMargin(LOWER_BOTTOM_MARGIN)
    
    pframe = pad2.DrawFrame(0.0, ylo, xmax_use, yhi)
    pframe.SetTitle("")
    pframe.GetXaxis().SetTitle(info["xtitle"])
    pframe.GetYaxis().SetTitle(ytit)
    pframe.GetXaxis().SetLabelSize(LOWER_LABEL_SIZE)
    pframe.GetYaxis().SetLabelSize(LOWER_LABEL_SIZE)
    pframe.GetXaxis().SetTitleSize(LOWER_TITLE_SIZE)
    pframe.GetYaxis().SetTitleSize(LOWER_TITLE_SIZE)
    pframe.GetXaxis().SetTitleOffset(LOWER_X_TITLE_OFFSET)
    pframe.GetYaxis().SetTitleOffset(LOWER_Y_TITLE_OFFSET)
    pframe.GetXaxis().SetTickSize(LOWER_X_TICK)
    pframe.GetYaxis().SetTickSize(LOWER_Y_TICK)
    pframe.GetXaxis().SetNdivisions(X_NDIV)
    pframe.GetYaxis().SetNdivisions(LOWER_Y_NDIV if lower == "pull" else 505)
    keep_alive.append(pframe)

    for yline in hlines:
        ln = ROOT.TLine(0., yline, xmax_use, yline)
        ln.SetLineColor(ROOT.kGray + 1)
        ln.SetLineStyle(2)
        ln.SetLineWidth(1)
        ln.Draw("SAME")
        keep_alive.append(ln)

    if lower == "pull":
        if data["pull"] is not None and data["pull"][0]:
            xp, yp = data["pull"]
            gpull = make_graph(xp, yp, f"pull_{tag}")
            gpull.SetMarkerStyle(20)
            gpull.SetMarkerSize(PULL_MARKER_SIZE)
            gpull.SetMarkerColor(PULL_COLOR if PULL_COLOR is not None
                                 else info["color"])
            gpull.Draw("P SAME")             # points only, no line
            keep_alive.append(gpull)
    else:
        nominal_for_ratio = data["nominal_total"]
        if nominal_for_ratio is None and data["total"] is not None:
            print(f"[plot_bands] {tag}: nominal total not available, "
                  f"using the middle of the total band as default",
                  file=sys.stderr)
            xb, lob, hib = data["total"]
            nominal_for_ratio = (xb, [0.5 * (a + b)
                                      for a, b in zip(lob, hib)])
        rb = compute_ratio_band(pts, data["total"], nominal_for_ratio,
                                func=data["nominal_func"])
        if rb is None:
            print(f"[plot_bands] {tag}: cannot build the ratio band "
                  f"(missing data, total band or nominal)", file=sys.stderr)
        else:
            xr, rlow, rhigh, rcen = rb
            gband = make_band_graph((xr, rlow, rhigh), f"ratioband_{tag}",
                                    info["color"],
                                    style["total"]["band_alpha"])
            gband.Draw("F SAME")
            keep_alive.append(gband)
            gcen = make_graph(xr, rcen, f"ratiocentral_{tag}")
            gcen.SetLineColor(RATIO_LINE_COLOR if RATIO_LINE_COLOR is not None
                              else info["color"])
            gcen.SetLineWidth(RATIO_LINE_WIDTH)
            gcen.SetFillStyle(0)
            gcen.Draw("L SAME")
            keep_alive.append(gcen)

    pad2.RedrawAxis()

    canvas.cd()
    canvas.Modified()
    canvas.Update()

    output_file.cd()
    canvas.Write(cname, ROOT.TObject.kOverwrite)

    canvas._keep_alive = keep_alive
    print(f"[plot_bands] wrote canvas {cname} to ROOT file")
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
    parser.add_argument("--ymin", type=float, default=0.952)
    parser.add_argument("--ymax", type=float, default=1.3)
    parser.add_argument("--xmax", type=float, default=None)
    parser.add_argument("--pmin", type=float, default=PULL_YMIN,
                        help="lower y limit of the pull pad")
    parser.add_argument("--pmax", type=float, default=PULL_YMAX,
                        help="upper y limit of the pull pad")
    parser.add_argument("--lower", nargs="+", default=["pull", "ratio"],
                        choices=["pull", "ratio"],
                        help="content of the lower pad (one canvas each)")
    parser.add_argument("--rmin", type=float, default=RATIO_YMIN,
                        help="lower y limit of the ratio pad")
    parser.add_argument("--rmax", type=float, default=RATIO_YMAX,
                        help="upper y limit of the ratio pad")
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
    set_style()

    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    output_file = ROOT.TFile.Open(args.out, "RECREATE")
    if not output_file or output_file.IsZombie():
        input_file.Close()
        sys.exit(f"Cannot create output file: {args.out}")

    canvases = []
    for tag in args.channels:
        for lower in args.lower:
            canvas = plot_channel(
                input_file, output_file, tag, args.ymin, args.ymax, args.xmax,
                not args.no_legend, style, args.pmin, args.pmax,
                lower=lower, rmin=args.rmin, rmax=args.rmax
            )
            if canvas:
                canvases.append(canvas)

    output_file.Write()
    output_file.Close()
    input_file.Close()
    for canvas in canvases:
        canvas.SaveAs(f"/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalPdfFigures/{canvas.GetName()}_bin1.pdf")

    print(f"[plot_bands] output saved in {args.out}")


if __name__ == "__main__":
    main()