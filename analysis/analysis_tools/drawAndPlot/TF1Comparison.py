#!/usr/bin/env python3
"""
plot_tf1_pairs.py

Reads pairs of TF1 objects (each one loaded from its own ROOT file, as
specified in a YAML config), draws each pair overlaid in a top pad and their
ratio in a bottom pad, and writes everything (canvases + individual TF1s) to
a single output .root file.

Usage:
    python3 plot_tf1_pairs.py config.yaml

Requirements:
    - PyROOT (i.e. a ROOT installation built with Python bindings)
    - PyYAML (pip install pyyaml --break-system-packages)
"""

import sys
import array
import argparse

import yaml
import ROOT

ROOT.gROOT.SetBatch(True)

# Set to True to print diagnostic info while running (function formulas,
# parameters, and point-by-point evaluation of numerator/denominator).
DEBUG = True

# Keeps Python-side references to objects ROOT does not itself keep alive
# strongly enough on the Python side (legends, lines, graphs).
_KEEP_ALIVE = []


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def resolve_color(value):
    """Accepts an int (ROOT color code), a ROOT color name string
    (e.g. 'kRed', 'kAzure+2') or a hex string ('#ff0000') and returns an
    integer ROOT color code."""
    if isinstance(value, int):
        return value
    if isinstance(value, str):
        if value.startswith("#"):
            return ROOT.TColor.GetColor(value)
        # supports things like "kRed" or "kAzure+2" via eval in ROOT's namespace
        try:
            return int(eval(value, {}, {n: getattr(ROOT, n) for n in dir(ROOT) if n.startswith("k")}))
        except Exception as exc:
            raise ValueError(f"Cannot resolve color '{value}': {exc}")
    raise TypeError(f"Invalid color spec: {value!r}")


def get_tf1(path, obj_name, unique_name=None):
    """Open a ROOT file, retrieve a TF1 by name, clone it under a UNIQUE
    name so it survives after the file is closed, and so it never collides
    in ROOT's internal name registry with a same-named TF1 loaded from a
    different file (this was silently causing both functions of a pair to
    evaluate identically when they shared the same obj_name)."""
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open file '{path}'")
    obj = f.Get(obj_name)
    if not obj:
        f.Close()
        raise RuntimeError(f"Object '{obj_name}' not found in '{path}'")
    clone_name = unique_name if unique_name else obj_name
    obj = obj.Clone(clone_name)
    obj.SetDirectory(0) if hasattr(obj, "SetDirectory") else None
    f.Close()
    return obj


def style_function(f, style_cfg):
    """Apply line/marker style to a TF1/TGraph (or any styleable ROOT
    object) from a style config dict."""
    base_color = resolve_color(style_cfg.get("color", "kBlack"))
    line_color = resolve_color(style_cfg["line_color"]) if "line_color" in style_cfg else base_color
    marker_color = resolve_color(style_cfg["marker_color"]) if "marker_color" in style_cfg else base_color

    f.SetLineColor(line_color)
    f.SetMarkerColor(marker_color)
    f.SetLineStyle(style_cfg.get("line_style", 1))
    f.SetLineWidth(style_cfg.get("line_width", 2))
    f.SetMarkerStyle(style_cfg.get("marker_style", 20))
    f.SetMarkerSize(style_cfg.get("marker_size", 1.0))
    return f


def apply_axis_style(axis, cfg, prefix):
    """Apply title/label sizes and offsets to a TAxis, reading keys like
    '<prefix>_title_size', '<prefix>_label_size', '<prefix>_title_offset'
    from cfg if present."""
    if f"{prefix}_title_size" in cfg:
        axis.SetTitleSize(cfg[f"{prefix}_title_size"])
    if f"{prefix}_label_size" in cfg:
        axis.SetLabelSize(cfg[f"{prefix}_label_size"])
    if f"{prefix}_title_offset" in cfg:
        axis.SetTitleOffset(cfg[f"{prefix}_title_offset"])


def make_ratio_graph(f_num, f_den, xmin, xmax, name, n_points):
    """Build a TGraph representing f_num(x)/f_den(x), sampled explicitly
    point-by-point in Python.

    NOTE: we deliberately use a TGraph here instead of a TF1 built from a
    Python callable. PyROOT's TF1-from-Python-functor mechanism is not
    always re-evaluated at every one of the Npx sampling points when the
    canvas is drawn/written -- in some ROOT/PyROOT versions it can end up
    drawing (close to) a single cached value across the whole range, which
    looks exactly like a flat/constant ratio even though the underlying
    numerator and denominator functions are genuinely different. Sampling
    explicitly into a TGraph removes that ambiguity entirely: what you
    compute here is exactly what gets drawn.
    """
    xs = array.array('d')
    ys = array.array('d')
    step = (xmax - xmin) / (n_points - 1) if n_points > 1 else 0.0

    for i in range(n_points):
        x = xmin + i * step
        den = f_den.Eval(x)
        val = 0.0 if den == 0 else f_num.Eval(x) / den
        xs.append(x)
        ys.append(val)

    if DEBUG:
        # print a handful of sample points, not all n_points of them
        idxs = sorted(set([0, n_points // 4, n_points // 2, (3 * n_points) // 4, n_points - 1]))
        for i in idxs:
            print(f"[DEBUG ratio] pair={name} x={xs[i]:.5f} "
                  f"num={f_num.Eval(xs[i]):.6f} den={f_den.Eval(xs[i]):.6f} ratio={ys[i]:.6f}")

    g = ROOT.TGraph(n_points, xs, ys)
    g.SetName(f"ratio_{name}")
    return g


# --------------------------------------------------------------------------- #
# Core: build one canvas (top pad = functions, bottom pad = ratio) for a pair
# --------------------------------------------------------------------------- #
def build_pair_canvas(pair_cfg, global_cfg, out_file):
    name = pair_cfg["name"]
    funcs_cfg = pair_cfg["functions"]
    if len(funcs_cfg) != 2:
        raise ValueError(f"Pair '{name}' must have exactly 2 functions, got {len(funcs_cfg)}")

    # --- load + style the two functions -----------------------------------
    funcs = []
    for i, fc in enumerate(funcs_cfg):
        unique_name = f"{name}_{i}_{fc['obj_name']}"
        f = get_tf1(fc["path"], fc["obj_name"], unique_name=unique_name)

        if DEBUG:
            print(f"[DEBUG] pair={name} idx={i} name={f.GetName()} "
                  f"formula={f.GetExpFormula('p') if hasattr(f, 'GetExpFormula') else 'n/a'} "
                  f"nfree={f.GetNpar() if hasattr(f, 'GetNpar') else 'n/a'}")
            if hasattr(f, "GetNpar"):
                for p in range(f.GetNpar()):
                    print(f"        par[{p}] = {f.GetParameter(p)}")

        style_function(f, fc)
        funcs.append(f)

    # --- x range must be resolved BEFORE any debug evaluation of funcs -----
    x_range = pair_cfg.get("x_range")
    if x_range is None:
        x_range = [funcs[0].GetXmin(), funcs[0].GetXmax()]
    xmin, xmax = x_range

    if DEBUG:
        for x in [xmin, (xmin + xmax) / 3, (xmin + xmax) * 2 / 3, xmax]:
            v0 = funcs[0].Eval(x)
            v1 = funcs[1].Eval(x)
            r = v0 / v1 if v1 != 0 else float("nan")
            print(f"[DEBUG] pair={name} x={x:.4f}  f0={v0:.6f}  f1={v1:.6f}  ratio={r:.6f}")

    n_points = pair_cfg.get("n_points", 1000)
    for f in funcs:
        f.SetNpx(n_points)

    # --- canvas + pads geometry ---------------------------------------------
    canvas_cfg = global_cfg.get("canvas", {})
    width = canvas_cfg.get("width", 800)
    height = canvas_cfg.get("height", 800)
    split = canvas_cfg.get("pad_split", 0.3)  # fractional height of the bottom pad

    left_margin = canvas_cfg.get("left_margin", 0.12)
    right_margin = canvas_cfg.get("right_margin", 0.05)
    top_margin = canvas_cfg.get("top_margin", 0.08)
    bottom_margin = canvas_cfg.get("bottom_margin", 0.35)

    c = ROOT.TCanvas(f"c_{name}", pair_cfg.get("title", name), width, height)

    pad_top = ROOT.TPad(f"pad_top_{name}", "", 0, split, 1, 1)
    pad_bot = ROOT.TPad(f"pad_bot_{name}", "", 0, 0, 1, split)

    pad_top.SetBottomMargin(0.02)
    pad_top.SetLeftMargin(left_margin)
    pad_top.SetRightMargin(right_margin)
    pad_top.SetTopMargin(top_margin)

    pad_bot.SetTopMargin(0.02)
    pad_bot.SetBottomMargin(bottom_margin)
    pad_bot.SetLeftMargin(left_margin)
    pad_bot.SetRightMargin(right_margin)

    top_cfg = global_cfg.get("top_pad", {})
    bottom_cfg = global_cfg.get("bottom_pad", {})

    if top_cfg.get("log_y", False):
        pad_top.SetLogy()
    if bottom_cfg.get("log_y", False):
        pad_bot.SetLogy()

    pad_top.Draw()
    pad_bot.Draw()

    # ------------------------------- TOP PAD --------------------------------
    pad_top.cd()

    draw_opt0 = funcs_cfg[0].get("draw_option", "L")
    draw_opt1 = funcs_cfg[1].get("draw_option", "L")

    funcs[0].Draw(draw_opt0)
    funcs[0].GetXaxis().SetRangeUser(xmin, xmax)
    funcs[0].GetXaxis().SetLabelSize(0)  # hide x labels on the top pad (shown on bottom)

    # IMPORTANT: encode the axis titles directly in the TF1's title string
    # using ROOT's "Main;XTitle;YTitle" convention, instead of relying only
    # on GetYaxis().SetTitle(). A TF1's internal drawing histogram is
    # transient (not saved to the ROOT file), so if you set axis titles
    # only via GetYaxis()/GetXaxis(), they get lost the next time the
    # canvas is redrawn (e.g. reopening the output .root file in a
    # TBrowser) -- ROOT regenerates the histogram from SetTitle() alone at
    # that point. Embedding them in SetTitle() makes them persistent.
    main_title = pair_cfg.get("title", "")
    x_title_top = top_cfg.get("x_title", "")  # normally empty: x title lives on the bottom pad
    y_title_top = top_cfg.get("y_title", "")
    funcs[0].SetTitle(f"{main_title};{x_title_top};{y_title_top}")
    funcs[0].GetYaxis().SetTitle(y_title_top)

    y_range_top = pair_cfg.get("y_range_top", top_cfg.get("y_range"))
    if y_range_top:
        funcs[0].SetMinimum(y_range_top[0])
        funcs[0].SetMaximum(y_range_top[1])

    apply_axis_style(funcs[0].GetYaxis(), top_cfg, "y")
    apply_axis_style(funcs[0].GetXaxis(), top_cfg, "x")

    funcs[1].Draw(draw_opt1 + " SAME")

    # legend
    leg_cfg = global_cfg.get("legend", {})
    leg = ROOT.TLegend(
        leg_cfg.get("x1", 0.60), leg_cfg.get("y1", 0.70),
        leg_cfg.get("x2", 0.88), leg_cfg.get("y2", 0.88),
    )
    leg.SetTextSize(leg_cfg.get("text_size", 0.04))
    leg.SetBorderSize(leg_cfg.get("border_size", 0))
    leg.SetFillStyle(leg_cfg.get("fill_style", 0))
    for f, fc in zip(funcs, funcs_cfg):
        leg.AddEntry(f, fc.get("legend_label", fc["obj_name"]), fc.get("legend_option", "pl"))
    leg.Draw()
    _KEEP_ALIVE.append(leg)

    # ------------------------------ BOTTOM PAD ------------------------------
    pad_bot.cd()

    ratio_cfg = pair_cfg.get("ratio", {})
    num_idx = ratio_cfg.get("numerator", 0)
    den_idx = ratio_cfg.get("denominator", 1)

    g_ratio = make_ratio_graph(
        funcs[num_idx], funcs[den_idx], xmin, xmax, name, n_points
    )
    style_function(g_ratio, ratio_cfg.get("style", {}))
    _KEEP_ALIVE.append(g_ratio)

    y_range_bot = pair_cfg.get("y_range_bottom", bottom_cfg.get("y_range", [0.8, 1.2]))
    g_ratio.SetMinimum(y_range_bot[0])
    g_ratio.SetMaximum(y_range_bot[1])

    g_ratio.GetXaxis().SetTitle(bottom_cfg.get("x_title", ""))
    g_ratio.GetYaxis().SetTitle(bottom_cfg.get("y_title", "Ratio"))
    g_ratio.GetXaxis().SetRangeUser(xmin, xmax)
    g_ratio.GetYaxis().SetNdivisions(bottom_cfg.get("y_ndivisions", 505))

    # scale text sizes to compensate for the smaller pad, unless overridden explicitly
    scale = (1.0 - split) / split if split > 0 else 1.0
    if "y_title_size" not in bottom_cfg:
        g_ratio.GetYaxis().SetTitleSize(g_ratio.GetYaxis().GetTitleSize() * scale)
    if "x_title_size" not in bottom_cfg:
        g_ratio.GetXaxis().SetTitleSize(g_ratio.GetXaxis().GetTitleSize() * scale)
    if "y_label_size" not in bottom_cfg:
        g_ratio.GetYaxis().SetLabelSize(g_ratio.GetYaxis().GetLabelSize() * scale)
    if "x_label_size" not in bottom_cfg:
        g_ratio.GetXaxis().SetLabelSize(g_ratio.GetXaxis().GetLabelSize() * scale)

    apply_axis_style(g_ratio.GetYaxis(), bottom_cfg, "y")
    apply_axis_style(g_ratio.GetXaxis(), bottom_cfg, "x")

    # "A" draws axes -- required the first time something is drawn in this
    # pad since, unlike TF1, TGraph does not draw axes by default.
    draw_opt_ratio = ratio_cfg.get("draw_option", "PL")
    if "A" not in draw_opt_ratio.upper():
        draw_opt_ratio = "A" + draw_opt_ratio
    g_ratio.Draw(draw_opt_ratio)

    ref_line_val = bottom_cfg.get("ref_line", 1.0)
    if ref_line_val is not None:
        line = ROOT.TLine(xmin, ref_line_val, xmax, ref_line_val)
        line.SetLineStyle(bottom_cfg.get("ref_line_style", 2))
        line.SetLineColor(resolve_color(bottom_cfg.get("ref_line_color", "kGray+2")))
        line.SetLineWidth(bottom_cfg.get("ref_line_width", 1))
        line.Draw("SAME")
        _KEEP_ALIVE.append(line)

    # ------------------------------- SAVE -----------------------------------
    c.cd()
    out_file.cd()
    c.Write()
    for f in funcs:
        f.Write()
    g_ratio.Write()

    return c


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    parser = argparse.ArgumentParser(
        description="Draw pairs of TF1 (top pad) and their ratio (bottom pad), fully config-driven."
    )
    parser.add_argument("config", help="Path to the YAML config file")
    args = parser.parse_args()

    with open(args.config, "r") as fh:
        cfg = yaml.safe_load(fh)

    out_path = cfg["output"]["file"]
    out_file = ROOT.TFile.Open(out_path, "RECREATE")
    if not out_file or out_file.IsZombie():
        raise RuntimeError(f"Cannot create output file '{out_path}'")

    n_ok, n_fail = 0, 0
    for pair_cfg in cfg["pairs"]:
        pair_name = pair_cfg.get("name", "?")
        try:
            c = build_pair_canvas(pair_cfg, cfg, out_file)
            _KEEP_ALIVE.append(c)
            print(f"[OK]    pair '{pair_name}'")
            n_ok += 1
        except Exception as exc:
            print(f"[ERROR] pair '{pair_name}': {exc}", file=sys.stderr)
            n_fail += 1

    out_file.Close()
    print(f"\nDone: {n_ok} pair(s) written, {n_fail} failed.")
    print(f"Output: {out_path}")


if __name__ == "__main__":
    main()