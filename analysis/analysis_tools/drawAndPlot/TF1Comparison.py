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
import argparse

import yaml
import ROOT

ROOT.gROOT.SetBatch(True)

# Keeps Python-side references to objects ROOT does not itself keep alive
# strongly enough on the Python side (legends, lines, ratio functions).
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


def get_tf1(path, obj_name):
    """Open a ROOT file, retrieve a TF1 by name, clone it so it survives
    after the file is closed, and return it."""
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open file '{path}'")
    obj = f.Get(obj_name)
    if not obj:
        f.Close()
        raise RuntimeError(f"Object '{obj_name}' not found in '{path}'")
    obj = obj.Clone(obj_name)
    f.Close()
    return obj


def style_function(f, style_cfg):
    """Apply line/marker style to a TF1 (or any styleable ROOT object) from
    a style config dict."""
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


def make_ratio_function(f_num, f_den, xmin, xmax, name, n_points):
    """Build a TF1 representing f_num(x)/f_den(x), evaluated point-wise."""
    def ratio(x, par):
        den = f_den.Eval(x[0])
        if den == 0:
            return 0.0
        return f_num.Eval(x[0]) / den

    fr = ROOT.TF1(name, ratio, xmin, xmax, 0)
    fr.SetNpx(n_points)
    return fr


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
    for fc in funcs_cfg:
        f = get_tf1(fc["path"], fc["obj_name"])
        style_function(f, fc)
        funcs.append(f)

    x_range = pair_cfg.get("x_range")
    if x_range is None:
        x_range = [funcs[0].GetXmin(), funcs[0].GetXmax()]
    xmin, xmax = x_range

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
    funcs[0].SetTitle(pair_cfg.get("title", ""))
    funcs[0].GetYaxis().SetTitle(top_cfg.get("y_title", ""))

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
        leg.AddEntry(f, fc.get("legend_label", fc["obj_name"]), fc.get("legend_option", "l"))
    leg.Draw()
    _KEEP_ALIVE.append(leg)

    # ------------------------------ BOTTOM PAD ------------------------------
    pad_bot.cd()

    ratio_cfg = pair_cfg.get("ratio", {})
    num_idx = ratio_cfg.get("numerator", 0)
    den_idx = ratio_cfg.get("denominator", 1)

    f_ratio = make_ratio_function(
        funcs[num_idx], funcs[den_idx], xmin, xmax, f"ratio_{name}", n_points
    )
    style_function(f_ratio, ratio_cfg.get("style", {}))
    _KEEP_ALIVE.append(f_ratio)

    y_range_bot = pair_cfg.get("y_range_bottom", bottom_cfg.get("y_range", [0.8, 1.2]))
    f_ratio.SetMinimum(y_range_bot[0])
    f_ratio.SetMaximum(y_range_bot[1])

    f_ratio.GetXaxis().SetTitle(bottom_cfg.get("x_title", ""))
    f_ratio.GetYaxis().SetTitle(bottom_cfg.get("y_title", "Ratio"))
    f_ratio.GetXaxis().SetRangeUser(xmin, xmax)
    f_ratio.GetYaxis().SetNdivisions(bottom_cfg.get("y_ndivisions", 505))

    # scale text sizes to compensate for the smaller pad, unless overridden explicitly
    scale = (1.0 - split) / split if split > 0 else 1.0
    if "y_title_size" not in bottom_cfg:
        f_ratio.GetYaxis().SetTitleSize(f_ratio.GetYaxis().GetTitleSize() * scale)
    if "x_title_size" not in bottom_cfg:
        f_ratio.GetXaxis().SetTitleSize(f_ratio.GetXaxis().GetTitleSize() * scale)
    if "y_label_size" not in bottom_cfg:
        f_ratio.GetYaxis().SetLabelSize(f_ratio.GetYaxis().GetLabelSize() * scale)
    if "x_label_size" not in bottom_cfg:
        f_ratio.GetXaxis().SetLabelSize(f_ratio.GetXaxis().GetLabelSize() * scale)

    apply_axis_style(f_ratio.GetYaxis(), bottom_cfg, "y")
    apply_axis_style(f_ratio.GetXaxis(), bottom_cfg, "x")

    f_ratio.Draw(ratio_cfg.get("draw_option", "L"))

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
    f_ratio.Write()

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
