#!/usr/bin/env python3
"""
restyle_canvas.py
-----------------
Reads one (or several) TCanvas from a .root file and redraws them applying the
settings of a config.yaml: canvas size, pad margins, axes, legend, text blocks,
and style of the drawn objects (lines, colours, widths, fill, markers...).

Anything that is null / missing in the config is NOT modified.

Usage:
  python restyle_canvas.py config.yaml
  python restyle_canvas.py config.yaml -i in.root -c cSource_SC_final -o out.root
  python restyle_canvas.py config.yaml -i in.root --list              # list canvases in the file
  python restyle_canvas.py config.yaml -i in.root -c myCanvas --dump  # print object tree
"""
import argparse
import copy
import os
import re
import sys

import yaml
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)


# =============================================================================
# Utilities
# =============================================================================

def warn(msg):
    print(f"[restyle] WARNING: {msg}", file=sys.stderr)


def info(msg):
    print(f"[restyle] {msg}")


def deep_merge(base, over):
    """Recursive merge: non-None values of `over` override `base`."""
    out = copy.deepcopy(base) if base else {}
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def parse_color(c):
    """int | 'kAzure+1' | 'kRed' | '#rrggbb' -> ROOT colour int. None -> None."""
    if c is None:
        return None
    if isinstance(c, int):
        return c
    if isinstance(c, str):
        s = c.strip()
        if s.startswith("#"):
            return ROOT.TColor.GetColor(s)
        m = re.fullmatch(r"(k[A-Za-z0-9]+)\s*([+-]\s*\d+)?", s)
        if m and hasattr(ROOT, m.group(1)):
            off = int(m.group(2).replace(" ", "")) if m.group(2) else 0
            return getattr(ROOT, m.group(1)) + off
    raise ValueError(f"invalid colour: {c!r}")


def maybe_color_arg(a):
    """For gStyle calls: convert 'kBlack' etc. to int, leave everything else untouched."""
    if isinstance(a, str) and re.fullmatch(r"k[A-Za-z0-9]+([+-]\d+)?", a):
        try:
            return parse_color(a)
        except ValueError:
            return a
    return a


def call_if(obj, method, *args):
    """Call obj.method(*args) if the method exists."""
    fn = getattr(obj, method, None)
    if fn is None:
        return False
    fn(*args)
    return True


# =============================================================================
# Generic style of a ROOT object (TAttLine / TAttFill / TAttMarker / TAttText)
# =============================================================================

def apply_style(obj, p):
    """
    Supported keys (all optional):
      line_color, line_width, line_style, line_alpha
      fill_color, fill_style, fill_alpha
      marker_color, marker_style, marker_size, marker_alpha
      text_color, text_size, text_font, text_align, text_angle
    """
    if not p or obj is None:
        return

    # --- line ---
    lc = parse_color(p.get("line_color"))
    if lc is not None:
        call_if(obj, "SetLineColor", lc)
    if p.get("line_width") is not None:
        call_if(obj, "SetLineWidth", int(p["line_width"]))
    if p.get("line_style") is not None:
        call_if(obj, "SetLineStyle", int(p["line_style"]))
    if p.get("line_alpha") is not None and hasattr(obj, "GetLineColor"):
        obj.SetLineColorAlpha(obj.GetLineColor(), float(p["line_alpha"]))

    # --- fill ---
    fc = parse_color(p.get("fill_color"))
    if fc is not None:
        call_if(obj, "SetFillColor", fc)
    if p.get("fill_style") is not None:
        call_if(obj, "SetFillStyle", int(p["fill_style"]))
    if p.get("fill_alpha") is not None and hasattr(obj, "GetFillColor"):
        obj.SetFillColorAlpha(obj.GetFillColor(), float(p["fill_alpha"]))

    # --- marker ---
    mc = parse_color(p.get("marker_color"))
    if mc is not None:
        call_if(obj, "SetMarkerColor", mc)
    if p.get("marker_style") is not None:
        call_if(obj, "SetMarkerStyle", int(p["marker_style"]))
    if p.get("marker_size") is not None:
        call_if(obj, "SetMarkerSize", float(p["marker_size"]))
    if p.get("marker_alpha") is not None and hasattr(obj, "GetMarkerColor"):
        obj.SetMarkerColorAlpha(obj.GetMarkerColor(), float(p["marker_alpha"]))

    # --- text ---
    tc = parse_color(p.get("text_color"))
    if tc is not None:
        call_if(obj, "SetTextColor", tc)
    if p.get("text_size") is not None:
        call_if(obj, "SetTextSize", float(p["text_size"]))
    if p.get("text_font") is not None:
        call_if(obj, "SetTextFont", int(p["text_font"]))
    if p.get("text_align") is not None:
        call_if(obj, "SetTextAlign", int(p["text_align"]))
    if p.get("text_angle") is not None:
        call_if(obj, "SetTextAngle", float(p["text_angle"]))


# =============================================================================
# Pad navigation
# =============================================================================

def iter_prims(pad):
    """List of (object, link) for the primitives of a pad (the link gives access to the draw option)."""
    out = []
    lst = pad.GetListOfPrimitives()
    link = lst.FirstLink()
    while link:
        out.append((link.GetObject(), link))
        link = link.Next()
    return out


def leaf_pads(pad):
    """'Leaf' pads: those that contain no other pad. If the canvas has no sub-pads, it is the canvas itself."""
    subs = [o for o, _ in iter_prims(pad) if o and o.InheritsFrom("TPad")]
    if not subs:
        return [pad]
    out = []
    for s in subs:
        out += leaf_pads(s)
    return out


def get_option(link):
    try:
        return link.GetOption()
    except Exception:
        return ""


def dump_pad(pad, indent=0):
    sp = "  " * indent
    print(f"{sp}[{pad.ClassName()}] name={pad.GetName()!r}")
    for i, (obj, link) in enumerate(iter_prims(pad)):
        if obj is None:
            continue
        if obj.InheritsFrom("TPad"):
            dump_pad(obj, indent + 1)
            continue
        extra = ""
        if obj.InheritsFrom("TGraph") or obj.InheritsFrom("TH1"):
            n = obj.GetN() if obj.InheritsFrom("TGraph") else obj.GetNbinsX()
            extra = f" n={n}"
        if obj.InheritsFrom("TLegend"):
            labels = [e.GetLabel() for e in obj.GetListOfPrimitives()]
            extra = f" entries={labels}"
        if obj.InheritsFrom("TLatex"):
            extra = f" text={obj.GetTitle()!r}"
        print(f"{sp}  #{i:<2} {obj.ClassName():<12} name={obj.GetName()!r:<28} "
              f"opt={get_option(link)!r}{extra}")


# =============================================================================
# Config sections
# =============================================================================

def apply_gstyle(cfg):
    if not cfg or not cfg.get("enabled", True):
        return
    st = ROOT.gStyle
    if cfg.get("reset"):
        st.Reset(cfg["reset"])
    for call in cfg.get("calls") or []:
        name, *args = call
        args = [maybe_color_arg(a) for a in args]
        try:
            getattr(st, name)(*args)
        except Exception as e:
            warn(f"gStyle.{name}{tuple(args)} failed: {e}")
    if cfg.get("force", False):
        ROOT.gROOT.ForceStyle(True)


def apply_canvas_size(canvas, cfg):
    if not cfg or not cfg.get("enabled", True):
        return
    w, h = cfg.get("width"), cfg.get("height")
    if w is None and h is None:
        return
    w = int(w if w is not None else canvas.GetWw())
    h = int(h if h is not None else canvas.GetWh())
    canvas.SetCanvasSize(w, h)
    canvas.SetWindowSize(w + (w - canvas.GetWw()), h + (h - canvas.GetWh()))


def apply_pad_settings(pad, cfg):
    m = cfg.get("margins") or {}
    for key, setter in (("left", "SetLeftMargin"), ("right", "SetRightMargin"),
                        ("top", "SetTopMargin"), ("bottom", "SetBottomMargin")):
        if m.get(key) is not None:
            getattr(pad, setter)(float(m[key]))

    t = cfg.get("ticks") or {}
    if t.get("x") is not None:
        pad.SetTickx(int(t["x"]))
    if t.get("y") is not None:
        pad.SetTicky(int(t["y"]))

    lg = cfg.get("log") or {}
    if lg.get("x") is not None:
        pad.SetLogx(int(bool(lg["x"])))
    if lg.get("y") is not None:
        pad.SetLogy(int(bool(lg["y"])))
    if lg.get("z") is not None:
        pad.SetLogz(int(bool(lg["z"])))

    gr = cfg.get("grid") or {}
    if gr.get("x") is not None:
        pad.SetGridx(int(bool(gr["x"])))
    if gr.get("y") is not None:
        pad.SetGridy(int(bool(gr["y"])))

    if cfg.get("fill_color") is not None:
        pad.SetFillColor(parse_color(cfg["fill_color"]))
    if cfg.get("fill_style") is not None:
        pad.SetFillStyle(int(cfg["fill_style"]))


def find_frame_holder(pad):
    """First object owning the axes: a TH1 (e.g. the hframe of DrawFrame), then TGraph/TMultiGraph/THStack."""
    prims = [o for o, _ in iter_prims(pad) if o]
    for o in prims:
        if o.InheritsFrom("TH1"):
            return o
    for o in prims:
        if o.InheritsFrom("TGraph") or o.InheritsFrom("TMultiGraph") or o.InheritsFrom("THStack"):
            return o
    return None


def axis_hist(holder):
    if holder is None:
        return None
    if holder.InheritsFrom("TH1"):
        return holder
    try:
        return holder.GetHistogram()
    except Exception:
        return None


def apply_axis(axis, p):
    """
    Keys: title, label_size, title_size, label_offset, title_offset, ndivisions,
          label_font, title_font, tick_length, center_title, no_exponent,
          more_log_labels, title_color, label_color
    """
    if not p:
        return
    if p.get("title") is not None:
        axis.SetTitle(str(p["title"]))
    if p.get("label_size") is not None:
        axis.SetLabelSize(float(p["label_size"]))
    if p.get("title_size") is not None:
        axis.SetTitleSize(float(p["title_size"]))
    if p.get("label_offset") is not None:
        axis.SetLabelOffset(float(p["label_offset"]))
    if p.get("title_offset") is not None:
        axis.SetTitleOffset(float(p["title_offset"]))
    if p.get("ndivisions") is not None:
        axis.SetNdivisions(int(p["ndivisions"]))
    if p.get("label_font") is not None:
        axis.SetLabelFont(int(p["label_font"]))
    if p.get("title_font") is not None:
        axis.SetTitleFont(int(p["title_font"]))
    if p.get("tick_length") is not None:
        axis.SetTickLength(float(p["tick_length"]))
    if p.get("center_title") is not None:
        axis.CenterTitle(bool(p["center_title"]))
    if p.get("no_exponent") is not None:
        axis.SetNoExponent(bool(p["no_exponent"]))
    if p.get("more_log_labels") is not None:
        axis.SetMoreLogLabels(bool(p["more_log_labels"]))
    lc = parse_color(p.get("label_color"))
    if lc is not None:
        axis.SetLabelColor(lc)
    tc = parse_color(p.get("title_color"))
    if tc is not None:
        axis.SetTitleColor(tc)


def apply_axes(pad, cfg):
    axes_cfg = cfg.get("axes") or {}
    rng = cfg.get("range") or {}
    frame_style = cfg.get("frame")
    if not (axes_cfg or rng or frame_style):
        return

    holder = find_frame_holder(pad)
    h = axis_hist(holder)
    if h is None:
        warn(f"pad {pad.GetName()}: no object with axes found")
        return

    if frame_style:
        apply_style(h, frame_style)

    for name, getter in (("x", h.GetXaxis), ("y", h.GetYaxis), ("z", h.GetZaxis)):
        if axes_cfg.get(name):
            apply_axis(getter(), axes_cfg[name])

    xr = rng.get("x")
    if xr and xr[0] is not None and xr[1] is not None:
        if holder.InheritsFrom("TH1"):
            h.GetXaxis().SetRangeUser(float(xr[0]), float(xr[1]))
        else:
            h.GetXaxis().SetLimits(float(xr[0]), float(xr[1]))
    yr = rng.get("y")
    if yr:
        if yr[0] is not None:
            holder.SetMinimum(float(yr[0]))
        if yr[1] is not None:
            holder.SetMaximum(float(yr[1]))


# ---- object rules -------------------------------------------------------------

def as_list(v):
    if v is None:
        return None
    return v if isinstance(v, (list, tuple)) else [v]


def rule_matches(rule_match, obj, idx, pad, pad_index):
    m = rule_match or {}
    if m.get("name") is not None and not re.search(m["name"], obj.GetName() or ""):
        return False
    if m.get("title") is not None and not re.search(m["title"], obj.GetTitle() or ""):
        return False
    if m.get("class") is not None:
        classes = as_list(m["class"])
        if not any(obj.InheritsFrom(c) or obj.ClassName() == c for c in classes):
            return False
    if m.get("index") is not None and idx not in as_list(m["index"]):
        return False
    if m.get("pad") is not None:
        pads = as_list(m["pad"])
        if pad_index not in pads and pad.GetName() not in pads:
            return False
    return True


def apply_object_rules(pad, pad_index, rules):
    if not rules:
        return
    prims = iter_prims(pad)
    to_remove = []
    for rule in rules:
        if rule.get("enabled", True) is False:
            continue
        for idx, (obj, link) in enumerate(prims):
            if obj is None or obj.InheritsFrom("TPad"):
                continue
            if not rule_matches(rule.get("match"), obj, idx, pad, pad_index):
                continue
            if rule.get("hide"):
                to_remove.append(obj)
                continue
            apply_style(obj, rule.get("style"))
            if rule.get("draw_option") is not None:
                try:
                    link.SetOption(rule["draw_option"])
                except Exception:
                    warn(f"cannot change draw_option of {obj.GetName()}")
    for obj in to_remove:
        pad.GetListOfPrimitives().Remove(obj)


# ---- legend -------------------------------------------------------------------

def apply_legend(pad, cfg):
    if not cfg or not cfg.get("enabled", True):
        return
    legends = [o for o, _ in iter_prims(pad) if o and o.InheritsFrom("TLegend")]
    if not legends:
        return
    for leg in legends:
        if cfg.get("hide"):
            pad.GetListOfPrimitives().Remove(leg)
            continue

        pos = cfg.get("pos")  # [x1, y1, x2, y2] NDC
        if pos:
            leg.SetX1NDC(pos[0]); leg.SetY1NDC(pos[1])
            leg.SetX2NDC(pos[2]); leg.SetY2NDC(pos[3])
        if cfg.get("text_size") is not None:
            leg.SetTextSize(float(cfg["text_size"]))
        if cfg.get("text_font") is not None:
            leg.SetTextFont(int(cfg["text_font"]))
        tc = parse_color(cfg.get("text_color"))
        if tc is not None:
            leg.SetTextColor(tc)
        if cfg.get("margin") is not None:
            leg.SetMargin(float(cfg["margin"]))
        if cfg.get("border_size") is not None:
            leg.SetBorderSize(int(cfg["border_size"]))
        if cfg.get("fill_style") is not None:
            leg.SetFillStyle(int(cfg["fill_style"]))
        fc = parse_color(cfg.get("fill_color"))
        if fc is not None:
            leg.SetFillColor(fc)
        if cfg.get("ncolumns") is not None:
            leg.SetNColumns(int(cfg["ncolumns"]))
        if cfg.get("entry_separation") is not None:
            leg.SetEntrySeparation(float(cfg["entry_separation"]))
        if cfg.get("header") is not None:
            leg.SetHeader(str(cfg["header"]))

        # rules on individual entries
        entries = [e for e in leg.GetListOfPrimitives()]
        for rule in cfg.get("entries") or []:
            if rule.get("enabled", True) is False:
                continue
            for i, e in enumerate(entries):
                m = rule.get("match") or {}
                if m.get("label") is not None and not re.search(m["label"], e.GetLabel() or ""):
                    continue
                if m.get("index") is not None and i not in as_list(m["index"]):
                    continue
                if rule.get("hide"):
                    leg.GetListOfPrimitives().Remove(e)
                    continue
                if rule.get("label") is not None:
                    e.SetLabel(str(rule["label"]))
                if rule.get("option") is not None:
                    e.SetOption(str(rule["option"]))
                # style goes on both the entry and the linked object (the one the legend actually draws)
                apply_style(e, rule.get("style"))
                apply_style(e.GetObject(), rule.get("style"))


# ---- text ---------------------------------------------------------------------

def apply_texts(pad, cfg):
    if not cfg or not cfg.get("enabled", True):
        return
    mode = cfg.get("mode", "keep")  # keep | replace
    if mode == "replace":
        for obj, _ in iter_prims(pad):
            if obj and obj.InheritsFrom("TLatex"):
                pad.GetListOfPrimitives().Remove(obj)

    pad.cd()
    for block in cfg.get("blocks") or []:
        if block.get("enabled", True) is False:
            continue
        lines = block.get("lines") or []
        x, y = block.get("pos", [0.5, 0.5])
        tex = ROOT.TLatex()
        tex.SetNDC(bool(block.get("ndc", True)))
        tex.SetTextFont(int(block.get("font", 42)))
        tex.SetTextSize(float(block.get("size", 0.04)))
        tex.SetTextAlign(int(block.get("align", 13)))
        tc = parse_color(block.get("color"))
        if tc is not None:
            tex.SetTextColor(tc)
        if block.get("angle") is not None:
            tex.SetTextAngle(float(block["angle"]))
        spacing = float(block.get("spacing", block.get("size", 0.04) * 1.3))
        for line in lines:
            tex.DrawLatex(x, y, line)
            y -= spacing


# =============================================================================
# Pipeline for one canvas
# =============================================================================

def process_canvas(canvas, cfg):
    apply_canvas_size(canvas, cfg.get("canvas"))

    pads = leaf_pads(canvas)
    pad_cfg_default = cfg.get("pad") or {}
    overrides = cfg.get("pad_overrides") or {}

    for i, pad in enumerate(pads, start=1):
        # per-pad override, keyed by 1-based index or by pad name
        ov = overrides.get(i) or overrides.get(str(i)) or overrides.get(pad.GetName())
        pcfg = deep_merge(pad_cfg_default, ov)

        pad.cd()
        apply_pad_settings(pad, pcfg)
        apply_object_rules(pad, i, cfg.get("objects"))
        apply_axes(pad, pcfg)
        apply_legend(pad, deep_merge(cfg.get("legend") or {}, (ov or {}).get("legend")))
        apply_texts(pad, deep_merge(cfg.get("texts") or {}, (ov or {}).get("texts")))
        pad.RedrawAxis()
        pad.Modified()

    canvas.cd()
    canvas.Modified()
    canvas.Update()
    return canvas


def list_canvases(tfile):
    out = []
    for key in tfile.GetListOfKeys():
        if key.GetClassName() in ("TCanvas",):
            out.append(key.GetName())
    return out


# =============================================================================
# Main
# =============================================================================

def main():
    ap = argparse.ArgumentParser(description="Redraw ROOT canvases with the style defined in a config.yaml")
    ap.add_argument("config", help="config.yaml file")
    ap.add_argument("-i", "--input", help="input .root file (overrides the config)")
    ap.add_argument("-c", "--canvas", nargs="+", help="canvas name(s), or 'all'")
    ap.add_argument("-o", "--out", help="output .root file (overrides the config)")
    ap.add_argument("--pdf-dir", help="folder for PDF/image output (overrides the config)")
    ap.add_argument("--list", action="store_true", help="list the canvases in the file and exit")
    ap.add_argument("--dump", action="store_true", help="print the object tree of the canvases and exit")
    args = ap.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f) or {}

    cin = cfg.get("input") or {}
    cout = cfg.get("output") or {}
    in_path = args.input or cin.get("file")
    if not in_path:
        sys.exit("No input file (config.input.file or -i)")

    tin = ROOT.TFile.Open(in_path, "READ")
    if not tin or tin.IsZombie():
        sys.exit(f"Cannot open {in_path}")

    if args.list:
        for n in list_canvases(tin):
            print(n)
        return

    # global style BEFORE reading/redrawing
    apply_gstyle(cfg.get("gstyle"))

    names = args.canvas or as_list(cin.get("canvas"))
    if not names:
        sys.exit("No canvas given (config.input.canvas or -c)")
    if names == ["all"]:
        names = list_canvases(tin)

    if args.dump:
        for n in names:
            c = tin.Get(n)
            if not c:
                warn(f"canvas {n} not found")
                continue
            print(f"=== {n} ===")
            dump_pad(c)
        return

    out_path = args.out or cout.get("root_file")
    pdf_dir = args.pdf_dir or cout.get("pdf_dir")
    formats = as_list(cout.get("formats")) or []
    suffix = cout.get("suffix") or ""
    name_tpl = cout.get("canvas_name") or "{name}"

    if out_path and os.path.abspath(out_path) == os.path.abspath(in_path):
        sys.exit("Output file and input file must be different")

    tout = None
    if out_path:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        tout = ROOT.TFile.Open(out_path, "RECREATE")
        if not tout or tout.IsZombie():
            sys.exit(f"Cannot create {out_path}")
    if pdf_dir and formats:
        os.makedirs(pdf_dir, exist_ok=True)

    for n in names:
        canvas = tin.Get(n)
        if not canvas or not canvas.InheritsFrom("TCanvas"):
            warn(f"canvas {n} not found / not a TCanvas")
            continue
        process_canvas(canvas, cfg)

        # save PDF etc. NOW, while all the objects are still alive
        if pdf_dir:
            for fmt in formats:
                p = f"{pdf_dir}/{n}{suffix}.{fmt}"
                canvas.SaveAs(p)
                info(f"wrote {p}")
        if tout:
            tout.cd()
            canvas.Write(name_tpl.format(name=n), ROOT.TObject.kOverwrite)
            info(f"canvas {n} written to {out_path}")

    if tout:
        tout.Write()
        tout.Close()
    tin.Close()


if __name__ == "__main__":
    main()