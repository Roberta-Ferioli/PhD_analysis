#!/usr/bin/env python3
# =============================================================================
# PlotBands.py
#
# Legge un file di dati e N coppie di file .root (ognuna con un TF1 o TGraph),
# per ogni coppia costruisce una banda "abs(yA - yB)" attorno al centro
# (yA+yB)/2, la plotta insieme ai dati, calcola il chi2 dati-banda e disegna
# l'nsigma punto per punto in un pad sottostante.
#
# Uso:
#   python3 PlotBands.py [config.yaml]
#
# Se non specificato, usa "PlotBandsConfig.yaml" nella cartella corrente.
# =============================================================================

import os
import sys
import math
import array
import yaml

import ROOT


# -----------------------------------------------------------------------------
# I/O helpers
# -----------------------------------------------------------------------------

def open_object(file_name, obj_name):
    """Apre file_name, prende obj_name, ne fa una copia scollegata dal file
    (Clone + SetDirectory(0) se histogram) e richiude il file."""
    f = ROOT.TFile.Open(file_name, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Impossibile aprire il file: {file_name}")

    obj = f.Get(obj_name)
    if not obj:
        f.Close()
        raise RuntimeError(f"Oggetto '{obj_name}' non trovato in '{file_name}'")

    obj = obj.Clone(obj_name + "_clone")
    if hasattr(obj, "SetDirectory"):
        obj.SetDirectory(0)
    obj.SetName(obj_name)  # ripristina nome pulito
    f.Close()
    return obj


def eval_obj(obj, x, obj_type):
    """Valuta un TF1 o un TGraph in un punto x."""
    if obj_type == "TF1":
        return obj.Eval(x)
    elif obj_type == "TGraph":
        return obj.Eval(x)  # interpolazione lineare di default
    else:
        raise ValueError(f"object_type non supportato: {obj_type}")


def get_data_points(data_cfg):
    """Ritorna liste (x, y, ex, ey) a partire dalla configurazione 'data'."""
    obj = open_object(
    data_cfg["file"],
    data_cfg.get("canvas_name", data_cfg["name"])
    )

    if data_cfg.get("canvas_name") is not None:
        obj = obj.GetPrimitive(data_cfg["name"])
    dtype = data_cfg.get("type", "TGraphErrors")

    xs, ys, exs, eys = [], [], [], []

    if dtype in ("TGraphErrors", "TGraph"):
        n = obj.GetN()
        for i in range(n):
            x = ROOT.Double(0) if hasattr(ROOT, "Double") else 0.0
            y = ROOT.Double(0) if hasattr(ROOT, "Double") else 0.0
            # GetPoint funziona anche passando array python-side via ctypes in ROOT6
            xbuf = array.array('d', [0.0])
            ybuf = array.array('d', [0.0])
            obj.GetPoint(i, xbuf, ybuf)
            xs.append(xbuf[0])
            ys.append(ybuf[0])
            if dtype == "TGraphErrors":
                eys.append(obj.GetErrorY(i))
                exs.append(obj.GetErrorX(i))
            else:
                eys.append(0.0)
                exs.append(0.0)

    elif dtype == "TH1":
        nb = obj.GetNbinsX()
        for i in range(1, nb + 1):
            xs.append(obj.GetBinCenter(i))
            ys.append(obj.GetBinContent(i))
            eys.append(obj.GetBinError(i))
            exs.append(obj.GetBinWidth(i) / 2.0)

    else:
        raise ValueError(f"data type non supportato: {dtype}")

    return xs, ys, exs, eys


# -----------------------------------------------------------------------------
# Costruzione banda
# -----------------------------------------------------------------------------

def compute_band_scan(obj_a, obj_b, type_a, type_b, x_min, x_max, n_points):
    """Scansione in x: ritorna liste xs, centers, halfwidths (per disegno)."""
    xs, centers, halfw = [], [], []
    if n_points < 2:
        n_points = 2
    step = (x_max - x_min) / float(n_points - 1)
    for i in range(n_points):
        x = x_min + i * step
        ya = eval_obj(obj_a, x, type_a)
        yb = eval_obj(obj_b, x, type_b)
        c = 0.5 * (ya + yb)
        hw = 0.5 * abs(ya - yb)
        xs.append(x)
        centers.append(c)
        halfw.append(hw)
    return xs, centers, halfw


def make_band_polygon(xs, centers, halfw, fill_color, fill_style, line_color):
    """Crea un TGraph chiuso (poligono) che rappresenta la banda ombreggiata."""
    n = len(xs)
    poly_x = array.array('d', xs + xs[::-1])
    poly_y = array.array('d',
                          [centers[i] + halfw[i] for i in range(n)] +
                          [centers[i] - halfw[i] for i in reversed(range(n))])
    g = ROOT.TGraph(2 * n, poly_x, poly_y)
    g.SetFillColor(fill_color)
    g.SetFillStyle(fill_style)
    g.SetLineColor(fill_color if line_color is None else line_color)
    g.SetLineWidth(0)
    return g


def make_center_line(xs, centers, line_color):
    n = len(xs)
    gx = array.array('d', xs)
    gy = array.array('d', centers)
    g = ROOT.TGraph(n, gx, gy)
    g.SetLineColor(line_color)
    g.SetLineWidth(2)
    g.SetLineStyle(2)
    return g


# -----------------------------------------------------------------------------
# Chi2 e nsigma (valutati sui punti dati, non sulla griglia di scan)
# -----------------------------------------------------------------------------

def compute_chi2_and_nsigma(xs_data, ys_data, eys_data,
                             obj_a, obj_b, type_a, type_b):
    chi2 = 0.0
    nsigma_list = []
    center_list = []
    halfw_list = []

    for x, y, ey in zip(xs_data, ys_data, eys_data):
        ya = eval_obj(obj_a, x, type_a)
        yb = eval_obj(obj_b, x, type_b)
        c = 0.5 * (ya + yb)
        hw = 0.5 * abs(ya - yb)

        denom2 = ey * ey + hw * hw
        denom = math.sqrt(denom2) if denom2 > 0 else 0.0

        diff = y - c
        if denom > 0:
            chi2 += (diff * diff) / denom2
            nsig = diff / denom
        else:
            nsig = 0.0

        nsigma_list.append(nsig)
        center_list.append(c)
        halfw_list.append(hw)

    ndof = len(xs_data)
    return chi2, ndof, nsigma_list, center_list, halfw_list


# -----------------------------------------------------------------------------
# Grafica
# -----------------------------------------------------------------------------

def build_data_graph(xs, ys, exs, eys, data_cfg):
    n = len(xs)
    gx = array.array('d', xs)
    gy = array.array('d', ys)
    gex = array.array('d', exs)
    gey = array.array('d', eys)
    g = ROOT.TGraphErrors(n, gx, gy, gex, gey)
    g.SetMarkerStyle(data_cfg.get("marker_style", 20))
    g.SetMarkerColor(data_cfg.get("marker_color", 1))
    g.SetMarkerSize(data_cfg.get("marker_size", 1.0))
    g.SetLineColor(data_cfg.get("marker_color", 1))
    g.SetTitle(data_cfg.get("title", "Data"))
    return g


def build_nsigma_graph(xs_data, nsigma_list, color):
    n = len(xs_data)
    gx = array.array('d', xs_data)
    gy = array.array('d', nsigma_list)
    g = ROOT.TGraph(n, gx, gy)
    g.SetMarkerStyle(20)
    g.SetMarkerColor(color)
    g.SetLineColor(color)
    g.SetMarkerSize(0.9)
    return g


def draw_main_pad(pad, data_graph, band_poly, center_line, band_cfg,
                   plot_cfg, chi2, ndof, x_min, x_max,
                   show_data=True, show_x_labels=False):
    """Se show_data=False, non disegna i dati, non mette la legend entry dei
    dati e non scrive il chi2 (perche' per quella banda non e' stato calcolato)."""
    pad.cd()
    pad.SetGrid(plot_cfg.get("grid", True), plot_cfg.get("grid", True))
    if plot_cfg.get("log_x", False):
        pad.SetLogx()
    if plot_cfg.get("log_y", False):
        pad.SetLogy()

    # frame per fissare assi e range.
    # Se ci sono i dati, il range y si basa sui dati; altrimenti sulla banda stessa.
    if show_data:
        y_vals = [data_graph.GetY()[i] for i in range(data_graph.GetN())]
    else:
        y_vals = [band_poly.GetY()[i] for i in range(band_poly.GetN())]
    y_lo = min(y_vals) * 0.9 if min(y_vals) >= 0 else min(y_vals) * 1.1
    y_hi = max(y_vals) * 1.1 if max(y_vals) >= 0 else max(y_vals) * 0.9
    frame = pad.DrawFrame(x_min, y_lo, x_max, y_hi)
    frame.GetXaxis().SetTitle(plot_cfg.get("x_title", "x"))
    frame.GetYaxis().SetTitle(plot_cfg.get("y_title", "y"))
    if not show_x_labels:
        frame.GetXaxis().SetLabelSize(0.0)  # le label le mette il pad nsigma sotto

    band_poly.Draw("F SAME")
    if center_line is not None:
        center_line.Draw("L SAME")
    if show_data:
        data_graph.Draw("P SAME")

    legend = ROOT.TLegend(plot_cfg.get("legend_x1", 0.55),
                           plot_cfg.get("legend_y1", 0.70),
                           plot_cfg.get("legend_x2", 0.89),
                           plot_cfg.get("legend_y2", 0.89))
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    if show_data:
        legend.AddEntry(data_graph, data_graph.GetTitle(), "p")
    legend.AddEntry(band_poly, band_cfg.get("title", band_cfg["name"]), "f")
    legend.Draw()

    chi2_text = None
    if show_data and chi2 is not None:
        ndof_safe = ndof if ndof > 0 else 1
        chi2_text = ROOT.TLatex()
        chi2_text.SetNDC()
        chi2_text.SetTextSize(0.045)
        chi2_text.DrawLatex(0.15, 0.85,
                             f"#chi^{{2}}/ndof = {chi2:.2f} / {ndof} = {chi2/ndof_safe:.2f}")

    pad.Update()
    return frame, legend, chi2_text


def draw_nsigma_pad(pad, nsigma_graph, plot_cfg, x_min, x_max, band_color):
    pad.cd()
    pad.SetGrid(plot_cfg.get("grid", True), plot_cfg.get("grid", True))
    if plot_cfg.get("log_x", False):
        pad.SetLogx()

    frame = pad.DrawFrame(x_min, -5.0, x_max, 5.0)
    frame.GetXaxis().SetTitle(plot_cfg.get("x_title", "x"))
    frame.GetYaxis().SetTitle(plot_cfg.get("nsigma_title", "n#sigma"))
    frame.GetYaxis().SetNdivisions(505)

    zero_line = ROOT.TLine(x_min, 0, x_max, 0)
    zero_line.SetLineStyle(2)
    zero_line.SetLineColor(ROOT.kBlack)
    zero_line.Draw("SAME")

    plus1 = ROOT.TLine(x_min, 3, x_max, 3)
    minus1 = ROOT.TLine(x_min, -3, x_max, -3)
    plus1.SetLineStyle(3)
    minus1.SetLineStyle(3)
    plus1.SetLineColor(ROOT.kGray + 2)
    minus1.SetLineColor(ROOT.kGray + 2)
    plus1.Draw("SAME")
    minus1.Draw("SAME")

    nsigma_graph.SetMarkerColor(band_color)
    nsigma_graph.SetLineColor(band_color)
    nsigma_graph.Draw("P SAME")

    pad.Update()
    return frame, zero_line, plus1, minus1


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main():
    cfg_path = sys.argv[1] if len(sys.argv) > 1 else "PlotBandsConfig.yaml"
    with open(cfg_path, "r") as f:
        cfg = yaml.safe_load(f)

    out_cfg = cfg.get("output", {})
    ROOT.gROOT.SetBatch(out_cfg.get("batch_mode", True))
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)

    outdir = out_cfg.get("outdir", "output")
    os.makedirs(outdir, exist_ok=True)

    # ---- dati -------------------------------------------------------------
    data_cfg = cfg["data"]
    xs_data, ys_data, exs_data, eys_data = get_data_points(data_cfg)
    data_graph = build_data_graph(xs_data, ys_data, exs_data, eys_data, data_cfg)

    global_obj_type = cfg.get("object_type", "TF1")
    scan_cfg = cfg.get("scan", {})
    x_min = scan_cfg.get("x_min", min(xs_data))
    x_max = scan_cfg.get("x_max", max(xs_data))
    n_points = scan_cfg.get("n_points", 200)

    plot_cfg = cfg.get("plot", {})
    bands_cfg = cfg["bands"]

    # ---- calcolo di tutte le bande -----------------------------------------
    results = []  # una entry per banda: dict con tutto il necessario al disegno
    for band_cfg in bands_cfg:
        type_a = band_cfg.get("object_type_a", global_obj_type)
        type_b = band_cfg.get("object_type_b", global_obj_type)

        obj_a = open_object(band_cfg["file_a"], band_cfg.get("canvas_a", band_cfg["object_a"]))
        if "canvas_a" in band_cfg:
            obj_a = obj_a.GetPrimitive(band_cfg["object_a"])

        obj_b = open_object(band_cfg["file_b"], band_cfg.get("canvas_b", band_cfg["object_b"]))
        if "canvas_b" in band_cfg:
            obj_b = obj_b.GetPrimitive(band_cfg["object_b"])

        xs_scan, centers_scan, halfw_scan = compute_band_scan(
            obj_a, obj_b, type_a, type_b, x_min, x_max, n_points)

        band_poly = make_band_polygon(
            xs_scan, centers_scan, halfw_scan,
            fill_color=band_cfg.get("fill_color", 2),
            fill_style=band_cfg.get("fill_style", 3004),
            line_color=band_cfg.get("line_color", None))

        center_line = None
        if band_cfg.get("center_line", True):
            center_line = make_center_line(
                xs_scan, centers_scan, band_cfg.get("line_color", band_cfg.get("fill_color", 2)))

        compare_to_data = band_cfg.get("compare_to_data", True)

        if compare_to_data:
            chi2, ndof, nsigma_list, center_data, halfw_data = compute_chi2_and_nsigma(
                xs_data, ys_data, eys_data, obj_a, obj_b, type_a, type_b)

            nsigma_graph = build_nsigma_graph(
                xs_data, nsigma_list, band_cfg.get("fill_color", 2))

            print(f"[PlotBands] {band_cfg['name']}: "
                  f"chi2 = {chi2:.3f}, ndof = {ndof}, chi2/ndof = {chi2/max(ndof,1):.3f}")
        else:
            chi2, ndof, nsigma_graph = None, None, None
            print(f"[PlotBands] {band_cfg['name']}: compare_to_data=false -> "
                  f"nessun confronto con i dati, nessun chi2/nsigma calcolato")

        results.append({
            "cfg": band_cfg,
            "band_poly": band_poly,
            "center_line": center_line,
            "chi2": chi2,
            "ndof": ndof,
            "nsigma_graph": nsigma_graph,
            "compare_to_data": compare_to_data,
        })

    # ---- disegno ------------------------------------------------------------
    canvases = []
    keep_alive = []  # per evitare garbage collection prematuro degli oggetti ROOT

    if plot_cfg.get("combined_canvas", True):
        n_bands = len(results)
        c_width = plot_cfg.get("canvas_width", 900)
        row_h = plot_cfg.get("canvas_height_per_band", 600)
        c = ROOT.TCanvas(out_cfg.get("canvas_name", "PlotBands"),
                          out_cfg.get("canvas_name", "PlotBands"),
                          c_width, row_h * n_bands)
        c.Divide(1, n_bands)
        for i, res in enumerate(results):
            outer_pad = c.cd(i + 1)
            compare = res["compare_to_data"]

            if compare:
                main_frac = plot_cfg.get("main_pad_fraction", 0.7)
                pad_main = ROOT.TPad(f"pad_main_{i}", "", 0, main_frac, 1, 1)
                pad_nsig = ROOT.TPad(f"pad_nsig_{i}", "", 0, 0, 1, main_frac)
                pad_main.SetBottomMargin(0.02)
                pad_nsig.SetTopMargin(0.02)
                pad_nsig.SetBottomMargin(0.30)
                pad_main.Draw()
                pad_nsig.Draw()

                objs = draw_main_pad(pad_main, data_graph, res["band_poly"],
                                      res["center_line"], res["cfg"], plot_cfg,
                                      res["chi2"], res["ndof"], x_min, x_max,
                                      show_data=True, show_x_labels=False)
                objs2 = draw_nsigma_pad(pad_nsig, res["nsigma_graph"], plot_cfg,
                                         x_min, x_max, res["cfg"].get("fill_color", 2))
                keep_alive.extend([pad_main, pad_nsig, objs, objs2])
            else:
                # niente confronto dati -> un solo pad a tutta altezza, senza nsigma
                pad_main = ROOT.TPad(f"pad_main_{i}", "", 0, 0, 1, 1)
                pad_main.SetBottomMargin(0.12)
                pad_main.Draw()

                objs = draw_main_pad(pad_main, data_graph, res["band_poly"],
                                      res["center_line"], res["cfg"], plot_cfg,
                                      res["chi2"], res["ndof"], x_min, x_max,
                                      show_data=False, show_x_labels=True)
                keep_alive.extend([pad_main, objs])

        c.Update()
        canvases.append((out_cfg.get("canvas_name", "PlotBands"), c))

    else:
        for i, res in enumerate(results):
            name = f"{out_cfg.get('canvas_name', 'PlotBands')}_{res['cfg']['name']}"
            c = ROOT.TCanvas(name, name,
                              plot_cfg.get("canvas_width", 900),
                              plot_cfg.get("canvas_height_per_band", 600))
            compare = res["compare_to_data"]

            if compare:
                main_frac = plot_cfg.get("main_pad_fraction", 0.7)
                pad_main = ROOT.TPad("pad_main", "", 0, main_frac, 1, 1)
                pad_nsig = ROOT.TPad("pad_nsig", "", 0, 0, 1, main_frac)
                pad_main.SetBottomMargin(0.02)
                pad_nsig.SetTopMargin(0.02)
                pad_nsig.SetBottomMargin(0.30)
                pad_main.Draw()
                pad_nsig.Draw()

                objs = draw_main_pad(pad_main, data_graph, res["band_poly"],
                                      res["center_line"], res["cfg"], plot_cfg,
                                      res["chi2"], res["ndof"], x_min, x_max,
                                      show_data=True, show_x_labels=False)
                objs2 = draw_nsigma_pad(pad_nsig, res["nsigma_graph"], plot_cfg,
                                         x_min, x_max, res["cfg"].get("fill_color", 2))
                keep_alive.extend([pad_main, pad_nsig, objs, objs2])
            else:
                pad_main = ROOT.TPad("pad_main", "", 0, 0, 1, 1)
                pad_main.SetBottomMargin(0.12)
                pad_main.Draw()

                objs = draw_main_pad(pad_main, data_graph, res["band_poly"],
                                      res["center_line"], res["cfg"], plot_cfg,
                                      res["chi2"], res["ndof"], x_min, x_max,
                                      show_data=False, show_x_labels=True)
                keep_alive.extend([pad_main, objs])

            c.Update()
            canvases.append((name, c))

    # ---- salvataggio ----------------------------------------------------------
    formats = out_cfg.get("save_formats", ["png"])
    image_formats = [f for f in formats if f.lower() != "root"]

    # formati immagine/vettoriali: un file per canvas
    for name, c in canvases:
        for fmt in image_formats:
            path = os.path.join(outdir, f"{name}.{fmt}")
            c.SaveAs(path)
            print(f"[PlotBands] Salvato: {path}")

    # formato root: tutti i canvas in un unico file
    if "root" in [f.lower() for f in formats]:
        root_file_name = out_cfg.get("root_file", f"{out_cfg.get('canvas_name', 'PlotBands')}.root")
        root_path = os.path.join(outdir, root_file_name)
        fout = ROOT.TFile.Open(root_path, "RECREATE")
        for name, c in canvases:
            c.Write(name)
        fout.Close()
        print(f"[PlotBands] Salvato (unico file root): {root_path} "
              f"({len(canvases)} canvas)")
 
 
if __name__ == "__main__":
    main()