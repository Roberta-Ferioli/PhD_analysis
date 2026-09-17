#!/usr/bin/env python3
"""
compare_histos.py

Legge N istogrammi da N file ROOT (anche annidati in cartelle interne),
li normalizza (opzionale), li plotta sullo stesso canvas con colori diversi
e, opzionalmente, aggiunge un pannello con uno o più rapporti bin-per-bin
tra le coppie di istogrammi che scegli tu nel config.

Uso:
    python3 compare_histos.py config.yaml
"""

import sys
import yaml
import ROOT


def get_root_color(name):
    """Converte una stringa tipo 'kBlue+1' in un codice colore ROOT."""
    name = str(name).strip()
    if "+" in name:
        base, offset = name.split("+")
        return getattr(ROOT, base) + int(offset)
    if "-" in name:
        base, offset = name.split("-")
        return getattr(ROOT, base) - int(offset)
    return getattr(ROOT, name)


def load_histogram(filename, histpath):
    f = ROOT.TFile.Open(filename)
    if not f or f.IsZombie():
        sys.exit(f"Errore: impossibile aprire il file '{filename}'")

    h = f.Get(histpath)
    if not h:
        sys.exit(f"Errore: istogramma '{histpath}' non trovato in '{filename}'")

    h.SetDirectory(0)  # stacca l'istogramma dal file cosi' sopravvive alla chiusura
    f.Close()
    return h


def style_hist(h, cfg):
    h.SetLineColor(get_root_color(cfg["color"]))
    h.SetMarkerColor(get_root_color(cfg["color"]))
    h.SetLineWidth(cfg.get("line_width", 2))
    h.SetLineStyle(cfg.get("line_style", 1))
    marker_style = cfg.get("marker_style", 0)
    if marker_style:
        h.SetMarkerStyle(marker_style)


def main():
    if len(sys.argv) < 2:
        sys.exit("Uso: python3 compare_histos.py config.yaml")

    with open(sys.argv[1], "r") as f:
        cfg = yaml.safe_load(f)

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(1 if cfg["style"].get("stat_box", False) else 0)

    hist_cfgs = cfg["histograms"]
    if len(hist_cfgs) < 1:
        sys.exit("Errore: la lista 'histograms' nel config e' vuota")

    # --- Caricamento, rebinning, normalizzazione, stile ---
    histos = {}  # name -> TH1
    normalize = cfg.get("normalize", True)

    for hcfg in hist_cfgs:
        name = hcfg["name"]
        h = load_histogram(hcfg["file"], hcfg["path"])
        h = h.Clone(f"{name}_clone")

        rebin = hcfg.get("rebin", 1)
        if rebin and rebin != 1:
            h.Rebin(rebin)

        if normalize and h.Integral() != 0:
            h.Scale(1.0 / h.Integral())

        style_hist(h, hcfg)
        h.SetTitle("")

        histos[name] = h

    first_h = histos[hist_cfgs[0]["name"]]

    axis_cfg = cfg["style"].get("axis", {})
    if axis_cfg.get("x_title"):
        first_h.GetXaxis().SetTitle(axis_cfg["x_title"])
    if axis_cfg.get("y_title"):
        first_h.GetYaxis().SetTitle(axis_cfg["y_title"])

    # --- Rapporti richiesti ---
    ratio_cfgs = cfg.get("ratios", []) or []
    plot_ratio = cfg.get("plot_ratio", True) and len(ratio_cfgs) > 0

    # --- Canvas e pad ---
    canvas_cfg = cfg["style"]["canvas"]
    c1 = ROOT.TCanvas("c1", canvas_cfg.get("title", "Confronto istogrammi"),
                       canvas_cfg.get("width", 800), canvas_cfg.get("height", 800))

    if plot_ratio:
        pad1 = ROOT.TPad("pad1", "pad1", 0, 0.3, 1, 1.0)
        pad1.SetBottomMargin(0.02)
        pad1.Draw()

        pad2 = ROOT.TPad("pad2", "pad2", 0, 0.0, 1, 0.3)
        pad2.SetTopMargin(0.02)
        pad2.SetBottomMargin(0.3)
        pad2.Draw()

        pad1.cd()
        first_h.GetXaxis().SetLabelSize(0)
    else:
        c1.cd()

    # --- Disegno di tutti gli istogrammi sullo stesso pad ---
    legend_cfg = cfg["style"]["legend"]
    legend = ROOT.TLegend(legend_cfg.get("x1", 0.65), legend_cfg.get("y1", 0.70),
                           legend_cfg.get("x2", 0.88), legend_cfg.get("y2", 0.88))
    legend.SetBorderSize(legend_cfg.get("border_size", 0))

    draw_opt = "HIST"
    for hcfg in hist_cfgs:
        h = histos[hcfg["name"]]
        h.Draw(draw_opt)
        draw_opt = "HIST SAME"
        legend.AddEntry(h, hcfg.get("legend_label", hcfg["name"]), "l")

    legend.Draw()

    # --- Pannello ratio opzionale, con una o più curve di rapporto ---
    if plot_ratio:
        panel_cfg = cfg.get("ratio_panel", {})
        ratio_histos = []

        for i, rcfg in enumerate(ratio_cfgs):
            num_name = rcfg["numerator"]
            den_name = rcfg["denominator"]

            if num_name not in histos:
                sys.exit(f"Errore: numeratore '{num_name}' non definito in 'histograms'")
            if den_name not in histos:
                sys.exit(f"Errore: denominatore '{den_name}' non definito in 'histograms'")

            hratio = histos[num_name].Clone(f"ratio_{num_name}_{den_name}")
            hratio.Divide(histos[den_name])

            hratio.SetLineColor(get_root_color(rcfg.get("color", "kBlack")))
            hratio.SetMarkerColor(get_root_color(rcfg.get("color", "kBlack")))
            hratio.SetMarkerStyle(rcfg.get("marker_style", 20))
            hratio.SetTitle("")

            ratio_histos.append((hratio, rcfg.get("legend_label", f"{num_name}/{den_name}")))

        pad2.cd()

        first_ratio = ratio_histos[0][0]
        first_ratio.GetYaxis().SetTitle(panel_cfg.get("y_axis_title", "Rapporto"))
        first_ratio.GetYaxis().SetNdivisions(505)
        first_ratio.GetYaxis().SetTitleSize(0.10)
        first_ratio.GetYaxis().SetTitleOffset(0.4)
        first_ratio.GetYaxis().SetLabelSize(0.09)
        first_ratio.GetXaxis().SetTitleSize(0.11)
        first_ratio.GetXaxis().SetLabelSize(0.10)

        y_min = panel_cfg.get("y_min")
        y_max = panel_cfg.get("y_max")
        if y_min is not None and y_max is not None:
            first_ratio.GetYaxis().SetRangeUser(y_min, y_max)

        first_ratio.Draw("EP")
        for hratio, _ in ratio_histos[1:]:
            hratio.Draw("EP SAME")

        ref_val = panel_cfg.get("ref_line", 1.0)
        line = ROOT.TLine(first_ratio.GetXaxis().GetXmin(), ref_val,
                           first_ratio.GetXaxis().GetXmax(), ref_val)
        line.SetLineStyle(2)
        line.SetLineColor(ROOT.kGray + 2)
        line.Draw("same")

        if panel_cfg.get("show_legend", True) and len(ratio_histos) > 1:
            rleg = ROOT.TLegend(0.15, 0.75, 0.5, 0.95)
            rleg.SetBorderSize(0)
            rleg.SetTextSize(0.08)
            rleg.SetNColumns(min(len(ratio_histos), 2))
            for hratio, label in ratio_histos:
                rleg.AddEntry(hratio, label, "lp")
            rleg.Draw()

    c1.cd()
    c1.Update()

    outname = cfg.get("output", "confronto.png")
    c1.SaveAs(outname)
    print(f"Salvato: {outname}")


if __name__ == "__main__":
    main()