#!/usr/bin/env python3
"""
Plot di r0 e PrimFracSquared vs kT a partire dai file .yml dei fit.
Due subpad nello stesso canvas, una serie per ogni lista di file,
più serie extra opzionali lette da file di testo (x, y).
Tutta la configurazione sta nella sezione CONFIG qui sotto.

Uso:
    python plot_rp_vs_kt.py
"""
import re
import sys

import yaml
import ROOT

# =====================================================================
# CONFIG  <-- modifica solo questa parte
# =====================================================================

FILE_LISTS = [
    [   # lista 1
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT1_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT2_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT3_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT4_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT5_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT6_singlegaus_results.yml",
    ],
    [   # lista 2
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT1_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT2_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT3_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT4_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT5_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_oc_kT6_singlegaus_results.yml",
    ],
    [   # lista 3
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT1_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT2_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT3_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT4_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT5_singlegaus_results.yml",
        "/home/feriorob/coulomb3b/fits/singlegaus_v2/FitCF_sc_kT6_singlegaus_results.yml",
    ],
      [   # lista 3
            "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT1_singlegaus_2_results.yml",
            "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT2_singlegaus_2_results.yml",
            "/home/feriorob/coulomb3b/fits/singlegaus_comb_samekt_v2/FitCF_kT3_singlegaus_2_results.yml",
        ],
]

LABELS = ["Combined", "Mixed charge", "Same Charge","Combined free frac"]

# Bordi dei bin di kT in GeV/c (N+1 valori per N bin)
KT_EDGES = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
 
NO_XERR = False   # True = niente barre di errore in x
DX = 0            # shift in x (GeV/c) tra liste diverse, 0 per disattivarlo

# Variabili da plottare: (nome del parametro nel yml, esattamente come scritto; titolo asse y)
# Il bin di kT viene ricavato dal nome del file (..._kT<n>_...).
VARIABLES = [
    ("r0",              "r_{0} (fm)"),
    ("PrimFracSquared", "PrimFrac^{2}"),
]

# Un colore e un marker per lista
COLORS  = [ROOT.kRed, ROOT.kOrange, ROOT.kBlue, ROOT.kGreen + 2, ROOT.kViolet + 1]
MARKERS = [20, 21, 33, 22, 23]

# Serie extra da file di testo (x, y senza errori). Una voce per file.
# "variable"  = in quale pad disegnarla (uno dei nomi in VARIABLES)
# "divide_by" = (opzionale) ogni y viene divisa per questo valore
CSV_SERIES = [
    dict(
        file="/home/feriorob/PhD_analysis/analysis/CoulombStudies/Run1Rad.csv",
        variable="r0",
        label="Run1 r_{0}",
        color=ROOT.kBlack,
        marker=22,
    ),
    dict(
        file="/home/feriorob/PhD_analysis/analysis/CoulombStudies/Run1Lambda.csv",
        variable="PrimFracSquared",
        label="Run1 PrimFrac^{2}",
        color=ROOT.kBlack,
        marker=22,
        divide_by=0.85 * 0.93,
    ),
]

OUT_ROOT = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/Radii_vsKT_SingleGauss2.root"
OUT_PNG = None    # es. "Radii_vsKT.png" per salvare anche un'immagine

# =====================================================================
# FINE CONFIG
# =====================================================================

KT_BINS = {i + 1: (KT_EDGES[i], KT_EDGES[i + 1]) for i in range(len(KT_EDGES) - 1)}


def read_file(fname, varname):
    """Ritorna lista con al più un dict (kt, val, err) per il parametro varname.
    L'indice di kT viene preso dal nome del file (..._kT<n>_...)."""
    m = re.search(r"kT(\d+)", fname.split("/")[-1])
    if not m:
        print(f"[WARN] {fname}: nessun kT<n> nel nome del file, salto")
        return []
    i = int(m.group(1))
    if i not in KT_BINS:
        print(f"[WARN] {fname}: kT{i} non coperto da KT_EDGES, salto")
        return []

    with open(fname) as fh:
        data = yaml.safe_load(fh)
    params = data["params"]
    if varname not in params:
        print(f"[WARN] {fname}: manca {varname}, salto")
        return []

    return [dict(kt=i, val=params[varname]["value"], err=params[varname]["error"])]


def read_csv(fname):
    """Ritorna lista di (x, y) dalle prime due colonne del file.
    Separatori accettati: tab, spazi, virgola, punto e virgola."""
    pts = []
    with open(fname) as fh:
        for line in fh:
            row = [t for t in re.split(r"[,;\s]+", line.strip()) if t]
            if len(row) < 2:
                continue
            try:
                pts.append((float(row[0]), float(row[1])))
            except ValueError:
                continue  # intestazione o riga non numerica
    return sorted(pts)


def style_graph(g, color, marker, size=1.3):
    g.SetMarkerStyle(marker)
    g.SetMarkerSize(size)
    g.SetMarkerColor(color)
    g.SetLineColor(color)


def main():
    lists = FILE_LISTS
    labels = list(LABELS) + [f"list {j+1}" for j in range(len(LABELS), len(lists))]

    if len(lists) > min(len(MARKERS), len(COLORS)):
        sys.exit(f"Troppe liste (max {min(len(MARKERS), len(COLORS))}).")

    ROOT.gStyle.SetOptStat(0)
    c = ROOT.TCanvas("c", "r0 e PrimFracSquared vs kT", 1400, 650)
    c.Divide(len(VARIABLES), 1)

    var_names = [var for var, _ in VARIABLES]

    # graphs[v][j] = TGraphErrors della variabile v, lista j
    graphs = [[] for _ in VARIABLES]
    # csv_graphs[v] = lista di (TGraph, label) da disegnare nel pad v
    csv_graphs = [[] for _ in VARIABLES]
    all_x = []
    all_y = [[] for _ in VARIABLES]

    # ---- serie da file di testo (opzionali) ----
    for k, s in enumerate(CSV_SERIES):
        if s["variable"] not in var_names:
            sys.exit(f"CSV_SERIES[{k}]: variabile '{s['variable']}' non è in VARIABLES.")
        v = var_names.index(s["variable"])
        pts = read_csv(s["file"])
        if not pts:
            print(f"[WARN] {s['file']}: nessun punto valido letto")
            continue
        g = ROOT.TGraph()
        g.SetName(f"g_{s['variable']}_csv{k+1}")
        style_graph(g, s["color"], s["marker"])
        div = s.get("divide_by", 1.0)
        for x, y in pts:
            y = y / div
            g.SetPoint(g.GetN(), x, y)
            all_x.append(x)
            all_y[v].append(y)
        csv_graphs[v].append((g, s["label"]))

    # ---- serie dai file yml ----
    for v, (var, _) in enumerate(VARIABLES):
        for j, files in enumerate(lists):
            shift = (j - 0.5 * (len(lists) - 1)) * DX

            g = ROOT.TGraphErrors()
            g.SetName(f"g_{var}_list{j+1}")
            style_graph(g, COLORS[j], MARKERS[j])

            rows = []
            for fname in files:
                rows += read_file(fname, var)
            rows.sort(key=lambda r: r["kt"])

            for r in rows:
                lo, hi = KT_BINS[r["kt"]]
                x = 0.5 * (lo + hi) + shift
                ex = 0.0 if NO_XERR else 0.5 * (hi - lo)
                n = g.GetN()
                g.SetPoint(n, x, r["val"])
                g.SetPointError(n, ex, r["err"])
                all_x += [x - ex, x + ex]
                all_y[v].append(r["val"] + r["err"])

            graphs[v].append(g)

    if not any(all_y):
        sys.exit("Nessun parametro trovato nei file.")

    # ---- disegno ----
    for v, (var, ytitle) in enumerate(VARIABLES):
        pad = c.cd(v + 1)
        pad.SetLeftMargin(0.13)
        ymax = 1.25 * max(all_y[v]) if all_y[v] else 1.0
        frame = pad.DrawFrame(min(all_x) - 0.05, 0, max(all_x) + 0.05, ymax,
                              f";k_{{T}} (GeV/#it{{c}});{ytitle}")
        frame.GetYaxis().SetTitleOffset(1.4)

        for g in graphs[v]:
            g.Draw("P SAME")
        for g, _ in csv_graphs[v]:
            g.Draw("P SAME")

        # legenda in ogni pad
        leg = ROOT.TLegend(0.17, 0.68, 0.60, 0.88)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        for j, g in enumerate(graphs[v]):
            leg.AddEntry(g, labels[j], "pe")
        for g, lab in csv_graphs[v]:
            leg.AddEntry(g, lab, "p")
        leg.Draw()
        ROOT.SetOwnership(leg, False)  # evita che il garbage collector la distrugga

    c.Update()
    if OUT_PNG:
        c.SaveAs(OUT_PNG)

    # ---- output ----
    fout = ROOT.TFile(OUT_ROOT, "RECREATE")
    for v in range(len(VARIABLES)):
        for g in graphs[v]:
            g.Write()
        for g, _ in csv_graphs[v]:
            g.Write()
    c.Write()
    fout.Close()
    print(f"[INFO] Output scritto in {OUT_ROOT}")


if __name__ == "__main__":
    main()