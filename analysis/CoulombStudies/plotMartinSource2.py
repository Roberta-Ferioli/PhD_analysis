#!/usr/bin/env python3
"""
script.py
=========
Confronta 6 file .dat raggruppati per 2 valori di ctau e 3 valori di z (0,1,2).

Formato atteso di ogni file .dat:
    colonna 0 : x
    colonna 1 : y della funzione 1
    colonna 2 : y della funzione 2
    colonna 3 : y della funzione 3
    colonna 4 : y della funzione 4
    colonna 5 : y della funzione 5

Per ogni valore di ctau viene prodotto:
    1) un canvas con il confronto della funzione 5 tra z=0,1,2
    2) un canvas 2x2 (4 pad) con il confronto delle funzioni 1,2,3,4
       (una per pad) tra z=0,1,2

Per ogni valore di z viene prodotto lo stesso tipo di canvas, ma con il
confronto tra i 2 valori di ctau.

Convenzione colori/stili (coerente su tutti i canvas):
    - colore  -> associato al valore di z (kRed, kBlue, kGreen+2)
    - stile   -> associato al valore di ctau (linea intera per il primo
                 ctau, tratteggiata per il secondo ctau)

Tutti i canvas vengono salvati in output.root.

MODIFICA SOLO LA SEZIONE "CONFIGURAZIONE" QUI SOTTO per adattare lo script
ai tuoi file/etichette reali.
"""

import os
import sys
from array import array

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


# ============================================================
# CONFIGURAZIONE (modifica qui i nomi dei file e le etichette)
# ============================================================

# Etichette dei 2 valori di ctau (usate per nomi/titoli dei canvas)
CTAU_LABELS = ["5fm", "25fm"]

# Etichette dei 3 valori di z (fissi: 0,1,2)
Z_LABELS = ["0", "1", "2"]

FUNC_names = ["Prim-Prim-Prim", "Prim-Reso-Reso", "Prim-Prim-Reso", "Reso-Reso-Reso", "Total"]

# Mappa (indice_ctau, indice_z) -> percorso file .dat
# indice_ctau: 0 -> CTAU_LABELS[0], 1 -> CTAU_LABELS[1]
# indice_z:    0 -> z=0, 1 -> z=1, 2 -> z=2
FILES = {
    (0, 0): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition5fmZ=0.dat",
    (0, 1): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition5fmZ=1.dat",
    (0, 2): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition5fmZ=2.dat",
    (1, 0): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition25fmZ=0.dat",
    (1, 1): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition25fmZ=1.dat",
    (1, 2): "/home/feriorob/data/CoulombStudies/pi+pi+pi+_3BSourceDecomposition25fmZ=2.dat",
}

OUTPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/ComparisonMartin_Zdep.root"

# Numero di funzioni y presenti (colonne 1..N_FUNCS del file)
N_FUNCS = 5

# ============================================================
# FINE CONFIGURAZIONE
# ============================================================


# Colore per ogni valore di z
Z_COLORS = {0: ROOT.kRed + 1, 1: ROOT.kBlue + 1, 2: ROOT.kGreen + 2}

# Stile linea per ogni valore di ctau: intera per il primo, tratteggiata per il secondo
CTAU_STYLES = {0: 1, 1: 2}  # 1 = kSolid, 2 = kDashed


def load_columns(filename):
    """Legge un file .dat a colonne numeriche e restituisce una lista di
    liste, una per colonna (senza usare numpy, solo libreria standard)."""
    columns = None
    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            values = [float(v) for v in line.split()]
            if columns is None:
                columns = [[] for _ in values]
            for i, v in enumerate(values):
                columns[i].append(v)
    if columns is None:
        raise ValueError(f"Nessun dato letto da {filename}")
    return columns


def make_graph(x_vals, y_vals, name, title, color, style):
    """Crea un TGraph con nome/titolo/colore/stile impostati."""
    n = len(x_vals)
    x_arr = array("d", x_vals)
    y_arr = array("d", y_vals)
    g = ROOT.TGraph(n, x_arr, y_arr)
    g.SetName(name)
    g.SetTitle(title)
    g.SetLineColor(color)
    g.SetLineStyle(style)
    g.SetLineWidth(2)
    g.SetMarkerColor(color)
    g.SetMarkerStyle(20)
    g.SetMarkerSize(0.0)  # solo linee, niente marker visibili
    return g


def build_all_graphs(data):
    """Costruisce tutti i TGraph necessari.

    Ritorna un dizionario:
        graphs[(ctau_idx, z_idx, func_idx)] = TGraph
    func_idx va da 1 a N_FUNCS (corrisponde alla colonna del file).
    """
    graphs = {}
    for (ctau_idx, z_idx), columns in data.items():
        x = columns[0]
        for func_idx in range(1, N_FUNCS + 1):
            y = columns[func_idx]
            name = f"cut{CTAU_LABELS[ctau_idx]}fm_z{Z_LABELS[z_idx]}_{FUNC_names[func_idx-1]}"
            title = (
                f"Funzione {func_idx} - ctau={CTAU_LABELS[ctau_idx]}, "
                f"z={Z_LABELS[z_idx]}"
            )
            color = Z_COLORS[z_idx]
            style = CTAU_STYLES[ctau_idx]
            graphs[(ctau_idx, z_idx, func_idx)] = make_graph(
                x, y, name, title, color, style
            )
    return graphs


def make_legend(entries):
    """entries: lista di tuple (graph, label)."""
    leg = ROOT.TLegend(0.65, 0.70, 0.89, 0.89)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    for g, label in entries:
        leg.AddEntry(g, label, "l")
    return leg


def graph_range(g):
    """Ritorna (xmin, xmax, ymin, ymax) per un TGraph usando solo gli
    accessor grezzi GetX()/GetY() (nessuna logica di painting coinvolta)."""
    n = g.GetN()
    xs = [g.GetX()[i] for i in range(n)]
    ys = [g.GetY()[i] for i in range(n)]
    return min(xs), max(xs), min(ys), max(ys)


def combined_range(graphs):
    """Calcola il range complessivo (x,y) su piu' TGraph, con un margine
    extra in alto per lasciare spazio alla legenda."""
    xmins, xmaxs, ymins, ymaxs = [], [], [], []
    for g in graphs:
        xmin, xmax, ymin, ymax = graph_range(g)
        xmins.append(xmin)
        xmaxs.append(xmax)
        ymins.append(ymin)
        ymaxs.append(ymax)
    xmin, xmax = min(xmins), max(xmaxs)
    ymin, ymax = min(ymins), max(ymaxs)
    yspan = ymax - ymin
    if yspan == 0:
        yspan = 1.0
    return xmin, xmax, ymin - 0.1 * yspan, ymax + 0.2 * yspan


def draw_overlay(pad, graphs_with_labels, title):
    """Disegna su un pad piu' TGraph sovrapposti usando un frame esplicito
    (TH1F via DrawFrame) invece di TMultiGraph, per evitare un bug noto di
    ROOT (TMultiGraph::GetHistogram/GetXaxis) che causa crash in batch mode.
    graphs_with_labels: lista di (graph, label).
    """
    pad.cd()
    graphs = [g for g, _ in graphs_with_labels]
    xmin, xmax, ymin, ymax = combined_range(graphs)

    frame = pad.DrawFrame(xmin, ymin, xmax, ymax)
    frame.SetTitle(title)
    frame.GetXaxis().SetTitle("Q_{3} (MeV/c)")
    frame.GetYaxis().SetTitle("C_{#pi^{+}#pi^{+}#pi^{+}}(Q_{3})")

    for g, _ in graphs_with_labels:
        g.Draw("L SAME")

    leg = make_legend(graphs_with_labels)
    leg.Draw()

    # Manteniamo un riferimento vivo per evitare garbage collection di ROOT
    pad._objects_keepalive = (frame, leg)
    return frame, leg


def canvas_func5_vs_z(ctau_idx, graphs):
    """Canvas 1 per un dato ctau: confronto funzione 5 tra z=0,1,2."""
    name = f"cut{CTAU_LABELS[ctau_idx]}fm_{FUNC_names[N_FUNCS-1]}_vs_z"
    title = f"Confronto funzione {FUNC_names[N_FUNCS-1]} tra z=0,1,2 (ctau={CTAU_LABELS[ctau_idx]})"
    c = ROOT.TCanvas(name, title, 800, 600)
    entries = []
    for z_idx in range(3):
        g = graphs[(ctau_idx, z_idx, N_FUNCS)]
        entries.append((g, f"z={Z_LABELS[z_idx]}"))
    draw_overlay(c, entries, title)
    return c


def canvas_func1to4_vs_z(ctau_idx, graphs):
    """Canvas 2 per un dato ctau: 4 pad con funzioni 1-4, confronto tra z."""
    name = f"cut{CTAU_LABELS[ctau_idx]}fm_{FUNC_names[0]}_to_{FUNC_names[3]}_vs_z"
    title = f"Confronto funzioni 1-4 tra z=0,1,2 (ctau={CTAU_LABELS[ctau_idx]})"
    c = ROOT.TCanvas(name, title, 1000, 800)
    c.Divide(2, 2)
    for func_idx in range(1, 5):  # funzioni 1,2,3,4
        pad = c.cd(func_idx)
        entries = []
        for z_idx in range(3):
            g = graphs[(ctau_idx, z_idx, func_idx)]
            entries.append((g, f"z={Z_LABELS[z_idx]}"))
        pad_title = f"Funzione {FUNC_names[func_idx-1]} - ctau={CTAU_LABELS[ctau_idx]}"
        draw_overlay(pad, entries, pad_title)
    return c


def canvas_func5_vs_ctau(z_idx, graphs):
    """Canvas 1 per un dato z: confronto funzione 5 tra i 2 ctau."""
    name = f"{FUNC_names[N_FUNCS-1]}_vs_ctau_Z={Z_LABELS[z_idx]}"
    title = f"Confronto funzione {FUNC_names[N_FUNCS-1]} tra ctau (z={Z_LABELS[z_idx]})"
    c = ROOT.TCanvas(name, title, 800, 600)
    entries = []
    for ctau_idx in range(2):
        g = graphs[(ctau_idx, z_idx, N_FUNCS)]
        entries.append((g, f"ctau={CTAU_LABELS[ctau_idx]}"))
    draw_overlay(c, entries, title)
    return c


def canvas_func1to4_vs_ctau(z_idx, graphs):
    """Canvas 2 per un dato z: 4 pad con funzioni 1-4, confronto tra ctau."""
    name = f"{FUNC_names[0]}_to_{FUNC_names[3]}_vs_ctau_Z={Z_LABELS[z_idx]}"
    title = f"Confronto funzioni 1-4 tra ctau (z={Z_LABELS[z_idx]})"
    c = ROOT.TCanvas(name, title, 1000, 800)
    c.Divide(2, 2)
    for func_idx in range(1, 5):
        pad = c.cd(func_idx)
        entries = []
        for ctau_idx in range(2):
            g = graphs[(ctau_idx, z_idx, func_idx)]
            entries.append((g, f"ctau={CTAU_LABELS[ctau_idx]}"))
        pad_title = f"Funzione {FUNC_names[func_idx-1]} - z={Z_LABELS[z_idx]}"
        draw_overlay(pad, entries, pad_title)
    return c


def main():
    # 1) Caricamento dati
    data = {}
    for key, filename in FILES.items():
        if not os.path.isfile(filename):
            sys.exit(f"ERRORE: file non trovato: {filename}")
        columns = load_columns(filename)
        if len(columns) < N_FUNCS + 1:
            sys.exit(
                f"ERRORE: {filename} ha {len(columns)} colonne, "
                f"ne servono almeno {N_FUNCS + 1}"
            )
        data[key] = columns

    # 2) Costruzione di tutti i TGraph
    graphs = build_all_graphs(data)

    # 3) Costruzione canvas
    canvases = []

    # Per ogni ctau: confronto tra z
    for ctau_idx in range(2):
        canvases.append(canvas_func5_vs_z(ctau_idx, graphs))
        canvases.append(canvas_func1to4_vs_z(ctau_idx, graphs))

    # Per ogni z: confronto tra ctau
    for z_idx in range(3):
        canvases.append(canvas_func5_vs_ctau(z_idx, graphs))
        canvases.append(canvas_func1to4_vs_ctau(z_idx, graphs))

    # 4) Salvataggio in output.root
    fout = ROOT.TFile(OUTPUT_FILE, "RECREATE")
    for c in canvases:
        c.Write()
    fout.Close()

    print(f"Fatto. {len(canvases)} canvas salvati in '{OUTPUT_FILE}'.")


if __name__ == "__main__":
    main()