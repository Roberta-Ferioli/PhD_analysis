#!/usr/bin/env python3
"""
3B_Band_CF_sys.py

Per ogni canale (SC, MC):
  - legge i dati sperimentali (TGraph)
  - legge n modelli (TGraph da file ROOT oppure colonna di un .dat di Martin)
  - corregge i modelli:  y_corr = norm * ((1 - lambdaFlat) * y + lambdaFlat)
  - flat:                y_flat = norm * lambdaFlat
  - per ogni punto i dei dati prende l'i-esimo punto di tutti i modelli e calcola min/max
    (modelli originali, modelli corretti, flat)
  - disegna un canvas diviso in due (SC | MC) con dati + 3 bande + legenda
"""
import sys
import ROOT
from ROOT import (TFile, TGraph, TGraphErrors, TCanvas, TLegend, TLatex,
                  kBlack, kRed, kAzure, kGreen)

ROOT.gROOT.SetBatch(True)   # metti False se vuoi vedere il canvas a schermo

# ============================================================================
# CONFIGURAZIONE (da adattare)
# ============================================================================
NORM = 1.0                       # normalizzazione della CF (come nella macro)
XSCALE_DATA = 1000.0             # x dei dati: GeV -> MeV (come nella macro: *1000)
XSCALE_MODEL = 1.0               # x dei modelli (nei .dat sono gia' in MeV)

OUT_ROOT = "3B_Band_CF_sys.root"

DATA_FILE = "/home/feriorob/data/CoulombStudies/pipiRun1data.root"
MARTIN_DIR = "/home/feriorob/data/CoulombStudies/MartinData_September/"

# lambdaFlat = 1 - lambdaGen3B, con lambdaGen3B = (lambdaGenData*(1-f)^2)^1.5
LAMBDA_GEN_DATA = 0.8
def lambda_flat_3b(frac_res):
    return 1.0 - (LAMBDA_GEN_DATA * (1.0 - frac_res) ** 2) ** 1.5

LF_5FM  = lambda_flat_3b(0.122)
LF_25FM = lambda_flat_3b(0.0342)

# Ogni modello: sorgente + lambda_flat.
#   - da .dat di Martin:  {"file": "...dat", "col": 0, "lambda_flat": ...}   (col = 0 -> prima y)
#   - da file ROOT:       {"file": "...root", "graph": "nome/del/TGraph", "lambda_flat": ...}
CONFIG = {
    "SC": {
        "title": "#pi^{-}#pi^{-}#pi^{-} #oplus #pi^{+}#pi^{+}#pi^{+}",
        "ylabel": "C_{#pi^{+}#pi^{+}#pi^{+}}(Q_{3})",
        "data_graph": "Table 6/Graph1D_y1",
        "models": [
            {"file": MARTIN_DIR + "C3p_5.dat",  "col": 0, "lambda_flat": LF_5FM},
            {"file": MARTIN_DIR + "C3p_25.dat", "col": 0, "lambda_flat": LF_25FM},
            # aggiungi altri modelli qui
        ],
    },
    "MC": {
        "title": "#pi^{+}#pi^{+}#pi^{-} #oplus #pi^{-}#pi^{-}#pi^{+}",
        "ylabel": "C_{#pi^{+}#pi^{+}#pi^{-}}(Q_{3})",
        "data_graph": "Table 12/Graph1D_y1",
        "models": [
            {"file": MARTIN_DIR + "C2p1m_5.dat",  "col": 0, "lambda_flat": LF_5FM},
            {"file": MARTIN_DIR + "C2p1m_25.dat", "col": 0, "lambda_flat": LF_25FM},
        ],
    },
}

Y_RANGE = (0.0, 2.5)
X_RANGE = (0.0, 100.0)           # in MeV/c: adatta al tuo range di Q3

# stile delle bande: (colore, trasparenza)
STYLE_ORIG = (kRed,       0.35)
STYLE_CORR = (kAzure + 1, 0.35)
STYLE_FLAT = (kGreen + 1, 0.35)

_keep = []   # tiene vivi gli oggetti ROOT (il garbage collector di Python li cancellerebbe)


# ============================================================================
# Lettura input
# ============================================================================
def read_dat_column(path, col, nheader=4, ncols=8):
    """Legge un .dat di Martin: 4 righe di header, poi x, y1..y8. Ritorna TGraph (x, y[col])."""
    xs, ys = [], []
    with open(path) as f:
        for _ in range(nheader):
            f.readline()
        for line in f:
            parts = line.split()
            if len(parts) < ncols + 1:
                continue
            xs.append(float(parts[0]))
            ys.append(float(parts[1 + col]))
    g = TGraph(len(xs))
    for i, (x, y) in enumerate(zip(xs, ys)):
        g.SetPoint(i, x, y)
    return g


def load_model(spec):
    path = spec["file"]
    if path.endswith(".dat"):
        return read_dat_column(path, spec.get("col", 0))
    f = TFile.Open(path, "READ")
    if not f or f.IsZombie():
        sys.exit("ERRORE: impossibile aprire " + path)
    g = f.Get(spec["graph"])
    if not g:
        sys.exit("ERRORE: grafico %s non trovato in %s" % (spec["graph"], path))
    g = g.Clone()
    _keep.append(f)
    return g


def load_data(data_file, graph_name):
    """Ritorna liste x, ex, y, ey dei dati, con x gia' scalato in MeV."""
    f = TFile.Open(data_file, "READ")
    if not f or f.IsZombie():
        sys.exit("ERRORE: impossibile aprire " + data_file)
    g = f.Get(graph_name)
    if not g:
        sys.exit("ERRORE: grafico %s non trovato in %s" % (graph_name, data_file))
    n = g.GetN()
    xs  = [g.GetX()[i] * XSCALE_DATA for i in range(n)]
    ys  = [g.GetY()[i] for i in range(n)]
    exs = [g.GetErrorX(i) * XSCALE_DATA for i in range(n)]
    eys = [g.GetErrorY(i) for i in range(n)]   # funziona per TGraphErrors e AsymmErrors
    f.Close()
    return xs, exs, ys, eys


# ============================================================================
# Calcolo delle bande
# ============================================================================
def model_value(g, i, x, n_data):
    """i-esimo punto del modello se ha lo stesso numero di punti dei dati,
    altrimenti interpolazione alla x del dato."""
    if g.GetN() == n_data:
        return g.GetY()[i]
    return g.Eval(x / XSCALE_MODEL)


def compute_bands(xs, models):
    """models: lista di (TGraph, lambda_flat).
    Ritorna dict con (lo, hi) per 'orig', 'corr', 'flat'."""
    n = len(xs)
    bands = {k: ([0.0] * n, [0.0] * n) for k in ("orig", "corr", "flat")}
    for i in range(n):
        orig, corr, flat = [], [], []
        for g, lf in models:
            y = model_value(g, i, xs[i], n)
            orig.append(y)
            corr.append(NORM * ((1.0 - lf) * y + lf))
            flat.append(NORM * lf)
        for key, vals in (("orig", orig), ("corr", corr), ("flat", flat)):
            bands[key][0][i] = min(vals)
            bands[key][1][i] = max(vals)
    return bands


def band_graph(xs, lo, hi, style):
    """Poligono chiuso: andata sul bordo alto, ritorno sul bordo basso."""
    n = len(xs)
    g = TGraph(2 * n)
    for i in range(n):
        g.SetPoint(i, xs[i], hi[i])
        g.SetPoint(n + i, xs[n - 1 - i], lo[n - 1 - i])
    color, alpha = style
    g.SetFillColorAlpha(color, alpha)
    g.SetLineColor(color)
    g.SetLineWidth(1)
    return g


# ============================================================================
# Disegno
# ============================================================================
def draw_channel(pad, key, cfg):
    xs, exs, ys, eys = load_data(DATA_FILE, cfg["data_graph"])
    models = []
    for spec in cfg["models"]:
        g = load_model(spec)
        models.append((g, spec["lambda_flat"]))
    bands = compute_bands(xs, models)

    pad.cd()
    pad.SetLeftMargin(0.14)
    pad.SetBottomMargin(0.13)
    frame = pad.DrawFrame(X_RANGE[0], Y_RANGE[0], X_RANGE[1], Y_RANGE[1],
                          ";Q_{3} (MeV/c);" + cfg["ylabel"])
    frame.GetYaxis().SetTitleOffset(1.3)

    g_orig = band_graph(xs, *bands["orig"], STYLE_ORIG)
    g_corr = band_graph(xs, *bands["corr"], STYLE_CORR)
    g_flat = band_graph(xs, *bands["flat"], STYLE_FLAT)
    for g in (g_orig, g_corr, g_flat):
        g.Draw("F same")
        g.Draw("L same")

    gdata = TGraphErrors(len(xs))
    for i in range(len(xs)):
        gdata.SetPoint(i, xs[i], ys[i])
        gdata.SetPointError(i, 0.0, eys[i])      # solo barre in y; metti exs[i] per quelle in x
    gdata.SetMarkerStyle(20)
    gdata.SetMarkerColor(kBlack)
    gdata.SetLineColor(kBlack)
    gdata.Draw("PE same")

    leg = TLegend(0.45, 0.62, 0.89, 0.89)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.AddEntry(gdata,  "Data", "lep")
    leg.AddEntry(g_orig, "Original models band", "f")
    leg.AddEntry(g_corr, "Corrected models band", "f")
    leg.AddEntry(g_flat, "Flat band", "f")
    leg.Draw()

    txt = TLatex(0.17, 0.92, cfg["title"] + ", #sqrt{s_{NN}} = 2.76 TeV")
    txt.SetNDC()
    txt.SetTextSize(0.04)
    txt.Draw()

    pad.RedrawAxis()
    _keep.extend([frame, g_orig, g_corr, g_flat, gdata, leg, txt])
    return g_orig, g_corr, g_flat, gdata


def main():
    c = TCanvas("cBands", "3-body CF: model bands vs data", 1500, 700)
    c.Divide(2, 1)

    out = TFile(OUT_ROOT, "RECREATE")
    for ipad, key in enumerate(("SC", "MC"), start=1):
        g_orig, g_corr, g_flat, gdata = draw_channel(c.cd(ipad), key, CONFIG[key])
        out.cd()
        g_orig.Write("band_orig_" + key)
        g_corr.Write("band_corr_" + key)
        g_flat.Write("band_flat_" + key)
        gdata.Write("data_" + key)

    c.Update()
    out.cd()
    c.Write()
    out.Close()
    print("Salvati: %s," % (OUT_ROOT))


if __name__ == "__main__":
    main()