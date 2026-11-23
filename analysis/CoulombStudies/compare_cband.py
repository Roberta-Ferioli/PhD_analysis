#!/usr/bin/env python3
"""
Confronta un TGraph (di default quello chiamato 'graph' scelto con --pad e --index) del canvas
cBand_SC in due file ROOT prodotti da CF_pipi_SingleFitSyst.cpp. Versione PyROOT: il disegno e'
fatto interamente con ROOT (TCanvas, TPad, TGraph, TLegend), senza matplotlib.

Modo di default (curva):
  pad superiore : le due curve sovrapposte
  pad inferiore : rapporto A/B punto per punto (B interpolata sulla griglia x di A)

Con --band l'oggetto viene trattato come BANDA (poligono: primi N punti = bordo ALTO a x crescente,
ultimi N = bordo BASSO a x decrescente) e si confrontano bordo alto, bordo basso e larghezza.

Usa --list per vedere quali oggetti ci sono in ogni canvas e scegliere --pad / --index.

Esempi:
  python compare_cband_root.py outA.root outB.root --labels "5 fm" "50 fm"
  python compare_cband_root.py outA.root outB.root --canvas cBand_MC --out band_MC.pdf
  python compare_cband_root.py outA.root outB.root --list                 # elenca gli oggetti dei canvas
  python compare_cband_root.py outA.root outB.root --pad p2 --index 1     # altri grafici (es. pull)
"""
import argparse
import sys

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)


# ---------------------------------------------------------------------------
def walk(pad, path=""):
    for obj in pad.GetListOfPrimitives():
        if obj.InheritsFrom("TPad"):
            yield from walk(obj, path + "/" + obj.GetName())
        else:
            yield path if path else "/", obj


def candidates(canvas):
    out = []
    for path, obj in walk(canvas, canvas.GetName()):
        if obj.InheritsFrom("TGraph") or obj.InheritsFrom("TF1"):
            out.append((path, obj))
        elif obj.InheritsFrom("TH1") and not obj.GetName().startswith("hframe"):
            out.append((path, obj))
    return out


def list_objects(label, cands):
    print(f"\n--- {label} ---")
    print(f"{'#':>3}  {'pad':<28} {'classe':<16} {'nome':<22} punti")
    for i, (path, obj) in enumerate(cands):
        if obj.InheritsFrom("TGraph"):
            n = obj.GetN()
        elif obj.InheritsFrom("TH1"):
            n = obj.GetNbinsX()
        else:
            n = "-"
        print(f"{i:>3}  {path:<28} {obj.ClassName():<16} {obj.GetName():<22} {n}")


def select(cands, name, pad, index):
    sel = [(p, o) for p, o in cands
           if o.GetName().lower() == name.lower() and (pad is None or pad in p)]
    if not sel:
        return None
    if index >= len(sel):
        sys.exit(f"--index {index} fuori range: ci sono {len(sel)} oggetti '{name}' (pad={pad}).")
    return sel[index]


def to_arrays(obj):
    ey = None
    if obj.InheritsFrom("TGraph"):
        n = obj.GetN()
        x = np.array([obj.GetX()[i] for i in range(n)], dtype=float)
        y = np.array([obj.GetY()[i] for i in range(n)], dtype=float)
        if obj.InheritsFrom("TGraphAsymmErrors"):
            ey = np.array([0.5 * (obj.GetEYlow()[i] + obj.GetEYhigh()[i]) for i in range(n)])
        elif obj.InheritsFrom("TGraphErrors"):
            ey = np.array([obj.GetEY()[i] for i in range(n)], dtype=float)
    elif obj.InheritsFrom("TH1"):
        n = obj.GetNbinsX()
        x = np.array([obj.GetBinCenter(i) for i in range(1, n + 1)])
        y = np.array([obj.GetBinContent(i) for i in range(1, n + 1)])
        ey = np.array([obj.GetBinError(i) for i in range(1, n + 1)])
    else:  # TF1
        x = np.linspace(obj.GetXmin(), obj.GetXmax(), 400)
        y = np.array([obj.Eval(xi) for xi in x])
        if not np.any(y):
            print("ATTENZIONE: la TF1 letta dal file vale 0 ovunque (TF1 da lambda non rivalutabile).",
                  file=sys.stderr)
    return x, y, ey


def is_band(x):
    """Poligono: prima meta' x crescente, seconda meta' x decrescente."""
    n = len(x)
    if n < 4 or n % 2:
        return False
    h = n // 2
    return bool(np.all(np.diff(x[:h]) >= 0) and np.all(np.diff(x[h:]) <= 0))


def split_band(x, y):
    h = len(x) // 2
    xu, yu = x[:h], y[:h]                    # bordo alto
    xl, yl = x[h:][::-1], y[h:][::-1]        # bordo basso, riordinato a x crescente
    return xu, yu, xl, yl


def safe_ratio(a, b):
    r = np.full_like(a, np.nan, dtype=float)
    ok = b != 0
    r[ok] = a[ok] / b[ok]
    return r


# ---------------------------------------------------------------------------
# Helper ROOT
def make_graph(x, y, color=ROOT.kBlack, lw=2, ls=1, marker=None, msize=0.8):
    """TGraph da array numpy (scarta i punti non finiti)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    x = np.ascontiguousarray(x[m], dtype=np.float64)
    y = np.ascontiguousarray(y[m], dtype=np.float64)
    if len(x) == 0:
        g = ROOT.TGraph()
    else:
        g = ROOT.TGraph(len(x), x, y)
    g.SetLineColor(color)
    g.SetLineWidth(lw)
    g.SetLineStyle(ls)
    if marker is not None:
        g.SetMarkerStyle(marker)
        g.SetMarkerSize(msize)
        g.SetMarkerColor(color)
    return g


def padded_range(arrays, frac=0.08, default=(0.0, 1.0)):
    vals = np.concatenate([np.asarray(a, dtype=float).ravel() for a in arrays])
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return default
    lo, hi = vals.min(), vals.max()
    if hi == lo:
        hi = lo + 1.0
    d = (hi - lo) * frac
    return lo - d, hi + d


def style_frame(h, top):
    """Stile degli assi con font in pixel (stesso aspetto nei due pad di altezza diversa)."""
    for ax in (h.GetXaxis(), h.GetYaxis()):
        ax.SetLabelFont(43)
        ax.SetTitleFont(43)
        ax.SetLabelSize(16)
        ax.SetTitleSize(18)
    h.GetYaxis().SetTitleOffset(1.6 if top else 1.6)
    h.GetXaxis().SetTitleOffset(3.6)
    if top:
        h.GetXaxis().SetLabelSize(0)
        h.GetXaxis().SetTitleSize(0)
    h.GetYaxis().SetNdivisions(506)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fileA")
    ap.add_argument("fileB")
    ap.add_argument("--canvas", default="cBand_SC")
    ap.add_argument("--name", default="graph", help="nome oggetto (default graph = 'Graph' di ROOT)")
    ap.add_argument("--pad", default="p1", help="sottostringa del pad (default p1 = pad superiore)")
    ap.add_argument("--index", type=int, default=0, help="quale oggetto in ordine di disegno (default 0 = primo)")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--band", action="store_true",
                    help="tratta l'oggetto come banda (poligono) e confronta bordi e larghezza")
    ap.add_argument("--labels", nargs=2, default=None)
    ap.add_argument("--out", default="comparison.pdf")
    ap.add_argument("--xlabel", default="k* (MeV/c)")
    ap.add_argument("--ylabel", default="C(k*)")
    ap.add_argument("--rlim", nargs=2, type=float, default=None, help="limiti y del pad rapporto")
    args = ap.parse_args()

    data = []
    for fname in (args.fileA, args.fileB):
        f = ROOT.TFile.Open(fname)
        if not f or f.IsZombie():
            sys.exit(f"Impossibile aprire {fname}")
        c = f.Get(args.canvas)
        if not c:
            sys.exit(f"Canvas '{args.canvas}' non trovato in {fname}")
        cands = candidates(c)
        if args.list:
            list_objects(fname, cands)
            f.Close()
            continue
        sel = select(cands, args.name, args.pad, args.index)
        if sel is None:
            list_objects(fname, cands)
            sys.exit(f"\nNessun oggetto '{args.name}' nel pad '{args.pad}' di {fname}.")
        path, obj = sel
        print(f"{fname}: uso {obj.ClassName()} '{obj.GetName()}' in {path}")
        data.append(to_arrays(obj))  # array numpy: copiati, si puo' chiudere il file
        f.Close()
    if args.list:
        return

    labA, labB = args.labels if args.labels else (args.fileA, args.fileB)
    (xA, yA, eA), (xB, yB, eB) = data

    colA, colB = ROOT.kRed + 1, ROOT.kBlue + 1

    # ----------------------------- canvas e pad -----------------------------
    cv = ROOT.TCanvas("cCompare", "cCompare", 700, 750)
    p_top = ROOT.TPad("p_top", "p_top", 0, 0.30, 1, 1.0)
    p_bot = ROOT.TPad("p_bot", "p_bot", 0, 0.00, 1, 0.30)
    p_top.SetBottomMargin(0.0)
    p_top.SetLeftMargin(0.14)
    p_top.SetRightMargin(0.04)
    p_top.SetTopMargin(0.08)
    p_bot.SetTopMargin(0.0)
    p_bot.SetBottomMargin(0.36)
    p_bot.SetLeftMargin(0.14)
    p_bot.SetRightMargin(0.04)
    p_top.Draw()
    p_bot.Draw()

    keep = []  # evita che il garbage collector di Python distrugga gli oggetti disegnati

    leg = ROOT.TLegend(0.60, 0.72, 0.93, 0.90)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(43)
    leg.SetTextSize(16)

    if args.band and is_band(xA) and is_band(xB):
        # ------------------------- modo BANDA -------------------------
        xuA, yuA, xlA, ylA = split_band(xA, yA)
        xuB, yuB, xlB, ylB = split_band(xB, yB)

        xmin = min(xA.min(), xB.min())
        xmax = max(xA.max(), xB.max())
        ymin, ymax = padded_range([yA, yB])

        p_top.cd()
        fr1 = p_top.DrawFrame(xmin, ymin, xmax, ymax, f";;{args.ylabel}")
        style_frame(fr1, top=True)
        keep.append(fr1)

        for (xu, yu, xl, yl, x_poly, y_poly, lab, col) in (
                (xuA, yuA, xlA, ylA, xA, yA, labA, colA),
                (xuB, yuB, xlB, ylB, xB, yB, labB, colB)):
            # area: il poligono e' gia' nell'ordine giusto (alto crescente + basso decrescente)
            poly = make_graph(x_poly, y_poly, col, lw=1)
            poly.SetFillColorAlpha(col, 0.30)
            poly.SetFillStyle(1001)
            poly.Draw("F SAME")
            g_up = make_graph(xu, yu, col, lw=2)
            g_lo = make_graph(xl, yl, col, lw=2)
            g_up.Draw("L SAME")
            g_lo.Draw("L SAME")
            leg.AddEntry(poly, lab, "f")
            keep += [poly, g_up, g_lo]

        # tutto sulla griglia x di A (B interpolata nell'intervallo comune)
        lo_x = max(xuA.min(), xuB.min())
        hi_x = min(xuA.max(), xuB.max())
        sel = (xuA >= lo_x) & (xuA <= hi_x)
        x = xuA[sel]
        upA, loA = yuA[sel], np.interp(x, xlA, ylA)
        upB, loB = np.interp(x, xuB, yuB), np.interp(x, xlB, ylB)

        r_up = safe_ratio(upA, upB)
        r_lo = safe_ratio(loA, loB)
        r_w = safe_ratio(upA - loA, upB - loB)

        for nm, r in (("bordo alto", r_up), ("bordo basso", r_lo), ("larghezza", r_w)):
            if np.isfinite(r).any():
                print(f"Ratio {nm:<12}: media = {np.nanmean(r):.4f}, min = {np.nanmin(r):.4f}, max = {np.nanmax(r):.4f}")
            else:
                print(f"Ratio {nm:<12}: non definito (denominatore nullo)")
        print("NB: la banda nel macro e' ritagliata a [0, 5]; i bordi fuori da questo intervallo sono "
              "saturati e il rapporto li' non e' significativo.")

        if args.rlim:
            rmin, rmax = args.rlim
        else:
            rmin, rmax = padded_range([r_up, r_lo, r_w, np.array([1.0])], default=(0.5, 1.5))

        p_bot.cd()
        fr2 = p_bot.DrawFrame(xmin, rmin, xmax, rmax, f";{args.xlabel};A / B")
        style_frame(fr2, top=False)
        keep.append(fr2)

        g_rup = make_graph(x, r_up, ROOT.kGreen + 2, lw=2, ls=1)
        g_rlo = make_graph(x, r_lo, ROOT.kViolet + 1, lw=2, ls=1)
        g_rw = make_graph(x, r_w, ROOT.kBlack, lw=2, ls=2)
        for g in (g_rup, g_rlo, g_rw):
            if g.GetN() > 0:
                g.Draw("L SAME")
        keep += [g_rup, g_rlo, g_rw]

        leg_r = ROOT.TLegend(0.16, 0.66, 0.96, 0.78)
        leg_r.SetNColumns(3)
        leg_r.SetBorderSize(0)
        leg_r.SetFillStyle(0)
        leg_r.SetTextFont(43)
        leg_r.SetTextSize(13)
        leg_r.AddEntry(g_rup, "bordo alto", "l")
        leg_r.AddEntry(g_rlo, "bordo basso", "l")
        leg_r.AddEntry(g_rw, "larghezza banda", "l")
        leg_r.Draw()
        keep.append(leg_r)
    else:
        # ------------------------- modo curva/istogramma -------------------------
        print("Confronto come curva singola (rapporto A/B). Usa --band per trattarlo come banda.")
        iA, iB = np.argsort(xA), np.argsort(xB)
        xA, yA = xA[iA], yA[iA]
        xB, yB = xB[iB], yB[iB]

        xmin = min(xA.min(), xB.min())
        xmax = max(xA.max(), xB.max())
        ymin, ymax = padded_range([yA, yB])

        p_top.cd()
        fr1 = p_top.DrawFrame(xmin, ymin, xmax, ymax, f";;{args.ylabel}")
        style_frame(fr1, top=True)
        keep.append(fr1)

        gA = make_graph(xA, yA, colA, lw=2, marker=20, msize=0.7)
        gB = make_graph(xB, yB, colB, lw=2, marker=20, msize=0.7)
        gA.Draw("LP SAME")
        gB.Draw("LP SAME")
        leg.AddEntry(gA, labA, "lp")
        leg.AddEntry(gB, labB, "lp")
        keep += [gA, gB]

        ok = (xA >= xB.min()) & (xA <= xB.max())
        x = xA[ok]
        r = safe_ratio(yA[ok], np.interp(x, xB, yB))
        if np.isfinite(r).any():
            print(f"Ratio: media = {np.nanmean(r):.4f}, min = {np.nanmin(r):.4f}, max = {np.nanmax(r):.4f}")
        else:
            print("Ratio: non definito (denominatore nullo o nessun punto in comune)")

        if args.rlim:
            rmin, rmax = args.rlim
        else:
            rmin, rmax = padded_range([r, np.array([1.0])], default=(0.5, 1.5))

        p_bot.cd()
        fr2 = p_bot.DrawFrame(xmin, rmin, xmax, rmax, f";{args.xlabel};A / B")
        style_frame(fr2, top=False)
        keep.append(fr2)
        g_r = make_graph(x, r, ROOT.kBlack, lw=1, marker=20, msize=0.6)
        g_r.Draw("LP SAME")
        keep.append(g_r)

    # legenda e titolo nel pad superiore
    p_top.cd()
    leg.Draw()
    title = ROOT.TLatex()
    title.SetNDC()
    title.SetTextFont(43)
    title.SetTextSize(18)
    title.DrawLatex(0.14, 0.93, args.canvas)
    keep += [leg, title]

    # linea di riferimento a 1 nel pad del rapporto
    p_bot.cd()
    line = ROOT.TLine(xmin, 1.0, xmax, 1.0)
    line.SetLineColor(ROOT.kGray + 2)
    line.SetLineStyle(3)
    line.SetLineWidth(1)
    line.Draw()
    keep.append(line)

    p_top.RedrawAxis()
    p_bot.RedrawAxis()
    cv.SaveAs(args.out)
    print(f"Salvato {args.out}")


if __name__ == "__main__":
    main()