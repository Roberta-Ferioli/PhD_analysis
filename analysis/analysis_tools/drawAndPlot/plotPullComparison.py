import ROOT
import yaml
import ctypes
import math


# =========================
def load(cfg_path):
    with open(cfg_path) as f:
        return yaml.safe_load(f)


# =========================
def get_canvases(fin, selection):

    out = []

    for k in fin.GetListOfKeys():

        obj = k.ReadObj()

        if not obj.InheritsFrom("TCanvas"):
            continue

        name = obj.GetName()

        if selection == "*":
            out.append(obj)

        elif isinstance(selection, list):
            if name in selection:
                out.append(obj)

        elif isinstance(selection, str):
            if name == selection:
                out.append(obj)

    return out


# =========================
def extract_graphs(canvas):

    return [o for o in canvas.GetListOfPrimitives()
            if o.InheritsFrom("TGraph")]


# =========================
def split(main_name, graphs):

    main = None
    others = []

    for g in graphs:
        if g.GetName() == main_name:
            main = g
        else:
            others.append(g)

    return main, others


# =========================
def compute_pull(main, g, mode="ratio"):

    n = main.GetN()

    out = ROOT.TGraph()
    out.SetName(g.GetName() + "_pull")

    print("\n--- COMPUTE PULL:", g.GetName(), "---")

    for i in range(n):

        x1 = ctypes.c_double()
        y1 = ctypes.c_double()
        x2 = ctypes.c_double()
        y2 = ctypes.c_double()

        main.GetPoint(i, x1, y1)
        g.GetPoint(i, x2, y2)

        x = x1.value
        ym = y1.value
        yg = y2.value

        # debug raw
        print(f"i={i} x={x:.3f} main={ym:.3f} ref={yg:.3f}")

        if mode == "ratio":
            if ym == 0:
                val = 0
            else:
                val = yg / ym
                print(f"  -> ratio={val:.3f}")
        else:
            val = yg - ym
            print(f"  -> diff={val:.3f}")

        # HARD CHECK
        if not math.isfinite(val):
            print("  -> skipped (NaN/inf)")
            continue

        out.SetPoint(out.GetN(), x, val)

    print("FINAL N =", out.GetN())

    return out


# =========================
def process(canvas, cfg,outfile):

    graphs = extract_graphs(canvas)

    main_name = cfg["graph_rules"]["main_graph"]

    main, others = split(main_name, graphs)

    if main is None:
        print("NO MAIN:", canvas.GetName())
        return canvas

    c = ROOT.TCanvas(canvas.GetName() + "_pull", "", 900, 800)

    pad1 = ROOT.TPad("pad1", "", 0, 0.3, 1, 1)
    pad2 = ROOT.TPad("pad2", "", 0, 0, 1, 0.3)

    pad1.Draw()
    pad2.Draw()

    # =========================
    # PAD1
    # =========================
    pad1.cd()
    main.Draw("L")
    legend = ROOT.TLegend(0.6, 0.7, 0.9, 0.9)
    legend.AddEntry(main, "Standard coulomb", "L")
    
    index=0
    for g in others:
        legend.AddEntry(g, cfg["legend"]["models"][index], "P")
        if index==0:
            g.Draw("PL ")
        else:
            g.Draw("PL SAME")
        index += 1
    main.SetLineWidth(1)
    main.Draw("L SAME")
    legend.Draw()

    # =========================
    # PAD2
    # =========================
   

    # =========================
    # PULLS
    # =========================
    total = 0

    pulls=[]
    for g in others:

        pull = compute_pull(main, g, cfg["pull"]["type"])

        total += pull.GetN()

        if pull.GetN() == 0:
            print("EMPTY PULL:", g.GetName())
            continue

        pull.SetMarkerStyle(20)
        pull.SetMarkerSize(0.8)
        pull.SetMarkerColor(g.GetMarkerColor())
        pull.SetLineColor(g.GetLineColor())
        pull.SetMarkerStyle(g.GetMarkerStyle())
        pulls.append(pull)

    pad2.cd()

    frame = pad2.DrawFrame(0, -5, main.GetXaxis().GetXmax(), 5, ';;Pull')
    for p in pulls:
        p.Draw("PL SAME")

    print("\nTOTAL POINTS DRAWN =", total)

    outfile.cd()
    c.Write()


# =========================
def main(cfg_path):

    cfg = load(cfg_path)

    fout = ROOT.TFile.Open(cfg["output_file"], "RECREATE")

    for fcfg in cfg["input_files"]:

        fin = ROOT.TFile.Open(fcfg["path"])

        selection = fcfg.get("canvases", "*")

        canvases = get_canvases(fin, selection)

        for c in canvases:

            process(c, cfg, fout)

        fin.Close()

    fout.Close()


if __name__ == "__main__":
    import sys
    main(sys.argv[1])