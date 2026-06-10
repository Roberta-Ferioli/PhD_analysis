import ROOT
import ctypes


def extract_graphs(canvas):
    graphs = []

    for obj in canvas.GetListOfPrimitives():
        if obj.InheritsFrom("TGraph"):
            graphs.append(obj)

    return graphs


def split(main_name, graphs):
    main = None
    others = []

    for g in graphs:
        if g.GetName() == main_name:
            main = g
        else:
            others.append(g)

    return main, others


def compute_pull(main, g, mode="ratio"):

    n = main.GetN()

    out = ROOT.TGraph()
    out.SetName(g.GetName() + "_pull")

    for i in range(n):

        x1 = ctypes.c_double()
        y1 = ctypes.c_double()
        x2 = ctypes.c_double()
        y2 = ctypes.c_double()

        main.GetPoint(i, x1, y1)
        g.GetPoint(i, x2, y2)

        x1 = x1.value
        y1 = y1.value
        x2 = x2.value
        y2 = y2.value

        if mode == "ratio":
            val = y2 / y1 if y1 != 0 else 0
            print(f"i={i} x={x1:.3f} main={y1:.3f} ref={y2:.3f} ratio={val:.3f}")
        elif mode == "diff":
            val = y2 - y1
        else:
            val = 0

        out.SetPoint(i, x1, val)

    return out