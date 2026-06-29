import ROOT
import yaml

ROOT.gROOT.SetBatch(True)

def load_object(file_name, obj_name, source="object", canvas_name="canvas"):
    f = ROOT.TFile.Open(file_name)
    if not f or f.IsZombie():
        raise RuntimeError(f"Errore apertura {file_name}")
    if source == "object":
        obj = f.Get(obj_name)
    elif source == "canvas":
        c = f.Get(canvas_name)
        if not c:
            raise RuntimeError(f"Canvas {canvas_name} non trovato")
        obj = c.GetListOfPrimitives().FindObject(obj_name)
    else:
        raise ValueError("source deve essere object o canvas")
    if not obj:
        f.ls()
        raise RuntimeError(f"{obj_name} non trovato")
    obj = obj.Clone()
    f.Close()
    return obj

def style(obj, cfg):

    if obj is None:
        raise RuntimeError("Oggetto ROOT None")

    color = cfg.get("color", 1)

    classname = obj.ClassName()

    print("Styling:", classname)

    if classname.startswith("TGraph"):

        obj.SetMarkerColor(color)
        obj.SetMarkerStyle(
            cfg.get("marker",20)
        )
        obj.SetMarkerSize(
            cfg.get("marker_size",1)
        )

        if hasattr(obj, "SetLineColor"):
            obj.SetLineColor(color)

    elif classname.startswith("TH1"):

        obj.SetLineColor(color)
        obj.SetLineWidth(
            cfg.get("width",2)
        )

        obj.SetMarkerColor(color)
        obj.SetMarkerStyle(
            cfg.get("marker",20)
        )
     
def build_hist_ratio(h1, h2):

    ratio = h1.Clone(f"{h1.GetName()}_ratio")
    ratio.Reset()

    for ibin in range(1, h1.GetNbinsX() + 1):

        a = h1.GetBinContent(ibin)
        b = h2.GetBinContent(ibin)

        ea = h1.GetBinError(ibin)
        eb = h2.GetBinError(ibin)

        if b == 0:
            continue

        r = a / b

        err = 0.
        if a > 0:
            err = r * ((ea / a)**2 + (eb / b)**2)**0.5

        ratio.SetBinContent(ibin, r)
        ratio.SetBinError(ibin, err)

    return ratio


def build_graph_ratio(g1, g2):

    n = min(g1.GetN(), g2.GetN())

    ratio = ROOT.TGraphErrors(n)

    for i in range(n):

        x1 = ROOT.Double(0.)
        y1 = ROOT.Double(0.)

        x2 = ROOT.Double(0.)
        y2 = ROOT.Double(0.)

        g1.GetPoint(i, x1, y1)
        g2.GetPoint(i, x2, y2)

        ey1 = g1.GetErrorY(i)
        ey2 = g2.GetErrorY(i)

        if y2 == 0:
            continue

        r = y1 / y2

        err = 0.
        if y1 != 0:
            err = r * (
                (ey1 / y1)**2 +
                (ey2 / y2)**2
            )**0.5

        ratio.SetPoint(i, float(x1), r)
        ratio.SetPointError(i, 0., err)

    return ratio



def main():
    with open("simple.yaml") as f:
        cfg = yaml.safe_load(f)

    out = ROOT.TFile(cfg["output_file"], "RECREATE")

    for comp in cfg["comparisons"]:
        print("Disegno:", comp["name"])

        canvas = ROOT.TCanvas(
            comp["name"],
            comp.get("title", comp["name"]),
            comp.get("width", 800),
            comp.get("height", 600)
        )
        print("Canvas:", canvas.GetName(), canvas.GetTitle())
        doPull = comp.get("doPull", False)

        if doPull:

            padTop = ROOT.TPad(
                f"{comp['name']}_top",
                "",
                0.0, 0.30,
                1.0, 1.0
            )

            padBottom = ROOT.TPad(
                f"{comp['name']}_bottom",
                "",
                0.0, 0.0,
                1.0, 0.30
            )

            padTop.SetBottomMargin(0.02)

            padBottom.SetTopMargin(0.03)
            padBottom.SetBottomMargin(0.30)

            padTop.Draw()
            padBottom.Draw()

            padTop.cd()

            if comp.get("grid", False):
                padTop.SetGrid()

            if comp.get("logy", False):
                padTop.SetLogy()
                
            print("Pad Top:", padTop.GetName(), padTop.GetTitle())

        else:

            canvas.cd()

            if comp.get("grid", False):
                canvas.SetGrid()

            if comp.get("logy", False):
                canvas.SetLogy()

        objects = []
        legend_objects = []
        comparison_objects = []
        first = True
        print("Oggetti da disegnare:", len(comp["objects"]))

        for item in comp["objects"]:
            print("Carico oggetto:", item["name"], "da", item["file"])
            obj = load_object(
                item["file"],
                item["name"],
                item.get("source", "object"),
                item.get("canvas", "canvas")
            )
            print("prin1")

            print("DEBUG obj =", obj)
            print("DEBUG type =", type(obj))
            print("DEBUG class =", obj.ClassName())
            style(obj, item)
            print("prin2")
            objects.append(obj)
            print("prin3")
            legend_objects.append((obj, item))

            print("Aggiungo oggetto:", obj.GetName(), "alla lista di confronto")
            comparison_objects.append(obj)

            canvas.cd()
            print("Disegno oggetto:", obj.GetName(), "con draw:", item.get("draw", "P"))
            if first:
                if item["type"] == "hist":
                    obj.GetXaxis().SetTitle(comp.get("x_label", ""))
                    obj.GetYaxis().SetTitle(comp.get("y_label", ""))
                    obj.Draw(item.get("draw", "HIST"))
                else:
                    frame = ROOT.TH1F(
                        "frame",
                        "",
                        1,
                        comp["range"]["x_min"],
                        comp["range"]["x_max"]
                    )
                    frame.SetMinimum(comp["range"]["y_min"])
                    frame.SetMaximum(comp["range"]["y_max"])
                    frame.GetXaxis().SetTitle(comp.get("x_label", ""))
                    frame.GetYaxis().SetTitle(comp.get("y_label", ""))
                    frame.Draw()
                    objects.append(frame)
                    obj.Draw(item.get("draw", "P SAME"))
                first = False
                print("Disegno oggetto:", obj.GetName(), "come primo oggetto")
            else:
                obj.Draw(item.get("draw", "P SAME"))
                print("Disegno oggetto:", obj.GetName(), "come oggetto successivo")
#######################################################################
    if doPull and len(comparison_objects) >= 2:
        print("Disegno del rapporto tra i due oggetti di confronto")
        obj1 = comparison_objects[0]
        obj2 = comparison_objects[1]

        padBottom.cd()

        if obj1.InheritsFrom("TH1"):

            ratio = build_hist_ratio(obj1, obj2)

            ratio.SetMinimum(
                comp.get("pull", {}).get("y_min", 0.5)
            )

            ratio.SetMaximum(
                comp.get("pull", {}).get("y_max", 1.5)
            )

            ratio.GetXaxis().SetTitle(
                comp.get("x_label", "")
            )

            ratio.GetYaxis().SetTitle(
                comp.get("pull", {}).get(
                    "y_label",
                    "Ratio"
                )
            )

            ratio.Draw("E")

        else:
            print("Disegno del rapporto tra i due oggetti di confronto come grafico")

            frameRatio = ROOT.TH1F(
                f"{comp['name']}_ratioframe",
                "",
                100,
                comp["range"]["x_min"],
                comp["range"]["x_max"]
            )

            frameRatio.SetMinimum(
                comp.get("pull", {}).get(
                    "y_min",
                    0.5
                )
            )

            frameRatio.SetMaximum(
                comp.get("pull", {}).get(
                    "y_max",
                    1.5
                )
            )

            frameRatio.GetXaxis().SetTitle(
                comp.get("x_label", "")
            )

            frameRatio.GetYaxis().SetTitle(
                comp.get("pull", {}).get(
                    "y_label",
                    "Ratio"
                )
            )

            frameRatio.Draw()

            ratio = build_graph_ratio(obj1, obj2)

            ratio.SetMarkerStyle(20)
            ratio.Draw("P SAME")

            objects.append(frameRatio)

        line = ROOT.TLine(
            comp["range"]["x_min"],
            1.0,
            comp["range"]["x_max"],
            1.0
        )

        line.SetLineStyle(2)
        line.Draw()

        objects.append(line)
        objects.append(ratio)

        padTop.cd()
        print("Torno al pad superiore per disegnare la legenda")
    
    if comp.get("legend", True):
        print("Disegno legenda")
        pos = comp.get("legend_position", {})
        legend = ROOT.TLegend(
            pos.get("x1", 0.6),
            pos.get("y1", 0.7),
            pos.get("x2", 0.88),
            pos.get("y2", 0.88)
        )
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)

        for obj, item in zip(objects, comp["objects"]):
            if isinstance(obj, ROOT.TLegend):
                continue
            legend.AddEntry(
                obj,
                item.get("label", ""),
                "P"
            )

        legend.Draw()
        objects.append(legend)

        canvas.objects = objects
        canvas.Modified()
        canvas.Update()
        print("Aggiornato canvas:", canvas.GetName())
        out.cd()
        canvas.Write(comp["name"])
        print("Salvato canvas:", canvas.GetName(), "in", cfg["output_file"])
    out.Close()
    print("Salvato:", cfg["output_file"])

if __name__ == "__main__":
    main()