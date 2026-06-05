import ROOT
import yaml

ROOT.gROOT.SetBatch(True)

def load_object(file_name, obj_name):
    f = ROOT.TFile.Open(file_name)

    if not f or f.IsZombie():
        raise RuntimeError(f"Errore apertura file: {file_name}")

    obj = f.Get(obj_name)

    if not obj:
        raise RuntimeError(f"Oggetto {obj_name} non trovato in {file_name}")

    if hasattr(obj, "SetDirectory"):
        obj.SetDirectory(0)

    f.Close()
    return obj

def style_hist(h, cfg):
    h.SetLineColor(cfg.get("color", 1))
    h.SetLineStyle(cfg.get("style", 1))
    h.SetLineWidth(cfg.get("width", 2))

def style_graph(g, cfg):
    g.SetLineColor(cfg.get("color", 1))
    g.SetLineStyle(cfg.get("style", 1))
    g.SetLineWidth(cfg.get("width", 2))
    g.SetMarkerColor(cfg.get("color", 1))
    g.SetMarkerStyle(cfg.get("marker", 20))

def build_legend(cfg_global, entries):
    lg = cfg_global.get("legend", {})

    legend = ROOT.TLegend(
        lg.get("x1", 0.65),
        lg.get("y1", 0.65),
        lg.get("x2", 0.88),
        lg.get("y2", 0.88),
    )

    legend.SetBorderSize(0)
    legend.SetFillStyle(0)

    for obj, label in entries:
        legend.AddEntry(obj, label, "l")

    return legend

def process_comparison(comp, global_cfg, out_file):

    canvas = ROOT.TCanvas(
    comp.get("name", "canvas"),
    comp.get("title", "canvas"),
    800,
    600
    )

    if global_cfg.get("grid", False):
        canvas.SetGrid()

    if comp.get("logy", False):
        canvas.SetLogy()

    obj_type = comp.get("type", "hist")
    draw_opt = comp.get("draw", "HIST")

    x_min = comp.get("range", {}).get("x_min")
    x_max = comp.get("range", {}).get("x_max")
    y_min = comp.get("range", {}).get("y_min")
    y_max = comp.get("range", {}).get("y_max")

    objects = []
    legend_entries = []

    for i, o in enumerate(comp["histograms"]):

        obj = load_object(o["file"], o["name"])
        if obj_type == "hist":
            style_hist(obj, o)
        elif obj_type == "graph":
            style_graph(obj, o)
        else:
            raise ValueError("type deve essere 'hist' o 'graph'")
        
        if i == 0:

            obj.SetTitle(comp.get("title", ""))

            if obj_type == "hist":

                obj.GetXaxis().SetTitle(comp.get("x_label", ""))
                obj.GetYaxis().SetTitle(comp.get("y_label", ""))

                if x_min is not None and x_max is not None:
                    obj.GetXaxis().SetRangeUser(x_min, x_max)

                if y_min is not None and y_max is not None:
                    obj.GetYaxis().SetRangeUser(y_min, y_max)

                obj.Draw(draw_opt)

            elif obj_type == "graph":

                obj.GetXaxis().SetTitle(comp.get("x_label", ""))
                obj.GetYaxis().SetTitle(comp.get("y_label", ""))

                if x_min is not None and x_max is not None:
                    obj.GetXaxis().SetLimits(x_min, x_max)

                if y_min is not None and y_max is not None:
                    frame = canvas.DrawFrame(x_min, y_min, x_max, y_max)
                    frame.GetXaxis().SetTitle(comp.get("x_label", ""))
                    frame.GetYaxis().SetTitle(comp.get("y_label", ""))
                    obj.Draw(draw_opt + " SAME")
                else:
                    obj.Draw(draw_opt)

        
        else:
            obj.Draw(draw_opt + " SAME")

        objects.append(obj)
        legend_entries.append((obj, o.get("label", "obj")))

    legend = build_legend(global_cfg, legend_entries)
    legend.Draw()
    
    output_name = comp.get("output_name", comp["name"])
    canvas.Write(output_name)
    return canvas


def main(config_path):

    with open(config_path, "r") as f:
        cfg = yaml.safe_load(f)

    out = ROOT.TFile(cfg.get("output_file", "output.root"), "RECREATE")

    global_cfg = cfg.get("global", {})

    for comp in cfg.get("comparisons", []):
        process_comparison(comp, global_cfg, out)

    out.Write()
    out.Close()

    print("Salvato:", cfg.get("output_file", "output.root"))


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2:
        print("Uso: python compare_root.py config.yaml")
        exit(1)

    main(sys.argv[1])