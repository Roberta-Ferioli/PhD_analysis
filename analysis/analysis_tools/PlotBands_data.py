import ROOT
import yaml

def load_yaml(path):
    with open(path, "r") as f:
        return yaml.safe_load(f)

def get_obj(f, name):
    obj = f.Get(name)
    if not obj:
        raise RuntimeError(f"Object '{name}' not found")
    return obj

def make_band(obj_min, obj_max, n_points, xmin, xmax):
    xs = [xmin + i*(xmax-xmin)/(n_points-1) for i in range(n_points)]

    x_vals, y_vals = [], []

    for x in xs:
        x_vals.append(x)
        y_vals.append(obj_min.Eval(x))

    for x in reversed(xs):
        x_vals.append(x)
        y_vals.append(obj_max.Eval(x))

    g = ROOT.TGraph(len(x_vals))
    for i in range(len(x_vals)):
        g.SetPoint(i, x_vals[i], y_vals[i])

    return g

def style_band(g, color, alpha):
    g.SetFillColorAlpha(color, alpha)
    g.SetLineColor(color)

def style_data(g, cfg):
    g.SetMarkerStyle(cfg["marker_style"])
    g.SetMarkerSize(cfg["marker_size"])
    g.SetMarkerColor(cfg["color"])
    g.SetLineColor(cfg["color"])
    
def draw_annotation(cfg):
    ann = cfg.get("annotation", None)
    if not ann:
        return

    latex = ROOT.TLatex()
    latex.SetNDC(True)

    latex.SetTextSize(ann.get("size", 0.03))
    latex.SetTextColor(ann.get("color", 1))
    latex.DrawLatex(ann["x"], ann["y"], ann["text"])

def main():
    cfg = load_yaml("PlotBands_data.yaml")

    f_band = ROOT.TFile.Open(cfg["input"]["band_file"])
    f_data = ROOT.TFile.Open(cfg["input"]["data_file"])

    g_data = get_obj(f_data, cfg["objects"]["data"])

    n = cfg["plot"]["n_points"]
    xmin, xmax = cfg["plot"]["x_range"]

    # crea tutte le bande dinamicamente
    band_objects = []

    for band_cfg in cfg["bands"]:
        obj_min = get_obj(f_band, band_cfg["min"])
        obj_max = get_obj(f_band, band_cfg["max"])

        band = make_band(obj_min, obj_max, n, xmin, xmax)
        style_band(band, band_cfg["color"], band_cfg["alpha"])

        band_objects.append((band, band_cfg["name"]))

    style_data(g_data, cfg["style"]["data"])

    c = ROOT.TCanvas("c", cfg["axes"]["title"], 800, 600)

    g_data.SetTitle(cfg["axes"]["title"])
    g_data.GetXaxis().SetTitle(cfg["axes"]["x_title"])
    g_data.GetYaxis().SetTitle(cfg["axes"]["y_title"])

    if "y_range" in cfg["plot"]:
        g_data.GetYaxis().SetRangeUser(*cfg["plot"]["y_range"])
    if "x_range" in cfg["plot"]:
        g_data.GetXaxis().SetLimits(*cfg["plot"]["x_range"])

    g_data.Draw("AP")

    # disegna bande (ordine YAML = ordine layering)
    for band, _ in band_objects:
        band.Draw("F SAME")

    g_data.Draw("P SAME")

    # legenda
    x1,y1,x2,y2 = cfg["legend"]["position"]
    leg = ROOT.TLegend(x1,y1,x2,y2)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)

    leg.AddEntry(g_data, "Data", "pe")
    for band, name in band_objects:
        leg.AddEntry(band, name, "f")

    leg.Draw()
    draw_annotation(cfg)

    fout = ROOT.TFile(cfg["output"]["file"], "RECREATE")
    c.Write()
    fout.Close()
    print("done")

if __name__ == "__main__":
    main()