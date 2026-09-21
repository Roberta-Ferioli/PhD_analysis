import ROOT
import yaml
import ctypes


# =========================
# YAML
# =========================
def load_yaml(path):
    with open(path, "r") as f:
        return yaml.safe_load(f)


# =========================
# ROOT GETTER
# =========================
def get_obj(f, name):
    obj = f.Get(name)
    if not obj:
        raise RuntimeError(f"Object '{name}' not found in file {f.GetName()}")
    return obj


# =========================
# BAND
# =========================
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


# =========================
# DATA STYLE
# =========================
def style_data(g, cfg):
    g.SetMarkerStyle(cfg["marker_style"])
    g.SetMarkerSize(cfg["marker_size"])
    g.SetMarkerColor(cfg["color"])
    g.SetLineColor(cfg["color"])


# =========================
# MODEL GRAPH
# =========================
def band_to_graph_errors(obj_min, obj_max, g_data):
    n = g_data.GetN()
    g_model = ROOT.TGraphErrors(n)

    for i in range(n):
        x = ctypes.c_double(0.0)
        y = ctypes.c_double(0.0)

        g_data.GetPoint(i, x, y)
        x_val = float(x.value)

        ymin = obj_min.Eval(x_val)
        ymax = obj_max.Eval(x_val)

        ymid = 0.5 * (ymin + ymax)
        err = 0.5 * abs(ymax - ymin)

        g_model.SetPoint(i, x_val, ymid)
        g_model.SetPointError(i, 0, err)

    return g_model


# =========================
# PULL
# =========================
def make_pull_graph(g_data, g_model):
    n = g_data.GetN()
    g_pull = ROOT.TGraph(n)

    for i in range(n):

        x = ctypes.c_double(0.0)
        y_d = ctypes.c_double(0.0)
        y_m = ctypes.c_double(0.0)

        g_data.GetPoint(i, x, y_d)
        g_model.GetPoint(i, x, y_m)

        x_val = float(x.value)
        yd = float(y_d.value)
        ym = float(y_m.value)

        err_data = g_data.GetErrorY(i) if hasattr(g_data, "GetErrorY") else 0.0
        err_model = g_model.GetErrorY(i)

        sigma = (err_data**2 + err_model**2) ** 0.5

        pull = (yd - ym) / sigma if sigma > 0 else 0.0

        g_pull.SetPoint(i, x_val, pull)

    return g_pull


# =========================
# MAIN
# =========================
def main():

    cfg = load_yaml("PlotBands_data.yaml")

    # ===== DATA =====
    f_data = ROOT.TFile.Open(cfg["input"]["data_file"])
    g_data = get_obj(f_data, cfg["objects"]["data"])

    n = cfg["plot"]["n_points"]
    xmin_plot, xmax_plot = cfg["plot"]["x_range"]

    selected_band_name = cfg["chi2"]["band"]

    # =========================
    # FILE CACHE
    # =========================
    file_cache = {}

    def get_file(path):
        if path not in file_cache:
            f = ROOT.TFile.Open(path)
            if not f or f.IsZombie():
                raise RuntimeError(f"Cannot open file: {path}")
            file_cache[path] = f
        return file_cache[path]

    # =========================
    # LOAD BANDS
    # =========================
    bands = []
    selected_band_cfg = None

    for band_cfg in cfg["bands"]:

        f_band = get_file(band_cfg["file"])
        obj_min = get_obj(f_band, band_cfg["min"])
        obj_max = get_obj(f_band, band_cfg["max"])

        band = make_band(obj_min, obj_max, n, xmin_plot, xmax_plot)
        style_band(band, band_cfg["color"], band_cfg["alpha"])

        bands.append((band, band_cfg))

        if band_cfg["name"] == selected_band_name:
            selected_band_cfg = band_cfg

    if selected_band_cfg is None:
        raise RuntimeError(f"BAND '{selected_band_name}' NOT FOUND")

    # =========================
    # CANVAS
    # =========================
    c = ROOT.TCanvas("c", "", 900, 800)

    pad1 = ROOT.TPad("pad1", "", 0, 0.30, 1, 1.0)
    pad2 = ROOT.TPad("pad2", "", 0, 0.00, 1, 0.30)

    pad1.SetBottomMargin(0.02)
    pad2.SetTopMargin(0.02)
    pad2.SetBottomMargin(0.30)

    pad1.Draw()
    pad2.Draw()

    # =========================
    # PAD 1
    # =========================
    pad1.cd()

    style_data(g_data, cfg["style"]["data"])

    g_data.SetTitle(cfg["axes"]["title"])
    g_data.GetXaxis().SetLimits(xmin_plot, xmax_plot)

    if "y_range" in cfg["plot"]:
        g_data.GetYaxis().SetRangeUser(*cfg["plot"]["y_range"])

    g_data.Draw("AP")

    for band, _ in bands:
        band.Draw("F SAME")

    g_data.Draw("P SAME")

    leg = ROOT.TLegend(*cfg["legend"]["position"])
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)

    leg.AddEntry(g_data, "Data", "pe")
    for band, cfg_band in bands:
        leg.AddEntry(band, cfg_band["name"], "f")

    leg.Draw()
    
    # =========================
    # ANNOTATIONS (TEXT)
    # =========================
    if "annotation" in cfg:

        latex = ROOT.TLatex()
        latex.SetNDC()  # coordinate normalizzate (0-1)
        latex.SetTextFont(42)

        for ann in cfg["annotation"]:
            latex.SetTextSize(ann.get("size", 0.03))
            latex.SetTextColor(ann.get("color", 1))
            latex.DrawLatex(ann["x"], ann["y"], ann["text"])

    # =========================
    # PAD 2 (PULL SINGLE BAND)
    # =========================
    pad2.cd()
    pad2.SetGridy()

    frame = ROOT.TH1F("frame", "", 100, xmin_plot, xmax_plot)
    frame.SetMinimum(-5)
    frame.SetMaximum(5)
    frame.GetXaxis().SetTitle(cfg["axes"]["x_title"])
    frame.GetYaxis().SetTitle("n#sigma")
    frame.Draw()

    # ---- compute ONLY selected band ----
    f_band = get_file(selected_band_cfg["file"])
    obj_min = get_obj(f_band, selected_band_cfg["min"])
    obj_max = get_obj(f_band, selected_band_cfg["max"])

    g_model = band_to_graph_errors(obj_min, obj_max, g_data)
    g_pull = make_pull_graph(g_data, g_model)

    g_pull.SetMarkerStyle(20)
    g_pull.SetMarkerSize(1.0)
    g_pull.SetMarkerColor(selected_band_cfg["color"])
    g_pull.SetLineColor(selected_band_cfg["color"])

    g_pull.Draw("P SAME")

    # zero line
    line = ROOT.TLine(xmin_plot, 0, xmax_plot, 0)
    line.SetLineStyle(2)
    line.Draw()

    # legend
    leg_pull = ROOT.TLegend(0.7, 0.75, 0.88, 0.88)
    leg_pull.AddEntry(g_pull, selected_band_cfg["name"], "p")
    leg_pull.Draw()

    # =========================
    # OUTPUT
    # =========================
    fout = ROOT.TFile(cfg["output"]["file"], "RECREATE")
    c.Write()
    fout.Close()

    print("done")


if __name__ == "__main__":
    main()