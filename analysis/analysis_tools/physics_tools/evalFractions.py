import ROOT
import yaml
import os

ROOT.gROOT.SetBatch(True)


def open_file(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"File non trovato: {path}")
    return ROOT.TFile.Open(path)


def get_hist(file, path):
    hist = file.Get(path)
    if not hist:
        raise RuntimeError(f"Istogramma non trovato: {path}")
    hist.SetDirectory(0)
    return hist


def apply_style(hist, style):
    if not style:
        return

    hist.SetLineColor(style.get("color", 1))
    hist.SetMarkerColor(style.get("color", 1))
    hist.SetMarkerStyle(style.get("marker", 20))
    hist.SetLineWidth(style.get("line_width", 2))


def clone_ratio(h1, h2, name):
    ratio = h1.Clone(name)
    ratio.Reset()
    ratio.Divide(h1, h2, 1.0, 1.0, "B")
    return ratio


def draw(ratio, style, name):
    c = ROOT.TCanvas(name, name, 800, 600)

    ratio.SetTitle(style.get("title", name))
    ratio.GetXaxis().SetTitle(style.get("x_title", "X"))
    ratio.GetYaxis().SetTitle(style.get("y_title", "Ratio"))

    if "y_min" in style and "y_max" in style:
        ratio.SetMinimum(style["y_min"])
        ratio.SetMaximum(style["y_max"])

    apply_style(ratio, style.get("ratio_style", {}))

    ratio.Draw("E1")

    c.SaveAs(f"{name}.png")
    c.SaveAs(f"{name}.root")

    return c


def main(cfg_path):
    with open(cfg_path, "r") as f:
        cfg = yaml.safe_load(f)

    for pair in cfg["pairs"]:
        name = pair["name"]
        style = pair.get("style", {})

        f1 = open_file(pair["file1"])
        f2 = open_file(pair["file2"])

        h1 = get_hist(f1, pair["hist1"])
        h2 = get_hist(f2, pair["hist2"])

        apply_style(h1, style.get("hist1_style", {}))
        apply_style(h2, style.get("hist2_style", {}))

        ratio = clone_ratio(h1, h2, f"ratio_{name}")

        draw(ratio, style, name)

        print(f"[OK] creato: {name}")

        f1.Close()
        f2.Close()


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("Uso: python ratio_hists.py config.yaml")
        exit(1)

    main(sys.argv[1])