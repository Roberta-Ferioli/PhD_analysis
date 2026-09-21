import ROOT
import yaml
import os

ROOT.gROOT.SetBatch(True)


def open_file(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"Cannot find {path}")
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    return f


def get_hist(f, path):
    h = f.Get(path)
    if not h:
        raise RuntimeError(f"Histogram {path} not found in {f.GetName()}")
    h = h.Clone()
    h.SetDirectory(0)
    return h


def apply_style(h, cfg):
    h.SetLineColor(cfg.get("color", 1))
    h.SetMarkerColor(cfg.get("color", 1))
    h.SetMarkerStyle(cfg.get("marker", 20))
    h.SetLineWidth(cfg.get("line_width", 2))


def main(config):

    with open(config) as f:
        cfg = yaml.safe_load(f)

    out = ROOT.TFile(cfg["output"]["file"], "RECREATE")

    c_cfg = cfg["canvas"]

    c = ROOT.TCanvas(
        c_cfg["name"],
        c_cfg["title"],
        c_cfg.get("width",800),
        c_cfg.get("height",600)
    )

    if c_cfg.get("logy",False):
        c.SetLogy()

    if c_cfg.get("gridx",False):
        c.SetGridx()

    if c_cfg.get("gridy",False):
        c.SetGridy()

    leg_cfg = cfg["legend"]

    leg = ROOT.TLegend(
        leg_cfg["x1"],
        leg_cfg["y1"],
        leg_cfg["x2"],
        leg_cfg["y2"]
    )

    leg.SetBorderSize(leg_cfg.get("border",0))

    first = True

    opened_files = []

    for hcfg in cfg["histograms"]:

        f = open_file(hcfg["file"])
        opened_files.append(f)

        h = get_hist(f,hcfg["hist"])

        apply_style(h,hcfg)

        if first:

            h.SetTitle(c_cfg["title"])

            h.GetXaxis().SetTitle(cfg["axes"]["x_title"])
            h.GetYaxis().SetTitle(cfg["axes"]["y_title"])

            if cfg["axes"].get("y_min") is not None:
                h.SetMinimum(cfg["axes"]["y_min"])

            if cfg["axes"].get("y_max") is not None:
                h.SetMaximum(cfg["axes"]["y_max"])
                h.SetName(f"{h.GetName()}_first")

            h.Draw(hcfg.get("draw","E"))

            first=False

        else:

            option = hcfg.get("draw","E SAME")
            if "SAME" not in option:
                option += " SAME"

            h.Draw(option)

        leg.AddEntry(h,hcfg["label"],"lep")

    leg.Draw()

    out.cd()
    c.Write()

    out.Close()

    for f in opened_files:
        f.Close()

    print(f"Canvas salvato in {cfg['output']['file']}")


if __name__ == "__main__":

    import sys

    if len(sys.argv)!=2:
        print("Usage:")
        print("python plot_hists.py config.yaml")
        exit()

    main(sys.argv[1])