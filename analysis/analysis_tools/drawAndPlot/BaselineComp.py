import ROOT

# lista globale per tenere vive le legende
legends = []

def get_graph(f, name):
    g = f.Get(name)
    if not g:
        raise RuntimeError(f"Graph '{name}' not found")
    return g

def style_prefit(g, color):
    g.SetFillColorAlpha(color, 0.5)
    g.SetLineColor(color)
    g.SetMarkerColor(color)
    g.SetLineWidth(2)

def style_points(g, color):
    g.SetMarkerStyle(20)
    g.SetMarkerSize(1.0)
    g.SetMarkerColor(color)
    g.SetLineColor(color)

def draw_panel(pad, title, g_prefit, g_lamm, g_lam0, g_lamp):
    pad.cd()

    style_prefit(g_prefit, ROOT.kOrange-3)
    style_points(g_lamm, ROOT.kViolet-4)
    style_points(g_lam0, ROOT.kAzure+1)
    style_points(g_lamp, ROOT.kBlack)

    g_prefit.SetTitle(title)
    g_prefit.Draw("A3")

    if title == "Baseline":
        g_prefit.GetYaxis().SetRangeUser(1.22, 1.28)
    else:
        g_prefit.GetYaxis().SetRangeUser(-10., 10.)

    g_lamm.Draw("P SAME")
    g_lam0.Draw("P SAME")
    g_lamp.Draw("P SAME")

    leg = ROOT.TLegend(0.6, 0.7, 0.88, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)  # trasparente
    leg.AddEntry(g_prefit, "Prefit", "f")
    leg.AddEntry(g_lamm, "#lambda_{pars} * 0.9", "pl")
    leg.AddEntry(g_lam0, "#lambda_{pars}", "pl")
    leg.AddEntry(g_lamp, "#lambda_{pars} * 1.1", "pl")
    leg.Draw()

    # fondamentale: salva il riferimento
    legends.append(leg)

def main():
    f = ROOT.TFile.Open("../output_files/CF_pp_outputs/CF_pp_mid_steps/Fit_r0_375max_Pol3castHist.root")
    if not f or f.IsZombie():
        raise RuntimeError("File not found")

    output_file = ROOT.TFile("../output_files/CF_pp_outputs/CF_pp_final_results/BaselineComparison375HistPol3cast.root", "RECREATE")
    output_file.cd()

    c = ROOT.TCanvas("c", "c", 1200, 1000)
    c.Divide(2, 2)

    #base_names = ["Baseline", "Quadratic", "Cubic", "Linear"] #complete pol3
    base_names = ["Baseline", "Quadratic", "Cubic"] #without linear term pol3

    for i, base in enumerate(base_names, start=1):
        pad = c.cd(i)

        g_prefit = get_graph(f, f"{base} vs r0")
        g_lamm   = get_graph(f, f"{base} vs r0 lamm")
        g_lam0   = get_graph(f, f"{base} vs r0 lam0")
        g_lamp   = get_graph(f, f"{base} vs r0 lamp")

        draw_panel(pad, base, g_prefit, g_lamm, g_lam0, g_lamp)

    c.Write()


if __name__ == "__main__":
    main()