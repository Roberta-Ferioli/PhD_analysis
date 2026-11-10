from ROOT import TFile, TGraphErrors, TGraphAsymmErrors, TF1
from ROOT import TCanvas, kRed, kBlue, kBlack, TLine
import math

SCALE = 1000.   # GeV (grafico dati) -> unità dell'istogramma. Controlla con la stampa sotto!

INPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/kT-KT_simulationIntResults_Q3Nocut.root"
Data_INPUTFILE = "/home/feriorob/data/CoulombStudies/pipiRun1data.root"

OUTPUT_FILE = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/DataME_shifted_3body.root"

Hist_ME = "h_FirstBin_MixedCharge"
DataGraphSC = "Table 6/Graph1D_y1"
DataGraphMC = "Table 12/Graph1D_y1"

def shift_one(graph, hist_me, tag):
    """Ritorna un grafico con le x spostate alla mediana dell'area del pol1 in ogni bin.
    Per ogni bin scrive anche un canvas con istogramma + fit."""
    shifted = TGraphAsymmErrors(graph.GetN())
    for i in range(graph.GetN()):
        x0  = graph.GetX()[i]
        y   = graph.GetY()[i]
        exl = graph.GetErrorXlow(i)
        exh = graph.GetErrorXhigh(i)
        eyl = graph.GetErrorYlow(i)
        eyh = graph.GetErrorYhigh(i)

        # range del bin nell'unità dell'istogramma
        xmin = (x0 - exl) * SCALE
        xmax = (x0 + exh) * SCALE

        pol1 = TF1("pol1_%s_%d" % (tag, i), "pol1", xmin, xmax)
        hist_me.Fit(pol1, "RMQ0", "", xmin, xmax)

        a = pol1.GetParameter(0)
        b = pol1.GetParameter(1)
        I = pol1.Integral(xmin, xmax)

        x_half = 0.5 * (xmin + xmax)          # valore di ripiego: centro del bin
        if abs(b) > 1e-12 and I > 0:
            c = (b / 2.) * xmin**2 + a * xmin + I / 2.
            disc = a * a + 2. * b * c
            if disc >= 0:
                x_half = (-a + math.sqrt(disc)) / b
        print(f"[{tag}] bin {i}: range [{xmin:.3f}, {xmax:.3f}]  a={a:.4g} b={b:.4g}  x_half={x_half:.4f}")

        # ---------------- canvas: istogramma + fit ----------------
        cname = "cFit_%s_%d" % (tag, i)
        c = TCanvas(cname, cname, 700, 500)
        c.cd()

        hc = hist_me.Clone("hME_%s_%d" % (tag, i))   # clone: non tocco il range dell'originale
        hc.SetDirectory(0)
        margin = xmax - xmin                          # mostro un bin di margine per lato
        hc.GetXaxis().SetRangeUser(max(xmin - margin, hc.GetXaxis().GetXmin()),
                                   min(xmax + margin, hc.GetXaxis().GetXmax()))
        hc.SetMarkerStyle(20)
        hc.SetMarkerColor(kBlack)
        hc.SetLineColor(kBlack)
        hc.SetTitle("%s, bin %d;k* (unita' istogramma);ME" % (tag, i))
        hc.Draw("E")

        pol1.SetLineColor(kBlue)
        pol1.SetLineWidth(2)
        pol1.Draw("same")

        ymax = hc.GetMaximum()
        lo = TLine(xmin, 0., xmin, ymax); lo.SetLineStyle(2); lo.Draw("same")
        hi = TLine(xmax, 0., xmax, ymax); hi.SetLineStyle(2); hi.Draw("same")
        lh = TLine(x_half, 0., x_half, ymax); lh.SetLineColor(kRed); lh.SetLineWidth(2); lh.Draw("same")

        c.Write()
        # -----------------------------------------------------------

        shifted.SetPoint(i, x_half / SCALE, y)        # torno all'unità dei dati
        shifted.SetPointError(i, exl, exh, eyl, eyh)
        pol1.Write()
    return shifted


def shift_graph(Input_graph_SC, Input_graph_MC, hist_me, output_file):
    output_file.cd()
    print("Hist range:", hist_me.GetXaxis().GetXmin(), hist_me.GetXaxis().GetXmax(), "nbins", hist_me.GetNbinsX())
    gSC = shift_one(Input_graph_SC, hist_me, "SC")
    gMC = shift_one(Input_graph_MC, hist_me, "MC")
    gSC.Write("ShiftedSC")
    gMC.Write("ShiftedMC")
    hist_me.Write()
    return gSC, gMC



def draw_data(graph_data,graphShifted,name):
    canvas = TCanvas("canvas", "canvas", 800, 600)
    canvas.cd()
    graph_data.SetMarkerStyle(21)
    graph_data.SetMarkerSize(1.5)
    graph_data.SetMarkerColor(kRed)
    graph_data.SetName("DataGraph_" + name)
    graph_data.SetTitle(f"Data Graph {name}")
    graph_data.GetXaxis().SetTitle("k* (GeV/c)")
    graph_data.GetYaxis().SetTitle("C(k*)")
    graph_data.Draw("AP")

    graphShifted.SetMarkerStyle(20)
    graphShifted.SetMarkerSize(1.5)
    graphShifted.SetMarkerColor(kBlue)
    graphShifted.SetName("ShiftedDataGraph_" + name)
    graphShifted.SetTitle(f"Shifted Data Graph {name}")
    graphShifted.GetXaxis().SetTitle("k* (GeV/c)")
    graphShifted.GetYaxis().SetTitle("C(k*)")
    graphShifted.Draw("P same")
    canvas.BuildLegend(0.6, 0.7, 0.9, 0.9)
    canvas.Write()

        
        

if __name__ == "__main__":
    input_file = TFile(INPUT_FILE, "READ")
    data_input_file = TFile(Data_INPUTFILE, "READ")
    output_file = TFile(OUTPUT_FILE, "RECREATE")
    
    Hist_ME = input_file.Get(Hist_ME)
    Hist_ME.RebinX(2)
    Data_GraphSC = data_input_file.Get(DataGraphSC)
    Data_GraphMC = data_input_file.Get(DataGraphMC)
    
    DataGraphSC_shifted , DataGraphMC_shifted= shift_graph(Data_GraphSC,Data_GraphMC, Hist_ME,output_file)
    
    draw_data(Data_GraphSC, DataGraphSC_shifted, "Same Charge")
    draw_data(Data_GraphMC, DataGraphMC_shifted, "Mixed Charge")
    print("done")