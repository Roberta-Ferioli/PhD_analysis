

import sys
import csv
import ROOT

if len(sys.argv) != 3:
    print(f"Uso: {sys.argv[0]} input.csv output.root")
    sys.exit(1)

input_csv = sys.argv[1]
output_root = sys.argv[2]

x = []
y = []


with open(input_csv, newline='') as csvfile:
    reader = csv.DictReader(csvfile)

    if "x" not in reader.fieldnames or "y" not in reader.fieldnames:
        raise ValueError("Il CSV deve contenere le colonne 'x' e 'y'.")

    for row in reader:
        x.append(float(row["x"]))
        y.append(float(row["y"]))

graph = ROOT.TGraph(len(x))

for i in range(len(x)):
    graph.SetPoint(i, x[i], y[i])

graph.SetName("graph")
graph.SetTitle("Grafico;x;y")
graph.SetMarkerStyle(20)
graph.SetMarkerSize(1.0)


canvas = ROOT.TCanvas("c1", "Canvas", 800, 600)
graph.Draw("AP")


outfile = ROOT.TFile(output_root, "RECREATE")
graph.Write()
canvas.Write()
outfile.Close()

print(f"Creato '{output_root}' con:")
print(" - TGraph chiamato 'graph'")
print(" - TCanvas chiamato 'c1'")