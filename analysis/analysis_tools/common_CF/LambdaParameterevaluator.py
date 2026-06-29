import pandas as pd
import numpy as np
from ROOT import TGraph, TCanvas, TFile

# Lettura dei file
df1 = pd.read_csv("/home/feriorob/data/CoulombStudies/fractionSC.csv")
df2 = pd.read_csv("/home/feriorob/data/CoulombStudies/Puritypipi.csv")

# Colonne x e y
x1 = df1["x"].to_numpy()
y1 = df1["y"].to_numpy()

x2 = df2["x"].to_numpy()
y2 = df2["y"].to_numpy()

# Ordina il secondo dataset nel caso non sia già ordinato
idx = np.argsort(x2)
x2 = x2[idx]
y2 = y2[idx]

# Interpolazione lineare di y2 sui punti x1
y2_interp = np.interp(x1, x2, y2)

# Calcolo sqrt(y1)*sqrt(y2_interp)
prodotto = y1 * y2_interp

# Output
df_out = pd.DataFrame({
    "q_{inv}": x1,
    "y1": y1,
    "y2_interp": y2_interp,
    "LambdaParPiPiSameCharge": prodotto
})

graphLambdapar = TGraph(len(df_out), df_out["q_{inv}"].to_numpy(), df_out["LambdaParPiPiSameCharge"].to_numpy())
TGraph.SetName(graphLambdapar, "graphLambdapar")
TGraph.SetTitle(graphLambdapar, "Lambda Parameter for pi-pi Same Charge; q_{inv} (GeV/c); Lambda Parameter")

outfile = TFile("/home/feriorob/data/CoulombStudies/LambdaParPiPiSameCharge.root", "RECREATE")
outfile.cd()

canvas= TCanvas("canvas", "Lambda Parameter for pi-pi Same Charge", 800, 600)
canvas.cd()
graphLambdapar.Draw("AP")
canvas.Write()

print(df_out.head())