from ROOT import TH1, TGraph, TCanvas, TLegend, TFile, TGraphErrors, gStyle
import numpy as np
import pandas as pd

gStyle.SetPadTickX(1)
gStyle.SetPadTickY(1)
gStyle.SetOptStat(0)

gStyle.SetFrameLineColor(gStyle.GetCanvasColor())

def SetHistStyle(hist, title,titlex,titley,color=1,linestyle=1,markerstyle=20,markersize=0.8):
    hist.SetLineColor(color)
    hist.SetLineWidth(1)
    hist.SetMarkerColor(color)
    hist.SetMarkerStyle(markerstyle)
    hist.SetMarkerSize(markersize)
    hist.SetTitle(title)
    hist.GetXaxis().SetTitle(titlex)
    hist.GetYaxis().SetTitle(titley)