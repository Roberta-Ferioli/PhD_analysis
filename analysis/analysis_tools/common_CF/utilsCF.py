import ROOT
import ctypes

def EvaluateCF(histME,histSE):
    histCF = histSE.Clone("histME_copy")
    histCF.Divide(histME)
    return histCF
    
    
def EvaluateNormCF(histME,histSE, norm_range_min, norm_range_max):
    histCF = histSE.Clone("histME_copy")
    histCF.Divide(histME)
    
    bin_min = histCF.FindBin(norm_range_min)
    bin_max = histCF.FindBin(norm_range_max)
    
    integral = histCF.Integral(bin_min, bin_max)
    n_bins = bin_max - bin_min + 1
    
    if integral > 0 and n_bins > 0:
        norm_factor = n_bins / integral
        histCF.Scale(norm_factor)
    
    return histCF