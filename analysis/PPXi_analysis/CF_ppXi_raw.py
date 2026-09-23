from importlib.metadata import distributions
from platform import system
from turtle import title
import sys
import sys
sys.path.append("/home/feriorob/PhD_analysis/analysis")
import numpy as np

from ROOT import TFile, TH1, TH2,gStyle, TCanvas, TDirectory, TH1F, TLatex, TLine

EVENT_TYPES = {"SE", "ME"}
SYSTEMS = {"ppXi", "antippXi"}

def LoadData(file_paths, rebin):

    distributions = {}

    for system in SYSTEMS:
        print(f"\n[INFO] Processing system: {system}")
        distributions[system] = {}
        for event_type in EVENT_TYPES:
            h_mult_vs_q3_sum= None
            
            for file_path in file_paths:
                print(f"  -> Loading file: {file_path}")
                inFile = TFile.Open(file_path)
                if not inFile or inFile.IsZombie():
                    print(f"  [ERROR] Could not open file: {file_path}")
                    continue
                
                hist_path = (
                    f"femto-triplet-track-track-cascade_{system}/"
                    f"TrackTrackCascade/{event_type}/Analysis/hQ3VsMult"
                )
                
                obj=inFile.Get(hist_path)
                print(f"    Entries in {hist_path}: {obj.GetEntries()}")
                
                if not obj:
                    print(f"[WARNING] Missing {hist_path} in {file_path}")
                    inFile.Close()
                    continue

                h_tmp = obj.Clone()
                h_tmp.SetDirectory(0)
                
                if rebin > 1:
                    h_tmp.RebinX(rebin)

                if h_mult_vs_q3_sum is None:
                    h_mult_vs_q3_sum = h_tmp.Clone(
                        f'hmult_vs_q3_{system}_{event_type}'
                    )
                    h_mult_vs_q3_sum.SetDirectory(0)
                else:
                    h_mult_vs_q3_sum.Add(h_tmp)
                print(f"    Total entries in {system}_{event_type}: {h_mult_vs_q3_sum.GetEntries()}")

                inFile.Close()
                
            if h_mult_vs_q3_sum is None:
                continue

            distributions[system][event_type] = {}

            distributions[system][event_type]['mult_vs_q3'] = h_mult_vs_q3_sum

            h_q3 = h_mult_vs_q3_sum.ProjectionX(
                f'hQ3_{system}_{event_type}'
            )
            h_q3.SetDirectory(0)

            h_mult = h_mult_vs_q3_sum.ProjectionY(
                f'hMult_{system}_{event_type}'
            )
            h_mult.SetDirectory(0)

            distributions[system][event_type]['q3'] = h_q3
            distributions[system][event_type]['mult'] = h_mult
    return distributions


        
def ReweightMoltiplicity(distributions):
    

    for system in SYSTEMS:

        hSE = distributions[system]['SE']['mult_vs_q3']
        hME = distributions[system]['ME']['mult_vs_q3']
        
        nMultBins = hSE.GetYaxis().GetNbins()
        
        hSE_q3_Tot =TH1F(f'hSE_q3_Tot_{system}', 'hSE_q3_Tot', hSE.GetXaxis().GetNbins(), hSE.GetXaxis().GetXmin(), hSE.GetXaxis().GetXmax())
        hME_q3_Tot =TH1F(f'hME_q3_Tot_{system}', 'hME_q3_Tot', hME.GetXaxis().GetNbins(), hME.GetXaxis().GetXmin(), hME.GetXaxis().GetXmax())
        hME_mult_Tot =TH1F(f'hME_mult_Tot_{system}', 'hME_mult_Tot', hME.GetYaxis().GetNbins(), hME.GetYaxis().GetXmin(), hME.GetYaxis().GetXmax())
        hSE_mult_Tot =TH1F(f'hSE_mult_Tot_{system}', 'hSE_mult_Tot', hSE.GetYaxis().GetNbins(), hSE.GetYaxis().GetXmin(), hSE.GetYaxis().GetXmax())

        
        for iMult in range(1, nMultBins + 1):
            hSE_q3 = hSE.ProjectionX(f'hSE_q3_multbin_{iMult}', iMult, iMult)
            hME_q3 = hME.ProjectionX(f'hME_q3_multbin_{iMult}', iMult, iMult)
            integralSE = hSE_q3.Integral()
            integralME = hME_q3.Integral()
            if(integralME > 0 ):
                hME_q3.Scale(integralSE / integralME)
            hME_q3_Tot.Add(hME_q3)
            hSE_q3_Tot.Add(hSE_q3)
            hME_mult_Tot.SetBinContent(iMult,hME_q3.Integral())
            hSE_mult_Tot.SetBinContent(iMult,hSE_q3.Integral())
            
        distributions[system]['ME']['q3_reweighted'] = hME_q3_Tot
        distributions[system]['SE']['q3_reweighted'] = hSE_q3_Tot
        distributions[system]['ME']['mult_reweighted'] = hME_mult_Tot
        distributions[system]['SE']['mult_reweighted'] = hSE_mult_Tot
        
        
def SumParticleAntiparticle(distributions):
    h_particleSE=distributions['ppXi']['SE']['q3']
    h_antiparticleSE=distributions['antippXi']['SE']['q3']
    h_particleME=distributions['ppXi']['ME']['q3_reweighted']
    h_antiparticleME=distributions['antippXi']['ME']['q3_reweighted']
    
    h_sumSE = h_particleSE.Clone('hSumSE')
    h_sumME = h_particleME.Clone('hSumME')
    
    nQ3Bins = h_particleSE.GetXaxis().GetNbins()
    for iq3 in range(1, nQ3Bins + 1):
        sumSE = h_particleSE.GetBinContent(iq3) + h_antiparticleSE.GetBinContent(iq3)
        sumME = h_particleME.GetBinContent(iq3) + h_antiparticleME.GetBinContent(iq3)
        h_sumSE.SetBinContent(iq3, sumSE)
        h_sumME.SetBinContent(iq3, sumME)

        errorSE = np.sqrt(h_particleSE.GetBinError(iq3)**2 + h_antiparticleSE.GetBinError(iq3)**2)
        errorME = np.sqrt(h_particleME.GetBinError(iq3)**2 + h_antiparticleME.GetBinError(iq3)**2)
        h_sumSE.SetBinError(iq3, errorSE)
        h_sumME.SetBinError(iq3, errorME)
        
    return h_sumSE, h_sumME


def ComputeNormalization(hSE:TH1, hME:TH1, normMin:float, normMax:float):
    if normMin == 0 and normMax == 0:
        return hME.Integral() / hSE.Integral()
    
    firstBin = hSE.GetXaxis().FindBin(normMin * 1.0001)
    lastBin = hSE.GetXaxis().FindBin(normMax * 0.9999)

    return hME.Integral(firstBin, lastBin) / hSE.Integral(firstBin, lastBin)

def Normalization_to_one(hist:TH1):
    integral = hist.Integral()
    if integral > 0:
        hist.Scale(1.0 / integral)
    

def ComputeCorrelationFunction(hSE:TH1, hME:TH1, normMin:float, normMax:float):
    hCF = hSE.Clone('hCF')
    hCF.Sumw2()
    hCF.Divide(hME)
    norm = ComputeNormalization(hSE, hME, normMin,normMax)
    hCF.Scale(norm) 
    return hCF


def QA_histograms(distributions, directory, indexCall) -> None:
    directory.cd()
    if(indexCall==0):
        for system in SYSTEMS:
            hq3SE = distributions[system]['SE']['q3']
            hq3ME = distributions[system]['ME']['q3']
            for event_type in EVENT_TYPES: #TH2 for mult vs q3
                c = TCanvas(f'c_{system}_{event_type}',f'QA {system} {event_type}',800,600)
                distributions[system][event_type]['mult_vs_q3'].Draw('colz')
                c.Write()
            #q3 distributions, raw and normalize for comparison
            hq3SE.SetName(f'hq3_SE_{system}')
            hq3SE.Write()
            hq3SE_norm = hq3SE.Clone(f'hq3_SE_normalized_{system}') #normalization just for comparison
            Normalization_to_one(hq3SE_norm)
            hq3SE_norm.SetName(f'hq3_SE_normalized_{system}')
            
            hq3ME.SetName(f'hq3_ME_{system}')
            hq3ME.Write()
            hq3ME_norm = hq3ME.Clone(f'hq3_ME_normalized_{system}') ###normalization
            Normalization_to_one(hq3ME_norm)
            hq3ME_norm.SetName(f'hq3_ME_normalized_{system}')
            
            #multiplicity distributions, raw and normalize for comparison
            hMultME = distributions[system]['ME']['mult']
            hMultME.SetName(f'hMult_ME_{system}')
            hMultME.Write()
            hMultME_norm = hMultME.Clone(f'hMult_ME_normalized_{system}')
            Normalization_to_one(hMultME_norm)
            hMultME_norm.SetName(f'hMult_ME_normalized_{system}')
            
            hMultSE = distributions[system]['SE']['mult']
            hMultSE.SetName(f'hMult_SE_{system}')
            hMultSE.Write()
            hMultSE_norm = hMultSE.Clone(f'hMult_SE_normalized_{system}')
            hMultSE.SetName(f'hMult_SE_{system}')   
            Normalization_to_one(hMultSE_norm)
            hMultSE_norm.SetName(f'hMult_SE_normalized_{system}')

            c_q3_norm  = TCanvas(f'c_q3_{system}_norm1',f'q3 distributions {system} norm1',800,600)
            hq3SE_norm.SetLineColor(2)
            hq3ME_norm.SetLineColor(861)
            hq3SE_norm.SetStats(0)
            hq3ME_norm.SetStats(0)
            hq3SE_norm.SetTitle('SE;Q_{{3}} (GeV/c);Counts')
            hq3SE_norm.Draw('hist')
            hq3ME_norm.SetTitle('ME;Q_{{3}} (GeV/c);Counts')
            hq3ME_norm.Draw('hist same')
            c_q3_norm.BuildLegend()
            c_q3_norm.Write()
            
            c_mult_norm = TCanvas(f'c_mult_{system}_norm1',f'Multiplicity distributions {system} norm1',800,600)
            c_mult_norm.cd()
            c_mult_norm.SetTitle(f'Multiplicity distributions {system} norm1')
            hMultSE_norm.SetLineColor(2)
            hMultME_norm.SetLineColor(861)
            hMultSE_norm.SetStats(0)
            hMultME_norm.SetStats(0)
            hMultSE_norm.SetTitle('SE;Multiplicity;Counts')
            hMultSE_norm.Draw('hist')
            hMultME_norm.SetTitle('ME;Multiplicity;Counts')
            hMultME_norm.Draw('hist same')
            c_mult_norm.BuildLegend()
            c_mult_norm.Write()
        #################################################################################################
    if(indexCall==1):
        for system in SYSTEMS:  
            hq3SE = distributions[system]['SE']['q3']
            hq3ME = distributions[system]['ME']['q3']  
        
            hME_rew = distributions[system]['ME']['q3_reweighted']
            hME_rew_copy = hME_rew.Clone(f'hME_q3_reweighted_{system}') #avoid to change the original histogram
            Normalization_to_one(hME_rew_copy)
            hME_mult_rew = distributions[system]['ME']['mult_reweighted']
            hME_mult_rew_copy = hME_mult_rew.Clone(f'hME_mult_reweighted_{system}')
            Normalization_to_one(hME_mult_rew_copy)
            hSE_mult_rew = distributions[system]['SE']['mult_reweighted']
            hSE_mult_rew_copy = hSE_mult_rew.Clone(f'hSE_mult_reweighted_{system}')
            Normalization_to_one(hSE_mult_rew_copy)
            hME_norew_mult = distributions[system]['ME']['mult']
            hME_norew_mult_copy = hME_norew_mult.Clone(f'hME_mult_noreweighted_{system}')
            Normalization_to_one(hME_norew_mult_copy)
            
            gStyle.SetOptStat(0)
            c_mult_rew_norm = TCanvas(f'c_mult_{system}_rew',f'Multiplicity distributions reweighted {system} ',800,600)
            c_mult_rew_norm.cd()
            c_mult_rew_norm.SetTitle(f'Multiplicity distributions reweighted {system}')
            hME_mult_rew_copy.SetLineColor(1)
            hME_mult_rew_copy.SetMarkerStyle(24)
            hME_mult_rew_copy.SetLineWidth(2)
            hME_mult_rew_copy.SetMarkerColor(1)
            hME_mult_rew_copy.SetStats(0)
            hME_mult_rew_copy.SetTitle('ME multiplicity reweighted;Multiplicity;Counts')
            hSE_mult_rew_copy.SetLineColor(2)
            hSE_mult_rew_copy.SetMarkerStyle(21)
            hSE_mult_rew_copy.SetMarkerColor(2)
            hSE_mult_rew_copy.SetTitle('SE;Multiplicity;Counts')
            hSE_mult_rew_copy.Draw('E1')
            hME_norew_mult_copy.SetLineColor(861)
            hME_norew_mult_copy.SetMarkerStyle(22)
            hME_norew_mult_copy.SetMarkerColor(861)
            hME_norew_mult_copy.SetTitle('ME;Multiplicity;Counts')
            hME_norew_mult_copy.Draw('E1 same')
            hME_mult_rew_copy.Draw('E1 same')
            title = TLatex()
            title.SetNDC()
            title.SetTextSize(0.04)
            title.DrawLatex(0.15,0.93,f"Multiplicity distributions reweighted {system}")
            c_mult_rew_norm.BuildLegend()
            c_mult_rew_norm.Write()
            
            hq3SE_norm = hq3SE.Clone(f'hq3_SE_normalized_{system}_rew')
            Normalization_to_one(hq3SE_norm)
            hq3ME_norm = hq3ME.Clone(f'hq3_ME_normalized_{system}_rew')
            Normalization_to_one(hq3ME_norm)
            
            gStyle.SetOptStat(0)
            c_q3_rew_norm = TCanvas(f'c_q3_{system}_rew',f'q3 distributions reweighted {system} ',800,600)
            c_q3_rew_norm.cd()
            c_q3_rew_norm.SetTitle(f'q3 distributions reweighted {system}')
            hME_rew_copy.SetLineColor(1)
            hME_rew_copy.SetMarkerStyle(24)
            hME_rew_copy.SetLineWidth(2)
            hME_rew_copy.SetMarkerColor(1)
            hME_rew_copy.SetStats(0)
            hME_rew_copy.SetTitle('ME q3 reweighted;Q_{{3}} (GeV/c);Counts')
            hq3SE_norm.SetLineColor(2)
            hq3SE_norm.SetMarkerStyle(21)
            hq3SE_norm.SetMarkerColor(2)
            hq3SE_norm.Draw('E1')
            hq3ME_norm.SetLineColor(861)
            hq3ME_norm.SetMarkerStyle(22)
            hq3ME_norm.SetMarkerColor(861)
            hq3ME_norm.Draw('E1 same')
            hME_rew_copy.Draw('E1 same')
            title = TLatex()
            title.SetNDC()
            title.SetTextSize(0.04)
            title.DrawLatex(0.15,0.93,f"Q3 distributions reweighted {system}")
            c_q3_rew_norm.BuildLegend()
            c_q3_rew_norm.Write()
            
    if (indexCall==2):   
    
        for event_type in EVENT_TYPES:
            
            hPP = distributions['ppXi'][event_type]['q3']
            hPP_copy = hPP.Clone(f'hPP_q3_{event_type}_copy')
            hAntiPP = distributions['antippXi'][event_type]['q3']
            hAntiPP_copy = hAntiPP.Clone(f'hAntiPP_q3_{event_type}_copy')

            c = TCanvas(f'c_q3_particle_antiparticle_{event_type}',f'q3 comparison {event_type}',800,600)
            hPP_copy.SetLineColor(906)
            hAntiPP_copy.SetLineColor(8)
            hPP_copy.SetStats(0)
            hAntiPP_copy.SetStats(0)
            hPP_copy.SetTitle('particle;Q_{{3}} (GeV/c);Counts')
            hPP_copy.Draw('E1')
            hAntiPP_copy.SetTitle('antiparticle;Q_{{3}} (GeV/c);Counts')
            hAntiPP_copy.Draw('E1 same')
            
            hTOT_event_type = hPP_copy.Clone(f'hTOT_q3_{event_type}')
            hTOT_event_type.Add(hAntiPP_copy)
            hTOT_event_type.SetTitle(f'particle + antiparticle;Q_{{3}} (GeV/c);Counts')
            hTOT_event_type.SetLineColor(1)
            hTOT_event_type.Draw('E1 same')
            c.BuildLegend()
            c.Write()
            
            

        
        hPP_ME_rew = distributions['ppXi']['ME']['q3_reweighted']
        hPP_ME_rew_copy = hPP_ME_rew.Clone('hPP_q3_reweighted_copy')
        hAntiPP_ME_rew = distributions['antippXi']['ME']['q3_reweighted']
        hAntiPP_ME_rew_copy = hAntiPP_ME_rew.Clone('hAntiPP_q3_reweighted_copy')
        
        c_rew = TCanvas('c_q3_particle_antiparticle_reweighted','q3 comparison reweighted',800,600)
        hPP_ME_rew_copy.SetLineColor(906)
        hPP_ME_rew_copy.SetMarkerStyle(33)
        hPP_ME_rew_copy.SetMarkerColor(906)
        hAntiPP_ME_rew_copy.SetLineColor(8)
        hAntiPP_ME_rew_copy.SetMarkerStyle(20)
        hAntiPP_ME_rew_copy.SetMarkerColor(8)
        hPP_ME_rew_copy.SetStats(0)
        hAntiPP_ME_rew_copy.SetStats(0)
        hPP_ME_rew_copy.SetTitle('pp#Xi^{-} reweighted;Q_{{3}} (GeV/c);Counts')
        hPP_ME_rew_copy.Draw('E1')
        hAntiPP_ME_rew_copy.SetTitle('#bar{p}#bar{p}#bar{#Xi}^{+} reweighted;Q_{{3}} (GeV/c);Counts')
        hAntiPP_ME_rew_copy.Draw('E1 same')
        c_rew.BuildLegend()
        c_rew.Write()
        
        hCF_PP = ComputeCorrelationFunction(distributions['ppXi']['SE']['q3'],distributions['ppXi']['ME']['q3_reweighted'],1.7,2.)
        hCF_AntiPP = ComputeCorrelationFunction(distributions['antippXi']['SE']['q3'],distributions['antippXi']['ME']['q3_reweighted'],1.,2.)
        c_CF = TCanvas(f'c_q3_CF_particle_antiparticle_{event_type}',f'q3 CF comparison {event_type}',800,600)
        hCF_PP.SetLineColor(906)
        hCF_PP.SetMarkerStyle(33)
        hCF_PP.SetMarkerColor(906)
        hCF_AntiPP.SetMarkerStyle(20)
        hCF_AntiPP.SetMarkerColor(8)
        hCF_AntiPP.SetLineColor(8)
        hCF_AntiPP.SetTitle('#bar{p}#bar{p}#bar{#Xi}^{+};Q_{{3}} (GeV/c); C(Q_{{3}})')
        hCF_PP.SetStats(0)
        hCF_AntiPP.SetStats(0)
        hCF_PP.SetTitle('pp#Xi^{-} ;Q_{{3}} (GeV/c); C(Q_{{3}})')
        hCF_PP.Draw('E1')
        hCF_AntiPP.Draw('E1 same')
        c_CF.BuildLegend()
        c_CF.Write()
        
        hCF_ratio = hCF_PP.Clone('hCF_ratio_PP_AntiPP')
        hCF_ratio.Divide(hCF_AntiPP)
        c_CF_ratio = TCanvas('c_q3_CF_ratio_PP_AntiPP','q3 CF ratio PP/AntiPP',800,600)
        hCF_ratio.SetLineColor(1)
        hCF_ratio.SetMarkerStyle(21)
        hCF_ratio.SetMarkerColor(1)
        hCF_ratio.SetStats(0)
        hCF_ratio.SetTitle('pp#Xi^{-} / #bar{p}#bar{p}#bar{#Xi}^{+}; Q_{{3}} (GeV/c); pp#Xi^{-} / #bar{p}#bar{p}#bar{#Xi}^{+}')
        hCF_ratio.Draw('E1')
        
        line = TLine(0,1,hCF_ratio.GetXaxis().GetXmax(),1)
        line.SetLineColor(921)
        line.SetLineStyle(7)   # dashed
        line.SetLineWidth(2)
        line.Draw()
        c_CF_ratio.BuildLegend()
        c_CF_ratio.Write()

def WriteSeparateParticleAntiparticle(distr:dict, normMin:float, normMax:float) -> None:
    """Scrive nel file .root corrente SE, ME reweighted e funzione di correlazione
    separati per ogni sistema (ppXi, antippXi), con nomi distinti per sistema."""
    for system in SYSTEMS:
        hSE = distr[system]['SE']['q3'].Clone(f'hSE_{system}')
        hME = distr[system]['ME']['q3_reweighted'].Clone(f'hME_{system}')
        hSE.Write()
        hME.Write()

        hCorrFunc = ComputeCorrelationFunction(hSE, hME, normMin, normMax)
        hCorrFunc.SetName(f'hCorrFunc_{system}')
        if system == 'ppXi':
            hCorrFunc.SetTitle('pp#Xi^{-};Q_{{3}} (GeV/c); C(Q_{{3}})')
        else:
            hCorrFunc.SetTitle('#bar{p}#bar{p}#bar{#Xi}^{+};Q_{{3}} (GeV/c); C(Q_{{3}})')
        hCorrFunc.Write()


def ProcessTriplets(distr:dict, outFile:TFile, normMin:float, normMax:float, doQA:bool, sumParticleAntiparticle:bool=True) -> None:
    outFile.cd()
    if(doQA):
        initQAdir=outFile.mkdir('Initial_QA')
        QA_histograms(distr, initQAdir,0)
        
    ReweightMoltiplicity(distr)
    
    if(doQA):
        reweightQAdir=outFile.mkdir('Reweighted_QA')
        QA_histograms(distr, reweightQAdir,1)
        partAntipartQAdir=outFile.mkdir('Particle_Antiparticle_QA')
        QA_histograms(distr, partAntipartQAdir,2)
        
    if(not doQA):
        # Salva sempre i risultati separati per particella e antiparticella
        WriteSeparateParticleAntiparticle(distr, normMin, normMax)

        # Somma le due specie solo se richiesto
        if(sumParticleAntiparticle):
            hSEtot, hMEtot = SumParticleAntiparticle(distr)
            hSEtot.SetName('hSEtot')
            hMEtot.SetName('hMEtot')
            hSEtot.Write()
            hMEtot.Write()
            hCorrFunc = ComputeCorrelationFunction(hSEtot, hMEtot,normMin,normMax)
            hCorrFunc.SetTitle('pp#Xi^{-} + #bar{p}#bar{p}#bar{#Xi}^{+};Q_{{3}} (GeV/c); C(Q_{{3}})')
            hCorrFunc.SetName('hCorrFunc_PPXi_Raw')
            hCorrFunc.Write()
    

  
if __name__ == "__main__":
    
    input_files =[
        '/home/feriorob/data/PPXi/September_data_new_framework/2022dir/AnalysisResults.root',
        '/home/feriorob/data/PPXi/September_data_new_framework/2023dir/AnalysisResults.root',
        '/home/feriorob/data/PPXi/September_data_new_framework/2024dir/AnalysisResults.root',
        
    ]
    
    boolQA = False
    sumParticleAntiparticle = True  # se False, particella e antiparticella restano separate (vengono comunque sempre scritte separate)
    if(boolQA):
        print("[INFO] Running in QA mode.")
        outputFile_path = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/PPXi/CF_PPXi_testLiteProduction_QA.root"
    else:
        print("[INFO] Running in Analysis mode.")
        outputFile_path = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/PPXi/CF_PPXi_testNewProduction.root"

    outFile = TFile(outputFile_path, 'RECREATE')
    
    normMin = 1.7 #normalization range for the correlation function
    normMax = 2.
    
    distr = LoadData(input_files, 20)
       
    ProcessTriplets(distr,outFile,normMin,normMax,boolQA,sumParticleAntiparticle)