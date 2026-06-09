from importlib.metadata import distributions
from platform import system
from turtle import title

import numpy as np

from ROOT import TFile, TH1, TH2,gStyle, TCanvas, TDirectory, TH1F, TLatex, TLine

EVENT_TYPES = {"SE", "ME"}
SYSTEMS = {"ppXi", "antippXi"}




def LoadData(file_path, rebin):
    print(f"\n[INFO] Opening file: {file_path}")
    inFile = TFile.Open(file_path)
    if not inFile or inFile.IsZombie():
        raise RuntimeError(f"[ERROR] Cannot open ROOT file: {file_path}")

    distributions = {}

    for system in SYSTEMS:
        print(f"\n[INFO] Processing system: {system}")
        
        base_dir =f"femto-triplet-track-track-cascade_{system}"
        if not inFile.GetDirectory(base_dir):
            print(f"  [WARNING] Base directory not found: {base_dir}")
            continue
        
        ttc_dir = inFile.GetDirectory(f"{base_dir}/TrackTrackCascade")
        if not ttc_dir:
            print(f"  [WARNING] TrackTrackCascade directory not found in {base_dir}")
            continue
        
        distributions[system] = {}

        for event_type in EVENT_TYPES:
            print(f"  -> Event type: {event_type}")
            event_dir = f"{ttc_dir.GetPath()}/{event_type}"
            if not inFile.GetDirectory(event_dir):
                print(f"  [WARNING] Event type directory not found: {event_dir}")
                continue
        
            analysis_dir = f"{event_dir}/Analysis"
            if not inFile.GetDirectory(analysis_dir):
                print(f"  [WARNING] Analysis directory not found: {analysis_dir}")
                continue
            
            distributions[system][event_type] = {}
            hist_path = (f"femto-triplet-track-track-cascade_{system}/"f"TrackTrackCascade/{event_type}/Analysis/hQ3VsMult")

            obj = inFile.Get(hist_path)
            if not obj:
                print(f"  [WARNING] Histogram not found:")
                print(f"            {hist_path}")
                continue
            if not obj.InheritsFrom("TH2"):
                print(f"  [WARNING] Object is not a TH2:")
                print(f"            {hist_path}")
                print(f"            Type = {obj.ClassName()}")
                continue
            print(f"  [OK] Found histogram "f"({obj.GetNbinsX()} x {obj.GetNbinsY()} bins)")

            h_mult_vs_q3 = obj.Clone(f'hmult_vs_q3_{system}_{event_type}')
            h_mult_vs_q3.SetDirectory(0)

            if rebin > 1:
                print(f"  [INFO] RebinX({rebin})")
                h_mult_vs_q3.RebinX(rebin)

            distributions[system][event_type]['mult_vs_q3'] = h_mult_vs_q3

            # Projection Q3
            h_q3 = h_mult_vs_q3.ProjectionX(f'hQ3_{system}_{event_type}')
            h_q3.SetDirectory(0)

            distributions[system][event_type]['q3'] = h_q3

            # Projection multiplicity
            h_mult = h_mult_vs_q3.ProjectionY(f'hMult_{system}_{event_type}')
            h_mult.SetDirectory(0)

            distributions[system][event_type]['mult'] = h_mult

            print(f"  [OK] Created projections:"f" q3 ({h_q3.GetNbinsX()} bins),"f" mult ({h_mult.GetNbinsX()} bins)")

    print("\n[INFO] Finished loading distributions")
    inFile.Close()
    return distributions

        
def ReweightMoltiplicity(distributions,indexCall):
    

    for system in SYSTEMS:

        hSE = distributions[system]['SE']['mult_vs_q3']
        hME = distributions[system]['ME']['mult_vs_q3']
        
        nMultBins = hSE.GetYaxis().GetNbins()
        
        hSE_q3_Tot =TH1F(f'hSE_q3_Tot_{system}_{indexCall}', 'hSE_q3_Tot', hSE.GetXaxis().GetNbins(), hSE.GetXaxis().GetXmin(), hSE.GetXaxis().GetXmax())
        hME_q3_Tot =TH1F(f'hME_q3_Tot_{system}_{indexCall}', 'hME_q3_Tot', hME.GetXaxis().GetNbins(), hME.GetXaxis().GetXmin(), hME.GetXaxis().GetXmax())
        hME_mult_Tot =TH1F(f'hME_mult_Tot_{system}_{indexCall}', 'hME_mult_Tot', hME.GetYaxis().GetNbins(), hME.GetYaxis().GetXmin(), hME.GetYaxis().GetXmax())
        hSE_mult_Tot =TH1F(f'hSE_mult_Tot_{system}_{indexCall}', 'hSE_mult_Tot', hSE.GetYaxis().GetNbins(), hSE.GetYaxis().GetXmin(), hSE.GetYaxis().GetXmax())

        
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
    h_sumSE.Reset()
    h_sumSE.SetDirectory(0)
    h_sumME = h_particleME.Clone('hSumME')
    h_sumME.Reset()
    h_sumME.SetDirectory(0)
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


def QA_histograms(distributions, fileIn) -> None:
    print('Creating QA histograms...')
    fileIn.cd()
    
    Q3_mult_dir =fileIn.mkdir('Q3_mult')
    parti_antiparti_dir = fileIn.mkdir('Particle_Antiparticle')
    parti_antiparticle_CF_dir = fileIn.mkdir('Particle_Antiparticle_CF')
    
    for system in SYSTEMS:
        for event_type in EVENT_TYPES:
            c = TCanvas(f'c_{system}_{event_type}',f'QA {system} {event_type}',800,600)
            Q3_mult_dir.cd()
            distributions[system][event_type]['mult_vs_q3'].Draw('colz')
            c.Write()
            
        Q3_mult_dir.cd()
        hq3SE = distributions[system]['SE']['q3']
        hq3SE.SetName(f'hq3_SE_{system}')
        hq3SE_norm = hq3SE.Clone(f'hq3_SE_normalized_{system}')
        Normalization_to_one(hq3SE_norm)
        hq3SE_norm.SetName(f'hq3_SE_normalized_{system}')
        
        hq3ME = distributions[system]['ME']['q3']
        hq3ME.SetName(f'hq3_ME_{system}')
        hq3ME_norm = hq3ME.Clone(f'hq3_ME_normalized_{system}')
        Normalization_to_one(hq3ME_norm)
        hq3ME_norm.SetName(f'hq3_ME_normalized_{system}')
        
        hMultME = distributions[system]['ME']['mult']
        hMultME.SetName(f'hMult_ME_{system}')
        hMultME_norm = hMultME.Clone(f'hMult_ME_normalized_{system}')
        Normalization_to_one(hMultME_norm)
        hMultME_norm.SetName(f'hMult_ME_normalized_{system}')
        hMultSE = distributions[system]['SE']['mult']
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
        c_q3  = TCanvas(f'c_q3_{system}',f'q3 distributions {system}',800,600)  
        c_q3.cd()
        c_q3.SetTitle(f'q3 distributions {system}')
        hq3SE.SetLineColor(2)
        hq3ME.SetLineColor(861)
        hq3SE.SetStats(0)
        hq3ME.SetStats(0)
        hq3SE.SetTitle('SE;Q_{{3}} (GeV/c);Counts')
        hq3SE.Draw('hist')
        hq3ME.SetTitle('ME;Q_{{3}} (GeV/c);Counts')
        hq3ME.Draw('hist same')
        c_q3.BuildLegend()
        c_q3.Write()
        
        c_mult = TCanvas(f'c_mult_{system}',f'Multiplicity distributions {system} ',800,600)
        c_mult.cd()
        c_mult.SetTitle(f'Multiplicity distributions {system}')
        hMultSE.SetLineColor(2)
        hMultME.SetLineColor(861)
        hMultSE.SetStats(0)
        hMultME.SetStats(0)
        hMultSE.SetTitle('SE;Multiplicity;Counts')
        hMultSE.Draw('hist')
        hMultME.SetTitle('ME;Multiplicity;Counts')
        hMultME.Draw('hist same')
        c_mult.BuildLegend()
        c_mult.Write()
        
        ReweightMoltiplicity(distributions,0)
        
        hME_rew = distributions[system]['ME']['q3_reweighted']
        Normalization_to_one(hME_rew)
        hME_mult_rew = distributions[system]['ME']['mult_reweighted']
        Normalization_to_one(hME_mult_rew)
        
        hSE_mult_rew = distributions[system]['SE']['mult_reweighted']
        Normalization_to_one(hSE_mult_rew)
        
        hME_norew_mult = distributions[system]['ME']['mult']
        Normalization_to_one(hME_norew_mult)
        
        gStyle.SetOptStat(0)
        c_mult_rew_norm = TCanvas(f'c_mult_{system}_rew',f'Multiplicity distributions reweighted {system} ',800,600)
        c_mult_rew_norm.cd()
        c_mult_rew_norm.SetTitle(f'Multiplicity distributions reweighted {system}')
        hME_mult_rew.SetLineColor(1)
        hME_mult_rew.SetMarkerStyle(24)
        hME_mult_rew.SetLineWidth(2)
        hME_mult_rew.SetMarkerColor(1)
        hME_mult_rew.SetStats(0)
        hME_mult_rew.SetTitle('ME multiplicity reweighted;Multiplicity;Counts')
        hSE_mult_rew.SetLineColor(2)
        hSE_mult_rew.SetMarkerStyle(21)
        hSE_mult_rew.SetMarkerColor(2)
        hSE_mult_rew.SetTitle('SE;Multiplicity;Counts')
        hSE_mult_rew.Draw('E1')
        hME_norew_mult.SetLineColor(861)
        hME_norew_mult.SetMarkerStyle(22)
        hME_norew_mult.SetMarkerColor(861)
        hME_norew_mult.SetTitle('ME;Multiplicity;Counts')
        hME_norew_mult.Draw('E1 same')
        hME_mult_rew.Draw('E1 same')
        title = TLatex()
        title.SetNDC()
        title.SetTextSize(0.04)
        title.DrawLatex(0.15,0.93,f"Multiplicity distributions reweighted {system}")
        c_mult_rew_norm.BuildLegend()
        c_mult_rew_norm.Write()
        
        gStyle.SetOptStat(0)
        c_q3_rew_norm = TCanvas(f'c_q3_{system}_rew',f'q3 distributions reweighted {system} ',800,600)
        c_q3_rew_norm.cd()
        c_q3_rew_norm.SetTitle(f'q3 distributions reweighted {system}')
        hME_rew.SetLineColor(1)
        hME_rew.SetMarkerStyle(24)
        hME_rew.SetLineWidth(2)
        hME_rew.SetMarkerColor(1)
        hME_rew.SetStats(0)
        hME_rew.SetTitle('ME q3 reweighted;Q_{{3}} (GeV/c);Counts')
        hq3SE_norm.SetLineColor(2)
        hq3SE_norm.SetMarkerStyle(21)
        hq3SE_norm.SetMarkerColor(2)
        hq3SE_norm.Draw('E1')
        hq3ME_norm.SetLineColor(861)
        hq3ME_norm.SetMarkerStyle(22)
        hq3ME_norm.SetMarkerColor(861)
        hq3ME_norm.Draw('E1 same')
        hME_rew.Draw('E1 same')
        title = TLatex()
        title.SetNDC()
        title.SetTextSize(0.04)
        title.DrawLatex(0.15,0.93,f"Q3 distributions reweighted {system}")
        c_q3_rew_norm.BuildLegend()
        c_q3_rew_norm.Write()
        
            
    
    
    for event_type in EVENT_TYPES:
        parti_antiparti_dir.cd()
        hPP = distributions['ppXi'][event_type]['q3']
        hPP.SetName(f'hPP_q3_{event_type}') 
        hAntiPP = distributions['antippXi'][event_type]['q3']
        hAntiPP.SetName(f'hAntiPP_q3_{event_type}')

        c = TCanvas(f'c_q3_particle_antiparticle_{event_type}',f'q3 comparison {event_type}',800,600)
        hPP.SetLineColor(906)
        hAntiPP.SetLineColor(8)
        hPP.SetStats(0)
        hAntiPP.SetStats(0)
        hPP.SetTitle('particle;Q_{{3}} (GeV/c);Counts')
        hPP.Draw('E1')
        hAntiPP.SetTitle('antiparticle;Q_{{3}} (GeV/c);Counts')
        hAntiPP.Draw('E1 same')
        c.BuildLegend()
        c.Write()
    
    ReweightMoltiplicity(distributions,1)
    
    hPP_rew = distributions['ppXi']['ME']['q3_reweighted']
    hAntiPP_rew = distributions['antippXi']['ME']['q3_reweighted']
    
    c_rew = TCanvas('c_q3_particle_antiparticle_reweighted','q3 comparison reweighted',800,600)
    hPP_rew.SetLineColor(906)
    hPP_rew.SetMarkerStyle(33)
    hPP_rew.SetMarkerColor(906)
    hAntiPP_rew.SetLineColor(8)
    hAntiPP_rew.SetMarkerStyle(20)
    hAntiPP_rew.SetMarkerColor(8)
    hPP_rew.SetStats(0)
    hAntiPP_rew.SetStats(0)
    hPP_rew.SetTitle('pp#Xi^{-} reweighted;Q_{{3}} (GeV/c);Counts')
    hPP_rew.Draw('E1')
    hAntiPP_rew.SetTitle('#bar{p}#bar{p}#bar{#Xi}^{+} reweighted;Q_{{3}} (GeV/c);Counts')
    hAntiPP_rew.Draw('E1 same')
    c_rew.BuildLegend()
    c_rew.Write()
    
    parti_antiparticle_CF_dir.cd()
    hCF_PP = ComputeCorrelationFunction(distributions['ppXi']['SE']['q3'],distributions['ppXi']['ME']['q3_reweighted'],1.,2.)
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

def ProcessTriplets(distr:dict, outFile:TFile, normMin:float, normMax:float) -> None:
    dirFinal = outFile.mkdir('FinalResults')
    dirFinal.cd()
    ReweightMoltiplicity(distr)
    hSEtot, hMEtot = SumParticleAntiparticle(distr)
    hSEtot.SetName('hSEtot')
    hMEtot.SetName('hMEtot')
    hSEtot.Write()
    hMEtot.Write()
    hCorrFunc = ComputeCorrelationFunction(hSEtot, hMEtot,normMin,normMax)
    hCorrFunc.SetName('hCorrFunc_PPXi_Raw')
    hCorrFunc.Write()
    

  
if __name__ == "__main__":
    inputFile_path = '/home/feriorob/data/PPXi/PPXi_2023/AnalysisResults_ppXi_2023.root'
    outputFile_path = "/home/feriorob/PhD_analysis/analysis/output_files/PPXi/CF_PPXi_Raw_23.root"
    boolQA = True
    boolDoAnalysis = False
    
    distr = LoadData(inputFile_path,8)
    
    if boolQA: #only QA
        outputFileQA_path = "/home/feriorob/PhD_analysis/analysis/output_files/PPXi/CF_PPXi_Raw_23_QA.root"
        outFileQA = TFile(outputFileQA_path, 'RECREATE')
        QA_histograms(distr,outFileQA)
        
    if boolDoAnalysis: #Analysis
        normMin = 3.
        normMax = 6.
        outFile = TFile(outputFile_path, 'RECREATE')
        ProcessTriplets(distr, outFile,normMin,normMax)
        
    