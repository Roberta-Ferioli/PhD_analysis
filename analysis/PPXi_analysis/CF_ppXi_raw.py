from importlib.metadata import distributions
from platform import system

import numpy as np
from ROOT import TFile, TH1, TCanvas, TDirectory

EVENT_TYPES = {"SE", "ME"}
SYSTEMS = {"ppXi", "antippXi"}

def load_data(file_path,bw=None):
    inFile = TFile.Open(file_path)
    
    distributions = {}
    
    for system in SYSTEMS:
        distributions[system] = {}
        
        for event_type in EVENT_TYPES:
            distributions[system][event_type] = {}
            h_Q3vsMultvsCent = inFile.Get(f'femto-triplet-track-track-cascade_{system}/TrackTrackCascade/{event_type}/analysis/hQ3VsMultVsCent')
            
            distributions[system][event_type]['q3vsmult'] = h_Q3vsMultvsCent.Projection(0,2)
            distributions[system][event_type]['q3vsmult'].SetName(f'hQ3VsMult_{system}_{event_type}')
            distributions[system][event_type]['q3vsmult'].SetDirectory(0)
            
            distributions[system][event_type]['q3'] = distributions[system][event_type]['q3vsmult'].ProjectionY(f'hQ3_{system}_{event_type}')
            distributions[system][event_type]['q3'].SetDirectory(0)
            
            distributions[system][event_type]['mult'] = distributions[system][event_type]['q3vsmult'].ProjectionX(f'hMult_{system}_{event_type}')
            distributions[system][event_type]['mult'].SetDirectory(0)
            
            
            if bw is not None:
                    rebin = round(bw / distributions[system][event_type]['q3vsmult'].GetYaxis().GetBinWidth(1))
                    if rebin < 1:
                        print('Rebin value too small. Check your units')
                    if rebin >=  distributions[system][event_type]['q3vsmult'].GetNbinsX():
                        print('Very large rebin value. Check your units')

                    distributions[system][event_type]['q3vsmult'].RebinY(rebin)
    return distributions

        
def ReweightMoltiplicity(distributions):

    for system in SYSTEMS:

        hSE = distributions[system]['SE']['q3vsmult']
        hME = distributions[system]['ME']['q3vsmult']

        hMErew = hME.Clone(f'hME_reweighted_{system}')
        hMErew.Reset()
        hMErew.SetDirectory(0)

        nMultiBins = hME.GetXaxis().GetNbins()
        nQ3Bins = hME.GetYaxis().GetNbins()

        for iq3 in range(1, nQ3Bins + 1):

            hMultSE = hSE.ProjectionX(f'hMultSE_{system}_q3bin{iq3}', iq3, iq3)
            hMultME = hME.ProjectionX(f'hMultME_{system}_q3bin{iq3}', iq3, iq3)

            hMultSE.SetDirectory(0)
            hMultME.SetDirectory(0)

            for imult in range(1, nMultiBins + 1):

                seIntegral = hMultSE.Integral(imult, imult)
                meIntegral = hMultME.Integral(imult, imult)

                weight = seIntegral / meIntegral if meIntegral > 0 else 0.0

                old_content = hME.GetBinContent(imult, iq3)

                hMErew.SetBinContent(imult, iq3, old_content * weight)
                hMErew.SetBinError(imult, iq3, hME.GetBinError(imult, iq3) * weight)

        distributions[system]['ME']['q3vsmult_reweighted'] = hMErew
        distributions[system]['ME']['q3_reweighted'] = hMErew.ProjectionY(
            f'hQ3_ME_reweighted_{system}'
        )
        distributions[system]['ME']['q3_reweighted'].SetDirectory(0)

        distributions[system]['ME']['mult_reweighted'] = hMErew.ProjectionX(
            f'hMult_ME_reweighted_{system}'
        )
        distributions[system]['ME']['mult_reweighted'].SetDirectory(0)
        
        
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
    mult_projections_dir = fileIn.mkdir('Multiplicity_projections')
    parti_antiparti_dir = fileIn.mkdir('Particle_Antiparticle')
    parti_antiparti_reweted_dir = fileIn.mkdir('Particle_Antiparticle_Reweighted')
    parti_antiparticle_CF_dir = fileIn.mkdir('Particle_Antiparticle_CF')
    
    for system in SYSTEMS:
        for event_type in EVENT_TYPES:
            c = TCanvas(f'c_{system}_{event_type}',f'QA {system} {event_type}',800,600)
            Q3_mult_dir.cd()
            distributions[system][event_type]['q3vsmult'].Draw('colz')
            c.Write()

        h2_se = distributions[system]['SE']['q3vsmult']
        h2_me = distributions[system]['ME']['q3vsmult']
        nQ3Bins = h2_se.GetYaxis().GetNbins()
        for iq3 in range(1, nQ3Bins + 1):
            q3min = h2_se.GetYaxis().GetBinLowEdge(iq3)
            q3max = h2_se.GetYaxis().GetBinLowEdge(iq3+1)
            hMultSE = h2_se.ProjectionX(f'hMultSE_{system}_q3bin{iq3}',iq3,iq3)

            hMultME = h2_me.ProjectionX(f'hMultME_{system}_q3bin{iq3}',iq3,iq3)

            hMultSE.SetDirectory(0)
            hMultME.SetDirectory(0)

            cComp = TCanvas(f'c_{system}_q3bin{iq3}',f'{system}: {q3min:.3f} < q3 < {q3max:.3f}',800,600)

            hMultSE.SetLineColor(2)
            hMultME.SetLineColor(4)

            hMultSE.SetStats(0)
            hMultME.SetStats(0)

            hMultSE.SetTitle(f'{system};Multiplicity;Counts')
            mult_projections_dir.cd()
            hMultSE.Draw('hist')
            hMultME.Draw('hist same')

            cComp.BuildLegend()
            cComp.Write()
    
    parti_antiparti_dir.cd()
    for event_type in EVENT_TYPES:

        hPP = distributions['ppXi'][event_type]['q3']
        hAntiPP = distributions['antippXi'][event_type]['q3']

        c = TCanvas(f'c_q3_particle_antiparticle_{event_type}',f'q3 comparison {event_type}',800,600)
        hPP.SetLineColor(1)
        hAntiPP.SetLineColor(8)
        hPP.SetStats(0)
        hAntiPP.SetStats(0)
        hPP.SetTitle(f'{event_type};q_{{3}};Counts')
        hPP.Draw('hist')
        hAntiPP.Draw('hist same')
        c.BuildLegend()
        c.Write()
        
        parti_antiparti_reweted_dir.cd()
        ReweightMoltiplicity(distributions)
        hPP_rew = distributions['ppXi']['ME']['q3_reweighted']
        hAntiPP_rew = distributions['antippXi']['ME']['q3_reweighted']
        c_rew = TCanvas(f'c_q3_particle_antiparticle_reweighted_{event_type}',f'q3 comparison reweighted {event_type}',800,600)
        hPP_rew.SetLineColor(1)
        hAntiPP_rew.SetLineColor(8)
        hPP_rew.SetStats(0)
        hAntiPP_rew.SetStats(0)
        hPP_rew.SetTitle(f'{event_type} reweighted;q_{{3}};Counts')
        hPP_rew.Draw('hist')
        hAntiPP_rew.Draw('hist same')
        c_rew.BuildLegend()
        c_rew.Write()
        
        parti_antiparticle_CF_dir.cd()
        hCF_PP = ComputeCorrelationFunction(distributions['ppXi']['SE']['q3'],distributions['ppXi']['ME']['q3_reweighted'],0.8,1.2)
        hCF_AntiPP = ComputeCorrelationFunction(distributions['antippXi']['SE']['q3'],distributions['antippXi']['ME']['q3_reweighted'],0.8,1.2)
        c_CF = TCanvas(f'c_q3_CF_particle_antiparticle_{event_type}',f'q3 CF comparison {event_type}',800,600)
        hCF_PP.SetLineColor(1)
        hCF_AntiPP.SetLineColor(8)
        hCF_PP.SetStats(0)
        hCF_AntiPP.SetStats(0)
        hCF_PP.SetTitle(f'{event_type} CF comparison;q_{{3}};CF')
        hCF_PP.Draw('hist')
        hCF_AntiPP.Draw('hist same')
        c_CF.BuildLegend()
        c_CF.Write()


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
    inputFile_path = '/home/feriorob/data/PPXi/PPXi_2022/AnalysisResults_22.root'
    outputFile_path = "/home/feriorob/PhD_analysis/analysis/output_files/PPXi/CF_PPXi_Raw_22.root"
    boolQA = True
    boolDoAnalysis = False
    
    distr = load_data(inputFile_path)
    
    if boolQA: #only QA
        outputFileQA_path = "/home/feriorob/PhD_analysis/analysis/output_files/PPXi/CF_PPXi_Raw_22_QA.root"
        outFileQA = TFile(outputFileQA_path, 'RECREATE')
        QA_histograms(distr,outFileQA)
        
    if boolDoAnalysis: #Analysis
        normMin = 0.8
        normMax = 1.2
        outFile = TFile(outputFile_path, 'RECREATE')
        ProcessTriplets(distr, outFile,normMin,normMax)
        
    