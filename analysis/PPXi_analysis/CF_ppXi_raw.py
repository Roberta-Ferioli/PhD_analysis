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

def QA_histograms(distributions, directory: str) -> None:
    print('Creating QA histograms...')
    directory.cd()
    
    Q3_mult_dir =directory.mkdir('Q3_mult')
    mult_projections_dir = directory.mkdir('Multiplicity_projections')
    parti_antiparti_dir = directory.mkdir('Particle_Antiparticle')
    
    for system in SYSTEMS:
        for event_type in EVENT_TYPES:
            c = TCanvas(
                f'c_{system}_{event_type}',
                f'QA {system} {event_type}',
                800,
                600
            )
            Q3_mult_dir.cd()
            distributions[system][event_type]['q3vsmult'].Draw('colz')
            c.Write()

        h2_se = distributions[system]['SE']['q3vsmult']
        h2_me = distributions[system]['ME']['q3vsmult']
        nQ3Bins = h2_se.GetYaxis().GetNbins()
        for iq3 in range(1, nQ3Bins + 1):
            q3min = h2_se.GetYaxis().GetBinLowEdge(iq3)
            q3max = h2_se.GetYaxis().GetBinUpEdge(iq3)
            hMultSE = h2_se.ProjectionX(
                f'hMultSE_{system}_q3bin{iq3}',
                iq3,
                iq3
            )

            hMultME = h2_me.ProjectionX(
                f'hMultME_{system}_q3bin{iq3}',
                iq3,
                iq3
            )

            hMultSE.SetDirectory(0)
            hMultME.SetDirectory(0)

            cComp = TCanvas(
                f'c_{system}_q3bin{iq3}',
                f'{system}: {q3min:.3f} < q3 < {q3max:.3f}',
                800,
                600
            )

            hMultSE.SetLineColor(2)
            hMultME.SetLineColor(4)

            hMultSE.SetStats(0)
            hMultME.SetStats(0)

            hMultSE.SetTitle(
                f'{system};Multiplicity;Counts'
            )
            mult_projections_dir.cd()
            hMultSE.Draw('hist')
            hMultME.Draw('hist same')

            cComp.BuildLegend()
            cComp.Write()
    
    parti_antiparti_dir.cd()
    for event_type in EVENT_TYPES:

        hPP = distributions['ppXi'][event_type]['q3']
        hAntiPP = distributions['antippXi'][event_type]['q3']

        c = TCanvas(
            f'c_q3_particle_antiparticle_{event_type}',
            f'q3 comparison {event_type}',
            800,
            600
        )

        hPP.SetLineColor(1)
        hAntiPP.SetLineColor(8)

        hPP.SetStats(0)
        hAntiPP.SetStats(0)

        hPP.SetTitle(
            f'{event_type};q_{{3}};Counts'
        )

        hPP.Draw('hist')
        hAntiPP.Draw('hist same')
        c.BuildLegend()
        c.Write()
            
def Normalization():
    #to write
    
def ReweightMoltiplicity():
    #to write   
        

if __name__ == "__main__":
    inputFile_path = 'AnalysisResults.root'
    outputFile_path = 'CF_PPXi_Raw_QA.root'
    boolQA = True
    
    distr = load_data(inputFile_path)
    outFile = TFile(outputFile_path, 'RECREATE')
    if boolQA:
        QA_histograms(distr, outFile)