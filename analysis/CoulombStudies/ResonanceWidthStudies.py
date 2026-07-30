from torchic.roopdf import load_fit_modules
load_fit_modules()
from torchic.roopdf import RooSillGeneralizedKstarPdf
from ROOT import RooRealVar, RooFormulaVar, RooGenericPdf, RooProdPdf, RooArgList, RooFit, TFile, TCanvas
import ROOT

RESONANCES = {
    'rho_782': {
        'mass': 782.65,
        'width': 8.49,
        'l': 1,
        'mass_daughter_1': 139.57, #pion
        'mass_daughter_2': 139.57, #pion
    }
}

# Parametri della correzione termica (fissi):
# - T fissata al freeze-out chimico (156.8 MeV)
# - pT del genitore fissato al centro del bin kT considerato (0.2-0.3 GeV/c -> 250 MeV/c)
T_VALUE  = 156.8   # MeV
PT_VALUE = 250.    # MeV/c, centro bin kT in [200, 300] MeV/c

kstar = RooRealVar('kstar', '#it{k}* (MeV/#it{c})', 0, 500)
outFile = TFile("/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/resonanceStudy/omegaResonance.root", "RECREATE")

for resonance, params in RESONANCES.items():
    mass = params['mass']
    width = params['width']
    l = params['l']
    mass_dughter_1 = params['mass_daughter_1']
    mass_dughter_2 = params['mass_daughter_2']

    pdf_pars_intrinsic_resolution = {
        'mass': RooRealVar('mass', 'mass', mass),
        'gamma': RooRealVar('gamma', 'gamma', width),
        'mass_daughter_1': RooRealVar('mass_daughter_1', 'mass_daughter_1', mass_dughter_1),
        'mass_daughter_2': RooRealVar('mass_daughter_2', 'mass_daughter_2', mass_dughter_2),
        'l': RooRealVar('l', 'l', l),
            }
    pdf_intrinsic_resolution = RooSillGeneralizedKstarPdf('sill', 'sill', kstar, *pdf_pars_intrinsic_resolution.values())

    # --- Termical distortion factor ---
    T = RooRealVar('T', 'T (MeV)', T_VALUE)
    T.setConstant(True)

    pT = RooRealVar('pT', 'p_{T} (MeV/#it{c})', PT_VALUE)
    pT.setConstant(True)

    m1 = pdf_pars_intrinsic_resolution['mass_daughter_1']
    m2 = pdf_pars_intrinsic_resolution['mass_daughter_2']

    # M(k*) = sqrt(k*^2+m1^2) + sqrt(k*^2+m2^2)
    M_of_kstar = RooFormulaVar(
        'M_of_kstar', 'M(k*)',
        'sqrt(@0*@0+@1*@1)+sqrt(@0*@0+@2*@2)',
        RooArgList(kstar, m1, m2)
    )

    # PS(M(k*), pT, T) = (M/sqrt(M^2+pT^2)) * exp(-sqrt(M^2+pT^2)/T)
    pdf_thermal_factor = RooGenericPdf(
        'PS', 'PS(M(k*),p_{T},T)',
        '(@0/sqrt(@0*@0+@1*@1))*exp(-sqrt(@0*@0+@1*@1)/@2)',
        RooArgList(M_of_kstar, pT, T)
    )

    # pdf finale = forma intrinseca (Sill) x distorsione termica (PS)
    pdf_thermal = RooProdPdf(
        f'{resonance}_thermal', f'{resonance}_thermal',
        RooArgList(pdf_intrinsic_resolution, pdf_thermal_factor)
    )

    # --- plot di confronto: Sill puro vs Sill x PS termico ---
    frame = kstar.frame()
    pdf_intrinsic_resolution.plotOn(frame, RooFit.LineColor(ROOT.kBlue))
    pdf_thermal.plotOn(frame, RooFit.LineColor(ROOT.kRed))

    outFile.cd()
    canvas = TCanvas()
    frame.Draw()
    canvas.Write(f"{resonance}_pdf")


outFile.Close()

