#include "/home/feriorob/PhD_analysis/analysis/CoulombStudies/TwoBodyDoubleGauss.h"

#include <TCanvas.h>
#include <TMultiGraph.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TSystem.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <sstream>

struct Input {
    double M1 = 0, M2 = 0, q1q2 = 0;
    int    L = 0, nstarts = 50;
    double f = 0, d = 0, ferr = 0, derr = 0, kmin = 10, kmax = 60;
    TwoBodyDoubleGaus::FitRange rg;
};

// Formato come il file del Python: "chiave valore" o "chiave min max"; commenti con #.
// par1=V1, par2=sigma1, par3=V2, par4=sigma2. Un solo numero -> parametro fisso.
// coulomb = prodotto delle cariche con segno (pi+pi-: -1, pi+pi+: +1, pi0pi0: 0).
bool ReadInput(const char* fn, Input& in) {
    std::ifstream f(fn);
    if (!f) return false;
    auto setRange = [&](int idx, std::istringstream& ss) {
        double a, b; ss >> a; if (!(ss >> b)) b = a;
        in.rg.lo[idx] = a; in.rg.hi[idx] = b;
    };
    std::string line;
    while (std::getline(f, line)) {
        auto h = line.find('#');
        if (h != std::string::npos) line.erase(h);
        std::istringstream ss(line);
        std::string key;
        if (!(ss >> key)) continue;
        for (auto& c : key) c = std::tolower(c);
        if      (key == "m1")      ss >> in.M1;
        else if (key == "m2")      ss >> in.M2;
        else if (key == "coulomb") ss >> in.q1q2;
        else if (key == "pw")      { std::string w; ss >> w;
                                     char c = std::tolower(w.empty() ? 's' : w[0]);
                                     in.L = (c=='s')?0 : (c=='p')?1 : (c=='d')?2 : (c=='f')?3 : 0; }
        else if (key == "f_goal")  ss >> in.f;
        else if (key == "d_goal")  ss >> in.d;
        else if (key == "f_err")   ss >> in.ferr;
        else if (key == "d_err")   ss >> in.derr;
        else if (key == "kmin")    ss >> in.kmin;
        else if (key == "kmax")    ss >> in.kmax;
        else if (key == "nstarts") ss >> in.nstarts;
        else if (key == "par1")    setRange(2, ss);   // V1
        else if (key == "par2")    setRange(0, ss);   // sigma1
        else if (key == "par3")    setRange(3, ss);   // V2
        else if (key == "par4")    setRange(1, ss);   // sigma2
    }
    if (in.ferr == 0) in.ferr = std::max(0.01 * std::abs(in.f), 0.01);
    if (in.derr == 0) in.derr = std::max(0.01 * std::abs(in.d), 0.01);
    return true;
}

void two_body_double_gaus_fit(const char* inputFile = "input_pipi.txt") {
    gsl_set_error_handler_off();
    gSystem->mkdir("output", true);

    Input in;
    if (!ReadInput(inputFile, in)) { std::cerr << "Cannot open " << inputFile << "\n"; return; }
    if (in.M1 <= 0 || in.M2 <= 0) { std::cerr << "M1 and M2 must be set and > 0\n"; return; }

    TwoBodyDoubleGaus sys(in.M1, in.M2, in.q1q2, in.L);
    std::cout << "M1 = " << in.M1 << ", M2 = " << in.M2 << " MeV, q1q2 = " << in.q1q2
              << ", L = " << in.L << "\n"
              << "f0 = " << in.f << " +/- " << in.ferr
              << ", d0 = " << in.d << " +/- " << in.derr << "\n";

    sys.FitToScatteringParameters(in.f, in.d, in.ferr, in.derr, in.rg,
                                  in.kmin, in.kmax, in.nstarts, 1.0);

    // --- delta(k): potenziale fittato vs ERE ---
    TCanvas* c1 = new TCanvas("c1", "Phase shift", 900, 600);
    TGraph* gp = new TGraph();
    TGraph* ge = new TGraph();
    const double qmax = std::max(100.0, 1.5 * in.kmax);
    const int    np   = 100;
    for (int i = 0; i < np; ++i) {
        double q = 1.0 + (qmax - 1.0) * i / (np - 1);
        gp->SetPoint(i, q, sys.PhaseShift(q) * 180.0 / TBG_PI);
        ge->SetPoint(i, q, sys.EREPhaseShift(q, in.f, in.d) * 180.0 / TBG_PI);
    }
    gp->SetLineColor(kRed);   gp->SetLineWidth(3);
    ge->SetLineColor(kBlack); ge->SetLineStyle(2); ge->SetLineWidth(2);
    TMultiGraph* mg = new TMultiGraph();
    mg->Add(gp, "L"); mg->Add(ge, "L");
    mg->SetTitle(";#it{k}* (MeV/#it{c});#delta (degrees)");
    mg->Draw("A");
    TLegend* leg = new TLegend(0.55, 0.15, 0.88, 0.30);
    leg->AddEntry(gp, "Fitted potential", "l");
    leg->AddEntry(ge, "ERE (f0, d0)", "l");
    leg->SetBorderSize(0); leg->Draw();
    c1->Print("output/scatpar_phase_shift.pdf");

    // --- V(r) ---
    TCanvas* c2 = new TCanvas("c2", "Potential", 900, 600);
    TGraph* gv = new TGraph();
    for (int i = 0; i < 250; ++i) gv->SetPoint(i, i * 0.04, sys.Potential(i * 0.04));
    gv->SetLineColor(kBlue); gv->SetLineWidth(3);
    gv->SetTitle("Double-Gaussian potential;#it{r} (fm);#it{V} (MeV)");
    gv->Draw("AL");
    c2->Print("output/scatpar_potential.pdf");

    // --- parametri finali ---
    double s1, s2, V1, V2;
    sys.GetParameters(s1, s2, V1, V2);
    std::ofstream out("output/scatpar_potential_params.txt");
    out << "# V(r) = V1 exp(-r^2/sigma1^2) + V2 exp(-r^2/sigma2^2)\n"
        << "V1     " << V1 << "   # MeV\n"
        << "sigma1 " << s1 << "   # fm\n"
        << "V2     " << V2 << "   # MeV\n"
        << "sigma2 " << s2 << "   # fm\n";
    std::cout << "Parameters written to output/scatpar_potential_params.txt\n";
}