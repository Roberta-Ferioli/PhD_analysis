// Interpolation of (r_p, r_r) to the pT of fit 2, from the fits done in several pT bins.
//
// Input : one .txt per pT bin, columns:
//         name  p  f_res  lambdaFlat  r_p  err_r_p  r_r  err_r_r  chi2  ndf  valid
//         (the correlation between r_p and r_r is NOT in the files -> rho_stat = 0)
// Idea  : radii are linear in pT -> r*(config) = sum_i L_i * r_i(config), with L_i the weights of a
//         weighted linear fit evaluated at pT*. The SAME configuration is used in all the bins,
//         so the systematic is fully correlated between bins.
//         Configs are matched BY NAME in each bin (a missing config in one bin only discards that config).
// Output: r* +- stat +- sys (3 sources: ThermalFIST (pd... fr/p), lambdaFlat (pd), kmax),
//         and a file with the pairs for fit 2.
//
// Config name: pd<il>_fr<is>_p<is>_lin0_kmin0_kmax<ik>   nominal = pd1_fr1_p1_lin0_kmin0_kmax1
//   is : ThermalFIST pair (f_res, p)   il : lambdaFlat variation   ik : kmax
//
// Usage: root -l -q InterpolateRadii.C
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <map>
#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <cstdio>

// ===================== USER SETTINGS =====================
const std::string dir = "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/";
const std::vector<double>      pTbins = {0.25, 0.35, 0.45, 0.55, 0.65, 0.75};   // <pT> of each bin (GeV/c)
const std::vector<std::string> files  = {
    dir + "CF_pipi_CombinedFit_Syst_50_bin1Components_strongInt.txt",
    dir + "CF_pipi_CombinedFit_Syst_50_bin2Components_strongIn.txt",
    dir + "CF_pipi_CombinedFit_Syst_50_bin3Components_strongIn.txt",
    dir + "CF_pipi_CombinedFit_Syst_50_bin4Components_strongIn.txt",
    dir + "CF_pipi_CombinedFit_Syst_50_bin5Components_strongIn.txt",
    dir + "CF_pipi_CombinedFit_Syst_50_bin6Components_strongIn.txt"};
const double           pTstar = 0.2964;                      // <pT> of the data of fit 2
const std::vector<int> use    = {0, 1, 2, 3, 4, 5};          // bins in the linear fit (two neighbours -> {0,1})
const std::string      outTxt = dir + "CF_pipi_CombinedFit_Syst_50_Extrapolated_StrongInt.txt";
// =========================================================

struct Row { std::string name; double rp, drp, rr, drr, corr, chi2, ndf, p, lam; int valid; };

// columns: name p f_res lambdaFlat r_p err_r_p r_r err_r_r chi2 ndf valid
std::vector<Row> Read(const std::string& path)
{
    std::vector<Row> v;
    std::ifstream f(path);
    if (!f) { std::cerr << "ERROR: cannot open " << path << std::endl; return v; }
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::vector<std::string> t; std::string s;
        while (ss >> s) t.push_back(s);
        if (t.size() < 11) continue;
        auto d = [&](int i) { return std::strtod(t[i].c_str(), nullptr); };   // also reads "nan"
        Row r;
        r.name  = t[0];
        r.p     = d(1);
        r.lam   = d(3);
        r.rp    = d(4);  r.drp = d(5);
        r.rr    = d(6);  r.drr = d(7);
        r.corr  = 0.;                       // not available in the files
        r.chi2  = d(8);  r.ndf = d(9);
        r.valid = (int)d(10);
        v.push_back(r);
    }
    return v;
}

// weights L_i such that r*(x*) = sum_i L_i r_i for a weighted linear fit r = a + b x
std::vector<double> Weights(const std::vector<double>& x, const std::vector<double>& s, double xs)
{
    double S = 0, Sx = 0, Sxx = 0;
    for (int i : use) { double w = 1./(s[i]*s[i]); S += w; Sx += w*x[i]; Sxx += w*x[i]*x[i]; }
    double D = S*Sxx - Sx*Sx;
    std::vector<double> L(x.size(), 0.);
    for (int i : use) {
        double w = 1./(s[i]*s[i]);
        L[i] = w*(Sxx - Sx*x[i] + xs*(S*x[i] - Sx))/D;
    }
    return L;
}

// chi2/ndf of the linear fit on the nominal values (linearity check)
void LinearityCheck(const char* lab, const std::vector<double>& x, const std::vector<double>& y,
                    const std::vector<double>& s)
{
    if (use.size() < 3) { printf("%s: only two bins, no linearity check possible\n", lab); return; }
    double S = 0, Sx = 0, Sxx = 0, Sy = 0, Sxy = 0;
    for (int i : use) { double w = 1./(s[i]*s[i]); S += w; Sx += w*x[i]; Sxx += w*x[i]*x[i]; Sy += w*y[i]; Sxy += w*x[i]*y[i]; }
    double D = S*Sxx - Sx*Sx, a = (Sxx*Sy - Sx*Sxy)/D, b = (S*Sxy - Sx*Sy)/D, chi2 = 0;
    for (int i : use) chi2 += pow((y[i] - a - b*x[i])/s[i], 2);
    printf("%s: linear fit a = %.3f, b = %.3f fm/(GeV/c), chi2/ndf = %.2f/%d\n", lab, a, b, chi2, (int)use.size() - 2);
}

using M2 = std::array<std::array<double,2>,2>;

void InterpolateRadii()
{
    const int nb = files.size();
    if ((int)pTbins.size() != nb) { std::cerr << "ERROR: pTbins and files have different sizes\n"; return; }
    for (int i : use)
        if (i < 0 || i >= nb) { std::cerr << "ERROR: invalid bin index in use: " << i << "\n"; return; }

    // ----- read the files, index the configs by name in each bin -----
    std::vector<std::vector<Row>> T(nb);
    std::vector<std::map<std::string, size_t>> idx(nb);
    for (int i = 0; i < nb; ++i) {
        T[i] = Read(files[i]);
        if (T[i].empty()) { std::cerr << "ERROR: no rows read for bin " << i << "\n"; return; }
        for (size_t j = 0; j < T[i].size(); ++j) idx[i][T[i][j].name] = j;
        if (!idx[i].count("nominal")) { std::cerr << "ERROR: no nominal row in bin " << i << "\n"; return; }
        printf("bin %d: %zu configs read\n", i, T[i].size());
    }
    // list of configs = those of the first used bin
    const int i0 = use[0];
    const size_t nc = T[i0].size();
    auto get = [&](int i, const std::string& name) -> const Row* {
        auto it = idx[i].find(name);
        return it == idx[i].end() ? nullptr : &T[i][it->second];
    };
    auto nom = [&](int i) -> const Row& { return T[i][idx[i].at("nominal")]; };

    // ----- weights from the nominal errors of each bin -----
    std::vector<double> sp(nb), sr(nb), yp(nb), yr(nb);
    for (int i = 0; i < nb; ++i) {
        sp[i] = nom(i).drp; sr[i] = nom(i).drr;
        yp[i] = nom(i).rp;  yr[i] = nom(i).rr;
    }
    for (int i : use)
        if (!std::isfinite(sp[i]) || sp[i] <= 0 || !std::isfinite(sr[i]) || sr[i] <= 0) {
            std::cerr << "ERROR: invalid statistical uncertainty in bin " << i << "\n"; return;
        }
    std::vector<double> Lp = Weights(pTbins, sp, pTstar), Lr = Weights(pTbins, sr, pTstar);
    printf("pT* = %.4f ; weights L_p / L_r per bin:", pTstar);
    for (int i = 0; i < nb; ++i) printf("  [%d] %.3f / %.3f", i, Lp[i], Lr[i]);
    printf("\n");
    LinearityCheck("r_p nominal", pTbins, yp, sp);
    LinearityCheck("r_r nominal", pTbins, yr, sr);

    // ----- interpolated pair of every configuration -----
    std::vector<double> RP(nc, NAN), RR(nc, NAN);
    std::map<std::string, size_t> id;
    for (size_t j = 0; j < nc; ++j) {
        const std::string& name = T[i0][j].name;
        id[name] = j;
        bool ok = true;
        double a = 0, b = 0;
        for (int i : use) {
            const Row* r = get(i, name);
            if (!r || !r->valid || !std::isfinite(r->rp) || !std::isfinite(r->rr)) {
                std::cerr << "WARNING: config " << name << " missing/not valid in bin " << i << ": skipped\n";
                ok = false; break;
            }
            a += Lp[i]*r->rp;
            b += Lr[i]*r->rr;
        }
        if (ok) { RP[j] = a; RR[j] = b; }
    }
    const size_t jn = id["nominal"];
    const double rpN = RP[jn], rrN = RR[jn];
    if (!std::isfinite(rpN) || !std::isfinite(rrN)) { std::cerr << "ERROR: nominal not valid\n"; return; }

    // ----- statistical covariance of the interpolated pair (bins are independent data) -----
    M2 Cs = {{{0, 0}, {0, 0}}};
    for (int i : use) {
        Cs[0][0] += Lp[i]*Lp[i]*pow(nom(i).drp, 2);
        Cs[1][1] += Lr[i]*Lr[i]*pow(nom(i).drr, 2);
        Cs[0][1] += Lp[i]*Lr[i]*nom(i).corr*nom(i).drp*nom(i).drr;   // corr = 0 (not in the files)
    }
    Cs[1][0] = Cs[0][1];

    // ----- systematics: per source, max shift over ALL the pairs of configs that differ only in that source -----
    // is = ThermalFIST pair (fr, p), il = lambdaFlat variation (pd), ik = kmax. Nominal: (1,1,1)
    auto nameOf = [](int is, int il, int ik) {
        char b[96];
        snprintf(b, sizeof b, "pd%d_fr%d_p%d_lin0_kmin0_kmax%d", il, is, is, ik);
        return std::string(b);
    };
    using NamePairs = std::vector<std::pair<std::string, std::string>>;   // (reference, variation)
    auto maxSrc = [&](const char* label, const NamePairs& pairs, std::array<double,4>& as) {
        double mp = 0, mr = 0, best = -1; int sgn = 1, np = 0;
        as = {0., 0., 0., 0.};
        std::string where;
        for (auto& pr : pairs) {
            auto a0 = id.find(pr.first), a1 = id.find(pr.second);
            if (a0 == id.end() || a1 == id.end() ||
                !std::isfinite(RP[a0->second]) || !std::isfinite(RP[a1->second])) {
                std::cerr << "WARNING: pair " << pr.first << " / " << pr.second << " skipped\n"; continue;
            }
            ++np;
            double dp = RP[a1->second] - RP[a0->second], dr = RR[a1->second] - RR[a0->second];
            mp = std::max(mp, fabs(dp)); mr = std::max(mr, fabs(dr));
            as[0] = std::max(as[0], dp); as[1] = std::max(as[1], -dp);
            as[2] = std::max(as[2], dr); as[3] = std::max(as[3], -dr);
            if (dp*dp + dr*dr > best) { best = dp*dp + dr*dr; sgn = (dp*dr >= 0.) ? 1 : -1; where = pr.second + " vs " + pr.first; }
        }
        M2 C = {{{mp*mp, sgn*mp*mr}, {sgn*mp*mr, mr*mr}}};
        printf("%-22s (%2d shifts) -> sym: r_p %.3f, r_r %.3f | asym: r_p +%.3f/-%.3f, r_r +%.3f/-%.3f  (largest: %s)\n",
               label, np, mp, mr, as[0], as[1], as[2], as[3], where.c_str());
        return C;
    };
    NamePairs pTh, pLam, pK;
    // ThermalFIST: reference is=1, for each (il, ik)
    for (int il = 0; il < 3; ++il) for (int ik = 0; ik < 3; ++ik)
        for (int is : {0, 2}) pTh.push_back({nameOf(1,il,ik), nameOf(is,il,ik)});
    // lambdaFlat: reference il=1, for each (is, ik)
    for (int is = 0; is < 3; ++is) for (int ik = 0; ik < 3; ++ik)
        for (int il : {0, 2}) pLam.push_back({nameOf(is,1,ik), nameOf(is,il,ik)});
    // kmax: reference ik=1, for each (is, il)
    for (int is = 0; is < 3; ++is) for (int il = 0; il < 3; ++il)
        for (int ik : {0, 2}) pK.push_back({nameOf(is,il,1), nameOf(is,il,ik)});

    printf("\n===== Systematics on the interpolated radii =====\n");
    std::array<double,4> aTh, aLam, aK;
    M2 C1 = maxSrc("ThermalFIST (p,fRes)", pTh,  aTh);
    M2 C2 = maxSrc("lambdaFlat +-10%",     pLam, aLam);
    M2 C3 = maxSrc("fit range kmax",       pK,   aK);
    double sysAs[4];
    for (int i = 0; i < 4; ++i) sysAs[i] = sqrt(aTh[i]*aTh[i] + aLam[i]*aLam[i] + aK[i]*aK[i]);
    M2 Cy = {{{0, 0}, {0, 0}}};
    for (auto* C : {&C1, &C2, &C3}) for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) Cy[i][j] += (*C)[i][j];
    auto rho = [](const M2& C) { return C[0][0]*C[1][1] > 0 ? C[0][1]/sqrt(C[0][0]*C[1][1]) : 0.; };

    printf("\nAt pT* = %.4f GeV/c:\n", pTstar);
    printf("r_p = %.3f +- %.3f (stat) +- %.3f (sys)\n", rpN, sqrt(Cs[0][0]), sqrt(Cy[0][0]));
    printf("r_r = %.3f +- %.3f (stat) +- %.3f (sys)\n", rrN, sqrt(Cs[1][1]), sqrt(Cy[1][1]));
    printf("rho_stat = %+.3f (corr not in files)   rho_sys = %+.3f\n", rho(Cs), rho(Cy));
    printf("\nAsymmetric systematics:\n");
    printf("r_p = %.3f +- %.3f (stat) +%.3f -%.3f (sys)\n", rpN, sqrt(Cs[0][0]), sysAs[0], sysAs[1]);
    printf("r_r = %.3f +- %.3f (stat) +%.3f -%.3f (sys)\n", rrN, sqrt(Cs[1][1]), sysAs[2], sysAs[3]);

    // ----- principal axes of the statistical ellipse -----
    double a = Cs[0][0], b = Cs[0][1], d = Cs[1][1];
    double tr = a + d, det = a*d - b*b, disc = sqrt(std::max(0., tr*tr/4. - det));
    double l[2] = {tr/2. + disc, std::max(0., tr/2. - disc)};
    double th = 0.5*atan2(2.*b, a - d);
    double v[2][2] = {{cos(th), sin(th)}, {-sin(th), cos(th)}};

    // ----- file with the pairs to be used in fit 2 -----
    FILE* f = fopen(outTxt.c_str(), "w");
    if (!f) { std::cerr << "ERROR: cannot write " << outTxt << std::endl; return; }
    fprintf(f, "# name  r_p*  r_r*  p  lambdaFlat   (sys rows: the fit-1 configuration; stat rows: principal axes)\n");
    size_t nw = 0;
    for (size_t j = 0; j < nc; ++j) {
        if (!std::isfinite(RP[j])) continue;
        fprintf(f, "%-30s %9.5f %9.5f %9.5f %9.5f\n", T[i0][j].name.c_str(), RP[j], RR[j], T[i0][j].p, T[i0][j].lam);
        ++nw;
    }
    const char* sg[2] = {"up", "dn"};
    for (int k = 0; k < 2; ++k)
        for (int s = 0; s < 2; ++s) {
            double sign = s == 0 ? +1. : -1.;
            fprintf(f, "statAx%d_%-23s %9.5f %9.5f %9.5f %9.5f\n", k + 1, sg[s],
                    rpN + sign*sqrt(l[k])*v[k][0], rrN + sign*sqrt(l[k])*v[k][1],
                    T[i0][jn].p, T[i0][jn].lam);
        }
    fclose(f);
    printf("\nPairs for fit 2 written to %s (%zu sys rows + 4 stat rows)\n", outTxt.c_str(), nw);
}