#pragma once

#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>

#include <TRandom3.h>
#include <TMinuit.h>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_coulomb.h>
#include <gsl/gsl_sf_psi.h>

// Potenziale doppio gaussiano per un sistema di due particelle, una sola onda parziale:
//   V(r) = V1 exp(-r^2/s1^2) + V2 exp(-r^2/s2^2)
// Unita': MeV, fm, MeV/c.  Coulomb puntiforme (q1q2 = 0 -> nessun Coulomb).
// Convenzione: k^(2L+1) cot(delta) = 1/f0 + (1/2) d0 k^2   (f0>0 -> delta>0 a basso k, attrattivo)

static const double TBG_HBARC = 197.3269804;
static const double TBG_ALPHA = 1.0 / 137.035999084;
static const double TBG_PI    = 3.14159265358979323846;

class TwoBodyDoubleGaus {
public:
    TwoBodyDoubleGaus(double M1, double M2, double q1q2, int L)
        : mu_(M1 * M2 / (M1 + M2)), q1q2_(q1q2), L_(L)
    { sigma_[0] = 1.0; sigma_[1] = 2.0; V_[0] = 0.0; V_[1] = 0.0; }

    struct FitRange {                 // ordine: sigma1, sigma2, V1, V2;  hi<=lo -> parametro fisso
        double lo[4] = {0.3, 1.0, -300., -300.};
        double hi[4] = {1.5, 3.0,  300.,  300.};
    };

    void SetParameters(double s1, double s2, double V1, double V2) {
        sigma_[0] = s1; sigma_[1] = s2; V_[0] = V1; V_[1] = V2;
    }
    void GetParameters(double& s1, double& s2, double& V1, double& V2) const {
        s1 = sigma_[0]; s2 = sigma_[1]; V1 = V_[0]; V2 = V_[1];
    }
    double Potential(double r) const {
        return V_[0] * std::exp(-r*r / (sigma_[0]*sigma_[0]))
             + V_[1] * std::exp(-r*r / (sigma_[1]*sigma_[1]));
    }

    // delta(q) dal potenziale, radianti, riportato in (-pi/2, pi/2]  (q in MeV/c)
    double PhaseShift(double q) const {
        double d = PhaseShiftRaw(q);
        if (d >  TBG_PI/2) d -= TBG_PI;
        if (d <= -TBG_PI/2) d += TBG_PI;
        return d;
    }

    // delta(q) dall'ERE con (f0, d0), radianti in (-pi/2, pi/2]
    double EREPhaseShift(double q, double f0, double d0) const {
        const double k   = q / TBG_HBARC;
        const double eta = Eta(q);
        const double K   = 1.0/f0 + 0.5*d0*k*k;
        const double cot = (K / (CoulombProd(eta) * std::pow(k, 2*L_ + 1)) - 2.0*eta*CoulombH(eta)) / CoulombC2(eta);
        double d = std::atan2(1.0, cot);
        if (d > TBG_PI/2) d -= TBG_PI;
        return d;
    }

    // f0, d0 dal potenziale corrente: fit lineare di K(k^2) = 1/f0 + (d0/2) k^2
    bool ExtractScatteringParameters(double& f0, double& d0,
                                     double kmin, double kmax, int nk = 15) const {
        double Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
        int n = 0;
        for (int i = 0; i < nk; i++) {
            double q = kmin + (kmax - kmin) * i / (nk - 1);
            double d = PhaseShiftRaw(q);
            if (!std::isfinite(d)) continue;
            double t = std::tan(d);
            if (std::fabs(t) < 1e-300) continue;
            double k = q / TBG_HBARC;
            double eta = Eta(q);
            double y = CoulombProd(eta) * std::pow(k, 2*L_ + 1) * (CoulombC2(eta)/t + 2.0*eta*CoulombH(eta));
            if (!std::isfinite(y)) continue;
            double x = k*k;
            Sx += x; Sy += y; Sxx += x*x; Sxy += x*y; ++n;
        }
        if (n < 3) return false;
        double den = n*Sxx - Sx*Sx;
        if (den == 0) return false;
        double slope = (n*Sxy - Sx*Sy) / den;
        double icpt  = (Sy - slope*Sx) / n;
        if (icpt == 0) return false;
        f0 = 1.0 / icpt;
        d0 = 2.0 * slope;
        return true;
    }

    // Multi-start SIMPLEX+MIGRAD su chi2 = ((f0c-f0)/df)^2 + ((d0c-d0)/dd)^2.
    // Si ferma al primo start con chi2 < chi2_goal. Ritorna il chi2 migliore.
    double FitToScatteringParameters(double f0, double d0, double df, double dd,
                                     const FitRange& rg, double kmin, double kmax,
                                     int n_starts = 50, double chi2_goal = 1.0,
                                     unsigned seed = 12345)
    {
        s_inst_ = this;
        s_f_ = f0; s_d_ = d0; s_df_ = df; s_dd_ = dd; s_kmin_ = kmin; s_kmax_ = kmax;

        static const char* names[4] = {"sigma1", "sigma2", "V1", "V2"};
        TRandom3 rng(seed);
        double best = 1e99, bestPar[4] = {0, 0, 0, 0};
        int n_free = 0;
        for (int i = 0; i < 4; ++i) if (rg.hi[i] > rg.lo[i]) ++n_free;

        for (int is = 0; is < n_starts && best > chi2_goal; ++is) {
            TMinuit m(4);
            m.SetFCN(FCN);
            m.SetPrintLevel(-1);
            for (int i = 0; i < 4; ++i) {
                if (rg.hi[i] <= rg.lo[i]) {
                    m.DefineParameter(i, names[i], rg.lo[i], 0.01, 0., 0.);
                    m.FixParameter(i);
                } else {
                    double start = rng.Uniform(rg.lo[i], rg.hi[i]);
                    m.DefineParameter(i, names[i], start, 0.05*(rg.hi[i]-rg.lo[i]), rg.lo[i], rg.hi[i]);
                }
            }
            if (n_free > 0) {
                double arg[2] = {3000., 1e-3};
                int ierr = 0;
                m.mnexcm("SIMPLEX", arg, 2, ierr);
                m.mnexcm("MIGRAD",  arg, 2, ierr);
            }
            double par[4], e;
            for (int i = 0; i < 4; ++i) m.GetParameter(i, par[i], e);
            int npar = 4; double fval = 0;
            FCN(npar, nullptr, fval, par, 0);
            if (fval < best) {
                best = fval;
                for (int i = 0; i < 4; ++i) bestPar[i] = par[i];
                std::cout << "  start " << is << ": chi2 = " << best << "\n";
            }
            if (n_free == 0) break;
        }

        SetParameters(std::abs(bestPar[0]), std::abs(bestPar[1]), bestPar[2], bestPar[3]);
        double f_c = 0, d_c = 0;
        ExtractScatteringParameters(f_c, d_c, kmin, kmax);
        std::cout << "  chi2_min = " << best << (best <= chi2_goal ? "  (converged)\n" : "  (goal NOT reached)\n")
                  << "  f0: target " << f0 << "  fit " << f_c << " fm\n"
                  << "  d0: target " << d0 << "  fit " << d_c << " fm\n"
                  << "  sigma = {" << sigma_[0] << ", " << sigma_[1] << "} fm\n"
                  << "  V     = {" << V_[0]     << ", " << V_[1]     << "} MeV\n";
        return best;
    }

private:
    double mu_, q1q2_;
    int    L_;
    double sigma_[2], V_[2];

    static TwoBodyDoubleGaus* s_inst_;
    static double s_f_, s_d_, s_df_, s_dd_, s_kmin_, s_kmax_;

    static void FCN(int&, double*, double& fval, double* par, int) {
        TwoBodyDoubleGaus* s = s_inst_;
        s->SetParameters(std::abs(par[0]), std::abs(par[1]), par[2], par[3]);
        double f, d;
        if (!s->ExtractScatteringParameters(f, d, s_kmin_, s_kmax_)) { fval = 1e6; return; }
        fval = std::pow((f - s_f_)/s_df_, 2) + std::pow((d - s_d_)/s_dd_, 2);
        if (!std::isfinite(fval)) fval = 1e6;
        fval = std::min(fval, 1e6);
    }

    double Eta(double q) const { return q1q2_ * mu_ * TBG_ALPHA / q; }   // < 0 se attrattivo (pi+ pi-)

    static double CoulombC2(double eta) {          // C0^2(eta), vale 1 per eta = 0
        if (eta == 0.0) return 1.0;
        double x = 2.0 * TBG_PI * eta;
        return x / std::expm1(x);
    }
    static double CoulombH(double eta) {           // h(eta) = Re psi(1+i|eta|) - ln|eta|, pari in eta
        if (eta == 0.0) return 0.0;
        double a = std::fabs(eta);
        if (a > 10.0) {
            double e2 = a*a;
            return 1.0/(12*e2) + 1.0/(120*e2*e2) + 1.0/(252*e2*e2*e2);
        }
        return gsl_sf_psi_1piy(a) - std::log(a);
    }
    double CoulombProd(double eta) const {         // prod_{s=1..L} (1 + eta^2/s^2)
        double p = 1.0;
        for (int s = 1; s <= L_; ++s) p *= 1.0 + eta*eta / (double(s)*s);
        return p;
    }

    double PhaseShiftRaw(double q) const {
        const int    l       = L_;
        const double r_match = std::max(10.0, 6.0 * std::max(sigma_[0], sigma_[1]));
        const double dr      = 0.01;
        const int    n_r     = static_cast<int>(r_match / dr) + 1;
        const double r0      = 1e-4;
        const double hc2     = TBG_HBARC * TBG_HBARC;
        const double k2      = q*q / hc2;
        const double cstr    = 2.0 * mu_ * q1q2_ * TBG_ALPHA / TBG_HBARC;     // 2 mu q1q2 alpha / hbarc
        const double c2mu    = 2.0 * mu_ / hc2;

        auto f = [&](double rr) {
            return l*(l+1)/(rr*rr + 1e-30) - k2 + c2mu*Potential(rr) + cstr/(rr + 1e-30);
        };

        double u  = std::pow(r0, l + 1);
        double up = (l + 1) * std::pow(r0, l);
        double r  = r0;
        for (int ir = 0; ir < n_r; ir++, r += dr) {
            double k1u = up,                 k1p = f(r) * u;
            double k2u = up + 0.5*dr*k1p,    k2p = f(r+0.5*dr) * (u + 0.5*dr*k1u);
            double k3u = up + 0.5*dr*k2p,    k3p = f(r+0.5*dr) * (u + 0.5*dr*k2u);
            double k4u = up + dr*k3p,        k4p = f(r+dr)     * (u + dr*k3u);
            u  += (dr/6.0)*(k1u + 2*k2u + 2*k3u + k4u);
            up += (dr/6.0)*(k1p + 2*k2p + 2*k3p + k4p);
        }

        const double eta   = Eta(q);
        const double scale = q / TBG_HBARC;
        gsl_sf_result F, Fp, G, Gp;
        double eF, eG;
        if (gsl_sf_coulomb_wave_FG_e(eta, r*scale, static_cast<double>(l), 0,
                                     &F, &Fp, &G, &Gp, &eF, &eG) != GSL_SUCCESS)
            return std::numeric_limits<double>::quiet_NaN();

        const double dF = scale * Fp.val, dG = scale * Gp.val;
        const double W  = F.val*dG - G.val*dF;
        const double A  = (u*dG - up*G.val) / W;
        const double B  = (up*F.val - u*dF) / W;
        return std::atan2(B, A);       // u ∝ cos(d) F + sin(d) G
    }
};

TwoBodyDoubleGaus* TwoBodyDoubleGaus::s_inst_ = nullptr;
double TwoBodyDoubleGaus::s_f_ = 0, TwoBodyDoubleGaus::s_d_ = 0,
       TwoBodyDoubleGaus::s_df_ = 1, TwoBodyDoubleGaus::s_dd_ = 1,
       TwoBodyDoubleGaus::s_kmin_ = 5, TwoBodyDoubleGaus::s_kmax_ = 40;