// Zero-dependency ISO C++17 independent cross-check for PC-1567 (T1..T5).
// Build: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc1567_cc
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double H_PLANCK = 6.62607015e-34;
constexpr double HBAR = H_PLANCK / (2.0 * PI);
constexpr double C0 = 299792458.0;
constexpr double K_B = 1.380649e-23;
constexpr double T_TEMP = 300.0;
constexpr double LAM0 = 583.0e-9;
constexpr double N_DYE = 1.44;
constexpr double Q_MODE = 7.0;
constexpr double D0 = Q_MODE * LAM0 / (2.0 * N_DYE);
constexpr double M_PH = PI * HBAR * Q_MODE * N_DYE / (D0 * C0);
constexpr double ALPHA_V = M_PH * (C0 / N_DYE) * (C0 / N_DYE) / D0;
constexpr double T_RT = 2.0 * N_DYE * D0 / C0;
constexpr double GAMMA0 = 1.0 / 300.0e-12;
constexpr double KZ0 = 2.0 * PI * N_DYE / LAM0;

using cd = std::complex<double>;

double tmm_loss(double k_um, double lam_B, int n_pairs, cd n_si, double d_si, bool tm, double void_d = 0.0, int void_idx = -1) {
    double k = k_um * 1.0e6;
    double th = std::asin(k / std::sqrt(k * k + KZ0 * KZ0));
    double lam = LAM0 / std::sqrt(1.0 + (k / KZ0) * (k / KZ0));
    double k0 = 2.0 * PI / lam;
    double s_th = N_DYE * std::sin(th);
    double nH = 2.13, nL = 1.46, ns = 1.46;
    double dH = lam_B / (4.0 * nH);
    double dL = lam_B / (4.0 * nL);
    std::vector<std::pair<cd, double>> layers;
    layers.reserve(2 * n_pairs + 2);
    for (int i = 0; i < n_pairs; ++i) {
        layers.push_back({cd(nH, 0.0), dH});
        if (void_d > 0.0 && i == void_idx) {
            layers.push_back({cd(1.0, 0.0), void_d});
        }
        layers.push_back({cd(nL, 0.0), dL});
    }
    if (d_si > 0.0) {
        layers.push_back({n_si, d_si});
    }
    double kz0 = std::sqrt(N_DYE * N_DYE - s_th * s_th);
    double kzs = std::sqrt(ns * ns - s_th * s_th);
    double eta0 = tm ? (N_DYE * N_DYE) / kz0 : kz0;
    double etas = tm ? (ns * ns) / kzs : kzs;
    cd Z(etas, 0.0);
    cd im(0.0, 1.0);
    for (int i = static_cast<int>(layers.size()) - 1; i >= 0; --i) {
        cd n = layers[i].first;
        double d = layers[i].second;
        cd kz = std::sqrt(n * n - cd(s_th * s_th, 0.0));
        if (kz.imag() < 0.0 || (kz.imag() == 0.0 && kz.real() < 0.0)) {
            kz = -kz;
        }
        cd delta = k0 * d * kz;
        cd eta = tm ? (n * n) / kz : kz;
        cd c_d = std::cos(delta);
        cd s_d = std::sin(delta);
        Z = eta * (Z * c_d - im * eta * s_d) / (eta * c_d - im * Z * s_d);
    }
    cd den = cd(eta0, 0.0) + Z;
    return (4.0 * eta0 * Z.real()) / std::norm(den);
}

double single_wall_zeno_loss(double k_um, double dD_max_nm, double L_rt, double sigma_w) {
    const int n_slices = 320;
    const double dD_c_nm = 25.0;
    const double smooth_nm = 0.5;
    double k_in = k_um * 1.0e6;
    double E = HBAR * HBAR * k_in * k_in / (2.0 * M_PH);
    double gw = (L_rt > 0.0) ? (-std::log(1.0 - L_rt) / T_RT) : 0.0;
    double x_lo = -8.0e-6, x_hi = 8.0e-6;
    double dx = (x_hi - x_lo) / n_slices;

    cd V_R(ALPHA_V * dD_max_nm * 1.0e-9, -0.5 * HBAR * (GAMMA0 + gw * 0.5 * (1.0 + std::tanh((dD_max_nm - dD_c_nm) / smooth_nm))));
    cd k_R = std::sqrt(cd(2.0 * M_PH / (HBAR * HBAR), 0.0) * (cd(E, 0.0) - V_R));
    if (k_R.imag() < 0.0 || (k_R.imag() == 0.0 && k_R.real() < 0.0)) {
        k_R = -k_R;
    }
    cd Z = cd(0.0, 1.0) * k_R;
    for (int j = n_slices - 1; j >= 0; --j) {
        double xm = x_lo + (static_cast<double>(j) + 0.5) * dx;
        double hp = 0.5 * dD_max_nm * 1.0e-9 * (1.0 + std::erf(xm / (std::sqrt(2.0) * sigma_w)));
        double gp = GAMMA0 + gw * 0.5 * (1.0 + std::tanh((hp - dD_c_nm * 1.0e-9) / (smooth_nm * 1.0e-9)));
        cd V_eff(ALPHA_V * hp, -0.5 * HBAR * gp);
        cd qj = std::sqrt(cd(2.0 * M_PH / (HBAR * HBAR), 0.0) * (cd(E, 0.0) - V_eff));
        if (qj.imag() < 0.0) {
            qj = -qj;
        }
        cd z_arg = qj * dx;
        if (z_arg.imag() > 20.0) {
            Z = cd(0.0, 1.0) * qj;
        } else {
            cd tv = std::tan(z_arg);
            Z = qj * (Z + qj * tv) / (qj - Z * tv);
        }
    }
    cd ik(0.0, k_in);
    cd den = ik + Z;
    return std::max(0.0, (4.0 * k_in * Z.imag()) / std::norm(den));
}

// Open-boundary conservative (zero-loss) single-wall Riccati transmission
double open_boundary_conservative_T(double k_um, double dD_max_nm, double sigma_w) {
    const int n_slices = 320;
    double k_in = k_um * 1.0e6;
    double E = HBAR * HBAR * k_in * k_in / (2.0 * M_PH);
    double x_lo = -8.0e-6, x_hi = 8.0e-6;
    double dx = (x_hi - x_lo) / n_slices;

    cd V_R(ALPHA_V * dD_max_nm * 1.0e-9, 0.0);
    cd k_R = std::sqrt(cd(2.0 * M_PH / (HBAR * HBAR), 0.0) * (cd(E, 0.0) - V_R));
    if (k_R.imag() < 0.0 || (k_R.imag() == 0.0 && k_R.real() < 0.0)) {
        k_R = -k_R;
    }
    cd Z = cd(0.0, 1.0) * k_R;
    for (int j = n_slices - 1; j >= 0; --j) {
        double xm = x_lo + (static_cast<double>(j) + 0.5) * dx;
        double hp = 0.5 * dD_max_nm * 1.0e-9 * (1.0 + std::erf(xm / (std::sqrt(2.0) * sigma_w)));
        cd V_eff(ALPHA_V * hp, 0.0);
        cd qj = std::sqrt(cd(2.0 * M_PH / (HBAR * HBAR), 0.0) * (cd(E, 0.0) - V_eff));
        if (qj.imag() < 0.0 || (qj.imag() == 0.0 && qj.real() < 0.0)) {
            qj = -qj;
        }
        cd z_arg = qj * dx;
        if (z_arg.imag() > 20.0) {
            Z = cd(0.0, 1.0) * qj;
        } else {
            cd tv = std::tan(z_arg);
            Z = qj * (Z + qj * tv) / (qj - Z * tv);
        }
    }
    cd ik(0.0, k_in);
    cd den = ik + Z;
    return std::max(0.0, (4.0 * k_in * Z.imag()) / std::norm(den));
}

// Deterministic SplitMix64 PRNG for zero-dep 2D billiard verification
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t s) : state(s) {}
    double uniform() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z = z ^ (z >> 31);
        return static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0);
    }
};

double billiard_surv_rel(double k_um, double dD_max_nm, double sigma_w, int n_rays = 200, double t_end = 50.0e-12) {
    const double L = 40.0e-6;
    const double dt = 2.0e-15;
    const int n_steps = static_cast<int>(std::llround(t_end / dt));
    const double dD_max = dD_max_nm * 1.0e-9;
    const double dD_c = 25.0e-9;
    const double g_wall = -std::log(1.0 - 0.01) / T_RT;
    const double inv_s2 = 1.0 / (std::sqrt(2.0) * sigma_w);
    const double inv_n = 1.0 / (std::sqrt(2.0 * PI) * sigma_w);
    const double v0 = HBAR * (k_um * 1.0e6) / M_PH;
    Rng rng(15670001ULL + static_cast<uint64_t>(std::llround(k_um * 100.0)) * 97ULL + static_cast<uint64_t>(std::llround(dD_max_nm * 10.0)));

    auto eval_hgrad = [&](double x, double y, double& hv, double& hx, double& hy) {
        double ax = (x + 0.5 * L) * inv_s2;
        double bx = (x - 0.5 * L) * inv_s2;
        double ay = (y + 0.5 * L) * inv_s2;
        double by = (y - 0.5 * L) * inv_s2;
        double Sx = 0.5 * (std::erf(ax) - std::erf(bx));
        double Sy = 0.5 * (std::erf(ay) - std::erf(by));
        double dSx = (std::exp(-ax * ax) - std::exp(-bx * bx)) * inv_n;
        double dSy = (std::exp(-ay * ay) - std::exp(-by * by)) * inv_n;
        hv = dD_max * (1.0 - Sx * Sy);
        hx = -dD_max * dSx * Sy;
        hy = -dD_max * Sx * dSy;
    };

    double sum_surv = 0.0;
    for (int i = 0; i < n_rays; ++i) {
        double x = (rng.uniform() * 2.0 - 1.0) * (L / 3.0);
        double y = (rng.uniform() * 2.0 - 1.0) * (L / 3.0);
        double phi = rng.uniform() * 2.0 * PI;
        double vx = v0 * std::cos(phi);
        double vy = v0 * std::sin(phi);
        double hv = 0.0, hx = 0.0, hy = 0.0;
        eval_hgrad(x, y, hv, hx, hy);
        double ax = -ALPHA_V * hx / M_PH;
        double ay = -ALPHA_V * hy / M_PH;
        double tau_ex = 0.0;
        for (int s = 0; s < n_steps; ++s) {
            vx += 0.5 * ax * dt;
            vy += 0.5 * ay * dt;
            x += vx * dt;
            y += vy * dt;
            eval_hgrad(x, y, hv, hx, hy);
            ax = -ALPHA_V * hx / M_PH;
            ay = -ALPHA_V * hy / M_PH;
            vx += 0.5 * ax * dt;
            vy += 0.5 * ay * dt;
            if (hv >= dD_c) {
                tau_ex += g_wall * dt;
            }
        }
        sum_surv += std::exp(-tau_ex);
    }
    return sum_surv / static_cast<double>(n_rays);
}

// Compute erfinv(0.8) via Newton iteration with zero external deps
double compute_erfinv_08() {
    double x = 0.90619;
    for (int i = 0; i < 20; ++i) {
        double fx = std::erf(x) - 0.8;
        double dfx = (2.0 / std::sqrt(PI)) * std::exp(-x * x);
        x -= fx / dfx;
    }
    return x;
}

}  // namespace

int main() {
    double erfinv_08 = compute_erfinv_08();
    double sigma_w = 3.7e-6 / (2.0 * std::sqrt(2.0) * erfinv_08);

    // T1 checks
    double dD_per_kBT_nm = (K_B * T_TEMP / ALPHA_V) * 1.0e9;
    double k_25_um = std::sqrt(2.0 * M_PH * ALPHA_V * 25.0e-9) / HBAR * 1.0e-6;
    double k3 = 3.0e6;
    double E_k3_par_THz = (HBAR * HBAR * k3 * k3 / (2.0 * M_PH)) / H_PLANCK * 1.0e-12;
    double E_k3_ex_THz = (HBAR * C0 / N_DYE * std::sqrt(k3 * k3 + KZ0 * KZ0) - M_PH * (C0 / N_DYE) * (C0 / N_DYE)) / H_PLANCK * 1.0e-12;
    double omega_fsr = 2.0 * PI * C0 / (2.0 * N_DYE * D0);
    double v_perp_k3 = HBAR * k3 / M_PH;
    double adiab_phase = omega_fsr * (sigma_w / v_perp_k3);

    // T2 checks
    double m1_k0 = tmm_loss(0.0, 550.0e-9, 20, cd(4.2, 0.35), 30.0e-9, false);
    double m1_k3_te = tmm_loss(3.0, 550.0e-9, 20, cd(4.2, 0.35), 30.0e-9, false);
    double m1_k3_tm = tmm_loss(3.0, 550.0e-9, 20, cd(4.2, 0.35), 30.0e-9, true);
    double m1_k3_csi_te = tmm_loss(3.0, 550.0e-9, 20, cd(3.99, 0.028), 30.0e-9, false);
    double m1_void50_k3_te = tmm_loss(3.0, 550.0e-9, 20, cd(4.2, 0.35), 30.0e-9, false, 50.0e-9, 19);

    // T3 checks (erf & tanh slope-collapse heights at dD_max = 60 nm, dD_c = 25 nm)
    double dm = 60.0, dc = 25.0;
    double h_slope_erf_60 = dm * 0.5 * std::erfc(std::sqrt(std::log(dm / dc)));
    double h_slope_tanh_60 = dm * 0.5 * (1.0 - std::sqrt(1.0 - dc / dm));
    double k_slope_erf_60 = std::sqrt(2.0 * M_PH * ALPHA_V * h_slope_erf_60 * 1.0e-9) / HBAR * 1.0e-6;
    double k_slope_tanh_60 = std::sqrt(2.0 * M_PH * ALPHA_V * h_slope_tanh_60 * 1.0e-9) / HBAR * 1.0e-6;

    // T4 checks (single-wall complex Riccati/TMM reflection & absorption + open-boundary conservative T + Revision 1 analytical anchors)
    double zeno_1pct_k3p5 = single_wall_zeno_loss(3.5, 40.0, 0.01, sigma_w);
    double zeno_50pct_k3p5 = single_wall_zeno_loss(3.5, 40.0, 0.50, sigma_w);
    double cons_open_T_25_sub = open_boundary_conservative_T(2.905, 25.0, sigma_w);
    double cons_open_T_25_sup = open_boundary_conservative_T(3.015, 25.0, sigma_w);
    double cons_open_T_60_sup = open_boundary_conservative_T(4.616, 60.0, sigma_w);
    auto k_c_of = [](double ddc_nm, double q = Q_MODE, double lam_nm = 583.0) {
        double d0 = q * (lam_nm * 1.0e-9) / (2.0 * N_DYE);
        double mph = PI * HBAR * q * N_DYE / (d0 * C0);
        double av = mph * (C0 / N_DYE) * (C0 / N_DYE) / d0;
        return std::sqrt(2.0 * mph * av * ddc_nm * 1.0e-9) / HBAR * 1.0e-6;
    };
    double kc_15 = k_c_of(15.0);
    double kc_18 = k_c_of(18.0);
    double kc_20 = k_c_of(20.0);
    double kc_35 = k_c_of(35.0);
    double kc_45 = k_c_of(45.0);
    double gw_30ppm_ns = (-std::log(1.0 - 30.0e-6) / T_RT) * 1.0e-9;
    double kl_q8_k25 = k_c_of(25.0, 8.0, 583.0);
    double kl_q8_k27 = k_c_of(27.0, 8.0, 583.0);

    // T5 checks (independent deterministic 2D symplectic billiard)
    double b25_2p8 = billiard_surv_rel(2.8, 25.0, sigma_w);
    double b25_3p1 = billiard_surv_rel(3.1, 25.0, sigma_w);
    double b40_2p8 = billiard_surv_rel(2.8, 40.0, sigma_w);
    double b40_3p4 = billiard_surv_rel(3.4, 40.0, sigma_w);
    double b60_2p8 = billiard_surv_rel(2.8, 60.0, sigma_w);
    double b60_3p7 = billiard_surv_rel(3.7, 60.0, sigma_w);

    std::cout << std::setprecision(16) << std::scientific;
    std::cout << "{\n"
              << "  \"t1\": {\n"
              << "    \"D0_um\": " << D0 * 1.0e6 << ",\n"
              << "    \"m_kg\": " << M_PH << ",\n"
              << "    \"dD_per_kBT_nm\": " << dD_per_kBT_nm << ",\n"
              << "    \"k_25nm_um_inv\": " << k_25_um << ",\n"
              << "    \"E_k3_par_THz\": " << E_k3_par_THz << ",\n"
              << "    \"E_k3_ex_THz\": " << E_k3_ex_THz << ",\n"
              << "    \"adiabatic_phase\": " << adiab_phase << "\n"
              << "  },\n"
              << "  \"t2\": {\n"
              << "    \"m1_k0_loss\": " << m1_k0 << ",\n"
              << "    \"m1_k3_TE_loss\": " << m1_k3_te << ",\n"
              << "    \"m1_k3_TM_loss\": " << m1_k3_tm << ",\n"
              << "    \"m1_k3_cSi_TE_loss\": " << m1_k3_csi_te << ",\n"
              << "    \"m1_void50_l19_k3_TE_loss\": " << m1_void50_k3_te << "\n"
              << "  },\n"
              << "  \"t3\": {\n"
              << "    \"h_slope_erf_60nm\": " << h_slope_erf_60 << ",\n"
              << "    \"k_slope_erf_60nm\": " << k_slope_erf_60 << ",\n"
              << "    \"h_slope_tanh_60nm\": " << h_slope_tanh_60 << ",\n"
              << "    \"k_slope_tanh_60nm\": " << k_slope_tanh_60 << "\n"
              << "  },\n"
              << "  \"t4\": {\n"
              << "    \"zeno_1pct_k3p5_loss\": " << zeno_1pct_k3p5 << ",\n"
              << "    \"zeno_50pct_k3p5_loss\": " << zeno_50pct_k3p5 << ",\n"
              << "    \"cons_open_T_25nm_k2p905\": " << cons_open_T_25_sub << ",\n"
              << "    \"cons_open_T_25nm_k3p015\": " << cons_open_T_25_sup << ",\n"
              << "    \"cons_open_T_60nm_k4p616\": " << cons_open_T_60_sup << ",\n"
              << "    \"kc_15nm_um_inv\": " << kc_15 << ",\n"
              << "    \"kc_18nm_um_inv\": " << kc_18 << ",\n"
              << "    \"kc_20nm_um_inv\": " << kc_20 << ",\n"
              << "    \"kc_35nm_um_inv\": " << kc_35 << ",\n"
              << "    \"kc_45nm_um_inv\": " << kc_45 << ",\n"
              << "    \"kurtscheid_30ppm_gamma_w_ns_inv\": " << gw_30ppm_ns << ",\n"
              << "    \"kleebank_q8_k25nm_um_inv\": " << kl_q8_k25 << ",\n"
              << "    \"kleebank_q8_k27nm_um_inv\": " << kl_q8_k27 << "\n"
              << "  },\n"
              << "  \"t5\": {\n"
              << "    \"surv_rel_25nm_k2p8\": " << b25_2p8 << ",\n"
              << "    \"surv_rel_25nm_k3p1\": " << b25_3p1 << ",\n"
              << "    \"surv_rel_40nm_k2p8\": " << b40_2p8 << ",\n"
              << "    \"surv_rel_40nm_k3p4\": " << b40_3p4 << ",\n"
              << "    \"surv_rel_60nm_k2p8\": " << b60_2p8 << ",\n"
              << "    \"surv_rel_60nm_k3p7\": " << b60_3p7 << "\n"
              << "  }\n"
              << "}\n";
    return 0;
}
