/* sommerfeld.c — Sommerfeld展开与Fermi气体低温理论
 *
 * 参考: Sommerfeld, Z. Phys. 47, 1 (1928)
 *       Pathria & Beale, Statistical Mechanics (2011), §8.3
 *       Ashcroft & Mermin, Solid State Physics (1976), Ch.2
 *
 * 每个函数实现独立知识点. 严禁 filler/stub.
 */

#include "../include/sommerfeld.h"
#include "../include/quantum_stats.h"
#include "../include/fermi_gas.h"
#include <math.h>
#include <stdio.h>

/* ---- Sommerfeld展开系数 a_n = (2 - 2^{1-2n}) ζ(2n) ---- */
double sommerfeld_expansion_coefficient(int n)
{
    if (n <= 0) return 0.0;

    /* Bernoulli数与Zeta函数的关系:
     * ζ(2n) = (-1)^{n+1} B_{2n} (2π)^{2n} / (2·(2n)!) */

    /* 直接计算前几项 */
    switch (n) {
        case 1:  return QS_PI * QS_PI / 6.0;                          /* π²/6 */
        case 2:  return 7.0 * QS_PI * QS_PI * QS_PI * QS_PI / 360.0; /* 7π⁴/360 */
        case 3:  return 31.0 * QS_PI * QS_PI * QS_PI * QS_PI * QS_PI
                         * QS_PI / 15120.0;                           /* 31π⁶/15120 */
        case 4:  return 127.0 * QS_PI * QS_PI * QS_PI * QS_PI * QS_PI
                         * QS_PI * QS_PI * QS_PI / 604800.0;         /* 127π⁸/604800 */
        default: {
            /* 一般情况: 用级数求ζ(2n) */
            double zeta2n = 0.0;
            for (int k = 1; k <= 100000; k++) {
                double term = 1.0 / pow((double)k, 2.0 * n);
                zeta2n += term;
                if (term < 1e-14 * zeta2n && k > 10) break;
            }
            double factor = 1.0 - pow(2.0, 1.0 - 2.0 * n);
            return factor * zeta2n;
        }
    }
}

/* ---- 电子低温能量 E(T) = E_0 + (π²/6) g(E_F) (k_B T)² ---- */
double sommerfeld_electron_energy_low_T(double T, double n, double mass, double volume)
{
    if (T <= 0.0 || n <= 0.0 || mass <= 0.0 || volume <= 0.0) return 0.0;

    double e_fermi = fermi_energy_3D(n, mass);
    double N = n * volume;
    double E0 = fermi_gas_ground_state_energy(N, e_fermi);

    /* g(E_F) = (3/2) N / E_F */
    double dos_fermi = 1.5 * N / e_fermi;
    double thermal = QS_PI * QS_PI / 6.0 * dos_fermi * QS_K_B * QS_K_B * T * T;

    return E0 + thermal;
}

/* ---- 电子低温压强 P(T) = P_0 + (π²/6)(k_B T)² ∂g(E_F)/∂V ---- */
double sommerfeld_electron_pressure_low_T(double T, double n, double mass)
{
    if (T <= 0.0 || n <= 0.0 || mass <= 0.0) return 0.0;

    double e_fermi = fermi_energy_3D(n, mass);
    double P0 = fermi_gas_pressure_T0(n, e_fermi);

    /* ∂g(E_F)/∂V ≈ g(E_F)/V + ... (对自由电子气) */
    double thermal_correction = QS_PI * QS_PI / 6.0
                                * QS_K_B * QS_K_B * T * T
                                * n / e_fermi;

    return P0 + thermal_correction;
}

/* ---- 化学势Sommerfeld展开 μ(T) = E_F[1 - (π²/12)(k_B T/E_F)² - ...] ---- */
double sommerfeld_chemical_potential_expansion(double T, double e_fermi)
{
    if (e_fermi <= 0.0) return 0.0;
    if (T <= 0.0) return e_fermi;

    double x = QS_K_B * T / e_fermi;
    double x2 = x * x;

    /* μ(T) = E_F [1 - (π²/12)(k_B T/E_F)² - (π⁴/80)(k_B T/E_F)⁴ + O(T⁶)] */
    double correction = 1.0
                      - (QS_PI * QS_PI / 12.0) * x2
                      - (QS_PI * QS_PI * QS_PI * QS_PI / 80.0) * x2 * x2;

    if (correction < 0.0) correction = 0.0;
    return e_fermi * correction;
}

/* ---- 广义Fermi-Dirac积分 F_j(η) 数值实现 ---- */
double fermi_dirac_integral(double eta, double j, int n_points)
{
    if (n_points < 50) n_points = 200;

    /* F_j(η) = (1/Γ(j+1)) ∫_0^∞ t^j / (1 + exp(t-η)) dt */

    /* 对强简并 (η ≫ 1) 使用Sommerfeld展开 */
    if (eta > 20.0) {
        /* Sommerfeld展开近似 */
        double gamma_jp1 = tgamma(j + 1.0);
        double term0 = pow(eta, j + 1.0) / (j + 1.0);

        double a1 = QS_PI * QS_PI / 6.0;
        double term1 = a1 * j * pow(eta, j - 1.0);

        double a2 = 7.0 * QS_PI * QS_PI * QS_PI * QS_PI / 360.0;
        double term2 = 0.0;
        if (j >= 3.0) {
            term2 = a2 * j * (j - 1.0) * (j - 2.0) * pow(eta, j - 3.0);
        }

        return (term0 + term1 + term2) / gamma_jp1;
    }

    /* eta << -1: classical limit F_j(eta) ~ exp(eta) */
    if (eta < -10.0) {
        /* Integral: integral_0^inf t^j exp(-(t-eta)) dt = exp(eta) Gamma(j+1) */
        /* So F_j(eta) = exp(eta) Gamma(j+1) / Gamma(j+1) = exp(eta) */
        return exp(eta);
    }

    /* General numerical integration: Simpson */
    double t_max = eta + 20.0;
    if (t_max < 10.0) t_max = 10.0;
    if (eta > 10.0) t_max = eta + 15.0;

    double h = t_max / (double)n_points;
    if (n_points % 2 != 0) n_points++;

    double gamma_jp1 = tgamma(j + 1.0);
    double integral = 0.0;

    /* 端点 */
    double f0 = 0.0; /* t=0 */
    if (j > 0.0) f0 = 0.0; /* t^j = 0 at t=0 for j>0 */
    else if (j == 0.0) f0 = 1.0 / (1.0 + exp(-eta));

    double ft_max = pow(t_max, j) / (1.0 + exp(t_max - eta));
    integral = f0 + ft_max;

    for (int i = 1; i < n_points; i++) {
        double t = i * h;
        double ft = pow(t, j) / (1.0 + exp(t - eta));
        integral += (i % 2 == 0) ? 2.0 * ft : 4.0 * ft;
    }

    integral *= h / 3.0;
    return integral / gamma_jp1;
}

/* ---- F_{1/2}(η)的Sommerfeld渐近展开 ---- */
double fermi_dirac_integral_asymptotic_half(double eta)
{
    if (eta < 5.0) {
        /* 不在渐近区域, 降级到数值积分 */
        return fermi_dirac_integral(eta, 0.5, 200);
    }

    double eta32 = pow(eta, 1.5);
    double pi2 = QS_PI * QS_PI;

    /* F_{1/2}(η) ≈ (2/3) η^{3/2} [1 + π²/(8η²) + 7π⁴/(640η⁴) + ...] */
    double correction = 1.0
                      + pi2 / (8.0 * eta * eta)
                      + 7.0 * pi2 * pi2 / (640.0 * eta * eta * eta * eta)
                      + 31.0 * pi2 * pi2 * pi2 / (30720.0 * eta * eta * eta * eta * eta * eta);

    return 2.0 / 3.0 * eta32 * correction;
}

/* ---- 电子热导率 (Wiedemann-Franz) κ = (π²/3)(k_B/e)² σ T ---- */
double sommerfeld_thermal_conductivity(double T, double n, double tau, double mass)
{
    if (T <= 0.0 || n <= 0.0 || tau <= 0.0 || mass <= 0.0) return 0.0;

    /* 电导率 σ = n e² τ / m (Drude模型) */
    double sigma = n * QS_E_CHARGE * QS_E_CHARGE * tau / mass;

    /* Wiedemann-Franz: κ/σT = L (Lorenz数) */
    double L = lorenz_number();

    return L * sigma * T;
}

/* ---- Lorenz数 L = (π²/3)(k_B/e)² ---- */
double lorenz_number(void)
{
    return QS_PI * QS_PI / 3.0
           * (QS_K_B / QS_E_CHARGE) * (QS_K_B / QS_E_CHARGE);
}

/* ---- 热电势 (Mott公式) S = -(π²/3e) k_B² T (∂ln σ/∂ε)_{ε=μ} ---- */
double sommerfeld_thermopower(double T, double e_fermi)
{
    if (T <= 0.0 || e_fermi <= 0.0) return 0.0;

    /* 对于自由电子气: ∂ln σ/∂ε ≈ 3/(2E_F) */
    double dln_sigma_de = 1.5 / e_fermi;

    return -QS_PI * QS_PI / (3.0 * QS_E_CHARGE)
           * QS_K_B * QS_K_B * T * dln_sigma_de;
}
