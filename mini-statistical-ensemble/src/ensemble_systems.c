/**
 * ensemble_systems.c ? Canonical physical systems in the ensemble framework
 *
 * Reference: Pathria Ch.3-4,7-8
 *            MIT 8.044 ? Statistical Physics I
 *            Kittel Ch.4-5 ? Thermal properties of solids
 *
 * Each function implements a textbook system with its partition function
 * and derived thermodynamic quantities. These represent the six canonical
 * problems (L6) that every statistical mechanics student must master.
 *
 * Systems covered:
 *  1. Ideal gas (translational degrees of freedom)
 *  2. Quantum harmonic oscillator
 *  3. Rigid rotor (rotational spectroscopy)
 *  4. Two-level system (Schottky anomaly)
 *  5. Einstein solid (specific heat of solids)
 *  6. Debye model (T^3 law at low T)
 *  7. Photon gas (blackbody radiation, Stefan-Boltzmann)
 *  8. Classical paramagnet (Langevin, Brillouin, Curie law)
 */

#include "ensemble_systems.h"
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * Ideal Gas
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Single-particle translational partition function
 *
 * Z_1^trans = V / ?_th^3     where ?_th = h/?(2? m k_B T)
 *
 * Quantum derivation: free particle in a 3D box has energy
 * ?_{n_x,n_y,n_z} = (h^2/(8mL^2))(n_x^2+n_y^2+n_z^2), n_i = 1,2,3,...
 * Summing exp(-? ?) and taking continuum limit L ? ? yields V/?^3.
 * -------------------------------------------------------------------------- */
double ideal_gas_translational_partition_1(double V, double m, double T)
{
    if (V <= 0.0 || m <= 0.0 || T <= 0.0) return 0.0;
    double lambda = H_PLANCK / sqrt(2.0 * M_PI * m * K_B * T);
    return V / (lambda * lambda * lambda);
}

/* --------------------------------------------------------------------------
 * N-particle translational partition function (indistinguishable)
 *
 * Z_N = (Z_1)^N / N!
 *
 * The 1/N! factor (correct Boltzmann counting) resolves Gibbs' paradox
 * ? without it, the entropy would not be extensive. This factor arises
 * naturally in quantum mechanics from the symmetrization postulate.
 *
 * Using Stirling: ln Z_N ? N ln(Z_1/N) + N (for large N).
 * Returns ln(Z_N) for numerical stability.
 * -------------------------------------------------------------------------- */
double ideal_gas_translational_partition_N(double N, double V, double m, double T)
{
    if (N <= 0.0 || V <= 0.0 || m <= 0.0 || T <= 0.0) return 0.0;

    double Z1 = ideal_gas_translational_partition_1(V, m, T);
    if (Z1 <= 0.0) return 0.0;

    /* ln(Z_N) = N ln(Z1) - ln(N!) */
    double ln_Nfact;
    if (N < 100.0) {
        /* Exact factorial for small N */
        double fact = 1.0;
        for (int i = 2; i <= (int)N; i++) fact *= i;
        ln_Nfact = log(fact);
    } else {
        /* Stirling approximation */
        ln_Nfact = N * log(N) - N + 0.5 * log(2.0 * M_PI * N);
    }

    return N * log(Z1) - ln_Nfact;
}

/* --------------------------------------------------------------------------
 * Ideal Gas Pressure: P = N k_B T / V
 *
 * Derivation: F = -k_B T ln Z_N, P = -(?F/?V)_{T,N}.
 * With Z_N = (V/?^3)^N / N! and ln Z_N = N ln V + const,
 * P = k_B T (?/?V)(N ln V) = N k_B T / V.
 * -------------------------------------------------------------------------- */
double ideal_gas_pressure(double N, double V, double T)
{
    if (N <= 0.0 || V <= 0.0 || T <= 0.0) return 0.0;
    return N * K_B * T / V;
}

/* --------------------------------------------------------------------------
 * Ideal Gas Internal Energy: U = (3/2) N k_B T
 *
 * From equipartition: 3 translational DOF ? (1/2) k_B T each.
 * Also from: U = -?(ln Z_N)/?? with Z_N ? ?^{-3N/2}.
 * -------------------------------------------------------------------------- */
double ideal_gas_internal_energy(double N, double T)
{
    if (N <= 0.0 || T <= 0.0) return 0.0;
    return 1.5 * N * K_B * T;
}

/* --------------------------------------------------------------------------
 * Ideal Gas Heat Capacity: C_V = (3/2) N k_B
 *
 * Constant with temperature (classical result). The experimental
 * observation that C_V drops at low T led to quantum theory
 * (Einstein and Debye models for solids).
 * -------------------------------------------------------------------------- */
double ideal_gas_heat_capacity_CV(double N)
{
    return 1.5 * N * K_B;
}

/* ==========================================================================
 * Quantum Harmonic Oscillator
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Single harmonic oscillator partition function
 *
 * Z_ho = exp(-???/2) / (1 - exp(-???))
 *
 * Energy spectrum: E_n = ??(n + 1/2), n = 0,1,2,... (infinite ladder).
 * Summation: Z = ?_{n=0}^? exp(-???(n+1/2))
 *               = exp(-???/2) ?_{n=0}^? (exp(-???))^n
 *               = exp(-???/2) / (1 - exp(-???))    [geometric series]
 *
 * Low T (??? ? 1): Z ? exp(-???/2) ? only ground state populated
 * High T (??? ? 1): Z ? 1/(???) ? classical equipartition limit
 * -------------------------------------------------------------------------- */
double harmonic_oscillator_partition(double omega, double T)
{
    if (omega <= 0.0 || T <= 0.0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double x = beta * HBAR * omega;
    double Z = exp(-x / 2.0) / (1.0 - exp(-x));

    return Z;
}

/* --------------------------------------------------------------------------
 * Harmonic oscillator internal energy
 *
 * ?E? = ?? [1/2 + 1/(exp(???) - 1)]
 *
 * The first term is the zero-point energy (quantum origin, T-independent).
 * The second term is the thermal excitation (Planck distribution).
 *
 * High T: ?E? ? k_B T (equipartition, 2 quadratic DOF: KE + PE)
 * Low T: ?E? ? ??/2 (frozen in ground state)
 * -------------------------------------------------------------------------- */
double harmonic_oscillator_energy(double omega, double T)
{
    if (omega <= 0.0 || T <= 0.0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double x = beta * HBAR * omega;

    /* ?E? = ?? (1/2 + 1/(e^x - 1)) */
    double thermal = (x < 700.0) ? 1.0 / (exp(x) - 1.0) : 0.0;
    return HBAR * omega * (0.5 + thermal);
}

/* --------------------------------------------------------------------------
 * Harmonic oscillator heat capacity
 *
 * C = k_B (???)^2 exp(???) / (exp(???) - 1)^2
 *   = k_B x^2 e^x / (e^x - 1)^2      where x = ???
 *
 * This is the Einstein specific heat formula for one oscillator.
 * Low T: C ? k_B x^2 e^{-x} ? 0 (exponentially)
 * High T: C ? k_B (Dulong-Petit for one oscillator)
 * -------------------------------------------------------------------------- */
double harmonic_oscillator_heat_capacity(double omega, double T)
{
    if (omega <= 0.0 || T <= 0.0) return 0.0;

    double x = HBAR * omega / (K_B * T);

    if (x > 700.0) {
        /* Avoid overflow: C ? k_B x^2 e^{-x} */
        return K_B * x * x * exp(-x);
    }

    double ex = exp(x);
    double denom = ex - 1.0;
    return K_B * x * x * ex / (denom * denom);
}

/* ==========================================================================
 * Rigid Rotor (Diatomic Molecule)
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Rigid rotor partition function
 *
 * Z_rot = ?_{J=0}^{J_max} (2J+1) exp(-? B J(J+1))
 *
 * where B = ?^2/(2I) is the rotational constant.
 * Energy levels: E_J = B J(J+1), degeneracy g_J = 2J+1.
 *
 * For heteronuclear diatomics (CO, HCl): all J allowed.
 * For homonuclear (H_2, N_2): symmetry restrictions apply.
 * -------------------------------------------------------------------------- */
double rigid_rotor_partition(double B_rot, double T, int J_max)
{
    if (B_rot <= 0.0 || T <= 0.0 || J_max < 0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double Z = 0.0;

    for (int J = 0; J <= J_max; J++) {
        double E_J = B_rot * J * (J + 1);
        Z += (2.0 * J + 1.0) * exp(-beta * E_J);
    }

    return Z;
}

/* --------------------------------------------------------------------------
 * Rigid rotor internal energy
 *
 * ?E? = (1/Z) ?_{J=0}^{J_max} (2J+1) B J(J+1) exp(-? B J(J+1))
 *
 * High T limit (classical): ?E? ? k_B T (2 rotational DOF, each k_B T/2)
 * Low T limit: ?E? ? 0 (rotational "freezing")
 *
 * Characteristic temperature: ?_rot = B/k_B.
 * For H_2: ?_rot ? 85 K, for CO: ?_rot ? 2.8 K.
 * -------------------------------------------------------------------------- */
double rigid_rotor_energy(double B_rot, double T, int J_max)
{
    if (B_rot <= 0.0 || T <= 0.0 || J_max < 0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double Z = 0.0, sum_E = 0.0;

    for (int J = 0; J <= J_max; J++) {
        double E_J = B_rot * J * (J + 1);
        double weight = (2.0 * J + 1.0) * exp(-beta * E_J);
        Z += weight;
        sum_E += E_J * weight;
    }

    return (Z > 0.0) ? sum_E / Z : 0.0;
}

/* --------------------------------------------------------------------------
 * Rigid rotor heat capacity
 *
 * Low T (T ? ?_rot): C_V ? (?_rot/T)^2 exp(-?_rot/T)
 * High T (T ? ?_rot): C_V ? k_B
 *
 * The transition from C_V ? 0 to C_V = k_B occurs around T ? ?_rot.
 * -------------------------------------------------------------------------- */
double rigid_rotor_heat_capacity(double B_rot, double T, int J_max)
{
    if (B_rot <= 0.0 || T <= 0.0 || J_max < 0) return 0.0;

    double beta = 1.0 / (K_B * T);
    double Z = 0.0, sum_E = 0.0, sum_E2 = 0.0;

    for (int J = 0; J <= J_max; J++) {
        double E_J = B_rot * J * (J + 1);
        double weight = (2.0 * J + 1.0) * exp(-beta * E_J);
        Z += weight;
        sum_E += E_J * weight;
        sum_E2 += E_J * E_J * weight;
    }

    if (Z <= 0.0) return 0.0;

    double mean_E = sum_E / Z;
    double mean_E2 = sum_E2 / Z;
    double var_E = mean_E2 - mean_E * mean_E;

    return K_B * beta * beta * var_E;
}

/* ==========================================================================
 * Two-Level System (Schottky Anomaly)
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Two-level partition function
 *
 * Z = g_0 + g_1 exp(-? ?)  where ? = E_1 - E_0 > 0
 *
 * For spin-1/2 in magnetic field B:
 * E_? = -?_B B, E_? = +?_B B ? ? = 2 ?_B B, g_0 = g_1 = 1.
 *
 * Normalized: E_0 = -?/2, E_1 = +?/2 ? Z = 2 cosh(??/2).
 * -------------------------------------------------------------------------- */
double two_level_partition(double delta_E, double T)
{
    if (delta_E <= 0.0 || T <= 0.0) return 1.0;

    double x = delta_E / (2.0 * K_B * T);
    return 2.0 * cosh(x);
}

/* --------------------------------------------------------------------------
 * Two-level internal energy (per particle)
 *
 * With E_0 = -?/2, E_1 = +?/2:
 * U = (-?/2)?1 + (+?/2)?exp(-??) / (1 + exp(-??))
 *   = -(?/2) tanh(??/2)
 *
 * At T ? 0: U ? -?/2 (all particles in ground state)
 * At T ? ?: U ? 0 (equal population, equally mixed)
 * -------------------------------------------------------------------------- */
double two_level_energy(double delta_E, double T, double N)
{
    if (delta_E <= 0.0 || T <= 0.0 || N <= 0.0) return 0.0;

    double x = delta_E / (2.0 * K_B * T);
    return -N * (delta_E / 2.0) * tanh(x);
}

/* --------------------------------------------------------------------------
 * Two-level heat capacity ? Schottky anomaly
 *
 * C = N k_B x^2 sech^2(x)  where x = ??/2
 *
 * The Schottky anomaly is a broad peak in C_V(T) at k_B T ? ?/2.4.
 * This peak arises because the heat capacity measures the energy required
 * to change the population of the two levels. When k_B T ? ?, both levels
 * are frozen. When k_B T ? ?, both are equally populated and further
 * heating cannot change populations.
 *
 * Maximum: C_max ? 0.439 N k_B at T_max ? ?/(2.4 k_B).
 * -------------------------------------------------------------------------- */
double two_level_heat_capacity(double delta_E, double T, double N)
{
    if (delta_E <= 0.0 || T <= 0.0 || N <= 0.0) return 0.0;

    double x = delta_E / (2.0 * K_B * T);
    double sech_x = 1.0 / cosh(x);
    return N * K_B * x * x * sech_x * sech_x;
}

/* ==========================================================================
 * Einstein Solid
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Einstein solid ln(partition function)
 *
 * ln Z = -3N ln(2 sinh(??_E/(2 k_B T)))
 *
 * Model: 3N independent harmonic oscillators, all at the same
 * Einstein frequency ?_E. Each atom has 3 vibrational modes.
 *
 * Einstein temperature: ?_E = ??_E / k_B.
 * -------------------------------------------------------------------------- */
double einstein_solid_ln_partition(double N, double omega_E, double T)
{
    if (N <= 0.0 || omega_E <= 0.0 || T <= 0.0) return 0.0;

    double x = HBAR * omega_E / (2.0 * K_B * T);
    return -3.0 * N * log(2.0 * sinh(x));
}

/* --------------------------------------------------------------------------
 * Einstein solid internal energy
 *
 * U = 3N ??_E [1/2 + 1/(exp(??_E/k_B T) - 1)]
 *
 * Combines zero-point energy and thermal excitation for 3N oscillators.
 * High T: U ? 3N k_B T (classical Dulong-Petit, 6 DOF per atom)
 * -------------------------------------------------------------------------- */
double einstein_solid_energy(double N, double omega_E, double T)
{
    if (N <= 0.0 || omega_E <= 0.0 || T <= 0.0) return 0.0;

    double x = HBAR * omega_E / (K_B * T);
    double thermal = (x < 700.0) ? 1.0 / (exp(x) - 1.0) : 0.0;
    return 3.0 * N * HBAR * omega_E * (0.5 + thermal);
}

/* --------------------------------------------------------------------------
 * Einstein heat capacity
 *
 * C_V = 3N k_B (?_E/T)^2 exp(?_E/T) / (exp(?_E/T) - 1)^2
 *
 * where ?_E = ??_E / k_B is the Einstein temperature.
 *
 * High T (T ? ?_E): C_V ? 3N k_B = 3R per mole (Dulong-Petit law, 1819)
 * Low T (T ? ?_E): C_V ? 3N k_B (?_E/T)^2 exp(-?_E/T) ? 0
 *
 * Einstein (1907): first quantum explanation of low-T specific heat.
 * Limitation: predicts exponential drop-off, but experiments show T^3.
 * Debye (1912): corrected this by accounting for phonon spectrum.
 * -------------------------------------------------------------------------- */
double einstein_solid_heat_capacity(double N, double theta_E, double T)
{
    if (N <= 0.0 || theta_E <= 0.0 || T <= 0.0) return 0.0;

    double x = theta_E / T;

    if (x > 700.0) {
        /* Low T limit */
        return 3.0 * N * K_B * x * x * exp(-x);
    }

    double ex = exp(x);
    return 3.0 * N * K_B * x * x * ex / ((ex - 1.0) * (ex - 1.0));
}

/* ==========================================================================
 * Debye Model
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Debye function D_3(x)
 *
 * D_3(x) = (3/x^3) ?_0^x t^3/(e^t - 1) dt
 *
 * Key limits:
 * x ? 0: D_3(x) ? 1 (classical, full equipartition)
 * x ? ?: D_3(x) ? ?^4/(5 x^3) ? 19.48/x^3 ? 0
 *
 * The Debye function appears in:
 * - Internal energy: U = 3N k_B T D_3(?_D/T)
 * - Heat capacity: C_V = 3N k_B [4 D_3(?_D/T) - 3(?_D/T)/(exp(?_D/T)-1)]
 *
 * For T ? ?_D: C_V ? (12?^4/5) N k_B (T/?_D)^3 ? the famous T^3 law
 * -------------------------------------------------------------------------- */
double debye_function_D3(double x)
{
    if (x <= 0.0) return 1.0;

    /* Small x: series expansion */
    if (x < 0.1) {
        double x2 = x * x;
        double x4 = x2 * x2;
        /* D_3(x) = 1 - (3/8)x + (x^2/20) - (x^4/1680) + ... */
        return 1.0 - 0.375 * x + 0.05 * x2 - x4 / 1680.0;
    }

    /* Large x: asymptotic expansion */
    if (x > 50.0) {
        double x3 = x * x * x;
        /* D_3(x) ? ?^4/(5 x^3) */
        double pi4 = M_PI * M_PI * M_PI * M_PI;
        return pi4 / (5.0 * x3);
    }

    /* Intermediate: numerical integration via Simpson's rule */
    int n = 200;  /* must be even */
    double h = x / (double)n;
    double integral = 0.0;

    for (int i = 0; i <= n; i++) {
        double t = i * h;
        double integrand;
        if (t < 1e-10) {
            /* t^3/(e^t-1) ? t^2 for small t */
            integrand = t * t;
        } else {
            integrand = t * t * t / (exp(t) - 1.0);
        }

        if (i == 0 || i == n) {
            integral += integrand;
        } else if (i % 2 == 1) {
            integral += 4.0 * integrand;
        } else {
            integral += 2.0 * integrand;
        }
    }

    integral *= h / 3.0;
    return (3.0 / (x * x * x)) * integral;
}

/* --------------------------------------------------------------------------
 * Debye heat capacity
 *
 * C_V = 9N k_B (T/?_D)^3 ?_0^{?_D/T} x^4 e^x/(e^x - 1)^2 dx
 *
 * Using the Debye function:
 * C_V = 3N k_B [4 D_3(?_D/T) - 3(?_D/T)/(exp(?_D/T) - 1)]
 *
 * Low T limit: C_V ? (12?^4/5) N k_B (T/?_D)^3
 * High T limit: C_V ? 3N k_B
 *
 * Debye temperature values: Pb 105K, Cu 343K, Diamond 2230K.
 * -------------------------------------------------------------------------- */
double debye_heat_capacity(double N, double theta_D, double T)
{
    if (N <= 0.0 || theta_D <= 0.0 || T <= 0.0) return 0.0;

    double x = theta_D / T;
    double D3 = debye_function_D3(x);

    double correction;
    if (x > 700.0) {
        correction = 0.0;
    } else {
        correction = 3.0 * x / (exp(x) - 1.0);
    }

    return 3.0 * N * K_B * (4.0 * D3 - correction);
}

/* ==========================================================================
 * Photon Gas (Blackbody Radiation)
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Photon gas ln(partition function)
 *
 * ln Z = -2 ?_{k} ln(1 - exp(-? ? ?_k))
 *
 * In continuum limit (k-space integration in volume V):
 * ln Z = (?^2 V / (45 ?^3 c^3)) (k_B T)^4
 *
 * Photons: massless bosons with ? = 0 (photon number not conserved).
 * The factor 2 accounts for two polarization states.
 * -------------------------------------------------------------------------- */
double photon_gas_ln_partition(double V, double T)
{
    if (V <= 0.0 || T <= 0.0) return 0.0;

    double kT = K_B * T;
    double coeff = M_PI * M_PI / (45.0 * HBAR * HBAR * HBAR * C_LIGHT * C_LIGHT * C_LIGHT);
    return coeff * V * kT * kT * kT * kT;
}

/* --------------------------------------------------------------------------
 * Photon gas energy density: U/V = ?^2 (k_B T)^4 / (15 ?^3 c^3)
 *
 * The T^4 dependence is the Stefan-Boltzmann law for energy density.
 * U = -?(ln Z)/?? ? U/V ? T^4.
 * -------------------------------------------------------------------------- */
double photon_gas_energy_density(double T)
{
    if (T <= 0.0) return 0.0;

    double kT = K_B * T;
    double num = M_PI * M_PI * kT * kT * kT * kT;
    double den = 15.0 * HBAR * HBAR * HBAR * C_LIGHT * C_LIGHT * C_LIGHT;
    return num / den;
}

/* --------------------------------------------------------------------------
 * Planck spectral radiance
 *
 * B_?(?, T) = (2h?^3 / c^2) / (exp(h?/k_B T) - 1)
 *
 * Units: W?sr^{-1}?m^{-2}?Hz^{-1}
 *
 * This is the energy per unit time, per unit solid angle,
 * per unit area, per unit frequency from a blackbody at temperature T.
 *
 * Wien limit (h? ? k_B T): B_? ? (2h?^3/c^2) exp(-h?/k_B T)
 * Rayleigh-Jeans limit (h? ? k_B T): B_? ? 2?^2 k_B T / c^2
 * -------------------------------------------------------------------------- */
double planck_spectral_radiance(double nu, double T)
{
    if (nu <= 0.0 || T <= 0.0) return 0.0;

    double x = H_PLANCK * nu / (K_B * T);
    if (x > 700.0) {
        /* Wien limit */
        return (2.0 * H_PLANCK * nu * nu * nu / (C_LIGHT * C_LIGHT)) * exp(-x);
    }

    return (2.0 * H_PLANCK * nu * nu * nu / (C_LIGHT * C_LIGHT))
           / (exp(x) - 1.0);
}

/* --------------------------------------------------------------------------
 * Wien displacement constant
 *
 * b = ?_max T = hc / (x k_B) ? 2.898 ? 10^{-3} m?K
 *
 * Where x ? 4.965 is the solution of x = 5(1 - e^{-x}),
 * obtained by solving d/d? [?^3/(e^{h?/kT}-1)] = 0.
 * -------------------------------------------------------------------------- */
double wien_displacement_constant(void)
{
    /* x ? 4.965114231744276... solution of x = 5(1-e^{-x}) */
    double x_wien = 4.965114231744276;
    return H_PLANCK * C_LIGHT / (x_wien * K_B);
}

/* --------------------------------------------------------------------------
 * Stefan-Boltzmann constant
 *
 * ? = 2?^5 k_B^4 / (15 h^3 c^2) ? 5.670 ? 10^{-8} W?m^{-2}?K^{-4}
 * -------------------------------------------------------------------------- */
double stefan_boltzmann_constant(void)
{
    double pi5 = M_PI * M_PI * M_PI * M_PI * M_PI;
    double num = 2.0 * pi5 * K_B * K_B * K_B * K_B;
    double den = 15.0 * H_PLANCK * H_PLANCK * H_PLANCK * C_LIGHT * C_LIGHT;
    return num / den;
}

/* --------------------------------------------------------------------------
 * Stefan-Boltzmann power per unit area: P/A = ? T^4
 *
 * Total power radiated per unit area from a blackbody surface.
 * -------------------------------------------------------------------------- */
double stefan_boltzmann_power_per_area(double T)
{
    if (T <= 0.0) return 0.0;
    return stefan_boltzmann_constant() * T * T * T * T;
}

/* ==========================================================================
 * Paramagnetism
 * ========================================================================== */

/* --------------------------------------------------------------------------
 * Langevin function
 *
 * L(a) = coth(a) - 1/a
 *
 * For a classical magnetic dipole moment ? in field B:
 * ??_z? = ? L(a) where a = ? B / (k_B T).
 *
 * Small a (high T / weak field): L(a) ? a/3 ? Curie law
 * Large a (low T / strong field): L(a) ? 1 (saturation)
 * -------------------------------------------------------------------------- */
double langevin_function(double a)
{
    if (fabs(a) < 1e-8) {
        /* Taylor: L(a) ? a/3 - a^3/45 + 2a^5/945 */
        return a / 3.0 * (1.0 - a * a / 15.0);
    }

    double ea = exp(2.0 * a);
    double coth_a = (ea + 1.0) / (ea - 1.0);
    return coth_a - 1.0 / a;
}

/* --------------------------------------------------------------------------
 * Brillouin function for quantum spin J
 *
 * B_J(x) = ((2J+1)/(2J)) coth((2J+1)x/(2J)) - (1/(2J)) coth(x/(2J))
 *
 * where x = g ?_B J B / (k_B T) measures Zeeman energy vs thermal.
 *
 * J = 1/2: B_{1/2}(x) = tanh(x) (two-level system)
 * J ? ?: B_J(x) ? L(x) (Langevin, classical limit)
 *
 * The quantization of angular momentum causes step-like saturation
 * behavior at low T, in contrast to the smooth Langevin function.
 * -------------------------------------------------------------------------- */
double brillouin_function(double x, double J)
{
    if (J <= 0.0) return 0.0;

    if (fabs(x) < 1e-8) {
        /* Small x: B_J(x) ? (J+1)x/(3J) */
        return (J + 1.0) * x / (3.0 * J);
    }

    double a = (2.0 * J + 1.0) * x / (2.0 * J);
    double b = x / (2.0 * J);

    double coth_a, coth_b;

    if (fabs(a) > 50.0) {
        coth_a = 1.0;  /* coth ? 1 for large a > 0 */
        if (a < 0) coth_a = -1.0;
    } else {
        double ea = exp(2.0 * a);
        coth_a = (ea + 1.0) / (ea - 1.0);
    }

    if (fabs(b) > 50.0) {
        coth_b = 1.0;
        if (b < 0) coth_b = -1.0;
    } else {
        double eb = exp(2.0 * b);
        coth_b = (eb + 1.0) / (eb - 1.0);
    }

    return ((2.0 * J + 1.0) / (2.0 * J)) * coth_a - (1.0 / (2.0 * J)) * coth_b;
}

/* --------------------------------------------------------------------------
 * Curie susceptibility
 *
 * ? = C / T   where C = n ?_0 g^2 ?_B^2 J(J+1) / (3 k_B)
 *
 * This is the magnetic susceptibility of a paramagnet in the
 * high-temperature / low-field limit (Curie law, 1895).
 *
 * n: number density of magnetic ions [m^{-3}]
 * g: Land? g-factor (? 2 for electron spin)
 * J: total angular momentum quantum number
 *
 * The Curie constant C depends only on microscopic magnetic properties,
 * allowing experimental determination of effective magnetic moments.
 * -------------------------------------------------------------------------- */
double curie_susceptibility(double n, double g_factor, double J, double T)
{
    if (n <= 0.0 || g_factor <= 0.0 || J <= 0.0 || T <= 0.0) return 0.0;

    /* ?_B = e ? / (2 m_e) ? 9.274 ? 10^{-24} J/T */
    double mu_B = 9.274009994e-24;
    double mu_0 = 4.0 * M_PI * 1e-7;  /* vacuum permeability */

    double C = n * mu_0 * g_factor * g_factor * mu_B * mu_B * J * (J + 1.0)
               / (3.0 * K_B);

    return C / T;
}
