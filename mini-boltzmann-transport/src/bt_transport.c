/**
 * bt_transport.c -- Transport Coefficients from the Boltzmann Equation
 *
 * Computes electrical conductivity, thermal conductivity, thermopower,
 * Hall coefficient, mobility, and other transport properties within the
 * relaxation time approximation (RTA).
 *
 * Reference: Ashcroft & Mermin, Solid State Physics (1976), Ch.1,13,16
 *            Ziman, Principles of the Theory of Solids (1972), Ch.7
 *            Mahan, Many-Particle Physics (2000), Ch.7
 *
 * Knowledge coverage:
 *   L4: Drude conductivity, Wiedemann-Franz law, Mott formula
 *   L5: Transport integrals via Sommerfeld expansion
 *   L6: Bloch-Gruneisen resistivity, Matthiessen's rule
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"
#include "bt_transport.h"

/*
 * drude_conductivity
 *
 * Drude model (1900) for DC electrical conductivity:
 *   sigma = n e^2 tau / m*
 *
 * Assumes:
 *   - Independent electron approximation
 *   - Constant relaxation time tau
 *   - Classical equation of motion: m* dv/dt = -eE - m*v/tau
 *
 * In steady state (dv/dt=0): v_drift = -eE tau/m*,  j = -ne v_drift = sigma E
 *
 * Complexity: O(1)
 */
double drude_conductivity(double n_density, double tau, double m_eff, double charge)
{
    if (n_density <= 0.0 || tau <= 0.0 || m_eff <= 0.0) return 0.0;
    return n_density * charge * charge * tau / m_eff;
}

/*
 * sommerfeld_conductivity
 *
 * Sommerfeld (1928) generalization of Drude conductivity for degenerate
 * electron gas with energy-dependent relaxation time tau(E):
 *   sigma = (n e^2 / m*) * <tau(E)>
 *
 * where the energy average is weighted by the derivative of the
 * Fermi-Dirac distribution:
 *   <tau(E)> = integral tau(E) E^{3/2} (-df_0/dE) dE /
 *              integral E^{3/2} (-df_0/dE) dE
 *
 * At T=0: sigma = n e^2 tau(E_F) / m*  (only electrons at Fermi surface contribute)
 *
 * Reference: Ashcroft & Mermin, Ch.1,13
 *
 * Complexity: O(N_E) where N_E is number of energy grid points
 */
double sommerfeld_conductivity(double n_density, double chem_pot,
                                double temperature, double m_eff,
                                const BTScatteringRate* rates)
{
    if (n_density <= 0.0 || m_eff <= 0.0 || !rates || rates->N_E < 2) {
        /* Fall back to Drude if no scattering data */
        return 0.0;
    }

    double e = BT_E;
    double k_B = BT_KB;
    double beta = (temperature > 0.0) ? 1.0 / (k_B * temperature) : 1e20;

    /* Integrals: K_0 = integral tau(E) E^{3/2} (-df_0/dE) dE
     *            K_1 = integral E^{3/2} (-df_0/dE) dE */
    double K0 = 0.0, K1 = 0.0;

    for (int i = 0; i < rates->N_E - 1; i++) {
        double E_mid = 0.5 * (rates->energy[i] + rates->energy[i+1]);
        double dE = rates->energy[i+1] - rates->energy[i];
        if (E_mid <= 0.0) continue;

        /* -df_0/dE = beta * f_FD * (1 - f_FD) */
        double arg = beta * (E_mid - chem_pot);
        double f_FD, dfdE;
        if (temperature > 0.0) {
            if (arg > 100.0) {
                f_FD = 0.0;
                dfdE = 0.0;
            } else if (arg < -100.0) {
                f_FD = 1.0;
                dfdE = 0.0;
            } else {
                double exp_arg = exp(arg);
                f_FD = 1.0 / (exp_arg + 1.0);
                dfdE = beta * exp_arg / ((exp_arg + 1.0) * (exp_arg + 1.0));
            }
        } else {
            /* T=0: -df_0/dE = delta(E - E_F) */
            dfdE = (fabs(E_mid - chem_pot) < dE) ? 1.0 / dE : 0.0;
            f_FD = (E_mid < chem_pot) ? 1.0 : 0.0;
        }

        double E32 = E_mid * sqrt(E_mid);
        K1 += E32 * dfdE * dE;

        double rate = 0.5 * (rates->rate[i] + rates->rate[i+1]);
        if (rate > 0.0) {
            double tau = 1.0 / rate;
            K0 += tau * E32 * dfdE * dE;
        }
    }

    if (K1 <= 0.0) return 0.0;
    double avg_tau = K0 / K1;
    return n_density * e * e * avg_tau / m_eff;
}

/*
 * electron_mobility
 *
 * Carrier mobility: mu = e tau / m*
 *
 * Defined as the ratio of drift velocity magnitude to electric field:
 *   mu = |v_drift| / |E| = e tau / m*
 *
 * Units: [m^2 / (V·s)]
 *
 * This is the single most important figure of merit for semiconductor
 * devices. At room temperature, electron mobility in silicon is
 * approximately 0.14 m^2/(V·s) (1400 cm^2/V·s).
 *
 * Complexity: O(1)
 */
double electron_mobility(double tau, double m_eff, double charge)
{
    if (tau <= 0.0 || m_eff <= 0.0) return 0.0;
    return fabs(charge) * tau / m_eff;
}

/*
 * hall_coefficient
 *
 * Hall coefficient for a single carrier type in the low-field limit:
 *   R_H = E_y / (j_x B_z) = -1 / (n e)    (electrons)
 *   R_H = +1 / (n e)                      (holes)
 *
 * For multiple carrier types or energy-dependent tau, a Hall factor
 * r_H = <tau^2>/<tau>^2 multiplies this simple expression.
 *
 * Complexity: O(1)
 */
double hall_coefficient(double n_density, double charge)
{
    if (n_density <= 0.0 || charge == 0.0) return 0.0;
    return -1.0 / (n_density * charge);
}

/*
 * hall_factor
 *
 * Hall factor: r_H = <tau^2> / <tau>^2
 *
 * Accounts for the energy dependence of the scattering time.
 * For constant tau: r_H = 1
 * For ionized impurity scattering (tau ~ E^{3/2}): r_H = 1.93
 * For acoustic phonon scattering (tau ~ E^{-1/2}): r_H = 1.18
 *
 * Reference: Rode, phys. stat. sol. (b) 55, 687 (1973)
 */
double hall_factor(const BTScatteringRate* rates, double chem_pot,
                    double T, double m_eff)
{
    if (!rates || rates->N_E < 2) return 1.0;

    double k_B = BT_KB;
    double beta = (T > 0.0) ? 1.0 / (k_B * T) : 1e20;

    /* Compute <tau>, <tau^2> energies */
    double sum_tau = 0.0, sum_tau2 = 0.0, sum_w = 0.0;

    for (int i = 0; i < rates->N_E - 1; i++) {
        double E_mid = 0.5 * (rates->energy[i] + rates->energy[i+1]);
        double dE = rates->energy[i+1] - rates->energy[i];
        if (E_mid <= 0.0) continue;

        double arg = beta * (E_mid - chem_pot);
        double weight = 0.0;
        if (T > 0.0 && arg > -100.0 && arg < 100.0) {
            double exp_arg = exp(arg);
            weight = beta * exp_arg / ((exp_arg + 1.0)*(exp_arg + 1.0))
                     * E_mid * sqrt(E_mid) * dE;
        } else if (T <= 0.0) {
            weight = (fabs(E_mid - chem_pot) < dE) ? E_mid * sqrt(E_mid) : 0.0;
        }

        double rate = 0.5 * (rates->rate[i] + rates->rate[i+1]);
        if (rate > 0.0 && weight > 0.0) {
            double tau = 1.0 / rate;
            sum_tau += tau * weight;
            sum_tau2 += tau * tau * weight;
            sum_w += weight;
        }
    }

    if (sum_w <= 0.0 || sum_tau <= 0.0) return 1.0;
    double avg_tau = sum_tau / sum_w;
    double avg_tau2 = sum_tau2 / sum_w;
    return avg_tau2 / (avg_tau * avg_tau);
}

/*
 * wiedemann_franz_lorenz_number
 *
 * The Lorenz number from the Wiedemann-Franz law (1853):
 *   L = kappa / (sigma * T) = pi^2/3 * (k_B/e)^2
 *     = 2.443e-8 W·Ohm/K^2   (Sommerfeld value)
 *
 * This universal constant arises because in metals, both electrical and
 * thermal currents are carried by the same quasiparticles (electrons near
 * the Fermi surface). The law is exact for elastic scattering in the
 * degenerate limit.
 *
 * Reference: Ashcroft & Mermin, Ch.1
 *            Kittel, Introduction to Solid State Physics, Ch.6
 */
double wiedemann_franz_lorenz_number(void)
{
    return BT_PI * BT_PI * BT_KB * BT_KB / (3.0 * BT_E * BT_E);
}

/*
 * verify_wiedemann_franz
 *
 * Checks whether kappa/(sigma T) equals the Sommerfeld value
 * within given tolerance. Returns 1 if verified, 0 otherwise.
 */
int verify_wiedemann_franz(double kappa, double sigma, double T, double* L_out, double* tol)
{
    if (sigma <= 0.0 || T <= 0.0) return 0;

    double L_measured = kappa / (sigma * T);
    double L_sommerfeld = wiedemann_franz_lorenz_number();

    if (L_out) *L_out = L_measured;
    if (tol) {
        return (fabs(L_measured - L_sommerfeld) < *tol) ? 1 : 0;
    }
    return 0;
}

/*
 * matthiessen_rule
 *
 * Matthiessen''s rule (1864): In the relaxation time approximation,
 * scattering rates from independent mechanisms add:
 *   1/tau_total = sum_i 1/tau_i
 *   rho_total = sum_i rho_i
 *
 * This holds when scattering mechanisms are independent and the
 * relaxation time approximation is valid. Deviations occur when
 * the distribution function is significantly modified by one
 * mechanism, affecting the others.
 *
 * Complexity: O(n)
 */
double matthiessen_rule(const double* resistivities, int n)
{
    if (!resistivities || n <= 0) return 0.0;

    double total = 0.0;
    for (int i = 0; i < n; i++) {
        total += resistivities[i];
    }
    return total;
}

/*
 * bloch_gruneisen_resistivity
 *
 * Bloch (1930) - Gruneisen (1933) formula for the temperature-dependent
 * resistivity due to electron-phonon scattering:
 *   rho(T) = rho_0 + A * (T/theta_D)^5 * integral_0^{theta_D/T} x^5 dx / ((e^x-1)(1-e^{-x}))
 *
 * At high T (T >> theta_D): rho ~ T  (linear in T)
 * At low T (T << theta_D): rho ~ T^5  (Bloch T^5 law)
 *
 * The integral captures the Bose-Einstein statistics of phonons.
 * The T^5 factor at low T arises from the phase-space restriction:
 * only phonons with q < k_B T/(hbar v_s) can scatter electrons.
 *
 * Reference: Ziman, Electrons and Phonons, Ch.9
 *            Bloch, Z. Physik 59, 208 (1930)
 *
 * Complexity: O(N) where N = number of integration points (500 default)
 */
double bloch_gruneisen_resistivity(double T, double theta_D, double rho_0, double A)
{
    if (T <= 0.0) return rho_0;
    if (theta_D <= 0.0) return rho_0;

    double ratio = theta_D / T;
    int N_pts = 500;
    double x_max = ratio;
    double dx = x_max / (double)(N_pts - 1);

    double integral = 0.0;
    for (int i = 0; i < N_pts; i++) {
        double x = ((double)i + 0.5) * dx;
        if (x < 1e-10) {
            /* For small x: x^5/((e^x-1)(1-e^{-x})) ~ x^3 */
            integral += x*x*x * dx;
        } else {
            double ex = exp(x);
            double denom = (ex - 1.0) * (1.0 - exp(-x));
            if (denom > 0.0) {
                integral += pow(x, 5.0) / denom * dx;
            }
        }
    }

    double T_factor = pow(T / theta_D, 5.0);
    return rho_0 + A * T_factor * integral;
}

/*
 * residual_resistivity_ratio
 *
 * RRR = rho(300K) / rho(0K)
 *
 * A measure of sample purity/crystal quality. Higher RRR indicates
 * fewer defects and impurities. Ultra-pure metals can have RRR > 1000.
 */
double residual_resistivity_ratio(double rho_300K, double rho_0)
{
    if (rho_0 <= 0.0) return 0.0;
    return rho_300K / rho_0;
}

/*
 * kinetic_thermal_conductivity
 *
 * Kinetic formula for thermal conductivity (from gas kinetics):
 *   kappa = (1/3) C_V * v * l
 *
 * where C_V is the heat capacity per unit volume, v is the carrier
 * velocity, and l = v * tau is the mean free path.
 *
 * For electrons in metals: kappa = (pi^2/3) (k_B^2 n T / m*) tau
 *
 * Complexity: O(1)
 */
double kinetic_thermal_conductivity(double C_v, double velocity, double mean_free_path)
{
    return C_v * velocity * mean_free_path / 3.0;
}

/*
 * electronic_thermal_conductivity
 *
 * Electronic contribution to thermal conductivity from the Boltzmann eq:
 *   kappa_e = (1/3) C_Ve * v_F^2 * tau
 *
 * where C_Ve = (pi^2/2) n k_B (k_B T / E_F) is the electronic heat
 * capacity (Sommerfeld expansion).
 */
double electronic_thermal_conductivity(double n_density, double chem_pot,
                                        double T, double m_eff,
                                        const BTScatteringRate* rates)
{
    if (n_density <= 0.0 || m_eff <= 0.0) return 0.0;

    /* Sommerfeld electronic heat capacity: C_Ve = (pi^2/2) n k_B (k_B T / E_F) */
    double E_F = fabs(chem_pot);
    if (E_F <= 0.0) {
        /* Estimate E_F from density */
        double hbar = BT_HBAR;
        E_F = (hbar*hbar/(2.0*m_eff)) * pow(3.0*BT_PI*BT_PI*n_density, 2.0/3.0);
    }
    if (E_F <= 0.0) return 0.0;

    double C_Ve = (BT_PI*BT_PI/2.0) * n_density * BT_KB * (BT_KB * T / E_F);

    /* Fermi velocity: v_F = sqrt(2 E_F / m*) */
    double v_F = sqrt(2.0 * E_F / m_eff);

    /* Average tau */
    double avg_tau = 0.0;
    if (rates && rates->N_E >= 2) {
        double sum_tau = 0.0, sum_w = 0.0;
        for (int i = 0; i < rates->N_E - 1; i++) {
            double rate = 0.5 * (rates->rate[i] + rates->rate[i+1]);
            if (rate > 0.0) {
                sum_tau += 1.0 / rate;
                sum_w += 1.0;
            }
        }
        if (sum_w > 0.0) avg_tau = sum_tau / sum_w;
    }

    if (avg_tau <= 0.0) return 0.0;
    return C_Ve * v_F * v_F * avg_tau / 3.0;
}

/*
 * kinetic_diffusion_coefficient
 *
 * Kinetic theory diffusion coefficient:
 *   D = (1/3) v l
 *
 * where v is the mean particle speed and l = v tau is the mean free path.
 * Related to mobility via the Einstein relation: D/mu = k_B T / e
 *
 * Complexity: O(1)
 */
double kinetic_diffusion_coefficient(double velocity, double mean_free_path)
{
    return velocity * mean_free_path / 3.0;
}

/*
 * kinetic_shear_viscosity
 *
 * Kinetic theory shear viscosity:
 *   eta = (1/3) rho v l
 *
 * where rho = n m is the mass density, v is the thermal velocity,
 * and l is the mean free path.
 *
 * For a monatomic ideal gas: eta = (5/16 d^2) sqrt(m k_B T / pi)
 *
 * Complexity: O(1)
 */
double kinetic_shear_viscosity(double mass_density, double velocity,
                                double mean_free_path)
{
    return mass_density * velocity * mean_free_path / 3.0;
}

/*
 * mean_free_path
 *
 * Mean free path: l = v_F * tau
 *
 * The average distance a carrier travels between scattering events.
 * In metals at room temperature: l ~ 10-100 nm
 * In high-mobility semiconductor heterostructures: l ~ 10 µm
 *
 * Complexity: O(1)
 */
double mean_free_path(double fermi_velocity, double tau)
{
    return fermi_velocity * tau;
}

/*
 * collision_rate
 *
 * Collision (scattering) rate: Gamma = 1 / tau
 *
 * The average number of scattering events per unit time.
 * Typically Gamma ~ 10^{13}-10^{14} Hz at room temperature.
 *
 * Complexity: O(1)
 */
double collision_rate(double tau)
{
    if (tau <= 0.0) return 0.0;
    return 1.0 / tau;
}

/*
 * compute_transport_coefficients
 *
 * Convenience function to fill a BTTransportCoefficients struct
 * with computed values from fundamental parameters.
 *
 * Complexity: O(N_E) for energy-dependent calculations
 */
int compute_transport_coefficients(BTTransportCoefficients* coeffs,
                                    double n_density, double T, double m_eff,
                                    const BTScatteringRate* rates, double tau)
{
    if (!coeffs) return -1;

    double e = BT_E;
    double E_F = 0.0;
    double v_F = 0.0;

    if (n_density > 0.0 && m_eff > 0.0) {
        double hbar = BT_HBAR;
        E_F = (hbar*hbar/(2.0*m_eff)) * pow(3.0*BT_PI*BT_PI*n_density, 2.0/3.0);
        v_F = sqrt(2.0 * E_F / m_eff);
    }

    coeffs->carrier_density = n_density;
    coeffs->electrical_conductivity = drude_conductivity(n_density, tau, m_eff, e);
    coeffs->mobility = electron_mobility(tau, m_eff, e);
    coeffs->hall_coefficient = hall_coefficient(n_density, e);
    coeffs->lorenz_number = wiedemann_franz_lorenz_number();
    coeffs->collision_rate = collision_rate(tau);
    coeffs->mean_free_path = mean_free_path(v_F, tau);
    coeffs->resistivity = (coeffs->electrical_conductivity > 0.0)
                          ? 1.0 / coeffs->electrical_conductivity : 0.0;
    coeffs->fermi_energy = E_F;
    coeffs->fermi_velocity = v_F;
    coeffs->lorenz_number = wiedemann_franz_lorenz_number();

    /* Thermal conductivity */
    double C_v_elec = 0.0;
    if (n_density > 0.0 && E_F > 0.0 && T > 0.0) {
        C_v_elec = (BT_PI*BT_PI/2.0) * n_density * BT_KB * (BT_KB * T / E_F);
    }
    coeffs->thermal_conductivity = kinetic_thermal_conductivity(C_v_elec, v_F, coeffs->mean_free_path);

    /* Diffusion */
    coeffs->diffusion_coefficient = kinetic_diffusion_coefficient(v_F, coeffs->mean_free_path);

    /* Viscosity */
    double mass_density = n_density * m_eff;
    coeffs->shear_viscosity = kinetic_shear_viscosity(mass_density, v_F, coeffs->mean_free_path);

    /* Hall factor */
    coeffs->hall_factor = (rates && rates->N_E >= 2)
                          ? hall_factor(rates, E_F, T, m_eff) : 1.0;

    /* Thermal diffusivity */
    if (mass_density > 0.0 && C_v_elec > 0.0) {
        coeffs->thermal_diffusivity = coeffs->thermal_conductivity / (mass_density * C_v_elec);
    }

    return 0;
}

/*
 * thermoelectric_figure_of_merit
 *
 * Dimensionless figure of merit for thermoelectric materials:
 *   ZT = S^2 * sigma * T / kappa
 *
 * where S is the Seebeck coefficient, sigma is electrical conductivity,
 * kappa is thermal conductivity, and T is absolute temperature.
 *
 * ZT > 1 is considered good; ZT > 3 would enable wide deployment.
 * State-of-the-art (2024): ZT ~ 2.5 in PbTe-based nanostructures.
 *
 * Complexity: O(1)
 */
double thermoelectric_figure_of_merit(double S, double sigma, double kappa, double T)
{
    if (kappa <= 0.0 || T <= 0.0) return 0.0;
    return S * S * sigma * T / kappa;
}

/*
 * nernst_coefficient
 *
 * Nernst coefficient (transverse thermoelectric effect):
 *   N = E_y / (B_z * dT/dx) ~ S * sigma * mobility
 *
 * Measures the transverse electric field generated by a temperature
 * gradient in the presence of a perpendicular magnetic field.
 *
 * Complexity: O(1)
 */
double nernst_coefficient(double S, double sigma, double mobility, double B_field)
{
    if (B_field == 0.0) return 0.0;
    return S * sigma * mobility / B_field;
}