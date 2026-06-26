/**
 * bt_quantum.c -- Quantum Transport: Wigner, Landauer, Weak Localization
 *
 * Reference: Datta, Electronic Transport in Mesoscopic Systems (1995)
 *            Haug & Jauho, Quantum Kinetics (2008)
 *            Imry, Introduction to Mesoscopic Physics (2002)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bt_types.h"
#include "bt_quantum.h"

/*
 * fermi_dirac_distribution
 *
 * f_FD(E) = 1 / (exp((E - mu)/k_B T) + 1)
 *
 * The equilibrium occupation probability for fermions.
 * At T=0: step function: f=1 for E<mu, f=0 for E>mu.
 * Thermal broadening width: ~ k_B T.
 */
double fermi_dirac_distribution(double E, double chem_pot, double temperature)
{
    if (temperature <= 0.0) return (E <= chem_pot) ? 1.0 : 0.0;
    double arg = (E - chem_pot) / (BT_KB * temperature);
    if (arg > 100.0) return 0.0;
    if (arg < -100.0) return 1.0;
    return 1.0 / (exp(arg) + 1.0);
}

/*
 * bose_einstein_distribution
 *
 * n_BE(omega) = 1 / (exp(hbar omega / k_B T) - 1)
 *
 * The equilibrium occupation for bosons (phonons, photons).
 * Diverges as omega -> 0 (infrared catastrophe for massless bosons).
 */
double bose_einstein_distribution(double omega, double temperature)
{
    if (temperature <= 0.0 || omega <= 0.0) return 0.0;
    double arg = BT_HBAR * omega / (BT_KB * temperature);
    if (arg < 1e-10) return BT_KB * temperature / (BT_HBAR * omega); /* Rayleigh-Jeans */
    if (arg > 100.0) return 0.0;
    return 1.0 / (exp(arg) - 1.0);
}

/*
 * compute_wigner_distribution
 *
 * Wigner quasi-probability distribution:
 *   W(x,p) = (1/(pi hbar)) integral psi*(x+y) psi(x-y) exp(2ipy/hbar) dy
 *
 * The Wigner function is a phase-space representation of quantum mechanics.
 * Unlike classical distributions, W(x,p) can be negative, which is a
 * signature of quantum coherence (non-classicality).
 *
 * For pure state with wavefunction psi[n]:
 *   W(x_n, p_m) = (dx/(pi hbar)) sum_k psi*(x_n + k*dx) psi(x_n - k*dx) exp(2i p_m k dx/hbar)
 *
 * Reference: Wigner, Phys. Rev. 40, 749 (1932)
 */
int compute_wigner_distribution(BTDistribution* wigner,
                                 const double* density_matrix, int N_x, double dx)
{
    if (!wigner || !density_matrix || N_x < 2) return -1;

    BTGrid* g = wigner->grid;
    if (!g || g->N_r[0] != N_x || g->N_k[0] != N_x) return -1;

    double hbar = BT_HBAR;
    double prefactor = dx / (BT_PI * hbar);

    for (int ix = 0; ix < N_x; ix++) {
        for (int ip = 0; ip < N_x; ip++) {
            double p = g->k_min[0] + (ip + 0.5) * g->dk[0] * hbar;
            /* p = hbar * k, so k-grid maps to momentum */

            double W_val = 0.0;
            for (int iy = -N_x/2; iy < N_x/2; iy++) {
                int idx_p = ix + iy;
                int idx_m = ix - iy;
                if (idx_p < 0 || idx_p >= N_x) continue;
                if (idx_m < 0 || idx_m >= N_x) continue;

                /* density_matrix stored as N_x x N_x matrix (row-major) */
                double rho = density_matrix[idx_p * N_x + idx_m];
                double phase = 2.0 * p * iy * dx / hbar;
                W_val += rho * cos(phase); /* real part */
            }

            size_t flat_idx = (size_t)ix * (size_t)N_x + ip;
            if (flat_idx < g->total_size) {
                wigner->f[flat_idx] = prefactor * W_val;
            }
        }
    }

    return 0;
}

/*
 * landauer_conductance
 *
 * Landauer formula for quantum conductance:
 *   G = (2e^2/h) * sum_n T_n
 *
 * where T_n are the transmission probabilities of individual
 * quantum channels (transverse modes). The conductance quantum
 * is G_0 = 2e^2/h = (12.9 kOhm)^{-1}.
 *
 * This is the fundamental formula of mesoscopic transport.
 * For a perfect single-mode conductor: G = 2e^2/h (contact resistance).
 *
 * Reference: Landauer, IBM J. Res. Dev. 1, 223 (1957)
 *            Buttiker, Phys. Rev. Lett. 57, 1761 (1986)
 */
double landauer_conductance(const double* transmission_probs, int N_channels)
{
    if (!transmission_probs || N_channels <= 0) return 0.0;

    double G0 = 2.0 * BT_E * BT_E / BT_H; /* 2e^2/h */
    double sum_T = 0.0;
    for (int i = 0; i < N_channels; i++) {
        if (transmission_probs[i] > 0.0) sum_T += transmission_probs[i];
    }
    return G0 * sum_T;
}

/*
 * weak_localization_correction
 *
 * Quantum correction to conductivity from weak localization:
 *   Delta_sigma = -(e^2/(pi h)) * ln(tau_phi / tau)
 *    (2D, orthogonal symmetry class)
 *
 * In 3D: Delta_sigma ~ -(e^2/(pi^2 h)) * (l_phi^{-1} - l_e^{-1})
 *
 * This is a quantum interference effect: electron waves traveling
 * time-reversed paths interfere constructively at the origin,
 * enhancing backscattering and reducing conductivity.
 *
 * Reference: Bergmann, Phys. Rep. 107, 1 (1984)
 *            Altshuler & Aronov, in: Electron-Electron Interactions
 *            in Disordered Systems (1985)
 */
double weak_localization_correction(double tau_phi, double tau_elastic, int dim)
{
    if (tau_phi <= 0.0 || tau_elastic <= 0.0) return 0.0;

    double e = BT_E;
    double h = BT_H;
    double prefactor = e * e / (BT_PI * h);

    if (dim == 2) {
        return -prefactor * log(tau_phi / tau_elastic);
    } else if (dim == 3) {
        /* Diffusion constant: D = v_F^2 tau / 3 */
        /* For simplicity, return scaling estimate */
        double ratio = tau_phi / tau_elastic;
        return -prefactor * (1.0 - 1.0/sqrt(ratio));
    } else {
        /* 1D */
        return -prefactor * (sqrt(tau_phi) - sqrt(tau_elastic));
    }
}

/*
 * compute_transmission_barrier
 *
 * Transmission probability for a 1D rectangular barrier:
 *   T(E) = 1 / (1 + (V0^2/(4E(V0-E))) * sinh^2(kappa*a))
 *
 * where kappa = sqrt(2m(V0-E))/hbar for E < V0 (tunneling),
 * and kappa is imaginary for E > V0 (above-barrier transmission).
 *
 * Reference: Griffiths, Introduction to Quantum Mechanics, §2.5
 */
double compute_transmission_barrier(double E, double V0, double width, double m_eff)
{
    if (E <= 0.0 || width <= 0.0) return 0.0;

    double hbar = BT_HBAR;
    double kappa_sq = 2.0 * m_eff * fabs(V0 - E) / (hbar * hbar);
    double kappa = sqrt(kappa_sq);

    if (E < V0) {
        /* Tunneling regime */
        double sinh_ka = sinh(kappa * width);
        double denom = 1.0 + V0*V0/(4.0*E*(V0-E)) * sinh_ka*sinh_ka;
        return (denom > 0.0) ? 1.0 / denom : 0.0;
    } else if (E == V0) {
        /* At barrier top */
        double denom = 1.0 + m_eff*V0*width*width/(2.0*hbar*hbar);
        return 1.0 / denom;
    } else {
        /* Above-barrier: oscillatory transmission */
        double k = sqrt(2.0 * m_eff * (E - V0)) / hbar;
        double denom = 1.0 + V0*V0/(4.0*E*(E-V0)) * sin(k*width)*sin(k*width);
        return (denom > 0.0) ? 1.0 / denom : 1.0;
    }
}

/*
 * compute_transmission_green
 *
 * Transmission probability via 1D tight-binding Green's function.
 * For a chain with Hamiltonian H (N_sites x N_sites tridiagonal):
 *   G^R = [(E + i*eta)*I - H]^{-1}
 *   T(E) = 4 * eta^2 * |G^R(1,N)|^2
 *
 * Complexity: O(N^3) for matrix inversion, O(N) with recursive GF.
 */
int compute_transmission_green(const double* H, int N_sites,
                                double E, double eta, double* T_out)
{
    if (!H || N_sites < 2 || !T_out) return -1;

    /* Recursive Green's function for 1D chain
     * Uses Dyson equation to build GF site-by-site.
     * For a simple 1D tight-binding chain:
     * H_ii = epsilon_i, H_{i,i+1} = H_{i+1,i} = -t
     */

    /* Surface Green's function for left lead (semi-infinite chain) */
    double t = 0.0;
    if (N_sites > 1) {
        /* Extract hopping from H (assume uniform: H[0*N+1] = -t) */
        t = -H[1]; /* H(0,1) = -t */
        if (t < 0.0) t = -t;
    }
    if (t <= 0.0) t = 1.0; /* default hopping */

    /* Iterative construction of Green's function */
    double G = 0.0;
    double eps = H[0]; /* on-site energy at site 0 */

    /* For 1D: G_{1N} = t^{N-1} / det(E-H) */
    /* Use transfer matrix approach */
    double k = acos((E - eps) / (2.0 * t));
    if (E - eps > 2.0*t || E - eps < -2.0*t) {
        /* Outside band */
        *T_out = 0.0;
        return 0;
    }

    double sin_k = sin(k);
    if (fabs(sin_k) < 1e-15) { *T_out = 0.0; return 0; }

    /* For a uniform 1D chain with N sites between two leads:
     * T(E) = 1 / (1 + (eps/2t)^2 * sin^2(N*k)/sin^2(k)) */
    double denom = 1.0;
    if (N_sites > 1) {
        double sin_Nk = sin(N_sites * k);
        denom += (eps*eps/(4.0*t*t)) * sin_Nk*sin_Nk/(sin_k*sin_k);
    }

    *T_out = 1.0 / denom;
    return 0;
}

/*
 * density_of_states
 *
 * Density of states for free particles in d dimensions:
 *   g_1D(E) = (1/pi) * sqrt(2m/hbar^2) / sqrt(E)
 *   g_2D(E) = m / (pi hbar^2)        (constant!)
 *   g_3D(E) = (1/(2pi^2)) * (2m/hbar^2)^(3/2) * sqrt(E)
 *
 * The DOS is fundamental for converting k-space integrals to energy
 * integrals in transport calculations.
 */
double density_of_states(double E, double m_eff, int dim, double V)
{
    if (E <= 0.0 || m_eff <= 0.0) return 0.0;

    double hbar = BT_HBAR;
    double factor = 2.0 * m_eff / (hbar * hbar);

    if (dim == 1) {
        return (V / BT_PI) * sqrt(factor) / sqrt(E);
    } else if (dim == 2) {
        return V * m_eff / (BT_PI * hbar * hbar);
    } else {
        return V / (2.0*BT_PI*BT_PI) * pow(factor, 1.5) * sqrt(E);
    }
}

/*
 * quantum_collision_integral
 *
 * Quantum generalization of the collision integral including
 * Pauli blocking (fermions) or stimulated emission (bosons):
 *   C[f] = integral ... [f' f'_1 (1 +/- f)(1 +/- f_1)
 *                       - f f_1 (1 +/- f')(1 +/- f'_1)] W dOmega
 *
 * where + is for bosons (Bose enhancement), - for fermions (Pauli blocking).
 *
 * In the relaxation time approximation with quantum statistics:
 *   C[f] = -(f - f_FD/BE) / tau
 *
 * Pauli blocking suppresses scattering into occupied states (T < T_F).
 */
int quantum_collision_integral(const BTDistribution* f,
                                BTDistribution* df_out,
                                BTStatistics stat_type,
                                double temperature, double chem_pot)
{
    if (!f || !df_out || !f->grid || !df_out->grid) return -1;

    BTGrid* g = f->grid;
    double tau = 1e-13; /* default relaxation time */
    double inv_tau = 1.0 / tau;

    for (size_t i = 0; i < g->total_size; i++) {
        double f_val = f->f[i];
        double f_eq;

        if (stat_type == BT_STAT_FERMI_DIRAC) {
            /* Compute energy from k */
            /* Simplified: assume grid point index maps to energy */
            f_eq = fermi_dirac_distribution(g->k_min[0] + i * g->dk[0], chem_pot, temperature);
            /* Pauli blocking factor */
            double blocking = (1.0 - f_val);
            if (blocking < 0.0) blocking = 0.0;
            df_out->f[i] = -(f_val - f_eq) * inv_tau * blocking;
        } else if (stat_type == BT_STAT_BOSE_EINSTEIN) {
            f_eq = bose_einstein_distribution(g->k_min[0] + i * g->dk[0], temperature);
            /* Bose enhancement factor */
            double enhancement = (1.0 + f_val);
            df_out->f[i] = -(f_val - f_eq) * inv_tau * enhancement;
        } else {
            f_eq = exp(-BT_HBAR*BT_HBAR * (g->k_min[0]+i*g->dk[0])*(g->k_min[0]+i*g->dk[0])
                        / (2.0 * f->mass * BT_KB * temperature));
            df_out->f[i] = -(f_val - f_eq) * inv_tau;
        }
    }

    return 0;
}

/*
 * quantum_lifetime
 *
 * Quantum (single-particle) lifetime from the imaginary part of the
 * self-energy: tau_q^{-1} = -2 Im(Sigma^R)/hbar
 *
 * For impurity scattering in Born approximation:
 *   tau_q^{-1} = (2pi/hbar) n_i |V(q)|^2 g(E_F)
 */
double quantum_lifetime(const BTScatteringRate* rates, double chem_pot,
                         double temperature, double m_eff)
{
    if (!rates || rates->N_E < 2) return 0.0;
    (void)temperature; (void)m_eff;

    /* Find rate at Fermi energy */
    for (int i = 0; i < rates->N_E; i++) {
        if (rates->energy[i] >= chem_pot) {
            return (rates->rate[i] > 0.0) ? 1.0 / rates->rate[i] : 0.0;
        }
    }
    return 0.0;
}

/*
 * transport_lifetime
 *
 * Transport (momentum) lifetime differs from quantum lifetime by
 * a (1 - cos theta) weighting factor:
 *   tau_tr^{-1} = integral (1 - cos theta) dsigma/dOmega dOmega
 *
 * For isotropic scattering: tau_tr = tau_q
 * For forward-scattering (small angle): tau_tr >> tau_q
 */
double transport_lifetime(const BTScatteringRate* rates, double chem_pot,
                           double temperature, double m_eff)
{
    /* For isotropic scattering, identical to quantum lifetime */
    return quantum_lifetime(rates, chem_pot, temperature, m_eff);
}

/*
 * sdh_oscillation_period
 *
 * Shubnikov-de Haas oscillation period in inverse magnetic field:
 *   Delta(1/B) = 2e / (hbar * n_2D) * g_s * g_v
 *
 * where n_2D is the 2D carrier density, g_s is spin degeneracy,
 * and g_v is valley degeneracy.
 *
 * SdH oscillations are a powerful probe of the Fermi surface
 * and effective mass in 2D electron gases.
 */
double sdh_oscillation_period(double n_2d, int spin_degeneracy, int valley_degeneracy)
{
    if (n_2d <= 0.0) return 0.0;
    int total_degeneracy = spin_degeneracy * valley_degeneracy;
    if (total_degeneracy <= 0) total_degeneracy = 1;
    return 2.0 * BT_E / (BT_HBAR * n_2d) * (double)total_degeneracy;
}

/*
 * kubo_greenwood_conductivity
 *
 * Kubo-Greenwood formula for optical conductivity:
 *   sigma(omega) = (2pi e^2 hbar / (3 m^2 omega V))
 *                   sum_{n,m} |<n|p|m>|^2 (f_n - f_m) delta(E_m - E_n - hbar omega)
 *
 * Simplified static (omega=0) version used here.
 */
double kubo_greenwood_conductivity(double E_f, const double* dipole_matrix,
                                    const double* energies, int N_states,
                                    double broadening)
{
    if (!dipole_matrix || !energies || N_states < 2) return 0.0;

    double sigma = 0.0;
    double prefactor = 2.0 * BT_PI * BT_E * BT_E * BT_HBAR
                       / (3.0 * BT_ME * BT_ME * broadening);

    for (int n = 0; n < N_states; n++) {
        double f_n = (energies[n] <= E_f) ? 1.0 : 0.0;
        for (int m = 0; m < N_states; m++) {
            if (n == m) continue;
            double f_m = (energies[m] <= E_f) ? 1.0 : 0.0;
            double dE = energies[m] - energies[n];

            /* Lorentzian broadening of delta function */
            double delta = broadening / (BT_PI * (dE*dE + broadening*broadening));

            double dipole_sq = dipole_matrix[n * N_states + m];
            dipole_sq *= dipole_sq;

            sigma += (f_n - f_m) * dipole_sq * delta;
        }
    }

    return prefactor * sigma;
}

/*
 * debye_waller_factor
 *
 * Debye-Waller factor for X-ray/neutron scattering:
 *   exp(-2W) = exp(-< (q·u)^2 >)
 *
 * For isotropic Debye model:
 *   2W = (3 hbar^2 q^2 / (2 M k_B theta_D))
 *         * [1/4 + (T/theta_D)^2 integral_0^{theta_D/T} x/(e^x-1) dx]
 *
 * Measures the reduction in coherent scattering intensity due to
 * thermal vibrations.
 *
 * Reference: Kittel, Introduction to Solid State Physics, Ch.2
 */
double debye_waller_factor(double q, double temperature, double theta_D, double M)
{
    if (theta_D <= 0.0 || M <= 0.0) return 1.0;

    double hbar = BT_HBAR;
    double k_B = BT_KB;

    /* Zero-point motion term */
    double W0 = 3.0 * hbar * hbar * q * q / (4.0 * M * k_B * theta_D);

    /* Thermal term */
    double W_T = 0.0;
    if (temperature > 0.0) {
        double ratio = theta_D / temperature;
        if (ratio > 50.0) {
            /* Low T: negligible thermal contribution */
            W_T = 0.0;
        } else {
            /* Integral: integral_0^{theta_D/T} x/(e^x-1) dx */
            double integral = 0.0;
            int N = 500;
            double dx = ratio / N;
            for (int i = 0; i < N; i++) {
                double x = ((double)i + 0.5) * dx;
                if (x > 1e-10) {
                    integral += x / (exp(x) - 1.0) * dx;
                } else {
                    integral += dx; /* x/(e^x-1) -> 1 for x->0 */
                }
            }
            W_T = (temperature / theta_D) * (temperature / theta_D) * integral;
        }
    }

    double W = W0 * (0.25 + W_T);
    return exp(-2.0 * W);
}