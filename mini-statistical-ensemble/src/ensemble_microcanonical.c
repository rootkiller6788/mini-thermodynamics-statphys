/**
 * ensemble_microcanonical.c ? Microcanonical ensemble implementation
 *
 * Reference: Pathria Ch.1 ? The Statistical Basis of Thermodynamics
 *            MIT 8.044 ? Microcanonical distribution and entropy
 *
 * The microcanonical ensemble is the foundation of statistical mechanics.
 * All systems evolve under Hamiltonian dynamics, and the fundamental
 * postulate asserts equal a priori probability for all accessible microstates.
 *
 * Key derivations:
 *   S = k_B ln ?               (Boltzmann 1877)
 *   1/T = ?S/?E |_{V,N}        (thermodynamic definition of temperature)
 *   P = T ?S/?V |_{E,N}        (thermodynamic definition of pressure)
 *
 * Phase space volume ?(E) and density of states ?(E) = d?/dE are the
 * central mathematical objects connecting classical mechanics to
 * statistical thermodynamics.
 */

#include "ensemble_microcanonical.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* --------------------------------------------------------------------------
 * Boltzmann Entropy: S = k_B ln ?
 *
 * This is the fundamental equation of statistical mechanics. The logarithm
 * ensures extensivity: for independent subsystems A and B with ?_A and ?_B
 * microstates, the combined system has ?_{A+B} = ?_A ? ?_B, giving
 * S_{A+B} = k_B ln(?_A ?_B) = S_A + S_B (additive entropy).
 *
 * The function handles ? < 1 by returning 0 (zero or negative entropy
 * is unphysical for macroscopic systems where ? ? 1).
 * -------------------------------------------------------------------------- */
double microcanonical_entropy(double Omega)
{
    if (Omega < 1.0) return 0.0;
    return K_B * log(Omega);
}

/* --------------------------------------------------------------------------
 * Microcanonical Temperature: 1/T = (?S/?E)_{V,N}
 *
 * For systems where S is known at discrete energies, we estimate the
 * derivative using central difference on interior points and forward/
 * backward difference at boundaries.
 *
 * The thermodynamic temperature defined this way ensures:
 * - Positivity: T > 0 for systems with bounded phase space
 * - Consistency: equals kinetic definition (equipartition) for ideal gas
 *
 * Returns 1/T in units of 1/K. The caller inverts to get T.
 * -------------------------------------------------------------------------- */
double microcanonical_temperature(const double *energies,
                                   const double *entropies,
                                   size_t n)
{
    if (n < 2 || !energies || !entropies) return 0.0;

    /* Use central difference for most points, forward diff at start */
    double total_dS = 0.0, total_dE = 0.0;
    size_t points = 0;

    for (size_t i = 0; i < n - 1; i++) {
        double de = energies[i + 1] - energies[i];
        double ds = entropies[i + 1] - entropies[i];
        if (de > 0) {
            total_dS += ds;
            total_dE += de;
            points++;
        }
    }

    if (points == 0 || total_dE == 0.0) return 0.0;

    /* Average derivative: ?dS/dE? */
    double avg_dSdE = total_dS / total_dE;
    /* 1/T = avg(dS/dE) */
    return avg_dSdE;
}

/* --------------------------------------------------------------------------
 * Microcanonical Pressure: P = T (?S/?V)_{E,N}
 *
 * Derived from the thermodynamic identity dE = T dS - P dV + ? dN.
 * At fixed E, N: P = T (?S/?V).
 * For an ideal gas, this recovers P = N k_B T / V.
 * -------------------------------------------------------------------------- */
double microcanonical_pressure(double T,
                                const double *volumes,
                                const double *entropies,
                                size_t n)
{
    if (n < 2 || !volumes || !entropies || T <= 0.0) return 0.0;

    double total_dS = 0.0, total_dV = 0.0;
    size_t points = 0;

    for (size_t i = 0; i < n - 1; i++) {
        double dv = volumes[i + 1] - volumes[i];
        double ds = entropies[i + 1] - entropies[i];
        if (dv > 0) {
            total_dS += ds;
            total_dV += dv;
            points++;
        }
    }

    if (points == 0 || total_dV == 0.0) return 0.0;
    return T * (total_dS / total_dV);
}

/* --------------------------------------------------------------------------
 * Phase Space Volume ?(E) for N free particles in volume V
 *
 * Classical phase space integral:
 *   ?(E) = (1 / (N! h^{3N})) ?_{H < E} d^{3N}q d^{3N}p
 *
 * For free particles H = ?_i p_i^2 / (2m), the momentum integral gives
 * the volume of a 3N-dimensional hypersphere of radius R = ?(2mE):
 *   V_{3N}(R) = ?^{3N/2} R^{3N} / ?(3N/2 + 1)
 *
 * Combined with position integral ? d^{3N}q = V^N:
 *   ?(E) = (V^N / (N! h^{3N})) ? ?^{3N/2} (2mE)^{3N/2} / ?(3N/2 + 1)
 *
 * We use Stirling approximation for ?(3N/2 + 1) and ln(N!) since
 * N is typically large (Avogadro's number ~ 10^23).
 * Returns ln(?) for numerical stability.
 * -------------------------------------------------------------------------- */
double phase_space_volume_free_particles(double E, double V,
                                          double N, double m)
{
    if (E <= 0 || V <= 0 || N < 1 || m <= 0) return 0.0;

    double dim = 3.0 * N;

    /* Stirling: ln ?(z+1) ? z ln z - z + (1/2)ln(2?z) for large z */
    double half_dim = dim / 2.0;
    double ln_gamma = half_dim * log(half_dim) - half_dim
                       + 0.5 * log(2.0 * M_PI * half_dim);

    /* ln(N!) ? N ln N - N + (1/2)ln(2?N) */
    double ln_Nfact = N * log(N) - N + 0.5 * log(2.0 * M_PI * N);

    /* ln ?(E) = N ln V - ln(N!) - 3N ln(h)
                 + (3N/2) ln(?) + (3N/2) ln(2mE) - ln ?(3N/2 + 1) */
    double ln_Gamma = N * log(V)
                      - ln_Nfact
                      - dim * log(H_PLANCK)
                      + half_dim * log(M_PI)
                      + half_dim * log(2.0 * m * E)
                      - ln_gamma;

    /* Return log of the dimensionless count */
    return ln_Gamma;
}

/* --------------------------------------------------------------------------
 * Density of States ?(E) = d?/dE for free particles
 *
 * ?(E) = ?_{3N/2} ? (V^N/(N! h^{3N})) ? ?^{3N/2} ? (2m)^{3N/2} ? E^{3N/2 - 1}
 *
 * Returns ln(?) for numerical stability. The exponent 3N/2 - 1 is typically
 * enormous (~10^23), making ?(E) one of the most rapidly varying functions
 * in physics.
 * -------------------------------------------------------------------------- */
double density_of_states_free_particles(double E, double V,
                                         double N, double m)
{
    if (E <= 0 || V <= 0 || N < 1 || m <= 0) return 0.0;

    double dim = 3.0 * N;
    double half_dim = dim / 2.0;

    /* ln ?(3N/2): the gamma function in denominator */
    double ln_gamma_halfdim = half_dim * log(half_dim) - half_dim
                               + 0.5 * log(2.0 * M_PI * half_dim);

    /* ln(N!) */
    double ln_Nfact = N * log(N) - N + 0.5 * log(2.0 * M_PI * N);

    /* ln ?(E) = N ln V - ln(N!) - 3N ln h
                 + (3N/2) ln(?) + (3N/2) ln(2m)
                 + (3N/2 - 1) ln E - ln ?(3N/2) */
    double ln_omega = N * log(V)
                      - ln_Nfact
                      - dim * log(H_PLANCK)
                      + half_dim * log(M_PI)
                      + half_dim * log(2.0 * m)
                      + (half_dim - 1.0) * log(E)
                      - ln_gamma_halfdim;

    return ln_omega;
}

/* --------------------------------------------------------------------------
 * Microcanonical spin states
 *
 * For N independent spin-1/2 particles with N_up up-spins:
 *   N_down = N - N_up
 *   ?(N, N_up) = N! / (N_up! (N - N_up)!)
 *
 * This binomial coefficient counts microstates with fixed magnetization.
 * At N_up = N/2 (zero magnetization), ? is maximal ? corresponding to
 * maximum entropy (equilibrium).
 * -------------------------------------------------------------------------- */
double microcanonical_spin_states(int N, int N_up)
{
    if (N <= 0 || N_up < 0 || N_up > N) return 1.0;

    int N_down = N - N_up;

    /* For small N (<= 20), use exact integer arithmetic to avoid
       the ~1% error from Stirling approximation at N=10. */
    if (N <= 20) {
        unsigned long long fact_N = 1;
        for (int i = 2; i <= N; i++) fact_N *= i;

        unsigned long long fact_up = 1;
        for (int i = 2; i <= N_up; i++) fact_up *= i;

        unsigned long long fact_down = 1;
        for (int i = 2; i <= N_down; i++) fact_down *= i;

        return (double)(fact_N) / (double)(fact_up * fact_down);
    }

    /* For large N: Stirling approximation ln(n!) ~ n ln n - n + 0.5 ln(2*pi*n) */
    double ln_N = (N > 0) ? N * log((double)N) - N + 0.5 * log(2.0 * M_PI * N) : 0.0;
    double ln_Nup = (N_up > 0) ? N_up * log((double)N_up) - N_up
                                 + 0.5 * log(2.0 * M_PI * N_up) : 0.0;
    double ln_Ndown = (N_down > 0) ? N_down * log((double)N_down) - N_down
                                     + 0.5 * log(2.0 * M_PI * N_down) : 0.0;

    double ln_Omega = ln_N - ln_Nup - ln_Ndown;
    return exp(ln_Omega);
}

/* --------------------------------------------------------------------------
 * Sackur-Tetrode entropy
 *
 * The Sackur-Tetrode equation gives the entropy of a monatomic ideal gas:
 *   S = N k_B [ ln(V/(N ?^3)) + 5/2 ]
 *
 * where ? = h/?(2? m k_B T) is the thermal de Broglie wavelength.
 *
 * Derived from the microcanonical ensemble by computing ?(E,V,N) for
 * free particles and applying S = k_B ln ?, then expressing E in terms
 * of T via equipartition (E = 3N k_B T/2).
 *
 * This was one of the early triumphs of statistical mechanics (1912),
 * resolving Gibbs' paradox through the 1/N! factor (quantum indistinguishability).
 * -------------------------------------------------------------------------- */
double sackur_tetrode_entropy(double N, double V, double m, double T)
{
    if (N <= 0 || V <= 0 || m <= 0 || T <= 0) return 0.0;

    /* Thermal de Broglie wavelength */
    double lambda = H_PLANCK / sqrt(2.0 * M_PI * m * K_B * T);

    /* S = N k_B [ ln(V/(N ?^3)) + 5/2 ] */
    double arg = V / (N * lambda * lambda * lambda);
    if (arg <= 0) return 0.0;

    return N * K_B * (log(arg) + 2.5);
}
