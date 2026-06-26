/**
 * @example turing_pattern.c
 * @brief Turing Pattern Formation via Reaction-Diffusion (Brusselator)
 *
 * Alan Turing's 1952 paper "The Chemical Basis of Morphogenesis" showed
 * that coupled reaction and diffusion can spontaneously produce spatial
 * patterns from an initially homogeneous state. This is a paradigm of
 * non-equilibrium self-organization.
 *
 * This example:
 * 1. Computes the Turing instability conditions for the Brusselator
 * 2. Simulates the full 1D reaction-diffusion PDE
 * 3. Measures the characteristic pattern wavelength
 * 4. Compares with the linear stability prediction
 *
 * Canonical problem (L6): Reaction-diffusion systems, Turing instability
 * Application (L7): Biological morphogenesis, chemical pattern formation
 * Advanced (L8): Non-equilibrium self-organization, dissipative structures
 *
 * References:
 *   - Turing, Phil. Trans. R. Soc. B 237, 37-72 (1952)
 *   - Prigogine & Lefever, J. Chem. Phys. 48, 1695 (1968)
 *   - Murray, "Mathematical Biology" Vol. II, Ch. 2 (Springer, 2003)
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "nonequilibrium.h"
#include "reaction_diffusion.h"

int main(void)
{
    printf("=== Turing Pattern Formation (Brusselator) ===\n\n");

    /* Parameters for Turing instability */
    double a  = 2.0;     /* reservoir concentration of A */
    double b  = 5.5;     /* reservoir concentration of B (must satisfy Turing) */
    double Du = 1.0;     /* activator (X) diffusion coefficient */
    double Dv = 20.0;    /* inhibitor (Y) diffusion coefficient */

    /* Steady state */
    double u0, v0;
    brusselator_steady_state(a, b, &u0, &v0);
    printf("--- Homogeneous Steady State ---\n");
    printf("u0 = a = %.3f\n", u0);
    printf("v0 = b/a = %.3f\n", v0);

    /* Jacobian at steady state */
    double J[4];
    brusselator_jacobian(u0, v0, a, b, J);
    printf("\n--- Jacobian at Steady State ---\n");
    printf("J = [[%.4f, %.4f],\n     [%.4f, %.4f]]\n",
           J[0], J[1], J[2], J[3]);
    printf("Trace(J) = %.4f\n", J[0] + J[3]);
    printf("Det(J)  = %.4f\n", J[0]*J[3] - J[1]*J[2]);

    /* Turing condition check */
    int turing = brusselator_turing_condition(a, b, Du, Dv);
    printf("\n--- Turing Instability Conditions ---\n");
    printf("Condition 1 (Tr < 0): %s\n", (J[0] + J[3] < 0) ? "✓" : "✗");
    printf("Condition 2 (Det > 0): %s\n", (J[0]*J[3] - J[1]*J[2] > 0) ? "✓" : "✗");
    printf("Condition 3 (f_u > 0): %s\n", (J[0] > 0) ? "✓" : "✗");
    printf("Condition 4 (g_v < 0): %s\n", (J[3] < 0) ? "✓" : "✗");
    printf("Condition 5 (Dv/Du large): %s\n", turing ? "✓" : "✗");
    printf("Turing instability possible: %s\n", turing ? "YES ✓" : "NO ✗");

    /* Dispersion relation */
    printf("\n--- Dispersion Relation λ(q) ---\n");
    printf("  Wavenumber q    λ(q)        Stable?\n");
    printf("  -------------   -------     -------\n");
    double q_max = 0.0, lam_max = -1e10;
    for (int i = 0; i < 50; i++) {
        double q = 0.1 + i * 0.15;
        double lam;
        brusselator_dispersion(a, b, Du, Dv, q, &lam);
        printf("  %13.3f   %10.6f   %s\n", q, lam, lam > 0 ? "UNSTABLE" : "stable");
        if (lam > lam_max) {
            lam_max = lam;
            q_max = q;
        }
    }

    if (lam_max > 0) {
        double wavelength = 2.0 * NEQ_PI / q_max;
        printf("\nMost unstable mode: q* = %.3f, λ* = %.6f\n", q_max, lam_max);
        printf("Predicted pattern wavelength: λ = 2π/q* = %.3f\n", wavelength);

        /* Theoretical wavelength from linear analysis */
        double pred_wavelength = turing_wavelength(J[0], J[1], J[2], J[3], Du, Dv);
        printf("Linear theory wavelength:     λ = %.3f\n", pred_wavelength);
    }

    /* Full 1D simulation */
    printf("\n--- Full 1D Reaction-Diffusion Simulation ---\n");
    int nx = 200;
    double L = 20.0;  /* domain length */
    double dx = L / (double)(nx - 1);

    double *u = (double *)malloc((size_t)nx * sizeof(double));
    double *v = (double *)malloc((size_t)nx * sizeof(double));

    if (u == NULL || v == NULL) {
        printf("ERROR: memory allocation failed\n");
        free(u); free(v);
        return 1;
    }

    /* Initialize with small random perturbation around steady state */
    srand(12345);
    for (int i = 0; i < nx; i++) {
        double noise = (double)rand() / RAND_MAX * 0.02 - 0.01;
        u[i] = u0 * (1.0 + noise);
        v[i] = v0 * (1.0 - noise);  /* anti-correlated perturbation */
    }

    double dt = 0.001;
    int n_steps = 5000;

    printf("Grid: %d points, L = %.1f, dx = %.4f\n", nx, L, dx);
    printf("Time step: dt = %.4f, n_steps = %d\n", dt, n_steps);
    printf("Simulating...\n");

    brusselator_1d(u, v, a, b, Du, Dv, nx, dx, dt, n_steps);

    /* Find pattern wavelength from simulated profile */
    /* Count peaks (zero-crossings of u - u_mean) */
    double u_mean = 0.0;
    for (int i = 0; i < nx; i++) u_mean += u[i];
    u_mean /= (double)nx;

    int n_crossings = 0;
    for (int i = 1; i < nx; i++) {
        if ((u[i-1] - u_mean) * (u[i] - u_mean) < 0.0) {
            n_crossings++;
        }
    }
    int n_peaks = n_crossings / 2;
    double meas_wavelength = (n_peaks > 0) ? L / (double)n_peaks : 0.0;

    printf("\n--- Simulated Pattern ---\n");
    printf("Mean u: %.4f (steady state = %.4f)\n", u_mean, u0);
    printf("Number of peaks: %d\n", n_peaks);
    printf("Measured wavelength: %.3f\n", meas_wavelength);

    /* Print profile */
    printf("\nProfile (every 10th point):\n");
    printf("  x       u(x)      v(x)\n");
    printf("  ----    -----     -----\n");
    for (int i = 0; i < nx; i += 10) {
        double x = i * dx;
        printf("  %5.2f   %7.4f   %7.4f\n", x, u[i], v[i]);
    }

    free(u);
    free(v);

    printf("\n=== Turing Pattern example complete ===\n");
    return 0;
}
