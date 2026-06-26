/**
 * example_landau.c - Landau Theory Demo
 *
 * Demonstrates Landau theory of phase transitions:
 *   - Free energy as function of order parameter
 *   - Order parameter vs temperature (beta = 1/2)
 *   - Susceptibility divergence (gamma = 1)
 *   - Specific heat discontinuity
 *   - First-order vs second-order transitions
 *
 * L2 Core Concept: Landau theory of phase transitions
 * L4 Fundamental Law: Free energy minimization
 *
 * Reference: Landau (1937), Landau & Lifshitz SP I, Ch.XIV
 */
#include "phase_transition.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    LandauFreeEnergy p;

    printf("========================================\n");
    printf("  Landau Theory of Phase Transitions\n");
    printf("========================================\n\n");

    /* ---- Second-Order Transition ---- */
    printf("--- Second-Order Transition (b > 0) ---\n");
    p.a = 1.0; p.b = 2.0; p.c = 0.0; p.Tc = 100.0; p.h = 0.0;

    printf("\nFree energy F(phi) at various T:\n");
    printf("  phi        F(T=80)    F(T=90)    F(T=100)   F(T=110)\n");
    printf("  ------     --------   --------   --------   --------\n");
    for (int i = -20; i <= 20; i++) {
        double phi = 0.1 * i;
        printf("  %+6.2f    %+8.4f  %+8.4f  %+8.4f  %+8.4f\n",
               phi,
               landau_free_energy(phi, 80.0, &p),
               landau_free_energy(phi, 90.0, &p),
               landau_free_energy(phi, 100.0, &p),
               landau_free_energy(phi, 110.0, &p));
    }

    printf("\nOrder parameter vs T:\n");
    printf("  T      phi_eq      chi\n");
    printf("  -----  ---------   ---------\n");
    for (int i = 0; i <= 20; i++) {
        double T = 80.0 + i * 2.0;
        double phi = landau_order_parameter(T, &p);
        double chi = landau_susceptibility(T, &p);
        printf("  %5.1f  %+9.6f  %+9.6f\n", T, phi, chi);
    }

    printf("\nSpecific heat jump Delta C_V = %.4f\n",
           landau_specific_heat_jump(&p));

    /* ---- First-Order Transition ---- */
    printf("\n--- First-Order Transition (b < 0, c > 0) ---\n");
    LandauFreeEnergy p1;
    p1.a = 1.0; p1.b = -1.0; p1.c = 1.0; p1.Tc = 100.0; p1.h = 0.0;

    printf("Is first-order: %s\n",
           landau_is_first_order(&p1) ? "YES" : "NO");

    printf("\nFree energy F(phi) for first-order:\n");
    printf("  phi        F(T=80)    F(T=100)   F(T=120)\n");
    printf("  ------     --------   --------   --------\n");
    for (int i = -20; i <= 20; i++) {
        double phi = 0.1 * i;
        printf("  %+6.2f    %+8.4f  %+8.4f  %+8.4f\n",
               phi,
               landau_free_energy(phi, 80.0, &p1),
               landau_free_energy(phi, 100.0, &p1),
               landau_free_energy(phi, 120.0, &p1));
    }

    /* ---- Free Energy Barrier ---- */
    printf("\nFree energy barrier vs T (2nd order):\n");
    printf("  T      Barrier\n");
    printf("  -----  --------\n");
    for (int i = 0; i < 10; i++) {
        double T = 80.0 + i * 2.0;
        printf("  %5.1f  %8.4f\n", T,
               landau_free_energy_barrier(T, &p));
    }

    printf("\nKey results:\n");
    printf("1. Order parameter: phi ~ (Tc-T)^{1/2} => beta = 1/2\n");
    printf("2. Susceptibility: chi ~ |T-Tc|^{-1} => gamma = 1\n");
    printf("3. Specific heat: finite jump at Tc => alpha = 0\n");
    printf("4. All exponents are mean-field values.\n");

    return 0;
}