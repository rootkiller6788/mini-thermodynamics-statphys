/**
 * @file bench_transport.c
 * @brief Performance benchmark for transport solvers
 *
 * Measures throughput of Crank-Nicolson heat equation solver
 * for varying grid sizes. Reports million grid-points per second.
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "nonequilibrium.h"

int main(void)
{
    printf("=== Transport Solver Benchmark ===\n\n");
    printf("%8s %10s %12s %12s\n", "nx", "n_steps", "time(s)", "Mpts/s");
    printf("-------- ---------- ------------ ------------\n");

    int nx_sizes[] = {100, 500, 1000, 5000};
    int n_configs = sizeof(nx_sizes) / sizeof(nx_sizes[0]);

    for (int cfg = 0; cfg < n_configs; cfg++) {
        int nx = nx_sizes[cfg];
        int n_steps = 1000;

        double *u = (double *)malloc((size_t)nx * sizeof(double));
        if (u == NULL) {
            printf("  ERROR: allocation failed for nx=%d\n", nx);
            continue;
        }

        /* Initialize: linear profile */
        for (int i = 0; i < nx; i++) {
            u[i] = 100.0 * (1.0 - (double)i / (nx - 1));
        }

        double dx = 1.0 / (nx - 1);
        double D = 1.0;
        double t_final = 0.1;

        clock_t start = clock();
        diffusion_crank_nicolson(u, nx, dx, 1.0, D, t_final, n_steps, 100.0, 0.0);
        clock_t end = clock();

        double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
        double mpts_per_sec = (double)(nx * n_steps) / (elapsed * 1e6);

        printf("%8d %10d %12.4f %12.2f\n", nx, n_steps, elapsed, mpts_per_sec);

        free(u);
    }

    printf("\n=== Benchmark complete ===\n");
    return 0;
}
