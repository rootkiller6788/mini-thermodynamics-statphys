/**
 * example_nyquist_noise.c -- Johnson-Nyquist thermal noise in circuits
 *
 * Demonstrates: L4 (Nyquist theorem), L7 (noise thermometry)
 *
 * Computes Johnson noise for various resistors and demonstrates
 * Johnson noise thermometry as a primary thermometry method.
 */

#include <stdio.h>
#include <math.h>
#include "brownian_types.h"
#include "brownian_fluctuation.h"

int main(void) {
    printf("=== Example: Johnson-Nyquist Thermal Noise ===\n\n");

    /* Room temperature noise levels for common resistor values */
    double T_room = 293.15;
    double bandwidths[] = {1.0, 100.0, 1e4, 1e6};
    double resistances[] = {100.0, 1e3, 1e4, 1e5, 1e6};
    int n_bw = 4, n_r = 5;

    printf("Johnson Noise at T = %.1f K:\n", T_room);
    printf("%-10s %-10s %-15s %-15s\n", "R [Ohm]", "BW [Hz]", "Vrms [V]", "Irms [A]");
    printf("------------------------------------------------------\n");

    for (int i = 0; i < n_r; i++) {
        for (int j = 0; j < n_bw; j++) {
            double R = resistances[i];
            double df = bandwidths[j];
            double Vrms = sqrt(nyquist_voltage_noise(R, T_room, df));
            double Irms = sqrt(nyquist_current_noise(R, T_room, df));
            printf("%-10.0f %-10.0f %-15.3e %-15.3e\n", R, df, Vrms, Irms);
        }
    }

    /* Johnson noise thermometry */
    printf("\n=== Johnson Noise Thermometry ===\n");
    double T_actual = 77.35; /* Liquid nitrogen */
    double R_sensor = 1000.0;
    double df_meas = 100000.0;

    /* Simulate a measurement: Vrms = sqrt(4*kB*T*R*df) */
    double Vrms_measured = sqrt(nyquist_voltage_noise(R_sensor, T_actual, df_meas));

    NoiseThermometer nt;
    noise_thermometer_analyze(&nt, Vrms_measured, R_sensor, df_meas);

    printf("Sensor: R = %.0f Ohm, BW = %.0f Hz\n", R_sensor, df_meas);
    printf("Measured Vrms:      %.3e V\n", Vrms_measured);
    printf("Estimated T:        %.2f K\n", nt.estimated_T);
    printf("Actual T:           %.2f K\n", T_actual);
    printf("Measurement error:  %.2f %%\n",
           fabs(nt.estimated_T - T_actual) / T_actual * 100);

    /* Quantum correction at high frequency / low temperature */
    printf("\n=== Quantum Correction to Nyquist Formula ===\n");
    double T_cryo = 4.2; /* Liquid helium */
    double frequencies[] = {1e6, 1e9, 1e11, 1e13};
    int n_f = 4;

    printf("R = 50 Ohm, T = %.1f K:\n", T_cryo);
    printf("%-12s %-20s %-20s\n", "Freq [Hz]", "Classical S_V", "Quantum S_V");
    for (int i = 0; i < n_f; i++) {
        double f = frequencies[i];
        double S_classical = nyquist_voltage_spectral_density(R_sensor, T_cryo);
        double S_quantum = nyquist_quantum_correction(2.0 * BROWNIAN_PI * f,
                                                        R_sensor, T_cryo);
        printf("%-12.0e %-20.3e %-20.3e\n", f, S_classical, S_quantum);
    }

    printf("\nDone.\n");
    return 0;
}