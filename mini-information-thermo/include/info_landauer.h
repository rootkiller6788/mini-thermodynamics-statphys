/**
 * @file info_landauer.h
 * @brief Landauer principle, Szilard engine, and the physics of information.
 *
 * L2 Core Concepts: Landauer principle, reversible computation
 * L4 Fundamental Laws: Landauer bound, generalized second law with info
 * L6 Canonical Systems: Szilard engine
 *
 * University mapping:
 *   MIT 8.044, Caltech Ph 135, Cambridge Part II, ETH 402-0844
 */

#ifndef INFO_LANDAUER_H
#define INFO_LANDAUER_H

#include "info_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* L2/L4: Landauer principle */
double landauer_energy_c(double temperature);
double landauer_entropy_c(void);
double landauer_erase_c(LandauerCell *cell);
double landauer_write_c(LandauerCell *cell, int new_value);
void landauer_copy_c(const LandauerCell *src, LandauerCell *dst);

/* L6: Szilard engine */
void szilard_init_c(SzilardEngine *engine, double temperature, double volume);
double szilard_insert_partition_c(SzilardEngine *engine);
double szilard_measure_c(SzilardEngine *engine, double fidelity);
double szilard_extract_work_c(SzilardEngine *engine);
double szilard_remove_partition_c(SzilardEngine *engine);
double szilard_run_cycle_c(SzilardEngine *engine, double fidelity);
double szilard_work_c(double temperature);

/* L2: Maxwell demon resolution */
bool info_second_law_c(double work_extracted, double delta_F,
                        double temperature, double mutual_info);
double bennett_erasure_cost_c(double temperature, size_t n_bits);
double total_entropy_balance_c(double delta_S_sys, double delta_S_bath,
                                double delta_S_memory);

#ifdef __cplusplus
}
#endif

#endif /* INFO_LANDAUER_H */