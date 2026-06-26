/**
 * @file info_landauer.c
 * @brief Landauer principle, Szilard engine, physics of information.
 */
#include "info_landauer.h"
#include <math.h>
#include <stdlib.h>

double landauer_energy_c(double temperature)
{
    if (temperature < 0.0) return -1.0;
    if (temperature == 0.0) return 0.0;
    return INFO_K_B * temperature * INFO_LN2;
}

double landauer_entropy_c(void)
{
    return INFO_K_B * INFO_LN2;
}

double landauer_erase_c(LandauerCell *cell)
{
    if (!cell) return -1.0;
    double energy = 0.0;
    if (cell->state == 0 || cell->state == 1) {
        energy = landauer_energy_c(cell->temperature);
        cell->erasure_energy = energy;
        cell->total_heat += energy;
        cell->n_cycles++;
        cell->state = 0;
    } else if (cell->state == -1) {
        energy = 0.0;
        cell->state = 0;
    }
    return energy;
}

double landauer_write_c(LandauerCell *cell, int new_value)
{
    if (!cell) return -1.0;
    if (new_value != 0 && new_value != 1) return -1.0;
    double energy = 0.0;
    if (cell->state == -1) {
        energy = landauer_erase_c(cell);
    }
    if (cell->state != new_value) {
        cell->state = new_value;
    }
    return energy;
}

void landauer_copy_c(const LandauerCell *src, LandauerCell *dst)
{
    if (!src || !dst) return;
    if (dst->state != 0) {
        LandauerCell *mut_dst = (LandauerCell*)dst;
        landauer_erase_c(mut_dst);
    }
    if (src->state == 1) {
        LandauerCell *mut_dst = (LandauerCell*)dst;
        mut_dst->state = 1;
    }
}

void szilard_init_c(SzilardEngine *engine, double temperature, double volume)
{
    if (!engine) return;
    engine->temperature = temperature;
    engine->volume = volume;
    engine->molecule_side = -1;
    engine->work_extracted = 0.0;
    engine->heat_absorbed = 0.0;
    engine->n_cycles = 0;
    engine->partition_inserted = false;
    engine->measured = false;
}

double szilard_insert_partition_c(SzilardEngine *engine)
{
    if (!engine) return -1.0;
    if (engine->partition_inserted) return 0.0;
    engine->partition_inserted = true;
    return 0.0;
}

double szilard_measure_c(SzilardEngine *engine, double fidelity)
{
    if (!engine || !engine->partition_inserted) return -1.0;
    if (fidelity < 0.0 || fidelity > 1.0) return -1.0;
    engine->molecule_side = 0;
    engine->measured = true;
    double energy_cost = INFO_K_B * engine->temperature * (1.0 - fidelity) * INFO_LN2;
    return energy_cost;
}

double szilard_extract_work_c(SzilardEngine *engine)
{
    if (!engine || !engine->measured) return -1.0;
    if (engine->molecule_side < 0) return -1.0;
    double work = INFO_K_B * engine->temperature * INFO_LN2;
    engine->work_extracted += work;
    engine->heat_absorbed += work;
    return work;
}

double szilard_remove_partition_c(SzilardEngine *engine)
{
    if (!engine) return -1.0;
    if (!engine->partition_inserted) return 0.0;
    engine->partition_inserted = false;
    engine->measured = false;
    engine->molecule_side = -1;
    return 0.0;
}

double szilard_run_cycle_c(SzilardEngine *engine, double fidelity)
{
    if (!engine) return -1.0;
    double W_insert = szilard_insert_partition_c(engine);
    double W_meas = szilard_measure_c(engine, fidelity);
    double W_extract = szilard_extract_work_c(engine);
    double W_remove = szilard_remove_partition_c(engine);
    engine->n_cycles++;
    double net_work = W_extract - W_insert - W_meas - W_remove;
    return net_work;
}

double szilard_work_c(double temperature)
{
    if (temperature < 0.0) return -1.0;
    return INFO_K_B * temperature * INFO_LN2;
}

bool info_second_law_c(double work_extracted, double delta_F,
                        double temperature, double mutual_info)
{
    double max_work = -delta_F + INFO_K_B * temperature * mutual_info;
    return work_extracted <= max_work + 1e-12;
}

double bennett_erasure_cost_c(double temperature, size_t n_bits)
{
    if (temperature < 0.0) return -1.0;
    return (double)n_bits * INFO_K_B * temperature * INFO_LN2;
}

double total_entropy_balance_c(double delta_S_sys, double delta_S_bath,
                                double delta_S_memory)
{
    return delta_S_sys + delta_S_bath + delta_S_memory;
}