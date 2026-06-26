/**
 * ensemble_types.c ? Memory management and utility functions for ensemble types
 *
 * Reference: Pathria Ch.1 ? Basic ensemble concept implementations
 *
 * Knowledge: L1 ? Core type lifecycle management
 *             L3 ? Phase space operations
 */

#include "ensemble_types.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Safe calloc that checks for overflow and allocation failure.
   Uses multiplicative overflow check before calling calloc. */
void *ensemble_calloc(size_t nmemb, size_t size)
{
    /* Check for multiplication overflow */
    if (nmemb > 0 && size > 0 && nmemb > (size_t)(-1) / size) {
        fprintf(stderr, "ensemble_calloc: size overflow (%zu * %zu)\n",
                nmemb, size);
        exit(EXIT_FAILURE);
    }
    void *ptr = calloc(nmemb, size);
    if (!ptr) {
        fprintf(stderr, "ensemble_calloc: allocation failed (%zu bytes)\n",
                nmemb * size);
        exit(EXIT_FAILURE);
    }
    return ptr;
}

/* Free a PhaseSpacePoint and its internal arrays.
   Safe to call on NULL or already-freed struct. */
void phasespace_free(PhaseSpacePoint *ps)
{
    if (!ps) return;
    if (ps->q) { free(ps->q); ps->q = NULL; }
    if (ps->p) { free(ps->p); ps->p = NULL; }
    ps->dof = 0;
}

/* Deep copy an EnergySpectrum. The caller is responsible for
   calling energy_spectrum_free() on the returned copy.
   Complexity: O(n) where n = src->count. */
EnergySpectrum energy_spectrum_copy(const EnergySpectrum *src)
{
    EnergySpectrum copy;
    copy.count = src->count;
    if (src->count == 0) {
        copy.levels = NULL;
        return copy;
    }
    size_t bytes = src->count * sizeof(EnergyLevel);
    copy.levels = (EnergyLevel *)ensemble_calloc(src->count, sizeof(EnergyLevel));
    if (!copy.levels) {
        fprintf(stderr, "energy_spectrum_copy: allocation failed\n");
        copy.count = 0;
        return copy;
    }
    memcpy(copy.levels, src->levels, bytes);
    return copy;
}

/* Free an EnergySpectrum. Safe to call repeatedly or on NULL. */
void energy_spectrum_free(EnergySpectrum *spec)
{
    if (!spec) return;
    if (spec->levels) {
        free(spec->levels);
        spec->levels = NULL;
    }
    spec->count = 0;
}
