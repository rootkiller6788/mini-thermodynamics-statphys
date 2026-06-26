/**
 * rng_utils.c - Random Number Generator Utilities
 *
 * Provides xorshift64 PRNG for reproducible Monte Carlo simulations.
 *
 * The xorshift64 algorithm (Marsaglia, 2003) has:
 *   - Period: 2^64 - 1
 *   - State: 64 bits (nonzero)
 *   - Statistical quality: passes BigCrush (TestU01)
 *
 * L5 Computational Methods: Pseudorandom number generation
 *
 * Reference:
 *   Marsaglia, J. Stat. Soft. 8, 1 (2003)
 *   Vigna, "An experimental exploration of xorshift generators" (2016)
 */
#include "phase_transition.h"
#include <math.h>

/**
 * xorshift64_next - Generate next 64-bit random integer.
 *
 * The xorshift64 algorithm:
 *   state ^= state << a; state ^= state >> b; state ^= state << c;
 * with (a,b,c) = (13,7,17), a recommended parameter set.
 * State must never be zero.
 *
 * Complexity: O(1). 3 XOR + 3 shift operations.
 */
uint64_t xorshift64_next(uint64_t *state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

/**
 * xorshift64_uniform - Uniform double in [0, 1).
 *
 * Uses upper 53 bits for full double-precision coverage.
 * Complexity: O(1).
 */
double xorshift64_uniform(uint64_t *state) {
    return (double)(xorshift64_next(state) >> 11) * 0x1.0p-53;
}

/**
 * xorshift64_range - Uniform integer in [min, max].
 *
 * Uses rejection sampling to avoid modulo bias.
 * Complexity: O(1) expected.
 */
int xorshift64_range(uint64_t *state, int min, int max) {
    if (min >= max) return min;
    uint64_t range = (uint64_t)(max - min + 1);
    uint64_t limit = UINT64_MAX - UINT64_MAX % range;
    uint64_t r;
    do { r = xorshift64_next(state); } while (r >= limit);
    return min + (int)(r % range);
}

/**
 * xorshift64_gaussian - Standard normal via Box-Muller polar method.
 *
 * Complexity: O(1) expected. Reference: Marsaglia & Bray (1964).
 */
double xorshift64_gaussian(uint64_t *state) {
    double u1, u2, r;
    do {
        u1 = 2.0 * xorshift64_uniform(state) - 1.0;
        u2 = 2.0 * xorshift64_uniform(state) - 1.0;
        r = u1 * u1 + u2 * u2;
    } while (r >= 1.0 || r == 0.0);
    return u1 * sqrt(-2.0 * log(r) / r);
}

/**
 * xorshift64_exponential - Exponential random number.
 *
 * X = -ln(U) / lambda (inverse CDF method).
 * Complexity: O(1). Mean = 1/lambda.
 */
double xorshift64_exponential(uint64_t *state, double lambda) {
    double u = xorshift64_uniform(state);
    return -log(1.0 - u) / lambda;
}

/**
 * xorshift64_poisson - Poisson random number.
 *
 * Knuth algorithm for lambda < 30, Gaussian approx for larger.
 * Complexity: O(lambda) or O(1). Reference: Knuth TAOCP Vol.2.
 */
int xorshift64_poisson(uint64_t *state, double lambda) {
    if (lambda < 30.0) {
        double L = exp(-lambda);
        int k = 0;
        double p = 1.0;
        do { k++; p *= xorshift64_uniform(state); } while (p > L);
        return k - 1;
    } else {
        double g = xorshift64_gaussian(state);
        int k = (int)(lambda + sqrt(lambda) * g + 0.5);
        return (k < 0) ? 0 : k;
    }
}

/**
 * xorshift64_seed_from_time - Generate nonzero seed.
 *
 * Simple hash to produce a nonzero 64-bit seed.
 * Complexity: O(1).
 */
uint64_t xorshift64_seed_from_time(void) {
    uint64_t t = 123456789012345ULL;
    t ^= t << 21; t ^= t >> 35; t ^= t << 4;
    return (t == 0) ? 1ULL : t;
}