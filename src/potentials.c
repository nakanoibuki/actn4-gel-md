#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "potentials.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t xoshiro256ss_next(uint64_t s[4]) {
    const uint64_t result = rotl64(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45);
    return result;
}

/* Uniform in (0, 1]: strictly positive so log(u) is always finite */
static inline double rng_uniform_open0(uint64_t s[4]) {
    return (double)((xoshiro256ss_next(s) >> 11) + 1ULL) * (1.0 / 9007199254740992.0);
}

int rng_init(SimRng *rng, unsigned int seed, const int n_pol[NUM_TYPES]) {
    uint64_t sm = (uint64_t)seed ^ 0x243f6a8885a308d3ULL;
    for (int it = 0; it < NUM_TYPES; it++) {
        rng->n_pol[it] = n_pol[it];
        if (n_pol[it] > 0) {
            void *ptr = NULL;
            size_t bytes = (size_t)n_pol[it] * sizeof(PolymerRngState);
            if (posix_memalign(&ptr, 64, bytes) != 0 || !ptr) {
                fprintf(stderr, "Error: failed to allocate RNG state for type %d (%d polymers).\n",
                        it, n_pol[it]);
                rng_free(rng);
                return -1;
            }
            memset(ptr, 0, bytes);
            rng->streams[it] = (PolymerRngState *)ptr;
        } else {
            rng->streams[it] = NULL;
        }
        for (int ip = 0; ip < n_pol[it]; ip++) {
            rng->streams[it][ip].s[0] = splitmix64(&sm);
            rng->streams[it][ip].s[1] = splitmix64(&sm);
            rng->streams[it][ip].s[2] = splitmix64(&sm);
            rng->streams[it][ip].s[3] = splitmix64(&sm);
            rng->streams[it][ip].spare = 0.0;
            rng->streams[it][ip].has_spare = 0;
        }
        /* Preserve exact stream alignment with legacy pol_max=1000 layout for bit-exact regression */
        for (int ip = n_pol[it]; ip < LEGACY_RNG_POL_STRIDE; ip++) {
            (void)splitmix64(&sm);
            (void)splitmix64(&sm);
            (void)splitmix64(&sm);
            (void)splitmix64(&sm);
        }
    }
    return 0;
}

void rng_free(SimRng *rng) {
    if (!rng) return;
    for (int it = 0; it < NUM_TYPES; it++) {
        free(rng->streams[it]);
        rng->streams[it] = NULL;
        rng->n_pol[it] = 0;
    }
}

dblv3d rng_gauss3(SimRng *rng, int typ, int pol) {
    PolymerRngState *st = &rng->streams[typ][pol];
    dblv3d g;
    if (st->has_spare) {
        double u1 = rng_uniform_open0(st->s);
        double u2 = rng_uniform_open0(st->s);
        double rad = sqrt(-2.0 * log(u1));
        double theta = 2.0 * M_PI * u2;
        g.x = st->spare;
        g.y = rad * cos(theta);
        g.z = rad * sin(theta);
        st->has_spare = 0;
    } else {
        double u1 = rng_uniform_open0(st->s);
        double u2 = rng_uniform_open0(st->s);
        double r1 = sqrt(-2.0 * log(u1));
        double theta1 = 2.0 * M_PI * u2;
        double u3 = rng_uniform_open0(st->s);
        double u4 = rng_uniform_open0(st->s);
        double r2 = sqrt(-2.0 * log(u3));
        double theta2 = 2.0 * M_PI * u4;
        g.x = r1 * cos(theta1);
        g.y = r1 * sin(theta1);
        g.z = r2 * sin(theta2);
        st->spare = r2 * cos(theta2);
        st->has_spare = 1;
    }
    return g;
}
