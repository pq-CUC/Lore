#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "../params.h"
#include "../poly.h"
#include "../polyvec.h"
#include "../reduce.h"
#include "../symmetric.h"
#include "../lore_hash.h"
#include "../f_rounding.h"

/* Scalar reference shuffle used to verify the word-packed shuffle. */
static void ref_reverse_shuffle(int16_t dense[V6_SECRET_N], const unsigned char *bytes)
{
    static const unsigned end[] = {
        0, LORE_K_SECRET_M2, LORE_K_SECRET_M2 + LORE_K_SECRET_M1,
        LORE_K_SECRET_M2 + LORE_K_SECRET_M1 + LORE_K_SECRET_P1,
        LORE_K_SECRET_WEIGHT
    };
    static const int16_t values[] = { -2, -1, 1, 2 };
    memset(dense, 0, V6_SECRET_N * sizeof(*dense));
    for (unsigned type = 0; type < 4; ++type) {
        for (unsigned i = end[type]; i < end[type + 1]; ++i) {
            dense[i] = values[type];
        }
    }
    unsigned rejected = 0;
    uint16_t draws[LORE_K_SECRET_WEIGHT];
    for (unsigned i = 0; i < LORE_K_SECRET_WEIGHT; ++i) {
        unsigned bound = V6_SECRET_N - i;
        draws[i] = (uint16_t)i;
        while (rejected < SAMPLE_WINDOW) {
            const unsigned char *p = bytes + (i + rejected) * sizeof(sample_word);
            sample_word lo = 0;
            unsigned carry = 0;
            for (unsigned j = 0; j < sizeof lo; ++j) {
                unsigned t = p[j]*bound + carry;
                lo |= (sample_word)(t & 255u) << (8*j);
                carry = t >> 8;
            }
            if (lo >= (0 - (sample_word)bound) % bound) {
                draws[i] += (uint16_t)carry;
                break;
            }
            ++rejected;
        }
    }
    for (unsigned i = LORE_K_SECRET_WEIGHT; i-- != 0;) {
        uint16_t draw = draws[i];
        int16_t tmp = dense[i];
        dense[i] = dense[draw];
        dense[draw] = tmp;
    }
}

int main(void)
{
    uint8_t seed[LORE_SYMBYTES];
    unsigned char raw[V6_SAMPLE_BYTES];
    int16_t ref_dense[V6_SECRET_N];
    poly_crt_vec sample;
    const unsigned expected[5] = {
        LORE_K_SECRET_M2,
        LORE_K_SECRET_M1,
        V6_SECRET_N - LORE_K_SECRET_WEIGHT,
        LORE_K_SECRET_P1,
        LORE_K_SECRET_P2
    };

    /* Exercise every rejection offset and the sticky exhaustion case. */
    for (unsigned zeros = 0; zeros <= SAMPLE_WINDOW + 2; ++zeros) {
        memset(raw, 255, sizeof raw);
        memset(raw, 0, zeros*sizeof(sample_word));
        ref_reverse_shuffle(ref_dense, raw);
        v6_sample_from_bytes(&sample, raw);
        for (unsigned i = 0; i < V6_SECRET_N; ++i)
            if (sample.vec[i/LORE_N].t_poly.coeffs[i%LORE_N] != ref_dense[i])
                return 1;
    }

    for (unsigned trial = 0; trial < 32; ++trial) {
        for (unsigned i = 0; i < sizeof seed; ++i) {
            seed[i] = (uint8_t)(trial * 19u + i * 7u + 3u);
        }

        /* Cross-check v6_sample_r against scalar Fisher-Yates reference. */
        v6_random_bytes(raw, sizeof raw, seed, V6_DOMAIN_R, 0);
        ref_reverse_shuffle(ref_dense, raw);
        v6_sample_r(&sample, seed);

        unsigned counts[5] = { 0 };
        for (unsigned a = 0; a < LORE_K; ++a) {
            for (unsigned j = 0; j < LORE_N; ++j) {
                int16_t v = sample.vec[a].t_poly.coeffs[j];
                if (v != ref_dense[a * LORE_N + j] || sample.vec[a].q_poly.coeffs[j] != v) {
                    fprintf(stderr, "Sampler mismatch at trial %u pos %u\n", trial, a * LORE_N + j);
                    return 1;
                }
                counts[v + 2]++;
            }
        }
        if (memcmp(counts, expected, sizeof counts) != 0) {
            fprintf(stderr, "Sampler population count mismatch at trial %u\n", trial);
            return 1;
        }

        /* Check filtered secret sampler counts and spectral bound. */
        v6_sample_s(&sample, seed);
        if (!f_spectral(&sample)) {
            fprintf(stderr, "Filtered secret failed spectral check at trial %u\n", trial);
            return 1;
        }
        memset(counts, 0, sizeof counts);
        for (unsigned a = 0; a < LORE_K; ++a) {
            for (unsigned j = 0; j < LORE_N; ++j) {
                int16_t v = sample.vec[a].t_poly.coeffs[j];
                if (v < -2 || v > 2 || sample.vec[a].q_poly.coeffs[j] != v) {
                    return 1;
                }
                counts[v + 2]++;
            }
        }
        if (memcmp(counts, expected, sizeof counts) != 0) {
            fprintf(stderr, "Filtered secret count mismatch at trial %u\n", trial);
            return 1;
        }
    }

    puts("Sampler: 32 bit-exact shuffle, population, and spectral filter checks passed");
    return 0;
}
