#ifndef LORE_V6_PRIVATE_KEY_H
#define LORE_V6_PRIVATE_KEY_H

#include "verify.h"

/* Private key encoding: 2-byte suite tag followed by k*n 16-bit words,
 * each packing q mod 257 in bits 0..8 and (t + 2) in bits 9..11. */
enum {
    V6_SK_TAG = (LORE_LEVEL == 1 ? 0x4735 : (LORE_LEVEL == 4 ? 0x3743 : 0x3643)),
    V6_SK_USED = 2 + 2 * LORE_K * LORE_N
};
_Static_assert(V6_SK_USED <= LORE_SECRETKEYBYTES, "private key buffer too short");

static inline void pack_sk(unsigned char *out, const poly_crt_vec *s)
{
    lore_store16_le(out, V6_SK_TAG);
    for (unsigned a = 0; a < LORE_K; ++a) {
        for (unsigned j = 0; j < LORE_N; ++j) {
            int32_t q = s->vec[a].q_poly.coeffs[j] % LORE_Q;
            q += (q >> 31) & LORE_Q;
            uint16_t t = (uint16_t)(s->vec[a].t_poly.coeffs[j] + 2);
            lore_store16_le(out + 2 + 2 * (a * LORE_N + j), (uint16_t)q | (uint16_t)(t << 9));
        }
    }
    memset(out + V6_SK_USED, 0, LORE_SECRETKEYBYTES - V6_SK_USED);
}

static inline int unpack_sk(poly_crt_vec *s, const unsigned char *in)
{
    unsigned bad = lore_load16_le(in) ^ V6_SK_TAG;
    unsigned counts[5] = { 0 };
    for (unsigned a = 0; a < LORE_K; ++a) {
        for (unsigned j = 0; j < LORE_N; ++j) {
            unsigned word = lore_load16_le(in + 2 + 2 * (a * LORE_N + j));
            unsigned q = word & 511u, t = word >> 9;
            bad |= (q >= LORE_Q) | (t > 4);
            s->vec[a].q_poly.coeffs[j] = (int16_t)q;
            s->vec[a].t_poly.coeffs[j] = (int16_t)t - 2;
            for (unsigned value = 0; value < 5; ++value) {
                counts[value] += (t == value);
            }
        }
    }
    bad |= (counts[0] ^ LORE_K_SECRET_M2) | (counts[1] ^ LORE_K_SECRET_M1) |
           (counts[3] ^ LORE_K_SECRET_P1) | (counts[4] ^ LORE_K_SECRET_P2);
    for (unsigned i = V6_SK_USED; i < LORE_SECRETKEYBYTES; ++i) {
        bad |= in[i];
    }
    lore_memzero(counts, sizeof counts);
    return -(bad != 0);
}

#endif
