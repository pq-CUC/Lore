#ifndef F_ROUNDING_H
#define F_ROUNDING_H

#include <stdlib.h>
#include <string.h>
#include "f_twiddles.h"
#include "verify.h"
#ifdef LORE_BACKEND_SM3
#include "lore_sm3_wrapper.h"
#else
#include "lore_hash.h"
#include "lore_xof.h"
#endif

enum {
    K_DOMAIN_MASK_J = 15,
    K_DOMAIN_PK_DITHER = 16,
    K_DOMAIN_CU_DITHER = 17,
    K_DOMAIN_CV_DITHER = 18
};

#if LORE_LEVEL == 1
#define F_ROUND_BYTES    ((LORE_K * LORE_N) / 8u)
#define F_CV_NOISE_BYTES (LORE_N / 4u)
#else
#define F_ROUND_BYTES    ((LORE_K * LORE_N) / 2u)
#define F_CV_NOISE_BYTES (LORE_N / 2u)
#endif
#define F_UNIFORM_BYTES  ((LORE_N * LORE_T_BITS) / 8u)

static inline void f_xof_bytes(uint8_t *out, size_t outlen,
                               const unsigned char *seed, unsigned char role)
{
#ifdef LORE_BACKEND_SM3
    if (lore_sm3_xof_read(out, outlen, 0, role, 0, seed, LORE_SYMBYTES) != 0) {
        abort();
    }
#else
    uint8_t header[LORE_FRAME_BYTES];
    keccak_state state;
    lore_frame_header(header, role, 0, LORE_SYMBYTES);
    lore_xof_init(&state);
    lore_xof_absorb(&state, LORE_XOF_RATE, header, sizeof header);
    lore_xof_absorb(&state, LORE_XOF_RATE, seed, LORE_SYMBYTES);
    lore_xof_finalize(&state, LORE_XOF_RATE);
    lore_xof_squeeze(out, outlen, &state, LORE_XOF_RATE);
    lore_memzero(&state, sizeof state);
#endif
}

static inline unsigned int f_bitrev_idx(unsigned int j)
{
    static const uint8_t rev4[16] = {
        0u, 8u, 4u, 12u, 2u, 10u, 6u, 14u,
        1u, 9u, 5u, 13u, 3u, 11u, 7u, 15u
    };
#if LORE_N == 512
    return ((unsigned int)rev4[j & 15u] << 5)
         | ((unsigned int)rev4[(j >> 4) & 15u] << 1)
         | (j >> 8);
#elif LORE_N == 1024
    return ((unsigned int)rev4[j & 15u] << 6)
         | ((unsigned int)rev4[(j >> 4) & 15u] << 2)
         | ((unsigned int)rev4[j >> 8] >> 2);
#else
#error "Unsupported LORE_N for f_spectral bit reversal"
#endif
}

/* Normalized fixed-point radix-2 FFT spectral norm check with 1/1024 margin. */
static inline int f_spectral(const poly_crt_vec *s)
{
    const int64_t Q = INT64_C(1073741824);
    int64_t re[LORE_N], im[LORE_N];
    uint64_t sums[LORE_N] = { 0 };
    const int threshold = LORE_SPECTRAL_BOUND;
#if LORE_N == 512
    const int64_t limit = (int64_t)(threshold * 1024 - 1) * (Q >> 19);
    const unsigned int init_scale = 2u;
#else
    const int64_t limit = (int64_t)(threshold * 1024 - 1) * (Q >> 20);
    const unsigned int init_scale = 1u;
#endif
    const uint64_t limit_sq = (uint64_t)(limit * limit);
    int accepted = 1;

    for (int a = 0; a < LORE_K; a++) {
        for (unsigned j = 0; j < LORE_N; j++) {
            unsigned int index = j * init_scale;
            unsigned int br = f_bitrev_idx(j);
            int64_t coeff = (int64_t)s->vec[a].t_poly.coeffs[j];
            re[br] = coeff * f_cos[index];
            im[br] = -coeff * f_sin[index];
        }
        for (unsigned len = 2u, step = 1024u; len <= LORE_N; len <<= 1, step >>= 1) {
            const unsigned int half = len >> 1;
            for (unsigned start = 0; start < LORE_N; start += len) {
                for (unsigned j = 0; j < half; j++) {
                    unsigned int index = j * step;
                    unsigned int lo = start + j;
                    unsigned int hi = lo + half;
                    int64_t wr = f_cos[index], wi = -f_sin[index];
                    int64_t vr = (re[hi] * wr - im[hi] * wi) / Q;
                    int64_t vi = (re[hi] * wi + im[hi] * wr) / Q;
                    int64_t ur = re[lo], ui = im[lo];
                    re[lo] = (ur + vr) / 2;
                    im[lo] = (ui + vi) / 2;
                    re[hi] = (ur - vr) / 2;
                    im[hi] = (ui - vi) / 2;
                }
            }
        }
        for (unsigned j = 0; j < LORE_N; j++) {
            sums[j] += (uint64_t)(re[j] * re[j]) + (uint64_t)(im[j] * im[j]);
            accepted &= (sums[j] <= limit_sq);
        }
    }

    lore_memzero(re, sizeof re);
    lore_memzero(im, sizeof im);
    lore_memzero(sums, sizeof sums);
    return accepted;
}

#include "v6_sampler.h"

static inline int k_psi_from_nibble(unsigned int nib)
{
    unsigned int choice = nib & 7u;
    int e = (int)(choice == 0u) - (int)(choice == 1u);
    int u = (int)((nib >> 3) & 1u);
    return e + u;
}

static inline int k_even_delta(int x, int psi)
{
    return psi - (int)((unsigned int)(x + psi) & 1u);
}

static inline void f_round_from_bytes(poly_crt_vec *r, const uint8_t buf[F_ROUND_BYTES])
{
    for (unsigned a = 0; a < LORE_K; a++) {
        poly delta;
        for (unsigned j = 0; j < LORE_N; j++) {
            unsigned int idx = a * LORE_N + j;
            int x = (int)((unsigned int)r->vec[a].t_poly.coeffs[j] & (LORE_T - 1));
#if LORE_LEVEL == 1
            int psi = (int)((buf[idx >> 3] >> (idx & 7u)) & 1u);
#else
            unsigned int nib = (buf[idx >> 1] >> (4u * (idx & 1u))) & 0xFu;
            int psi = k_psi_from_nibble(nib);
#endif
            int d = k_even_delta(x, psi);
            delta.coeffs[j] = (int16_t)d;
            r->vec[a].t_poly.coeffs[j] = (int16_t)((unsigned int)(x + d) & (LORE_T - 1));
        }
        poly_ntt(&delta);
        poly_add(&r->vec[a].q_poly, &r->vec[a].q_poly, &delta);
        lore_memzero(&delta, sizeof delta);
    }
}

static inline void f_round(poly_crt_vec *r, const unsigned char *seed, unsigned char role)
{
    uint8_t buf[F_ROUND_BYTES];
    f_xof_bytes(buf, sizeof buf, seed, role);
    f_round_from_bytes(r, buf);
    lore_memzero(buf, sizeof buf);
}

static inline void f_cv_noise_from_bytes(poly_crt *v, const uint8_t buf[F_CV_NOISE_BYTES])
{
    for (unsigned j = 0; j < LORE_N; j++) {
#if LORE_LEVEL == 1
        unsigned int pair = (buf[j >> 2] >> (2u * (j & 3u))) & 3u;
        int e2 = (int)(pair & 1u) + (int)((pair >> 1) & 1u) - 1;
        int d = 2 * e2;
#else
        unsigned int nib = (buf[j >> 1] >> (4u * (j & 1u))) & 0xFu;
        int d = 2 * k_psi_from_nibble(nib) - 1;
#endif
        v->q_poly.coeffs[j] = barrett_reduce((int16_t)(v->q_poly.coeffs[j] + d));
        v->t_poly.coeffs[j] = sym_mod(v->t_poly.coeffs[j] + d, LORE_T);
    }
}

static inline void f_cv_noise(poly_crt *v, const unsigned char *seed)
{
    uint8_t buf[F_CV_NOISE_BYTES];
    f_xof_bytes(buf, sizeof buf, seed, K_DOMAIN_CV_DITHER);
    f_cv_noise_from_bytes(v, buf);
    lore_memzero(buf, sizeof buf);
}

static inline void f_uniform_from_bytes(poly *r, const uint8_t buf[F_UNIFORM_BYTES])
{
    for (unsigned j = 0; j < LORE_N; j++) {
#if LORE_T == 2
        int z = (int)((buf[j >> 3] >> (j & 7u)) & 1u);
        r->coeffs[j] = (int16_t)z;
#elif LORE_T == 4
        int z = (int)((buf[j >> 2] >> (2u * (j & 3u))) & 3u);
        r->coeffs[j] = (int16_t)(z > 2 ? z - 4 : z);
#else
#error "Unsupported LORE_T for f_uniform"
#endif
    }
}

static inline void f_uniform(poly *r, const unsigned char *seed)
{
    uint8_t buf[F_UNIFORM_BYTES];
    f_xof_bytes(buf, sizeof buf, seed, K_DOMAIN_MASK_J);
    f_uniform_from_bytes(r, buf);
    lore_memzero(buf, sizeof buf);
}

#endif
