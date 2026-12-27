#include "polyvec.h"
#include "poly.h"
#include "symmetric.h"
#include "lore_xof.h"
#include "verify.h"
#include <string.h>

#include "matrix_q.h"

#define GEN_MATRIX_Q_INIT_BYTES (4u * ((LORE_N + 2u) / 3u))

#define GEN_MATRIX_Q_BLOCKS ((GEN_MATRIX_Q_INIT_BYTES + XOF_BLOCKBYTES - 1u) / XOF_BLOCKBYTES)
#define GEN_MATRIX_T_BYTES  ((LORE_N * LORE_T_BITS) / 8u)
#define GEN_MATRIX_T_BLOCKS ((GEN_MATRIX_T_BYTES + XOF_BLOCKBYTES - 1u) / XOF_BLOCKBYTES)

_Static_assert((XOF_BLOCKBYTES % 4u) == 0u, "XOF_BLOCKBYTES must be a multiple of 4");
_Static_assert(((LORE_N * LORE_T_BITS) % 8u) == 0u, "A_t byte count must be exact");

static void unpack_matrix_t(int16_t *r, const uint8_t buf[GEN_MATRIX_T_BYTES])
{
#if LORE_T == 2
    for (unsigned int i = 0; i < LORE_N; ++i) {
        r[i] = (int16_t)((buf[i >> 3] >> (i & 7u)) & 1u);
    }
#elif LORE_T == 4
    for (unsigned int i = 0; i < LORE_N; ++i) {
        r[i] = (int16_t)((buf[i >> 2] >> (2u * (i & 3u))) & 3u);
    }
#else
#error "Unsupported LORE_T for unpack_matrix_t"
#endif
}

void polyvec_ntt(polyvec *v)
{
    for (int i = 0; i < LORE_K; i++) {
        poly_ntt(&v->vec[i]);
    }
}

void polyvec_invntt_tomont(polyvec *v)
{
    for (int i = 0; i < LORE_K; i++) {
        poly_invntt_tomont(&v->vec[i]);
    }
}

void polyvec_pointwise_acc_montgomery(poly *r, const polyvec *a, const polyvec *b)
{
    poly t;
    poly_pointwise_montgomery(r, &a->vec[0], &b->vec[0]);
    for (int i = 1; i < LORE_K; i++) {
        poly_pointwise_montgomery(&t, &a->vec[i], &b->vec[i]);
        poly_add(r, r, &t);
    }
}

void polyvec_add(polyvec *r, const polyvec *a, const polyvec *b)
{
    for (int i = 0; i < LORE_K; i++) {
        poly_add(&r->vec[i], &a->vec[i], &b->vec[i]);
    }
}

void poly_crt_vec_add(poly_crt_vec *r, const poly_crt_vec *a, const poly_crt_vec *b)
{
    for (int i = 0; i < LORE_K; ++i) {
        poly_crt_add(&r->vec[i], &a->vec[i], &b->vec[i]);
    }
}

void poly_crt_vec_ntt(poly_crt_vec *v)
{
    for (int i = 0; i < LORE_K; ++i) {
        poly_ntt(&v->vec[i].q_poly);
    }
}

void poly_crt_vec_invntt_tomont(poly_crt_vec *v)
{
    for (int i = 0; i < LORE_K; ++i) {
        poly_invntt_tomont(&v->vec[i].q_poly);
    }
}

void poly_crt_vec_pointwise_acc_montgomery(poly_crt *r, const poly_crt_vec *a_row, const poly_crt_vec *b)
{
    poly t;

    poly_pointwise_montgomery(&r->q_poly, &a_row->vec[0].q_poly, &b->vec[0].q_poly);
    for (int i = 1; i < LORE_K; i++) {
        poly_pointwise_montgomery(&t, &a_row->vec[i].q_poly, &b->vec[i].q_poly);
        poly_add(&r->q_poly, &r->q_poly, &t);
    }

    poly_mul_modt(&r->t_poly, &a_row->vec[0].t_poly, &b->vec[0].t_poly);
    for (int i = 1; i < LORE_K; i++) {
        poly_mul_modt(&t, &a_row->vec[i].t_poly, &b->vec[i].t_poly);
        poly_add_modt(&r->t_poly, &r->t_poly, &t);
    }
}

void gen_matrix_std(poly_crt_vec a[LORE_K], const unsigned char *seed)
{
    gen_matrix_ntt(a, seed, 0);
}

#ifdef __AVX2__
static void refill_matrix_q(int16_t *coeffs, unsigned int ctr_q,
                            const unsigned char *seed, uint8_t x, uint8_t y)
{
    uint8_t discard[GEN_MATRIX_Q_BLOCKS * XOF_BLOCKBYTES];
    uint8_t extra[XOF_BLOCKBYTES];
    xof_state state_q;
    xof_absorb(&state_q, seed, x, y);
    xof_squeezeblocks(discard, GEN_MATRIX_Q_BLOCKS, &state_q);
    while (ctr_q < LORE_N) {
        xof_squeezeblocks(extra, 1, &state_q);
        ctr_q += sample_matrix_q(coeffs + ctr_q, LORE_N - ctr_q, extra, XOF_BLOCKBYTES);
    }
}
#endif

void gen_matrix_ntt(poly_crt_vec a[LORE_K], const unsigned char *seed, int transposed)
{
#ifdef __AVX2__
    const size_t q_bytes = (size_t)GEN_MATRIX_Q_BLOCKS * XOF_BLOCKBYTES;
    const size_t t_bytes = (size_t)GEN_MATRIX_T_BYTES;
    uint8_t in4[4][LORE_FRAME_BYTES + LORE_SYMBYTES];
    uint8_t out4[4][GEN_MATRIX_Q_BLOCKS * XOF_BLOCKBYTES];

#if LORE_K == 1
    {
        uint8_t *outp[4] = { out4[0], out4[1], NULL, NULL };
        const size_t outl[4] = { q_bytes, t_bytes, 0u, 0u };
        const uint8_t *inp[4] = { in4[0], in4[1], in4[0], in4[1] };

        lore_frame_header(in4[0], LORE_DOMAIN_MATRIX, 0u, LORE_SYMBYTES);
        memcpy(in4[0] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
        lore_frame_header(in4[1], LORE_DOMAIN_MATRIX, (uint32_t)LORE_K << 8, LORE_SYMBYTES);
        memcpy(in4[1] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);

        lore_xof_4x_varlen(outp, outl, inp, LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
        unsigned int ctr_q = sample_matrix_q(a[0].vec[0].q_poly.coeffs, LORE_N,
                                             out4[0], (unsigned int)q_bytes);
        if (ctr_q < LORE_N) {
            refill_matrix_q(a[0].vec[0].q_poly.coeffs, ctr_q, seed, 0, 0);
        }
        unpack_matrix_t(a[0].vec[0].t_poly.coeffs, out4[1]);
        (void)transposed;
    }
#elif LORE_K == 3
    /* 9 entries: run 8 q in two 4-way batches, 8 t in two 4-way batches,
     * and pair the final (q, t) with varlen 2-lane squeeze (no extra q blocks for t). */
    for (unsigned int base = 0; base < 8u; base += 4u) {
        for (unsigned int lane = 0; lane < 4u; ++lane) {
            unsigned int idx = base + lane;
            unsigned int i = idx / 3u, j = idx % 3u;
            uint32_t ctr = transposed ? (((uint32_t)j << 8) | i) : (((uint32_t)i << 8) | j);
            lore_frame_header(in4[lane], LORE_DOMAIN_MATRIX, ctr, LORE_SYMBYTES);
            memcpy(in4[lane] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
        }
        lore_xof_4x(out4[0], out4[1], out4[2], out4[3], q_bytes,
                    in4[0], in4[1], in4[2], in4[3],
                    LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
        for (unsigned int lane = 0; lane < 4u; ++lane) {
            unsigned int idx = base + lane;
            unsigned int i = idx / 3u, j = idx % 3u;
            unsigned int ctr_q = sample_matrix_q(a[i].vec[j].q_poly.coeffs, LORE_N,
                                                 out4[lane], (unsigned int)q_bytes);
            if (ctr_q < LORE_N) {
                refill_matrix_q(a[i].vec[j].q_poly.coeffs, ctr_q, seed,
                                (uint8_t)(transposed ? j : i),
                                (uint8_t)(transposed ? i : j));
            }
        }
    }
    for (unsigned int base = 0; base < 8u; base += 4u) {
        for (unsigned int lane = 0; lane < 4u; ++lane) {
            unsigned int idx = base + lane;
            unsigned int i = idx / 3u, j = idx % 3u;
            uint32_t ctr = transposed ? (((uint32_t)(j + 3u) << 8) | i)
                                      : (((uint32_t)(i + 3u) << 8) | j);
            lore_frame_header(in4[lane], LORE_DOMAIN_MATRIX, ctr, LORE_SYMBYTES);
            memcpy(in4[lane] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
        }
        lore_xof_4x(out4[0], out4[1], out4[2], out4[3], t_bytes,
                    in4[0], in4[1], in4[2], in4[3],
                    LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
        for (unsigned int lane = 0; lane < 4u; ++lane) {
            unsigned int idx = base + lane;
            unsigned int i = idx / 3u, j = idx % 3u;
            unpack_matrix_t(a[i].vec[j].t_poly.coeffs, out4[lane]);
        }
    }
    {
        uint8_t *outp[4] = { out4[0], out4[1], NULL, NULL };
        const size_t outl[4] = { q_bytes, t_bytes, 0u, 0u };
        const uint8_t *inp[4] = { in4[0], in4[1], in4[0], in4[1] };

        lore_frame_header(in4[0], LORE_DOMAIN_MATRIX, ((uint32_t)2u << 8) | 2u, LORE_SYMBYTES);
        memcpy(in4[0] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
        lore_frame_header(in4[1], LORE_DOMAIN_MATRIX, ((uint32_t)5u << 8) | 2u, LORE_SYMBYTES);
        memcpy(in4[1] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);

        lore_xof_4x_varlen(outp, outl, inp, LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
        unsigned int ctr_q = sample_matrix_q(a[2].vec[2].q_poly.coeffs, LORE_N,
                                             out4[0], (unsigned int)q_bytes);
        if (ctr_q < LORE_N) {
            refill_matrix_q(a[2].vec[2].q_poly.coeffs, ctr_q, seed, 2, 2);
        }
        unpack_matrix_t(a[2].vec[2].t_poly.coeffs, out4[1]);
    }
#else
    /* LORE_K == 2: exactly 4 q entries and 4 t entries fill all 4 AVX2 lanes. */
    for (unsigned int lane = 0; lane < 4u; ++lane) {
        unsigned int i = lane / LORE_K;
        unsigned int j = lane % LORE_K;
        uint32_t ctr = transposed ? (((uint32_t)j << 8) | i) : (((uint32_t)i << 8) | j);
        lore_frame_header(in4[lane], LORE_DOMAIN_MATRIX, ctr, LORE_SYMBYTES);
        memcpy(in4[lane] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
    }
    lore_xof_4x(out4[0], out4[1], out4[2], out4[3], q_bytes,
                in4[0], in4[1], in4[2], in4[3],
                LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
    for (unsigned int lane = 0; lane < 4u; ++lane) {
        unsigned int i = lane / LORE_K;
        unsigned int j = lane % LORE_K;
        unsigned int ctr_q = sample_matrix_q(a[i].vec[j].q_poly.coeffs, LORE_N,
                                             out4[lane], (unsigned int)q_bytes);
        if (ctr_q < LORE_N) {
            refill_matrix_q(a[i].vec[j].q_poly.coeffs, ctr_q, seed,
                            (uint8_t)(transposed ? j : i),
                            (uint8_t)(transposed ? i : j));
        }
    }

    for (unsigned int lane = 0; lane < 4u; ++lane) {
        unsigned int i = lane / LORE_K;
        unsigned int j = lane % LORE_K;
        uint32_t ctr = transposed ? (((uint32_t)(j + LORE_K) << 8) | i)
                                  : (((uint32_t)(i + LORE_K) << 8) | j);
        lore_frame_header(in4[lane], LORE_DOMAIN_MATRIX, ctr, LORE_SYMBYTES);
        memcpy(in4[lane] + LORE_FRAME_BYTES, seed, LORE_SYMBYTES);
    }
    lore_xof_4x(out4[0], out4[1], out4[2], out4[3], t_bytes,
                in4[0], in4[1], in4[2], in4[3],
                LORE_FRAME_BYTES + LORE_SYMBYTES, XOF_BLOCKBYTES);
    for (unsigned int lane = 0; lane < 4u; ++lane) {
        unsigned int i = lane / LORE_K;
        unsigned int j = lane % LORE_K;
        unpack_matrix_t(a[i].vec[j].t_poly.coeffs, out4[lane]);
    }
#endif
#else
    uint8_t buf[GEN_MATRIX_Q_BLOCKS * XOF_BLOCKBYTES];

    for (unsigned int i = 0; i < LORE_K; i++) {
        for (unsigned int j = 0; j < LORE_K; j++) {
            xof_state state_q, state_t;
            if (transposed) {
                xof_absorb(&state_q, seed, (uint8_t)j, (uint8_t)i);
                xof_absorb(&state_t, seed, (uint8_t)(j + LORE_K), (uint8_t)i);
            } else {
                xof_absorb(&state_q, seed, (uint8_t)i, (uint8_t)j);
                xof_absorb(&state_t, seed, (uint8_t)(i + LORE_K), (uint8_t)j);
            }

            xof_squeezeblocks(buf, GEN_MATRIX_Q_BLOCKS, &state_q);
            unsigned int ctr_q = sample_matrix_q(a[i].vec[j].q_poly.coeffs, LORE_N,
                                                 buf, GEN_MATRIX_Q_BLOCKS * XOF_BLOCKBYTES);
            while (ctr_q < LORE_N) {
                xof_squeezeblocks(buf, 1, &state_q);
                ctr_q += sample_matrix_q(a[i].vec[j].q_poly.coeffs + ctr_q,
                                         LORE_N - ctr_q, buf, XOF_BLOCKBYTES);
            }

            xof_squeezeblocks(buf, GEN_MATRIX_T_BLOCKS, &state_t);
            unpack_matrix_t(a[i].vec[j].t_poly.coeffs, buf);
        }
    }
#endif
}
