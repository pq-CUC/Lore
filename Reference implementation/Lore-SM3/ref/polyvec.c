#include "polyvec.h"
#include "poly.h"
#include "matrix_q.h"
#include "symmetric.h"
#include "lore_sm3_wrapper.h"
#include <stdlib.h>

#define GEN_MATRIX_Q_RAW_BYTES  (4u * ((LORE_N + 2u) / 3u))
#define GEN_MATRIX_Q_INIT_BYTES (((GEN_MATRIX_Q_RAW_BYTES + 31u) / 32u) * 32u)
#define GEN_MATRIX_T_BYTES      ((LORE_N * LORE_T_BITS) / 8u)

_Static_assert((GEN_MATRIX_Q_INIT_BYTES % 4u) == 0u, "SM3 A_q initial read must be multiple of 4");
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

void gen_matrix_ntt(poly_crt_vec a[LORE_K], const unsigned char *seed, int transposed)
{
    uint8_t buf[GEN_MATRIX_Q_INIT_BYTES];

    for (unsigned int i = 0; i < LORE_K; i++) {
        for (unsigned int j = 0; j < LORE_K; j++) {
            uint32_t ctr_q_dom, ctr_t_dom;
            if (transposed) {
                ctr_q_dom = ((uint32_t)j << 8) | i;
                ctr_t_dom = ((uint32_t)(j + LORE_K) << 8) | i;
            } else {
                ctr_q_dom = ((uint32_t)i << 8) | j;
                ctr_t_dom = ((uint32_t)(i + LORE_K) << 8) | j;
            }

            if (lore_sm3_xof_read(buf, GEN_MATRIX_Q_INIT_BYTES, 0u, LORE_DOMAIN_MATRIX,
                                  ctr_q_dom, seed, LORE_SYMBYTES) != 0) {
                abort();
            }
            size_t off = GEN_MATRIX_Q_INIT_BYTES;
            unsigned int ctr_q = sample_matrix_q(a[i].vec[j].q_poly.coeffs, LORE_N,
                                                 buf, GEN_MATRIX_Q_INIT_BYTES);
            while (ctr_q < LORE_N) {
                if (lore_sm3_xof_read(buf, 64u, off, LORE_DOMAIN_MATRIX,
                                      ctr_q_dom, seed, LORE_SYMBYTES) != 0) {
                    abort();
                }
                off += 64u;
                ctr_q += sample_matrix_q(a[i].vec[j].q_poly.coeffs + ctr_q,
                                         LORE_N - ctr_q, buf, 64u);
            }

            if (lore_sm3_xof_read(buf, GEN_MATRIX_T_BYTES, 0u, LORE_DOMAIN_MATRIX,
                                  ctr_t_dom, seed, LORE_SYMBYTES) != 0) {
                abort();
            }
            unpack_matrix_t(a[i].vec[j].t_poly.coeffs, buf);
        }
    }
}
