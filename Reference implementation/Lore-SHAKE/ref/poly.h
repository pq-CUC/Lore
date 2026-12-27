#ifndef POLY_H
#define POLY_H

#include <stdint.h>
#include <stddef.h>
#include "params.h"

/* The two small moduli are powers of two. Keep the positive tie. */
static inline int16_t sym_mod(int32_t x, int32_t m)
{
    int32_t r = (int32_t)((uint32_t)x & (uint32_t)(m-1));
    return (int16_t)(r - (r > m/2)*m);
}

static inline int16_t lore_rounding_representative(int16_t idx) {
    return (int16_t)((2*idx)&(LORE_T-1));
}
typedef struct {
    int16_t coeffs[LORE_N];
} poly;

typedef struct {
    poly q_poly;
    poly t_poly;
} poly_crt;

typedef struct {
    poly_crt vec[LORE_K];
} poly_crt_vec;

#define poly_crt_decompose LORE_NAMESPACE(poly_crt_decompose)
void poly_crt_decompose(poly_crt *pc, const poly *p);

#define poly_crt_add LORE_NAMESPACE(poly_crt_add)
void poly_crt_add(poly_crt *r, const poly_crt *a, const poly_crt *b);
#define poly_crt_sub LORE_NAMESPACE(poly_crt_sub)
void poly_crt_sub(poly_crt *r, const poly_crt *a, const poly_crt *b);

#define poly_add_modt LORE_NAMESPACE(poly_add_modt)
void poly_add_modt(poly *r, const poly *a, const poly *b);

#define poly_add LORE_NAMESPACE(poly_add)
void poly_add(poly *r, const poly *a, const poly *b);
#define poly_mul_modt LORE_NAMESPACE(poly_mul_modt)
void poly_mul_modt(poly *r, const poly *a, const poly *b);


#define poly_ntt LORE_NAMESPACE(poly_ntt)
void poly_ntt(poly *r);
#define poly_invntt_tomont LORE_NAMESPACE(poly_invntt_tomont)
void poly_invntt_tomont(poly *r);
#define poly_pointwise_montgomery LORE_NAMESPACE(poly_pointwise_montgomery)
void poly_pointwise_montgomery(poly *r, const poly *a, const poly *b);

#if LORE_R_BITS > 0
#define find_closest_r_idx LORE_NAMESPACE(find_closest_r_idx)
int16_t find_closest_r_idx(int16_t x_t);
#define pack_t_bits LORE_NAMESPACE(pack_t_bits)
void pack_t_bits(unsigned char *r, const uint8_t *t_indices);
#define unpack_t_bits LORE_NAMESPACE(unpack_t_bits)
void unpack_t_bits(uint8_t *t_indices, const unsigned char *r);

#endif

#define poly_decode_msg_crt LORE_NAMESPACE(poly_decode_msg_crt)
void poly_decode_msg_crt(unsigned char *msg, const poly_crt *r_crt);

#define poly_encode_msg LORE_NAMESPACE(poly_encode_msg)
void poly_encode_msg(poly *r, const unsigned char *msg);
#define poly_decode_msg LORE_NAMESPACE(poly_decode_msg)
void poly_decode_msg(unsigned char *msg, const poly *r);

#define poly_add_scaled_msg LORE_NAMESPACE(poly_add_scaled_msg)
void poly_add_scaled_msg(poly_crt *r, const poly *msg_poly);

#endif
