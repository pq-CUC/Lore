#include <string.h>
#include "indcpa.h"
#include "polyvec.h"
#include "poly.h"
#include "randombytes.h"
#include "symmetric.h"
#include "reduce.h"
#include "encoding.h"
#include "radix257.h"
#include "verify.h"
#if LORE_LEVEL == 1
#include "grid162.h"
#else
#include "active.h"
#endif

#include "f_rounding.h"
#include "v6_private_key.h"

static void pack_pk_ntt(unsigned char *r, const unsigned char *seedA, const poly_crt_vec *b_ntt)
{
    memcpy(r, seedA, LORE_SYMBYTES);
    radix257_pack(r + LORE_SYMBYTES, b_ntt);
#if LORE_R_BITS > 0
    unsigned char *t_ptr = r + LORE_SYMBYTES + LORE_Q_PACKED_BYTES;
    size_t t_poly_len = LORE_POLY_COMPRESSED_BYTES_T;
    for (int i = 0; i < LORE_K; i++) {
        uint8_t p_t_indices[LORE_N];
        for (int j = 0; j < LORE_N; ++j) {
            p_t_indices[j] = (uint8_t)find_closest_r_idx(b_ntt->vec[i].t_poly.coeffs[j]);
        }
        pack_t_bits(t_ptr, p_t_indices);
        t_ptr += t_poly_len;
    }
#endif
}

static int unpack_pk_ntt(poly_crt_vec *b_ntt, unsigned char *seedA, const unsigned char *pk)
{
    memcpy(seedA, pk, LORE_SYMBYTES);
    const unsigned char *ptr = pk + LORE_SYMBYTES;

    if (radix257_unpack(b_ntt, ptr)) {
        return -1;
    }
#if LORE_R_BITS > 0
    const unsigned char *t_ptr = ptr + LORE_Q_PACKED_BYTES;
    size_t t_poly_len = LORE_POLY_COMPRESSED_BYTES_T;
    for (int i = 0; i < LORE_K; i++) {
        uint8_t p_t_indices[LORE_N];
        unpack_t_bits(p_t_indices, t_ptr);
        t_ptr += t_poly_len;
        for (int j = 0; j < LORE_N; ++j) {
            b_ntt->vec[i].t_poly.coeffs[j] = lore_rounding_representative(p_t_indices[j]);
        }
    }
#else
    for (int i = 0; i < LORE_K; i++) {
        for (int j = 0; j < LORE_N; j++) {
            b_ntt->vec[i].t_poly.coeffs[j] = 0;
        }
    }
#endif
    return 0;
}

static void pack_ciphertext_ntt(unsigned char *r, const poly_crt_vec *cu_ntt, const poly_crt *cv_crt)
{
    radix257_pack(r, cu_ntt);
    unsigned char *ptr = r + LORE_Q_PACKED_BYTES;

#if LORE_R_BITS > 0
    size_t t_poly_len = LORE_POLY_COMPRESSED_BYTES_T;
    for (int i = 0; i < LORE_K; ++i) {
        uint8_t t_indices[LORE_N];
        for (int j = 0; j < LORE_N; ++j) {
            t_indices[j] = (uint8_t)find_closest_r_idx(cu_ntt->vec[i].t_poly.coeffs[j]);
        }
        pack_t_bits(ptr, t_indices);
        ptr += t_poly_len;
    }
#endif

#if LORE_LEVEL == 1
    uint8_t code[118];
    g162_pack(code, cv_crt);
    r[512] |= (uint8_t)(code[117] << 3);
    memcpy(ptr, code, 117);
    lore_memzero(code, sizeof code);
#elif LORE_LEVEL == 3
    uint8_t temp[192];
    ac_pack(temp, cv_crt);
    r[LORE_Q_PACKED_BYTES - 1] |= (uint8_t)(temp[191] << 1);
    memcpy(ptr, temp, 191);
    lore_memzero(temp, sizeof temp);
#elif LORE_LEVEL == 4
    uint8_t temp[487];
    ac_pack(temp, cv_crt);
    r[LORE_Q_PACKED_BYTES - 1] |= (uint8_t)(temp[486] << 4);
    memcpy(ptr, temp, 486);
    lore_memzero(temp, sizeof temp);
#else
    ac_pack(ptr, cv_crt);
#endif
}

static int unpack_ciphertext_ntt(poly_crt_vec *cu_ntt, poly_crt *cv_crt, const unsigned char *c)
{
#if LORE_LEVEL == 1
    uint8_t upper[513];
    memcpy(upper, c, 513);
    upper[512] &= 0x87u; /* retain bit 7 for canonical padding check */
    if (radix257_unpack(cu_ntt, upper)) {
        return -1;
    }
#elif LORE_LEVEL == 3
    uint8_t upper[LORE_Q_PACKED_BYTES];
    memcpy(upper, c, sizeof upper);
    upper[LORE_Q_PACKED_BYTES - 1] &= 0xf9u;
    if (radix257_unpack(cu_ntt, upper)) {
        return -1;
    }
#elif LORE_LEVEL == 4
    uint8_t upper[LORE_Q_PACKED_BYTES];
    memcpy(upper, c, sizeof upper);
    upper[LORE_Q_PACKED_BYTES - 1] &= 15u;
    if (radix257_unpack(cu_ntt, upper)) {
        return -1;
    }
#else
    if (radix257_unpack(cu_ntt, c)) {
        return -1;
    }
#endif
    const unsigned char *ptr = c + LORE_Q_PACKED_BYTES;

#if LORE_R_BITS > 0
    size_t t_poly_len = LORE_POLY_COMPRESSED_BYTES_T;
    for (int i = 0; i < LORE_K; i++) {
        uint8_t t_indices[LORE_N];
        unpack_t_bits(t_indices, ptr);
        ptr += t_poly_len;
        for (int j = 0; j < LORE_N; ++j) {
            cu_ntt->vec[i].t_poly.coeffs[j] = lore_rounding_representative(t_indices[j]);
        }
    }
#else
    for (int i = 0; i < LORE_K; ++i) {
        for (int j = 0; j < LORE_N; ++j) {
            cu_ntt->vec[i].t_poly.coeffs[j] = 0;
        }
    }
#endif

#if LORE_LEVEL == 1
    uint8_t code[118];
    memcpy(code, ptr, 117);
    code[117] = (c[512] >> 3) & 15u;
    return g162_unpack(cv_crt, code);
#elif LORE_LEVEL == 3
    uint8_t temp[192];
    memcpy(temp, ptr, 191);
    temp[191] = (c[LORE_Q_PACKED_BYTES - 1] >> 1) & 3u;
    return ac_unpack(cv_crt, temp);
#elif LORE_LEVEL == 4
    uint8_t temp[487];
    memcpy(temp, ptr, 486);
    temp[486] = c[LORE_Q_PACKED_BYTES - 1] >> 4;
    return ac_unpack(cv_crt, temp);
#else
    return ac_unpack(cv_crt, ptr);
#endif
}

void indcpa_keypair_derand(unsigned char *pk, unsigned char *sk, const unsigned char *coins)
{
    poly_crt_vec a_ntt[LORE_K];
    poly_crt_vec s_crt;
    poly_crt_vec b_final;

    unsigned char buf[2 * LORE_SYMBYTES];
    const unsigned char *seedA = buf;
    const unsigned char *noiseseed = buf + LORE_SYMBYTES;

    lore_expand_seed(buf, coins);
    gen_matrix_ntt(a_ntt, seedA, 0);

    v6_sample_s(&s_crt, noiseseed);
    poly_crt_vec_ntt(&s_crt);

    for (int i = 0; i < LORE_K; i++) {
        poly_crt_vec_pointwise_acc_montgomery(&b_final.vec[i], &a_ntt[i], &s_crt);
    }

    f_round(&b_final, noiseseed, K_DOMAIN_PK_DITHER);
    pack_pk_ntt(pk, seedA, &b_final);
    pack_sk(sk, &s_crt);

    lore_memzero(&s_crt, sizeof s_crt);
    lore_memzero(buf, sizeof buf);
}

void indcpa_keypair(unsigned char *pk, unsigned char *sk)
{
    unsigned char coins[LORE_SYMBYTES];
    randombytes(coins, sizeof coins);
    indcpa_keypair_derand(pk, sk, coins);
    lore_memzero(coins, sizeof coins);
}

int indcpa_enc(unsigned char *c,
               const unsigned char *m,
               const unsigned char *pk,
               const unsigned char *coins)
{
    poly_crt_vec at_ntt[LORE_K];
    poly_crt_vec sp_crt;
    poly_crt_vec b_ntt;
    poly_crt_vec cu_final;
    poly_crt cv_crt;
    poly e_pp;
    poly msg_poly;
    unsigned char seedA[LORE_SYMBYTES];

    if (unpack_pk_ntt(&b_ntt, seedA, pk)) {
        memset(c, 0, LORE_CIPHERTEXTBYTES);
        return -1;
    }

    gen_matrix_ntt(at_ntt, seedA, 1);

#ifdef __AVX2__
    unsigned char r_buf[V6_SAMPLE_BYTES];
    uint8_t cu_buf[F_ROUND_BYTES];
    uint8_t cv_buf[F_CV_NOISE_BYTES];
    uint8_t mask_buf[F_UNIFORM_BYTES];
    uint8_t in4[4][LORE_FRAME_BYTES + LORE_SYMBYTES];
    const uint8_t domains[4] = {
        V6_DOMAIN_R, K_DOMAIN_CU_DITHER, K_DOMAIN_CV_DITHER, K_DOMAIN_MASK_J
    };
    uint8_t *outp[4] = { r_buf, cu_buf, cv_buf, mask_buf };
    const size_t outl[4] = { sizeof r_buf, sizeof cu_buf, sizeof cv_buf, sizeof mask_buf };
    const uint8_t *inp[4] = { in4[0], in4[1], in4[2], in4[3] };
    for (unsigned int k = 0; k < 4u; ++k) {
        lore_frame_header(in4[k], domains[k], 0u, LORE_SYMBYTES);
        memcpy(in4[k] + LORE_FRAME_BYTES, coins, LORE_SYMBYTES);
    }
    lore_xof_4x_varlen(outp, outl, inp, LORE_FRAME_BYTES + LORE_SYMBYTES, LORE_XOF_RATE);
    lore_memzero(in4, sizeof in4);

    v6_sample_from_bytes(&sp_crt, r_buf);
    lore_memzero(r_buf, sizeof r_buf);
#else
    v6_sample_r(&sp_crt, coins);
#endif
    poly_crt_vec_ntt(&sp_crt);

    for (int i = 0; i < LORE_K; i++) {
        poly_crt_vec_pointwise_acc_montgomery(&cu_final.vec[i], &at_ntt[i], &sp_crt);
    }
#ifdef __AVX2__
    f_round_from_bytes(&cu_final, cu_buf);
    lore_memzero(cu_buf, sizeof cu_buf);
#else
    f_round(&cu_final, coins, K_DOMAIN_CU_DITHER);
#endif

    poly_crt_vec_pointwise_acc_montgomery(&cv_crt, &b_ntt, &sp_crt);
    poly_invntt_tomont(&cv_crt.q_poly);
    for (int i = 0; i < LORE_N; ++i) {
        cv_crt.q_poly.coeffs[i] = montgomery_reduce((int32_t)cv_crt.q_poly.coeffs[i]);
    }

#ifdef __AVX2__
    f_cv_noise_from_bytes(&cv_crt, cv_buf);
    lore_memzero(cv_buf, sizeof cv_buf);
    f_uniform_from_bytes(&e_pp, mask_buf);
    lore_memzero(mask_buf, sizeof mask_buf);
#else
    f_cv_noise(&cv_crt, coins);
    f_uniform(&e_pp, coins);
#endif
    for (int i = 0; i < LORE_N; ++i) {
        cv_crt.q_poly.coeffs[i] = barrett_reduce((int16_t)(cv_crt.q_poly.coeffs[i] + e_pp.coeffs[i]));
        cv_crt.t_poly.coeffs[i] = sym_mod(cv_crt.t_poly.coeffs[i] + e_pp.coeffs[i], LORE_T);
    }

    poly_encode_msg(&msg_poly, m);
    poly_add_scaled_msg(&cv_crt, &msg_poly);

    pack_ciphertext_ntt(c, &cu_final, &cv_crt);

    lore_memzero(&sp_crt, sizeof sp_crt);
    lore_memzero(&cu_final, sizeof cu_final);
    lore_memzero(&cv_crt, sizeof cv_crt);
    lore_memzero(&e_pp, sizeof e_pp);
    lore_memzero(&msg_poly, sizeof msg_poly);
    return 0;
}

/* Returns -1 on malformed secret key, -2 on malformed ciphertext, 0 otherwise. */
int indcpa_dec(unsigned char *m,
               const unsigned char *c,
               const unsigned char *sk)
{
    poly_crt_vec cu_ntt;
    poly_crt cv_crt, s_dot_cu, R_crt;
    poly_crt_vec s_crt;

    int invalid_ct = unpack_ciphertext_ntt(&cu_ntt, &cv_crt, c);

    if (unpack_sk(&s_crt, sk)) {
        memset(m, 0, LORE_MSG_BYTES);
        lore_memzero(&s_crt, sizeof s_crt);
        return -1;
    }

    if (invalid_ct) {
        memset(m, 0, LORE_MSG_BYTES);
        lore_memzero(&s_crt, sizeof s_crt);
        return -2;
    }

    poly_crt_vec_pointwise_acc_montgomery(&s_dot_cu, &cu_ntt, &s_crt);
    poly_invntt_tomont(&s_dot_cu.q_poly);
    for (int i = 0; i < LORE_N; ++i) {
        s_dot_cu.q_poly.coeffs[i] = montgomery_reduce((int32_t)s_dot_cu.q_poly.coeffs[i]);
    }

    poly_crt_sub(&R_crt, &cv_crt, &s_dot_cu);
    poly_decode_msg_crt(m, &R_crt);

    lore_memzero(&s_crt, sizeof s_crt);
    lore_memzero(&s_dot_cu, sizeof s_dot_cu);
    lore_memzero(&R_crt, sizeof R_crt);
    return 0;
}
