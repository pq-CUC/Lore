#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../api.h"
#include "../indcpa.h"
#include "../poly.h"
#include "../polyvec.h"
#include "../randombytes.h"
#include "../symmetric.h"
#include "cpucycles.h"
#include "speed_print.h"

#define NTESTS 1000

static uint64_t t[NTESTS + 1];
static poly_crt_vec a_row;
static poly_crt_vec b_dense;
static poly_crt res_crt;

int main(void)
{
    unsigned char pk[CRYPTO_PUBLICKEYBYTES];
    unsigned char sk_pke[CRYPTO_PKE_SECRETKEYBYTES];
    unsigned char ct[CRYPTO_CIPHERTEXTBYTES];
    unsigned char msg[LORE_MSG_BYTES];
    unsigned long long mlen;
    unsigned char sk_kem[CRYPTO_SECRETKEYBYTES];
    unsigned char ss[CRYPTO_BYTES];
    unsigned char coins_kp[CRYPTO_KEYPAIRCOINBYTES];
    unsigned char coins_enc[CRYPTO_ENCCOINBYTES];
    unsigned char seed[LORE_SYMBYTES];
    unsigned char coins[LORE_SYMBYTES];
    poly_crt_vec a[LORE_K];
    int i;

    randombytes(msg, sizeof msg);
    randombytes(coins_kp, sizeof coins_kp);
    randombytes(coins_enc, sizeof coins_enc);
    randombytes(seed, sizeof seed);
    randombytes(coins, sizeof coins);

    printf("\nBenchmarking %s\n\n", CRYPTO_ALGNAME);

    printf("--- PKE API ---\n");
    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_pke_keypair(pk, sk_pke);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_pke_keypair:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_pke_encrypt(ct, msg, LORE_MSG_BYTES, pk);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_pke_encrypt:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_pke_decrypt(msg, &mlen, ct, sk_pke);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_pke_decrypt:", t, NTESTS);

    printf("\n--- IND-CPA Layer ---\n");
    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        indcpa_keypair(pk, sk_pke);
    }
    t[NTESTS] = cpucycles();
    print_results("indcpa_keypair:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        indcpa_enc(ct, msg, pk, coins);
    }
    t[NTESTS] = cpucycles();
    print_results("indcpa_enc:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        indcpa_dec(msg, ct, sk_pke);
    }
    t[NTESTS] = cpucycles();
    print_results("indcpa_dec:", t, NTESTS);

    printf("\n--- Polynomial Arithmetic & Matrix Expansion ---\n");
    gen_matrix_ntt(a, seed, 0);
    a_row = a[0];
    b_dense = a[0];

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        poly_ntt(&b_dense.vec[0].q_poly);
    }
    t[NTESTS] = cpucycles();
    print_results("poly_ntt (q-part):", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        poly_invntt_tomont(&b_dense.vec[0].q_poly);
    }
    t[NTESTS] = cpucycles();
    print_results("poly_invntt_tomont (q-part):", t, NTESTS);

    poly_crt_vec_ntt(&a_row);
    poly_crt_vec_ntt(&b_dense);
    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        poly_crt_vec_pointwise_acc_montgomery(&res_crt, &a_row, &b_dense);
    }
    t[NTESTS] = cpucycles();
    print_results("poly_crt_vec_acc:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        gen_matrix_std(a, seed);
    }
    t[NTESTS] = cpucycles();
    print_results("gen_matrix (XOF):", t, NTESTS);

    printf("\n--- KEM API ---\n");
    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_kem_keypair_derand(pk, sk_kem, coins_kp);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_kem_keypair_derand:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_kem_keypair(pk, sk_kem);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_kem_keypair:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_kem_enc_derand(ct, ss, pk, coins_enc);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_kem_enc_derand:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_kem_enc(ct, ss, pk);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_kem_enc:", t, NTESTS);

    for (i = 0; i < NTESTS; i++) {
        t[i] = cpucycles();
        crypto_kem_dec(ss, ct, sk_kem);
    }
    t[NTESTS] = cpucycles();
    print_results("crypto_kem_dec:", t, NTESTS);

    return 0;
}
