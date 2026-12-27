#ifndef PARAMS_H
#define PARAMS_H

#ifndef LORE_LEVEL
    #error "LORE_LEVEL is not defined (expected 1, 2, 3, or 4)"
#endif

#define LORE_NAMESPACE(s) lore_ref_##s

#define LORE_Q 257

#if LORE_LEVEL <= 2
#define LORE_SYMBYTES 32
#elif LORE_LEVEL == 3
#define LORE_SYMBYTES 48
#else
#define LORE_SYMBYTES 64
#endif

#if LORE_LEVEL == 1
#define LORE_HASHBYTES 32
#else
#define LORE_HASHBYTES (2 * LORE_SYMBYTES)
#endif

#if LORE_LEVEL == 1
    #define LORE_N 512
    #define LORE_KAPPA 128
    #define LORE_K_VEC 4
    #define LORE_K 1
    #define LORE_T 2
    #define LORE_GRID162 1
    #define LORE_R_BITS 0
    #define LORE_HWT_P1 50
    #define LORE_HWT_M1 50
    #define LORE_HWT_P2 1
    #define LORE_HWT_M2 1
    #define LORE_SPECTRAL_BOUND 33
#elif LORE_LEVEL == 2
    #define LORE_N 512
    #define LORE_KAPPA 256
    #define LORE_BCH_M 9
    #define LORE_BCH_T 30
    #define LORE_K 2
    #define LORE_T 2
    #define LORE_Q_LEVELS 2
    #define LORE_R_BITS 0
    #define LORE_HWT_P1 70
    #define LORE_HWT_M1 70
    #define LORE_HWT_P2 6
    #define LORE_HWT_M2 6
    #define LORE_SPECTRAL_BOUND 49
#elif LORE_LEVEL == 3
    #define LORE_N 512
    #define LORE_KAPPA 384
    #define LORE_BCH_M 9
    #define LORE_BCH_T 14
    #define LORE_K 3
    #define LORE_T 4
    #define LORE_Q_LEVELS 2
    #define LORE_R_BITS 1
    #define LORE_HWT_P1 90
    #define LORE_HWT_M1 90
    #define LORE_HWT_P2 20
    #define LORE_HWT_M2 20
    #define LORE_SPECTRAL_BOUND 72
#elif LORE_LEVEL == 4
    #define LORE_N 1024
    #define LORE_KAPPA 512
    #define LORE_BCH_M 10
    #define LORE_BCH_T 57
    #define LORE_K 2
    #define LORE_T 2
    #define LORE_Q_LEVELS 7
    #define LORE_R_BITS 0
    #define LORE_HWT_P1 128
    #define LORE_HWT_M1 128
    #define LORE_HWT_P2 1
    #define LORE_HWT_M2 1
    #define LORE_SPECTRAL_BOUND 127
#else
    #error "LORE_LEVEL must be defined as 1, 2, 3, or 4"
#endif

#define LORE_MSG_BYTES (LORE_KAPPA / 8)
#if LORE_LEVEL > 1
    #define LORE_ECC_BYTES ((LORE_BCH_M * LORE_BCH_T + 7) / 8)
    #define LORE_PARITY_BITS (LORE_LEVEL == 4 ? 510 : (LORE_LEVEL == 3 ? 126 : 252))
    #define LORE_CODEWORD_BYTES (LORE_MSG_BYTES + (LORE_PARITY_BITS + 7) / 8)
#endif

#define LORE_HWT_TOTAL (LORE_HWT_P1 + LORE_HWT_M1 + LORE_HWT_P2 + LORE_HWT_M2)

/* Exact global secret coefficient counts for (-2, -1, +1, +2). */
#if LORE_LEVEL == 1
#define LORE_K_SECRET_M2 1
#define LORE_K_SECRET_M1 50
#define LORE_K_SECRET_P1 50
#define LORE_K_SECRET_P2 1
#elif LORE_LEVEL == 2
#define LORE_K_SECRET_M2 8
#define LORE_K_SECRET_M1 88
#define LORE_K_SECRET_P1 88
#define LORE_K_SECRET_P2 8
#elif LORE_LEVEL == 3
#define LORE_K_SECRET_M2 38
#define LORE_K_SECRET_M1 169
#define LORE_K_SECRET_P1 169
#define LORE_K_SECRET_P2 38
#elif LORE_LEVEL == 4
#define LORE_K_SECRET_M2 2
#define LORE_K_SECRET_M1 256
#define LORE_K_SECRET_P1 256
#define LORE_K_SECRET_P2 2
#endif

#define LORE_K_SECRET_WEIGHT (LORE_K_SECRET_M2 + LORE_K_SECRET_M1 + LORE_K_SECRET_P1 + LORE_K_SECRET_P2)
#if LORE_K_SECRET_WEIGHT > LORE_K * LORE_HWT_TOTAL
#error "Secret weight exceeds configured limit"
#endif

#define LORE_R_SIZE (LORE_T / 2)
#define LORE_POLY_BYTES (LORE_N * 2)

#if LORE_LEVEL == 1
#define LORE_SECRETKEYBYTES 1282
#else
#define LORE_SECRETKEYBYTES ((LORE_K * 2) + (LORE_K_SECRET_WEIGHT * 4) + (LORE_K * LORE_POLY_BYTES))
#endif

#define LORE_POLY_COMPRESSED_BYTES_T ((LORE_N * LORE_R_BITS + 7) / 8)
#define LORE_T_BITS (LORE_T == 2 ? 1 : (LORE_T == 4 ? 2 : (LORE_T == 8 ? 3 : 4)))
#define LORE_CV_T_BYTES (LORE_N * LORE_T_BITS / 8)

#define LORE_Q_PACKED_BYTES (LORE_K * LORE_N + ((LORE_K * LORE_N + 1415) / 1416))
#define LORE_POLYVEC_COMPRESSED_BYTES_T (LORE_K * LORE_POLY_COMPRESSED_BYTES_T)
#define LORE_PUBLICKEYBYTES (LORE_SYMBYTES + LORE_Q_PACKED_BYTES + LORE_POLYVEC_COMPRESSED_BYTES_T)

#if LORE_LEVEL == 1
#define LORE_INDCPA_BYTES (LORE_Q_PACKED_BYTES + 117)
#else
#define LORE_INDCPA_BYTES (LORE_Q_PACKED_BYTES + LORE_POLYVEC_COMPRESSED_BYTES_T + \
                           (LORE_LEVEL == 2 ? 127 : LORE_LEVEL == 3 ? 191 : 486))
#endif

#define LORE_CIPHERTEXTBYTES     LORE_INDCPA_BYTES
#define LORE_KEM_SECRETKEYBYTES  (LORE_SECRETKEYBYTES + LORE_PUBLICKEYBYTES + LORE_HASHBYTES + LORE_SYMBYTES)
#define LORE_KEM_PUBLICKEYBYTES  LORE_PUBLICKEYBYTES
#define LORE_BYTES               LORE_SYMBYTES

#if LORE_LEVEL == 4
#if LORE_CODEWORD_BYTES * 8 > LORE_N
#error "BCH codeword exceeds ring degree"
#endif
#if LORE_HWT_TOTAL > LORE_N || LORE_K * LORE_N > 65535
#error "Sampler bounds invalid"
#endif
#endif

#endif
