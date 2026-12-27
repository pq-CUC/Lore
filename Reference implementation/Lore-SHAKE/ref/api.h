#ifndef API_H
#define API_H

#include "params.h"

#if (LORE_LEVEL == 1)
#define CRYPTO_ALGNAME "LORE-v8-H-L1-G162-128"
#elif (LORE_LEVEL == 2)
#define CRYPTO_ALGNAME "LORE-v8-K-C6-256"
#elif (LORE_LEVEL == 3)
#define CRYPTO_ALGNAME "LORE-v8-K-C6-384"
#elif (LORE_LEVEL == 4)
#define CRYPTO_ALGNAME "LORE-v8-K-C7-L4-512"
#endif

/* KEM API */
#define CRYPTO_SECRETKEYBYTES  LORE_KEM_SECRETKEYBYTES
#define CRYPTO_PUBLICKEYBYTES  LORE_KEM_PUBLICKEYBYTES
#define CRYPTO_CIPHERTEXTBYTES LORE_CIPHERTEXTBYTES
#define CRYPTO_BYTES           LORE_BYTES
#define CRYPTO_KEYPAIRCOINBYTES (2 * LORE_SYMBYTES)
#define CRYPTO_ENCCOINBYTES    LORE_MSG_BYTES

int crypto_kem_keypair_derand(unsigned char *pk, unsigned char *sk, const unsigned char *coins);
int crypto_kem_keypair(unsigned char *pk, unsigned char *sk);

int crypto_kem_enc_derand(unsigned char *ct, unsigned char *ss, const unsigned char *pk, const unsigned char *coins);
int crypto_kem_enc(unsigned char *ct, unsigned char *ss, const unsigned char *pk);

/* Returns -1 and zeroes ss on malformed secret keys. Invalid ciphertexts with a
 * valid key use implicit rejection and return 0. */
int crypto_kem_dec(unsigned char *ss, const unsigned char *ct, const unsigned char *sk);

/* PKE API */
#define CRYPTO_PKE_PUBLICKEYBYTES  LORE_PUBLICKEYBYTES
#define CRYPTO_PKE_SECRETKEYBYTES  LORE_SECRETKEYBYTES
#define CRYPTO_PKE_CIPHERTEXTBYTES LORE_INDCPA_BYTES

int crypto_pke_keypair(unsigned char *pk, unsigned char *sk);
int crypto_pke_encrypt(unsigned char *ct, const unsigned char *m, unsigned long long mlen, const unsigned char *pk);

/* Returns -1, zeroes m, and sets *mlen to 0 on malformed keys or ciphertexts. */
int crypto_pke_decrypt(unsigned char *m, unsigned long long *mlen, const unsigned char *ct, const unsigned char *sk);

#endif
