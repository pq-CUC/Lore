#include <stddef.h>
#include <string.h>
#include "kem.h"
#include "indcpa.h"
#include "symmetric.h"
#include "randombytes.h"
#include "verify.h"
#include "params.h"
#include "lore_hash.h"

int crypto_kem_keypair_derand(unsigned char *pk, unsigned char *sk, const unsigned char *coins)
{
    indcpa_keypair_derand(pk, sk, coins);
    /* sk = sk_indcpa || pk || H(pk) || z */
    unsigned char *sk_rest = sk + LORE_SECRETKEYBYTES;
    memcpy(sk_rest, pk, LORE_PUBLICKEYBYTES);
    sk_rest += LORE_PUBLICKEYBYTES;
    lore_hash_h(sk_rest, LORE_DOMAIN_PUBLIC_KEY, pk, LORE_PUBLICKEYBYTES);
    sk_rest += LORE_HASHBYTES;
    memcpy(sk_rest, coins + LORE_SYMBYTES, LORE_SYMBYTES);
    return 0;
}

int crypto_kem_keypair(unsigned char *pk, unsigned char *sk)
{
    unsigned char coins[2 * LORE_SYMBYTES];
    randombytes(coins, sizeof coins);
    crypto_kem_keypair_derand(pk, sk, coins);
    lore_memzero(coins, sizeof coins);
    return 0;
}

int crypto_kem_enc_derand(unsigned char *ct, unsigned char *ss,
                          const unsigned char *pk, const unsigned char *coins)
{
    unsigned char kr[2 * LORE_SYMBYTES];
    unsigned char buf[2 * LORE_HASHBYTES];

    lore_hash_h(buf, LORE_DOMAIN_MESSAGE, coins, LORE_MSG_BYTES);
    lore_hash_h(buf + LORE_HASHBYTES, LORE_DOMAIN_PUBLIC_KEY, pk, LORE_PUBLICKEYBYTES);
    lore_hash_g(kr, buf, sizeof buf);

    if (indcpa_enc(ct, coins, pk, kr + LORE_SYMBYTES)) {
        memset(ss, 0, LORE_SYMBYTES);
        lore_memzero(kr, sizeof kr);
        lore_memzero(buf, sizeof buf);
        return -1;
    }

    unsigned char kdf_buf[LORE_SYMBYTES + LORE_HASHBYTES];
    memcpy(kdf_buf, kr, LORE_SYMBYTES);
    lore_hash_h(kdf_buf + LORE_SYMBYTES, LORE_DOMAIN_CIPHERTEXT, ct, LORE_CIPHERTEXTBYTES);
    lore_kdf(ss, kdf_buf, sizeof kdf_buf);

    lore_memzero(kr, sizeof kr);
    lore_memzero(buf, sizeof buf);
    lore_memzero(kdf_buf, sizeof kdf_buf);
    return 0;
}

int crypto_kem_enc(unsigned char *ct, unsigned char *ss, const unsigned char *pk)
{
    unsigned char coins[LORE_MSG_BYTES];
    randombytes(coins, sizeof coins);
    int status = crypto_kem_enc_derand(ct, ss, pk, coins);
    lore_memzero(coins, sizeof coins);
    return status;
}

int crypto_kem_dec(unsigned char *ss, const unsigned char *ct, const unsigned char *sk)
{
    unsigned char mu[LORE_MSG_BYTES];
    unsigned char kr[2 * LORE_SYMBYTES];
    unsigned char buf[2 * LORE_HASHBYTES];
    unsigned char ct_cmp[LORE_CIPHERTEXTBYTES];
    unsigned char kdf_buf[LORE_SYMBYTES + LORE_HASHBYTES];

    memset(ct_cmp, 0, sizeof ct_cmp);

    const unsigned char *sk_indcpa = sk;
    const unsigned char *pk = sk + LORE_SECRETKEYBYTES;
    const unsigned char *pkh = pk + LORE_PUBLICKEYBYTES;
    const unsigned char *z = pkh + LORE_HASHBYTES;

    int decode_status = indcpa_dec(mu, ct, sk_indcpa);
    if (decode_status == -1) {
        memset(ss, 0, LORE_SYMBYTES);
        return -1;
    }

    lore_hash_h(buf, LORE_DOMAIN_MESSAGE, mu, LORE_MSG_BYTES);
    memcpy(buf + LORE_HASHBYTES, pkh, LORE_HASHBYTES);
    lore_hash_g(kr, buf, sizeof buf);

    int encode_status = indcpa_enc(ct_cmp, mu, pk, kr + LORE_SYMBYTES);

    unsigned char fail = (unsigned char)((verify(ct, ct_cmp, LORE_CIPHERTEXTBYTES) |
                                          (decode_status != 0) |
                                          (encode_status != 0)) != 0);

    lore_hash_h(kdf_buf + LORE_SYMBYTES, LORE_DOMAIN_CIPHERTEXT, ct, LORE_CIPHERTEXTBYTES);
    memcpy(kdf_buf, kr, LORE_SYMBYTES);
    cmov(kdf_buf, z, LORE_SYMBYTES, fail);
    lore_kdf(ss, kdf_buf, sizeof kdf_buf);

    lore_memzero(mu, sizeof mu);
    lore_memzero(kr, sizeof kr);
    lore_memzero(buf, sizeof buf);
    lore_memzero(ct_cmp, sizeof ct_cmp);
    lore_memzero(kdf_buf, sizeof kdf_buf);
    return 0;
}
