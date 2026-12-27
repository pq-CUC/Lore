#include "pke.h"
#include "indcpa.h"
#include "randombytes.h"
#include "verify.h"
#include "api.h"

int crypto_pke_keypair(unsigned char *pk, unsigned char *sk)
{
    indcpa_keypair(pk, sk);
    return 0;
}

int crypto_pke_encrypt(unsigned char *ct,
                       const unsigned char *m,
                       unsigned long long mlen,
                       const unsigned char *pk)
{
    if (mlen != LORE_MSG_BYTES) {
        return -1;
    }

    unsigned char coins[LORE_SYMBYTES];
    randombytes(coins, LORE_SYMBYTES);
    int status = indcpa_enc(ct, m, pk, coins);
    lore_memzero(coins, sizeof coins);
    return status;
}

int crypto_pke_decrypt(unsigned char *m,
                       unsigned long long *mlen,
                       const unsigned char *ct,
                       const unsigned char *sk)
{
    if (indcpa_dec(m, ct, sk)) {
        *mlen = 0;
        return -1;
    }
    *mlen = LORE_MSG_BYTES;
    return 0;
}
