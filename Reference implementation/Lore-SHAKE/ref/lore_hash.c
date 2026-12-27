#include "lore_hash.h"
#include "lore_xof.h"
#include "verify.h"
#include <string.h>

static void expand(uint8_t *out, size_t outlen, uint8_t domain,
                   const uint8_t *in, size_t inlen)
{
    uint8_t header[LORE_FRAME_BYTES];
    keccak_state state;
    lore_frame_header(header, domain, 0, inlen);
    lore_xof_init(&state);
    lore_xof_absorb(&state, LORE_XOF_RATE, header, sizeof header);
    lore_xof_absorb(&state, LORE_XOF_RATE, in, inlen);
    lore_xof_finalize(&state, LORE_XOF_RATE);
    lore_xof_squeeze(out, outlen, &state, LORE_XOF_RATE);
    lore_memzero(&state, sizeof state);
}

void lore_hash_h(uint8_t out[LORE_HASHBYTES], uint8_t domain,
                 const uint8_t *in, size_t inlen)
{
    expand(out, LORE_HASHBYTES, domain, in, inlen);
}

void lore_hash_g(uint8_t out[2 * LORE_SYMBYTES],
                 const uint8_t *in, size_t inlen)
{
    expand(out, 2 * LORE_SYMBYTES, LORE_DOMAIN_G, in, inlen);
}

void lore_kdf(uint8_t out[LORE_SYMBYTES], const uint8_t *in, size_t inlen)
{
    expand(out, LORE_SYMBYTES, LORE_DOMAIN_KDF, in, inlen);
}

void lore_expand_seed(uint8_t out[2 * LORE_SYMBYTES],
                      const uint8_t seed[LORE_SYMBYTES])
{
    expand(out, 2 * LORE_SYMBYTES, LORE_DOMAIN_KEYGEN, seed, LORE_SYMBYTES);
}
