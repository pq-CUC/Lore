#include "symmetric.h"
#include "verify.h"
#include <limits.h>
#include <stdlib.h>

void xof_absorb(xof_state *s, const uint8_t seed[LORE_SYMBYTES], uint8_t x, uint8_t y)
{
    uint8_t header[LORE_FRAME_BYTES];
    lore_frame_header(header, LORE_DOMAIN_MATRIX, ((uint32_t)x << 8) | y,
                      LORE_SYMBYTES);
    lore_xof_init(s);
    lore_xof_absorb(s, XOF_BLOCKBYTES, header, sizeof header);
    lore_xof_absorb(s, XOF_BLOCKBYTES, seed, LORE_SYMBYTES);
    lore_xof_finalize(s, XOF_BLOCKBYTES);
}

void xof_squeezeblocks(uint8_t *out, size_t outblocks, xof_state *s)
{
    if (outblocks > SIZE_MAX / XOF_BLOCKBYTES) {
        abort();
    }
    lore_xof_squeeze(out, outblocks * XOF_BLOCKBYTES, s, XOF_BLOCKBYTES);
}

void prf(uint8_t *out, size_t outlen, const uint8_t key[LORE_SYMBYTES], uint8_t nonce)
{
    uint8_t header[LORE_FRAME_BYTES];
    keccak_state state;
    lore_frame_header(header, LORE_DOMAIN_SAMPLE, nonce, LORE_SYMBYTES);
    lore_xof_init(&state);
    lore_xof_absorb(&state, LORE_XOF_RATE, header, sizeof header);
    lore_xof_absorb(&state, LORE_XOF_RATE, key, LORE_SYMBYTES);
    lore_xof_finalize(&state, LORE_XOF_RATE);
    lore_xof_squeeze(out, outlen, &state, LORE_XOF_RATE);
    lore_memzero(&state, sizeof state);
}
