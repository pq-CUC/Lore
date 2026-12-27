#ifndef LORE_XOF_H
#define LORE_XOF_H

#include "fips202.h"

/* Keccak-f[1600], 24 rounds, SHAKE suffix 0x1f. The 384/512-bit
 * instances extend the family; they are not FIPS 202 SHAKE functions. */
#if LORE_LEVEL == 3
#define LORE_XOF_RATE 104
#elif LORE_LEVEL == 4
#define LORE_XOF_RATE 72
#else
#define LORE_XOF_RATE SHAKE256_RATE
#endif

#if LORE_LEVEL == 1
#define XOF_BLOCKBYTES SHAKE128_RATE
#else
#define XOF_BLOCKBYTES LORE_XOF_RATE
#endif

#define lore_xof_init LORE_NAMESPACE(keccak_xof_init)
#define lore_xof_absorb LORE_NAMESPACE(keccak_xof_absorb)
#define lore_xof_finalize LORE_NAMESPACE(keccak_xof_finalize)
#define lore_xof_squeeze LORE_NAMESPACE(keccak_xof_squeeze)
#define lore_xof LORE_NAMESPACE(keccak_xof)
#ifdef __AVX2__
#define lore_xof_4x LORE_NAMESPACE(keccak_xof_4x)
#define lore_xof_4x_varlen LORE_NAMESPACE(keccak_xof_4x_varlen)
void lore_xof_4x(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                 size_t outlen,
                 const uint8_t *in0, const uint8_t *in1,
                 const uint8_t *in2, const uint8_t *in3,
                 size_t inlen, unsigned int rate);
void lore_xof_4x_varlen(uint8_t *out[4], const size_t outlen[4],
                        const uint8_t *in[4], size_t inlen,
                        unsigned int rate);
#endif

void lore_xof_init(keccak_state *state);
void lore_xof_absorb(keccak_state *state, unsigned int rate,
                     const uint8_t *in, size_t inlen);
void lore_xof_finalize(keccak_state *state, unsigned int rate);
void lore_xof_squeeze(uint8_t *out, size_t outlen, keccak_state *state,
                      unsigned int rate);
void lore_xof(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen,
               unsigned int rate);

#endif
