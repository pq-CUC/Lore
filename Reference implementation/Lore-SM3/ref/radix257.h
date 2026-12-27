#ifndef LORE_RADIX257_H
#define LORE_RADIX257_H

#include <stdint.h>
#include <string.h>

#define RADIX257_BLOCK 177
#if defined(__SIZEOF_INT128__)
__extension__ typedef unsigned __int128 radix257_wide;
enum { R257_BYTES = 7, R257_DIGITS = 7 };

/* Divide w = hi*2^56 + lo by D = 257^7 with hi < D.
 * Estimate floor(w/D) using the high 64 bits of
 * floor(w/2^55) * floor(2^119/D). The loss is less than
 * 2^55/D + 2*D/2^64 < 1. Thus q needs at most one increment.
 * The residual is below 2*D, so its low 64 bits suffice. */
static inline uint64_t radix257_divstep(uint64_t hi, uint64_t *limb)
{
    const uint64_t d = UINT64_C(74051159531521793);
    const uint64_t inv = (uint64_t)(((radix257_wide)1 << 119) / d);
    uint64_t top = (hi << 1) | (*limb >> 55);
    uint64_t q = (uint64_t)(((radix257_wide)top * inv) >> 64);
    uint64_t rem = ((hi << 56) | *limb) - q*d;
    uint64_t fix = rem >= d;
    *limb = q + fix;
    return rem - (d & (0u - fix));
}
#else
typedef uint64_t radix257_wide;
enum { R257_BYTES = 4, R257_DIGITS = 3 };

static inline uint64_t radix257_divstep(uint64_t hi, uint64_t *limb)
{
    uint64_t w = (hi << 32) | *limb;
    *limb = w / UINT32_C(16974593);
    return w % UINT32_C(16974593);
}
#endif

enum { R257_BITS = 8 * R257_BYTES, RADIX257_LIMBS = RADIX257_BLOCK / R257_BYTES + 1 };

/* Process the highest group of digits first. */
static inline void radix257_pack(unsigned char out[LORE_Q_PACKED_BYTES],
                          const poly_crt_vec *value)
{
    const unsigned total = LORE_K * LORE_N;
    memset(out, 0, LORE_Q_PACKED_BYTES);
    for (unsigned first = 0, bit = 0; first < total; bit += 8 * RADIX257_BLOCK + 1) {
        unsigned count = total - first;
        if (count > RADIX257_BLOCK) count = RADIX257_BLOCK;
        uint64_t x[RADIX257_LIMBS] = {0};
        for (unsigned left = count; left != 0;) {
            unsigned take = left % R257_DIGITS;
            if (take == 0) take = R257_DIGITS;
            uint64_t base = 1;
            uint64_t carry = 0;
            for (unsigned j = 0; j < take; ++j) {
                unsigned at = first + --left;
                int32_t digit = value->vec[at / LORE_N].q_poly.coeffs[at % LORE_N] % 257;
                digit += (digit < 0) * 257;
                carry = carry * 257 + (uint32_t)digit;
                base *= 257;
            }
            unsigned limbs = (count - left) / R257_BYTES + 1;
            for (unsigned j = 0; j < limbs; ++j) {
                radix257_wide t = (radix257_wide)x[j] * base + carry;
                x[j] = (uint64_t)t & ((UINT64_C(1) << R257_BITS) - 1);
                carry = (uint64_t)(t >> R257_BITS);
            }
        }
        /* Emit count full bytes and one high bit, without block padding. */
        for (unsigned j = 0; j <= count; ++j) {
            unsigned byte = (x[j / R257_BYTES] >> (8 * (j % R257_BYTES))) & (j == count ? 1u : 255u);
            unsigned at = bit / 8 + j;
            unsigned shift = bit % 8;
            out[at] |= (unsigned char)(byte << shift);
            if (j != count && shift != 0)
                out[at + 1] |= (unsigned char)(byte >> (8 - shift));
        }
        first += count;
    }
}

/* After extracting exactly count digits, a nonzero quotient is out of range. */
static inline int radix257_unpack(poly_crt_vec *value, const unsigned char in[LORE_Q_PACKED_BYTES])
{
    const unsigned total = LORE_K * LORE_N;
    const unsigned used = (total + RADIX257_BLOCK - 1) / RADIX257_BLOCK;
    uint64_t invalid = 0;
    if (used % 8 != 0)
        invalid = in[LORE_Q_PACKED_BYTES - 1] >> (used % 8);

    for (unsigned first = 0, bit = 0; first < total; bit += 8 * RADIX257_BLOCK + 1) {
        unsigned count = total - first;
        if (count > RADIX257_BLOCK) count = RADIX257_BLOCK;
        unsigned limbs = count / R257_BYTES + 1;
        uint64_t x[RADIX257_LIMBS] = {0};
        for (unsigned j = 0; j <= count; ++j) {
            unsigned at = bit / 8 + j;
            unsigned shift = bit % 8;
            unsigned byte = in[at] >> shift;
            if (j != count && shift != 0)
                byte |= (unsigned)in[at + 1] << (8 - shift);
            x[j / R257_BYTES] |= (uint64_t)(byte & (j == count ? 1u : 255u)) << (8 * (j % R257_BYTES));
        }
        for (unsigned j = 0; j < count;) {
            uint64_t carry = 0;
            for (unsigned i = (count - j) / R257_BYTES + 1; i-- != 0;)
                carry = radix257_divstep(carry, &x[i]);
            unsigned take = count - j;
            if (take > R257_DIGITS) take = R257_DIGITS;
            for (unsigned d = 0; d < take; ++d) {
                unsigned at = first + j++;
                unsigned digit = (unsigned)(carry % 257);
                carry /= 257;
                value->vec[at / LORE_N].q_poly.coeffs[at % LORE_N] = (int16_t)digit;
            }
            invalid |= carry;
        }
        for (unsigned j = 0; j < limbs; ++j) invalid |= x[j];
        first += count;
    }
    return invalid != 0 ? -1 : 0;
}

#endif
