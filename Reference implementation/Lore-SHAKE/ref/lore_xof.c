#include "lore_xof.h"
#include "verify.h"
#include <stdlib.h>
#include <string.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif

/* Include fips202.c directly so extended Keccak rates reuse its static sponge
 * helpers without modifying the upstream file. Do not compile fips202.c separately. */
#include "fips202.c"

static void check_rate(unsigned int rate)
{
    if (rate != 72 && rate != 104 && rate != 136 && rate != 168) {
        abort();
    }
}

void lore_xof_init(keccak_state *state)
{
    keccak_init(state->s);
    state->pos = 0;
}

void lore_xof_absorb(keccak_state *state, unsigned int rate,
                     const uint8_t *in, size_t inlen)
{
    check_rate(rate);
    state->pos = keccak_absorb(state->s, state->pos, rate, in, inlen);
}

void lore_xof_finalize(keccak_state *state, unsigned int rate)
{
    check_rate(rate);
    keccak_finalize(state->s, state->pos, rate, 0x1f);
    state->pos = rate;
}

void lore_xof_squeeze(uint8_t *out, size_t outlen, keccak_state *state,
                      unsigned int rate)
{
    check_rate(rate);
    state->pos = keccak_squeeze(out, outlen, state->s, state->pos, rate);
}

void lore_xof(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen,
              unsigned int rate)
{
    keccak_state state;
    lore_xof_init(&state);
    lore_xof_absorb(&state, rate, in, inlen);
    lore_xof_finalize(&state, rate);
    lore_xof_squeeze(out, outlen, &state, rate);
    lore_memzero(&state, sizeof state);
}

#ifdef __AVX2__
static inline __m256i rotl64_x4(__m256i x, int n)
{
    return _mm256_or_si256(_mm256_slli_epi64(x, n), _mm256_srli_epi64(x, 64 - n));
}

#define KECCAK_CHI_ROW(out0, out1, out2, out3, out4, b0, b1, b2, b3, b4) \
    do {                                                                 \
        out0 = _mm256_xor_si256(b0, _mm256_andnot_si256(b1, b2));        \
        out1 = _mm256_xor_si256(b1, _mm256_andnot_si256(b2, b3));        \
        out2 = _mm256_xor_si256(b2, _mm256_andnot_si256(b3, b4));        \
        out3 = _mm256_xor_si256(b3, _mm256_andnot_si256(b4, b0));        \
        out4 = _mm256_xor_si256(b4, _mm256_andnot_si256(b0, b1));        \
    } while (0)

#define KECCAK_ROUND_X4(dst, src, rc)                                                    \
    do {                                                                                 \
        __m256i C0 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256((src)[0], (src)[5]), \
                     _mm256_xor_si256((src)[10], (src)[15])), (src)[20]);                \
        __m256i C1 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256((src)[1], (src)[6]), \
                     _mm256_xor_si256((src)[11], (src)[16])), (src)[21]);                \
        __m256i C2 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256((src)[2], (src)[7]), \
                     _mm256_xor_si256((src)[12], (src)[17])), (src)[22]);                \
        __m256i C3 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256((src)[3], (src)[8]), \
                     _mm256_xor_si256((src)[13], (src)[18])), (src)[23]);                \
        __m256i C4 = _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256((src)[4], (src)[9]), \
                     _mm256_xor_si256((src)[14], (src)[19])), (src)[24]);                \
        __m256i D0 = _mm256_xor_si256(C4, rotl64_x4(C1, 1));                             \
        __m256i D1 = _mm256_xor_si256(C0, rotl64_x4(C2, 1));                             \
        __m256i D2 = _mm256_xor_si256(C1, rotl64_x4(C3, 1));                             \
        __m256i D3 = _mm256_xor_si256(C2, rotl64_x4(C4, 1));                             \
        __m256i D4 = _mm256_xor_si256(C3, rotl64_x4(C0, 1));                             \
        __m256i b0, b1, b2, b3, b4;                                                      \
        b0 = _mm256_xor_si256((src)[0], D0);                                             \
        b1 = rotl64_x4(_mm256_xor_si256((src)[6], D1), 44);                              \
        b2 = rotl64_x4(_mm256_xor_si256((src)[12], D2), 43);                             \
        b3 = rotl64_x4(_mm256_xor_si256((src)[18], D3), 21);                             \
        b4 = rotl64_x4(_mm256_xor_si256((src)[24], D4), 14);                             \
        KECCAK_CHI_ROW((dst)[0], (dst)[1], (dst)[2], (dst)[3], (dst)[4], b0, b1, b2, b3, b4); \
        (dst)[0] = _mm256_xor_si256((dst)[0], _mm256_set1_epi64x((long long)(rc)));      \
        b0 = rotl64_x4(_mm256_xor_si256((src)[3], D3), 28);                              \
        b1 = rotl64_x4(_mm256_xor_si256((src)[9], D4), 20);                              \
        b2 = rotl64_x4(_mm256_xor_si256((src)[10], D0), 3);                              \
        b3 = rotl64_x4(_mm256_xor_si256((src)[16], D1), 45);                             \
        b4 = rotl64_x4(_mm256_xor_si256((src)[22], D2), 61);                             \
        KECCAK_CHI_ROW((dst)[5], (dst)[6], (dst)[7], (dst)[8], (dst)[9], b0, b1, b2, b3, b4); \
        b0 = rotl64_x4(_mm256_xor_si256((src)[1], D1), 1);                               \
        b1 = rotl64_x4(_mm256_xor_si256((src)[7], D2), 6);                               \
        b2 = rotl64_x4(_mm256_xor_si256((src)[13], D3), 25);                             \
        b3 = rotl64_x4(_mm256_xor_si256((src)[19], D4), 8);                              \
        b4 = rotl64_x4(_mm256_xor_si256((src)[20], D0), 18);                             \
        KECCAK_CHI_ROW((dst)[10], (dst)[11], (dst)[12], (dst)[13], (dst)[14], b0, b1, b2, b3, b4); \
        b0 = rotl64_x4(_mm256_xor_si256((src)[4], D4), 27);                              \
        b1 = rotl64_x4(_mm256_xor_si256((src)[5], D0), 36);                              \
        b2 = rotl64_x4(_mm256_xor_si256((src)[11], D1), 10);                             \
        b3 = rotl64_x4(_mm256_xor_si256((src)[17], D2), 15);                             \
        b4 = rotl64_x4(_mm256_xor_si256((src)[23], D3), 56);                             \
        KECCAK_CHI_ROW((dst)[15], (dst)[16], (dst)[17], (dst)[18], (dst)[19], b0, b1, b2, b3, b4); \
        b0 = rotl64_x4(_mm256_xor_si256((src)[2], D2), 62);                              \
        b1 = rotl64_x4(_mm256_xor_si256((src)[8], D3), 55);                              \
        b2 = rotl64_x4(_mm256_xor_si256((src)[14], D4), 39);                             \
        b3 = rotl64_x4(_mm256_xor_si256((src)[15], D0), 41);                             \
        b4 = rotl64_x4(_mm256_xor_si256((src)[21], D1), 2);                              \
        KECCAK_CHI_ROW((dst)[20], (dst)[21], (dst)[22], (dst)[23], (dst)[24], b0, b1, b2, b3, b4); \
    } while (0)

static void keccak_f1600_x4(__m256i s[25], __m256i t[25])
{
    for (unsigned int round = 0; round < NROUNDS; round += 2u) {
        KECCAK_ROUND_X4(t, s, KeccakF_RoundConstants[round]);
        KECCAK_ROUND_X4(s, t, KeccakF_RoundConstants[round + 1u]);
    }
}

#undef KECCAK_ROUND_X4
#undef KECCAK_CHI_ROW

void lore_xof_4x(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                 size_t outlen,
                 const uint8_t *in0, const uint8_t *in1,
                 const uint8_t *in2, const uint8_t *in3,
                 size_t inlen, unsigned int rate)
{
    check_rate(rate);
    const unsigned int rwords = rate / 8u;
    __m256i s[25], t[25];
    uint8_t tail[4][168];
    uint64_t lane_out[4];

    for (unsigned int i = 0; i < 25u; ++i) {
        s[i] = _mm256_setzero_si256();
    }

    size_t pos = 0;
    while (inlen - pos >= rate) {
        for (unsigned int i = 0; i < rwords; ++i) {
            __m256i w = _mm256_setr_epi64x(
                (long long)load64(in0 + pos + 8u * i),
                (long long)load64(in1 + pos + 8u * i),
                (long long)load64(in2 + pos + 8u * i),
                (long long)load64(in3 + pos + 8u * i));
            s[i] = _mm256_xor_si256(s[i], w);
        }
        keccak_f1600_x4(s, t);
        pos += rate;
    }

    const size_t rem = inlen - pos;
    memset(tail, 0, sizeof tail);
    if (rem != 0u) {
        memcpy(tail[0], in0 + pos, rem);
        memcpy(tail[1], in1 + pos, rem);
        memcpy(tail[2], in2 + pos, rem);
        memcpy(tail[3], in3 + pos, rem);
    }
    for (unsigned int k = 0; k < 4u; ++k) {
        tail[k][rem] ^= 0x1fu;
        tail[k][rate - 1u] ^= 0x80u;
    }
    for (unsigned int i = 0; i < rwords; ++i) {
        __m256i w = _mm256_setr_epi64x(
            (long long)load64(tail[0] + 8u * i),
            (long long)load64(tail[1] + 8u * i),
            (long long)load64(tail[2] + 8u * i),
            (long long)load64(tail[3] + 8u * i));
        s[i] = _mm256_xor_si256(s[i], w);
    }

    size_t written = 0;
    while (written < outlen) {
        keccak_f1600_x4(s, t);
        size_t take = outlen - written;
        if (take > rate) {
            take = rate;
        }
        unsigned int full_words = (unsigned int)(take / 8u);
        for (unsigned int i = 0; i < full_words; ++i) {
            _mm256_storeu_si256((__m256i *)lane_out, s[i]);
            store64(out0 + written + 8u * i, lane_out[0]);
            store64(out1 + written + 8u * i, lane_out[1]);
            store64(out2 + written + 8u * i, lane_out[2]);
            store64(out3 + written + 8u * i, lane_out[3]);
        }
        if ((take % 8u) != 0u) {
            uint8_t tmp[4][8];
            _mm256_storeu_si256((__m256i *)lane_out, s[full_words]);
            for (unsigned int k = 0; k < 4u; ++k) {
                store64(tmp[k], lane_out[k]);
            }
            size_t tail_bytes = take % 8u;
            memcpy(out0 + written + 8u * full_words, tmp[0], tail_bytes);
            memcpy(out1 + written + 8u * full_words, tmp[1], tail_bytes);
            memcpy(out2 + written + 8u * full_words, tmp[2], tail_bytes);
            memcpy(out3 + written + 8u * full_words, tmp[3], tail_bytes);
            lore_memzero(tmp, sizeof tmp);
        }
        written += take;
    }

    lore_memzero(s, sizeof s);
    lore_memzero(t, sizeof t);
    lore_memzero(tail, sizeof tail);
    lore_memzero(lane_out, sizeof lane_out);
}

void lore_xof_4x_varlen(uint8_t *out[4], const size_t outlen[4],
                        const uint8_t *in[4], size_t inlen,
                        unsigned int rate)
{
    check_rate(rate);
    const unsigned int rwords = rate / 8u;
    __m256i s[25], t[25];
    uint8_t tail[4][168];
    uint64_t block_words[21][4];
    uint64_t lane_out[4];
    size_t written[4] = { 0, 0, 0, 0 };
    const uint8_t *src[4];

    for (unsigned int k = 0; k < 4u; ++k) {
        src[k] = (in[k] != NULL) ? in[k] : in[0];
    }
    for (unsigned int i = 0; i < 25u; ++i) {
        s[i] = _mm256_setzero_si256();
    }

    size_t pos = 0;
    while (inlen - pos >= rate) {
        for (unsigned int i = 0; i < rwords; ++i) {
            __m256i w = _mm256_setr_epi64x(
                (long long)load64(src[0] + pos + 8u * i),
                (long long)load64(src[1] + pos + 8u * i),
                (long long)load64(src[2] + pos + 8u * i),
                (long long)load64(src[3] + pos + 8u * i));
            s[i] = _mm256_xor_si256(s[i], w);
        }
        keccak_f1600_x4(s, t);
        pos += rate;
    }

    const size_t rem = inlen - pos;
    memset(tail, 0, sizeof tail);
    if (rem != 0u) {
        for (unsigned int k = 0; k < 4u; ++k) {
            memcpy(tail[k], src[k] + pos, rem);
        }
    }
    for (unsigned int k = 0; k < 4u; ++k) {
        tail[k][rem] ^= 0x1fu;
        tail[k][rate - 1u] ^= 0x80u;
    }
    for (unsigned int i = 0; i < rwords; ++i) {
        __m256i w = _mm256_setr_epi64x(
            (long long)load64(tail[0] + 8u * i),
            (long long)load64(tail[1] + 8u * i),
            (long long)load64(tail[2] + 8u * i),
            (long long)load64(tail[3] + 8u * i));
        s[i] = _mm256_xor_si256(s[i], w);
    }

    for (;;) {
        unsigned int active = 0;
        unsigned int solo = 0;
        size_t max_take = 0;
        for (unsigned int k = 0; k < 4u; ++k) {
            if (written[k] < outlen[k]) {
                size_t tk = outlen[k] - written[k];
                if (tk > rate) {
                    tk = rate;
                }
                if (tk > max_take) {
                    max_take = tk;
                }
                solo = k;
                ++active;
            }
        }
        if (active == 0u) {
            break;
        }
        if (active == 1u) {
            keccak_state st;
            for (unsigned int i = 0; i < 25u; ++i) {
                _mm256_storeu_si256((__m256i *)lane_out, s[i]);
                st.s[i] = lane_out[solo];
            }
            st.pos = rate;
            lore_xof_squeeze(out[solo] + written[solo],
                             outlen[solo] - written[solo], &st, rate);
            lore_memzero(&st, sizeof st);
            break;
        }

        keccak_f1600_x4(s, t);
        const unsigned int need_words = (unsigned int)((max_take + 7u) / 8u);
        for (unsigned int i = 0; i < need_words; ++i) {
            _mm256_storeu_si256((__m256i *)block_words[i], s[i]);
        }
        for (unsigned int k = 0; k < 4u; ++k) {
            if (written[k] >= outlen[k]) {
                continue;
            }
            size_t tk = outlen[k] - written[k];
            if (tk > rate) {
                tk = rate;
            }
            const unsigned int full_words = (unsigned int)(tk / 8u);
            for (unsigned int i = 0; i < full_words; ++i) {
                store64(out[k] + written[k] + 8u * i, block_words[i][k]);
            }
            if ((tk % 8u) != 0u) {
                uint8_t tmp[8];
                store64(tmp, block_words[full_words][k]);
                memcpy(out[k] + written[k] + 8u * full_words, tmp, tk % 8u);
                lore_memzero(tmp, sizeof tmp);
            }
            written[k] += tk;
        }
    }

    lore_memzero(s, sizeof s);
    lore_memzero(t, sizeof t);
    lore_memzero(tail, sizeof tail);
    lore_memzero(block_words, sizeof block_words);
    lore_memzero(lane_out, sizeof lane_out);
}
#endif
