#ifndef LORE_V6_SAMPLER_H
#define LORE_V6_SAMPLER_H

#include "encoding.h"
#include "verify.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef LORE_BACKEND_SM3
#include "lore_sm3_wrapper.h"
#else
#include "lore_xof.h"
#endif

typedef uint32_t sample_word;
enum { SAMPLE_WINDOW = LORE_LEVEL == 1 ? 9 : LORE_LEVEL == 2 ? 17 :
                       LORE_LEVEL == 3 ? 27 : 35 };

enum {
    V6_SECRET_N = LORE_K * LORE_N,
    SAMPLE_WORDS = LORE_K_SECRET_WEIGHT + SAMPLE_WINDOW - 1,
    V6_SAMPLE_BYTES = SAMPLE_WORDS * sizeof(sample_word),
    V6_DOMAIN_SK = 19,
    V6_DOMAIN_R = 20
};

_Static_assert(V6_SECRET_N % 8 == 0, "secret length must be a multiple of 8");

static inline void v6_random_bytes(unsigned char *out, size_t n, const unsigned char *seed,
                            unsigned char role, uint64_t attempt)
{
    unsigned char input[LORE_SYMBYTES + 8];
    size_t inlen = LORE_SYMBYTES + (role == V6_DOMAIN_SK ? 8u : 0u);
    memcpy(input, seed, LORE_SYMBYTES);
    for (unsigned i = 0; i < 8; ++i) {
        input[LORE_SYMBYTES + i] = (unsigned char)(attempt >> (8u * i));
    }
#ifdef LORE_BACKEND_SM3
    if (lore_sm3_xof_read(out, n, 0, role, 0, input, inlen) != 0) {
        abort();
    }
#else
    unsigned char header[LORE_FRAME_BYTES];
    keccak_state state;
    lore_frame_header(header, role, 0, inlen);
    lore_xof_init(&state);
    lore_xof_absorb(&state, LORE_XOF_RATE, header, sizeof header);
    lore_xof_absorb(&state, LORE_XOF_RATE, input, inlen);
    lore_xof_finalize(&state, LORE_XOF_RATE);
    lore_xof_squeeze(out, n, &state, LORE_XOF_RATE);
    lore_memzero(&state, sizeof state);
#endif
    lore_memzero(input, sizeof input);
}

/* High half of a word times a public bound of at most 2048. */
static inline unsigned sample_high(sample_word x, uint32_t bound)
{
    return (unsigned)(((uint64_t)x * bound) >> 32);
}

/* At step i the next word is i + skipped. Scan every possible offset
 * in reverse so that the earliest admissible word wins. Exhaustion sets
 * skipped to SAMPLE_WINDOW permanently and leaves all later swaps idle. */
static inline void sample_indices(uint16_t *draws, const unsigned char *bytes)
{
    /* Extra local zeros permit a full last vector load. Offsets past
     * the window cannot beat the sentinel, even for threshold zero. */
    sample_word pool[SAMPLE_WORDS+7] = {0};
    for (unsigned i = 0; i < SAMPLE_WORDS; ++i) {
        sample_word x = 0;
        for (unsigned j = 0; j < sizeof x; ++j)
            x |= (sample_word)bytes[i*sizeof x+j] << (8*j);
        pool[i] = x;
    }
    unsigned skipped = 0;
    for (unsigned i = 0; i < LORE_K_SECRET_WEIGHT; ++i) {
        uint32_t bound = V6_SECRET_N - i;
        sample_word threshold = (0 - (sample_word)bound) % bound;
#ifdef __AVX2__
        /* Score = offset || candidate. A lane-wise unsigned minimum
         * selects the first acceptable word without indexed loads. */
        __m256i best = _mm256_set1_epi32(SAMPLE_WINDOW << 16);
        __m256i off = _mm256_setr_epi32(0,1,2,3,4,5,6,7);
        __m256i b = _mm256_set1_epi32((int)bound);
        __m256i t = _mm256_set1_epi32((int)threshold);
        __m256i cursor = _mm256_set1_epi32((int)skipped);
        for (unsigned j = 0; j < SAMPLE_WINDOW; j += 8) {
            __m256i x = _mm256_loadu_si256((const __m256i *)(pool+i+j));
            __m256i even = _mm256_mul_epu32(x, b);
            __m256i odd = _mm256_mul_epu32(_mm256_srli_epi64(x,32), b);
            __m256i lo = _mm256_blend_epi32(even, _mm256_slli_epi64(odd,32), 0xaa);
            __m256i hi = _mm256_blend_epi32(_mm256_srli_epi64(even,32), odd, 0xaa);
            __m256i ok = _mm256_cmpeq_epi32(_mm256_min_epu32(lo,t), t);
            ok = _mm256_andnot_si256(_mm256_cmpgt_epi32(cursor,off), ok);
            __m256i score = _mm256_or_si256(_mm256_slli_epi32(off,16), hi);
            best = _mm256_min_epu32(best, _mm256_blendv_epi8(best,score,ok));
            off = _mm256_add_epi32(off, _mm256_set1_epi32(8));
        }
        __m128i m = _mm_min_epu32(_mm256_castsi256_si128(best),
                                  _mm256_extracti128_si256(best,1));
        m = _mm_min_epu32(m, _mm_shuffle_epi32(m,0x4e));
        m = _mm_min_epu32(m, _mm_shuffle_epi32(m,0xb1));
        uint32_t result = (uint32_t)_mm_cvtsi128_si32(m);
        skipped = result >> 16;
        draws[i] = (uint16_t)(i + (result & 65535u));
#else
        unsigned next = SAMPLE_WINDOW;
        sample_word chosen = 0;
        for (unsigned j = SAMPLE_WINDOW; j-- != 0;) {
            sample_word x = pool[i+j];
            unsigned ok = (j >= skipped) & (x * bound >= threshold);
            sample_word mask = 0 - (sample_word)ok;
            chosen ^= (chosen ^ x) & mask;
            next ^= (next ^ j) & (unsigned)mask;
        }
        draws[i] = (uint16_t)(i + sample_high(chosen, bound));
        skipped = next;
#endif
    }
    lore_memzero(pool, sizeof pool);
}

/* Constant-time partial Fisher-Yates shuffle packed 8 coefficients per word. */
static inline void v6_reverse_shuffle(uint64_t words[V6_SECRET_N / 8], const uint16_t *draws)
{
    static const unsigned end[] = {
        0, LORE_K_SECRET_M2, LORE_K_SECRET_M2 + LORE_K_SECRET_M1,
        LORE_K_SECRET_M2 + LORE_K_SECRET_M1 + LORE_K_SECRET_P1,
        LORE_K_SECRET_WEIGHT
    };
    static const int8_t values[] = { -2, -1, 1, 2 };

    memset(words, 0, (V6_SECRET_N / 8u) * sizeof(*words));
    for (unsigned type = 0; type < 4; ++type) {
        uint8_t byte = (uint8_t)values[type];
        for (unsigned i = end[type]; i < end[type + 1]; ++i) {
            words[i >> 3] |= (uint64_t)byte << ((i & 7u) << 3);
        }
    }

#ifdef __AVX2__
    _Static_assert((V6_SECRET_N % 32) == 0, "AVX2 shuffle requires multiple of 32");
    uint8_t *lanes = (uint8_t *)words;
    const __m256i idx_vec = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
        16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31);

    for (unsigned i = LORE_K_SECRET_WEIGHT; i-- != 0;) {
        uint16_t draw = draws[i];
        unsigned vi = i >> 5;
        unsigned vt = (unsigned)(draw >> 5);
        uint8_t before = lanes[i];
        __m256i before32 = _mm256_set1_epi8((char)before);
        __m256i lane_mask = _mm256_cmpeq_epi8(idx_vec, _mm256_set1_epi8((char)(draw & 31u)));
        __m256i vt_vec = _mm256_set1_epi32((int)vt);
        __m256i sel_vec = _mm256_setzero_si256();

        for (unsigned v = vi; v < V6_SECRET_N / 32u; ++v) {
            __m256i vmask = _mm256_cmpeq_epi32(_mm256_set1_epi32((int)v), vt_vec);
            __m256i mask = _mm256_and_si256(vmask, lane_mask);
            __m256i cur = _mm256_loadu_si256((const __m256i *)(lanes + 32u * v));
            sel_vec = _mm256_or_si256(sel_vec, _mm256_and_si256(cur, mask));
            __m256i upd = _mm256_xor_si256(cur, _mm256_and_si256(_mm256_xor_si256(cur, before32), mask));
            _mm256_storeu_si256((__m256i *)(lanes + 32u * v), upd);
        }

        __m128i x128 = _mm_or_si128(_mm256_castsi256_si128(sel_vec),
                                    _mm256_extracti128_si256(sel_vec, 1));
        uint64_t x64 = (uint64_t)_mm_cvtsi128_si64(x128) |
                       (uint64_t)_mm_cvtsi128_si64(_mm_srli_si128(x128, 8));
        uint32_t x32 = (uint32_t)(x64 | (x64 >> 32));
        uint16_t x16 = (uint16_t)(x32 | (x32 >> 16));
        lanes[i] = (uint8_t)(x16 | (x16 >> 8));
    }
#else
    for (unsigned i = LORE_K_SECRET_WEIGHT; i-- != 0;) {
        uint16_t draw = draws[i];
        unsigned wi = i >> 3;
        unsigned si = (i & 7u) << 3;
        uint8_t before = (uint8_t)(words[wi] >> si);
        uint64_t before8 = (uint64_t)before * UINT64_C(0x0101010101010101);

        unsigned wt = (unsigned)(draw >> 3);
        unsigned st = (unsigned)((draw & 7u) << 3);
        uint64_t lane_mask = UINT64_C(0xFF) << st;
        uint64_t sel_word = 0;

        for (unsigned w = wi; w < V6_SECRET_N / 8u; ++w) {
            uint64_t wmask = (uint64_t)0 - (uint64_t)(w == wt);
            uint64_t mask = wmask & lane_mask;
            uint64_t cur = words[w];
            sel_word |= cur & mask;
            words[w] = cur ^ ((cur ^ before8) & mask);
        }

        uint8_t selected = (uint8_t)(sel_word >> st);
        uint64_t imask = UINT64_C(0xFF) << si;
        words[wi] = (words[wi] & ~imask) | ((uint64_t)selected << si);
    }
#endif
}

static inline void v6_sample_from_bytes(poly_crt_vec *out, const unsigned char *bytes)
{
    uint64_t words[V6_SECRET_N / 8];
    uint16_t draws[LORE_K_SECRET_WEIGHT];
    sample_indices(draws, bytes);
    v6_reverse_shuffle(words, draws);
    lore_memzero(draws, sizeof draws);

    for (unsigned a = 0; a < LORE_K; ++a) {
        for (unsigned j = 0; j < LORE_N; ++j) {
            unsigned idx = a * LORE_N + j;
            int16_t val = (int16_t)(int8_t)(uint8_t)(words[idx >> 3] >> ((idx & 7u) << 3));
            out->vec[a].t_poly.coeffs[j] = val;
            out->vec[a].q_poly.coeffs[j] = val;
        }
    }
    lore_memzero(words, sizeof words);
}

static inline void v6_population(poly_crt_vec *out, const unsigned char *seed,
                                 unsigned char role, uint64_t attempt)
{
    unsigned char bytes[V6_SAMPLE_BYTES];
    v6_random_bytes(bytes, sizeof bytes, seed, role, attempt);
    v6_sample_from_bytes(out, bytes);
    lore_memzero(bytes, sizeof bytes);
}

static inline void v6_sample_s(poly_crt_vec *out, const unsigned char *seed)
{
    for (uint64_t attempt = 0;; ++attempt) {
        v6_population(out, seed, V6_DOMAIN_SK, attempt);
        if (f_spectral(out)) {
            return;
        }
        if (attempt == UINT64_MAX) {
            abort();
        }
    }
}

static inline void v6_sample_r(poly_crt_vec *out, const unsigned char *seed)
{
    v6_population(out, seed, V6_DOMAIN_R, 0);
}

#endif
