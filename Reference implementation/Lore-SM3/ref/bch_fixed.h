#ifndef LORE_BCH_FIXED_H
#define LORE_BCH_FIXED_H

#if LORE_LEVEL > 1
#include "bch_fixed_params.h"
#include "verify.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

_Static_assert(V6_ECC_BITS == LORE_PARITY_BITS, "wrong BCH generator");
#define V6_ECC_WORDS ((V6_ECC_BITS + 31) / 32)
#define V6_ECC_BYTES ((V6_ECC_BITS + 7) / 8)
#define V6_BCH_BYTES (LORE_MSG_BYTES + V6_ECC_BYTES)
#define V6_GF_MASK ((1u << LORE_BCH_M) - 1u)

_Static_assert(8 * V6_BCH_BYTES <= LORE_N, "BCH word exceeds polynomial");

static inline void bch_fixed_clear(void *p, size_t n)
{
    lore_memzero(p, n);
}

static inline uint32_t bch_gf_x(uint32_t a)
{
    return ((a << 1) ^ (V6_GF_PRIM & (0u - (a >> (LORE_BCH_M - 1))))) & V6_GF_MASK;
}

static inline uint32_t bch_gf_mul(uint32_t a, uint32_t b)
{
    uint32_t product = 0;
    for (unsigned j = 0; j < LORE_BCH_M; ++j) {
        product ^= a & (0u - (b & 1u));
        b >>= 1;
        a = bch_gf_x(a);
    }
    return product;
}

/* Systematic encoding, MSB first, with the original shortened-code polynomial. */
static inline void bch_fixed_encode(unsigned char ecc[V6_ECC_BYTES], const unsigned char *msg)
{
    uint32_t rem[V6_ECC_WORDS] = {0};
    for (unsigned i = 0; i < LORE_MSG_BYTES; ++i) {
        for (unsigned j = 8; j-- != 0;) {
            uint32_t feedback = ((rem[V6_ECC_WORDS-1] >> ((V6_ECC_BITS-1) % 32)) ^
                                 (msg[i] >> j)) & 1u;
            uint32_t carry = 0;
            for (unsigned k = 0; k < V6_ECC_WORDS; ++k) {
                uint32_t next = rem[k] >> 31;
                rem[k] = ((rem[k] << 1) | carry) ^ (v6_generator[k] & (0u - feedback));
                carry = next;
            }
        }
    }
    memset(ecc, 0, V6_ECC_BYTES);
    for (unsigned i = 0; i < V6_ECC_BITS; ++i) {
        unsigned exponent = V6_ECC_BITS - 1 - i;
        ecc[i/8] |= (unsigned char)(((rem[exponent/32] >> (exponent % 32)) & 1u)
                                    << (7 - i%8));
    }
    bch_fixed_clear(rem, sizeof rem);
}

/* Public indices only. Subtracting the parity of the received data leaves the
 * same syndromes and reduces the number of bits to scan. */
static inline void bch_fixed_syndromes(uint32_t syn[2*LORE_BCH_T], const unsigned char *word)
{
    unsigned char ecc[V6_ECC_BYTES];
    uint16_t power[V6_GF_MASK];
    uint32_t ecc_mask[V6_ECC_BITS];
    power[0] = 1;
    for (unsigned i = 1; i < V6_GF_MASK; ++i)
        power[i] = (uint16_t)bch_gf_x(power[i-1]);
    bch_fixed_encode(ecc, word);
    for (unsigned i = 0; i < sizeof ecc; ++i)
        ecc[i] ^= word[LORE_MSG_BYTES+i];
    for (unsigned j = 0; j < V6_ECC_BITS; ++j) {
        uint32_t bit = (ecc[j/8] >> (7 - j%8)) & 1u;
        ecc_mask[j] = 0u - bit;
    }
    for (unsigned i = 1; i <= 2*LORE_BCH_T; ++i) {
        if ((i & 1u) == 0) {
            syn[i-1] = bch_gf_mul(syn[i/2-1], syn[i/2-1]);
        } else {
            uint32_t value = 0;
            unsigned exponent = (unsigned)(((uint32_t)(V6_ECC_BITS - 1u) * i) % V6_GF_MASK);
            for (unsigned j = 0; j < V6_ECC_BITS; ++j) {
                value ^= power[exponent] & ecc_mask[j];
                exponent = (exponent >= i) ? (exponent - i) : (exponent + V6_GF_MASK - i);
            }
            syn[i-1] = value;
        }
    }
    bch_fixed_clear(ecc_mask, sizeof ecc_mask);
    bch_fixed_clear(ecc, sizeof ecc);
}

#ifdef __AVX2__
static inline __m256i bch_gf_mul_x16(__m256i a, __m256i b)
{
    const __m256i one = _mm256_set1_epi16(1);
    const __m256i zero = _mm256_setzero_si256();
    const __m256i prim = _mm256_set1_epi16((short)V6_GF_PRIM);
    const __m256i gfmask = _mm256_set1_epi16((short)V6_GF_MASK);
    __m256i prod = zero;
    for (unsigned bit = 0; bit < LORE_BCH_M; ++bit) {
        __m256i m = _mm256_sub_epi16(zero, _mm256_and_si256(b, one));
        prod = _mm256_xor_si256(prod, _mm256_and_si256(a, m));
        b = _mm256_srli_epi16(b, 1);
        __m256i hi = _mm256_sub_epi16(zero, _mm256_srli_epi16(a, LORE_BCH_M - 1));
        a = _mm256_and_si256(
            _mm256_xor_si256(_mm256_slli_epi16(a, 1), _mm256_and_si256(prim, hi)),
            gfmask);
    }
    return prod;
}
#endif

/* Inversionless BM. shifted is X^m B from the ordinary BM recurrence.
 * At every step the stored locator is a nonzero scalar times the monic one. */
static inline unsigned bch_fixed_locator(uint32_t locator[LORE_BCH_T+1], const uint32_t *syn)
{
#ifdef __AVX2__
    enum {
        BCH_LOC_VECS = (LORE_BCH_T + 1 + 15) / 16,
        BCH_LOC_PAD = BCH_LOC_VECS * 16
    };
    uint16_t loc[BCH_LOC_PAD] = {0};
    uint16_t sh[BCH_LOC_PAD] = {0};
    uint16_t old[BCH_LOC_PAD] = {0};
    uint16_t syn_rev[2 * LORE_BCH_T + BCH_LOC_PAD] = {0};
    uint32_t b = 1;
    unsigned degree = 0;
    loc[0] = 1;
    sh[1] = 1;
    for (unsigned k = 0; k < 2 * LORE_BCH_T; ++k) {
        syn_rev[2 * LORE_BCH_T - 1 - k] = (uint16_t)syn[k];
    }
    for (unsigned i = 0; i < 2 * LORE_BCH_T; ++i) {
        const unsigned base = 2 * LORE_BCH_T - 1 - i;
        __m256i acc = _mm256_setzero_si256();
        for (unsigned v = 0; v < BCH_LOC_VECS; ++v) {
            __m256i lv = _mm256_loadu_si256((const __m256i *)(loc + 16u * v));
            __m256i sv = _mm256_loadu_si256((const __m256i *)(syn_rev + base + 16u * v));
            acc = _mm256_xor_si256(acc, bch_gf_mul_x16(lv, sv));
        }
        __m128i d128 = _mm_xor_si128(_mm256_castsi256_si128(acc),
                                     _mm256_extracti128_si256(acc, 1));
        d128 = _mm_xor_si128(d128, _mm_srli_si128(d128, 8));
        d128 = _mm_xor_si128(d128, _mm_srli_si128(d128, 4));
        d128 = _mm_xor_si128(d128, _mm_srli_si128(d128, 2));
        uint32_t d = (uint32_t)(uint16_t)_mm_cvtsi128_si32(d128);
        uint32_t change = 0u - ((d != 0) & (2 * degree <= i));
        __m256i b_vec = _mm256_set1_epi16((short)b);
        __m256i d_vec = _mm256_set1_epi16((short)d);
        for (unsigned v = 0; v < BCH_LOC_VECS; ++v) {
            __m256i ov = _mm256_loadu_si256((const __m256i *)(loc + 16u * v));
            __m256i sv = _mm256_loadu_si256((const __m256i *)(sh + 16u * v));
            _mm256_storeu_si256((__m256i *)(old + 16u * v), ov);
            __m256i nv = _mm256_xor_si256(bch_gf_mul_x16(b_vec, ov),
                                          bch_gf_mul_x16(d_vec, sv));
            _mm256_storeu_si256((__m256i *)(loc + 16u * v), nv);
        }
        uint16_t ch16 = (uint16_t)change;
        for (unsigned j = LORE_BCH_T; j != 0; --j) {
            sh[j] = (uint16_t)((old[j-1] & ch16) | (sh[j-1] & (uint16_t)(~ch16)));
        }
        degree = ((i + 1 - degree) & change) | (degree & ~change);
        b = (d & change) | (b & ~change);
    }
    for (unsigned j = 0; j <= LORE_BCH_T; ++j) {
        locator[j] = loc[j];
    }
    bch_fixed_clear(loc, sizeof loc);
    bch_fixed_clear(sh, sizeof sh);
    bch_fixed_clear(old, sizeof old);
    bch_fixed_clear(syn_rev, sizeof syn_rev);
    return degree;
#else
    uint32_t shifted[LORE_BCH_T+1] = {0, 1};
    uint32_t old[LORE_BCH_T+1];
    uint32_t b = 1;
    unsigned degree = 0;
    locator[0] = 1;
    for (unsigned i = 0; i < 2*LORE_BCH_T; ++i) {
        unsigned terms = i < LORE_BCH_T ? i : LORE_BCH_T;
        uint32_t d = 0;
        for (unsigned j = 0; j <= terms; ++j)
            d ^= bch_gf_mul(locator[j], syn[i-j]);
        uint32_t change = 0u - ((d != 0) & (2*degree <= i));
        for (unsigned j = 0; j <= LORE_BCH_T; ++j) {
            old[j] = locator[j];
            locator[j] = bch_gf_mul(b, old[j]) ^ bch_gf_mul(d, shifted[j]);
        }
        for (unsigned j = LORE_BCH_T; j != 0; --j)
            shifted[j] = (old[j-1] & change) | (shifted[j-1] & ~change);
        degree = ((i+1-degree) & change) | (degree & ~change);
        b = (d & change) | (b & ~change);
    }
    bch_fixed_clear(old, sizeof old);
    bch_fixed_clear(shifted, sizeof shifted);
    return degree;
#endif
}

static inline unsigned bch_chien(unsigned char corrected[V6_BCH_BYTES], const uint32_t *locator)
{
    _Static_assert(LORE_BCH_T <= 64, "Chien bit planes need one lane per locator term");
#ifdef __AVX2__
    _Static_assert(LORE_BCH_M <= 12, "AVX2 Chien packs up to 12 bit planes");
    uint64_t terms_s[12] = {0};
    uint64_t par[12] = {0};
    uint64_t step_s[12][LORE_BCH_M] = {{0}};
    __m256i step4[3][LORE_BCH_M];
    uint32_t factor = 1;
    for (unsigned j = 0; j < LORE_BCH_T; ++j) {
        factor = bch_gf_mul(factor, V6_GF_PRIM >> 1);
        uint32_t image = factor;
        for (unsigned bit = 0; bit < LORE_BCH_M; ++bit) {
            terms_s[bit] |= (uint64_t)((locator[j+1] >> bit) & 1u) << j;
            for (unsigned out = 0; out < LORE_BCH_M; ++out)
                step_s[out][bit] |= (uint64_t)((image >> out) & 1u) << j;
            image = bch_gf_x(image);
        }
    }
    for (unsigned in = 0; in < LORE_BCH_M; ++in) {
        for (unsigned g = 0; g < 3u; ++g) {
            step4[g][in] = _mm256_setr_epi64x(
                (long long)step_s[4u * g + 0u][in],
                (long long)step_s[4u * g + 1u][in],
                (long long)step_s[4u * g + 2u][in],
                (long long)step_s[4u * g + 3u][in]);
        }
    }
    __m256i cur0 = _mm256_loadu_si256((const __m256i *)(terms_s + 0));
    __m256i cur1 = _mm256_loadu_si256((const __m256i *)(terms_s + 4));
    __m256i cur2 = _mm256_loadu_si256((const __m256i *)(terms_s + 8));
    unsigned roots = 0;
    for (unsigned i = 8*LORE_MSG_BYTES + V6_ECC_BITS; i-- != 0;) {
        __m256i p0 = cur0, p1 = cur1, p2 = cur2;
        p0 = _mm256_xor_si256(p0, _mm256_srli_epi64(p0, 32));
        p0 = _mm256_xor_si256(p0, _mm256_srli_epi64(p0, 16));
        p0 = _mm256_xor_si256(p0, _mm256_srli_epi64(p0, 8));
        p0 = _mm256_xor_si256(p0, _mm256_srli_epi64(p0, 4));
        p1 = _mm256_xor_si256(p1, _mm256_srli_epi64(p1, 32));
        p1 = _mm256_xor_si256(p1, _mm256_srli_epi64(p1, 16));
        p1 = _mm256_xor_si256(p1, _mm256_srli_epi64(p1, 8));
        p1 = _mm256_xor_si256(p1, _mm256_srli_epi64(p1, 4));
        p2 = _mm256_xor_si256(p2, _mm256_srli_epi64(p2, 32));
        p2 = _mm256_xor_si256(p2, _mm256_srli_epi64(p2, 16));
        p2 = _mm256_xor_si256(p2, _mm256_srli_epi64(p2, 8));
        p2 = _mm256_xor_si256(p2, _mm256_srli_epi64(p2, 4));
        _mm256_storeu_si256((__m256i *)(par + 0), p0);
        _mm256_storeu_si256((__m256i *)(par + 4), p1);
        _mm256_storeu_si256((__m256i *)(par + 8), p2);
        uint32_t at = locator[0];
        for (unsigned out = 0; out < LORE_BCH_M; ++out) {
            at ^= ((UINT32_C(0x6996) >> (par[out] & 15u)) & 1u) << out;
        }
        unsigned root = (at == 0);
        roots += root;
        corrected[i/8] ^= (unsigned char)(root << (7 - i%8));

        __m256i n0 = _mm256_setzero_si256();
        __m256i n1 = _mm256_setzero_si256();
        __m256i n2 = _mm256_setzero_si256();
        for (unsigned in = 0; in < LORE_BCH_M; ++in) {
            __m256i tin = _mm256_set1_epi64x((long long)terms_s[in]);
            n0 = _mm256_xor_si256(n0, _mm256_and_si256(tin, step4[0][in]));
            n1 = _mm256_xor_si256(n1, _mm256_and_si256(tin, step4[1][in]));
            n2 = _mm256_xor_si256(n2, _mm256_and_si256(tin, step4[2][in]));
        }
        cur0 = n0;
        cur1 = n1;
        cur2 = n2;
        _mm256_storeu_si256((__m256i *)(terms_s + 0), cur0);
        _mm256_storeu_si256((__m256i *)(terms_s + 4), cur1);
        _mm256_storeu_si256((__m256i *)(terms_s + 8), cur2);
    }
    bch_fixed_clear(terms_s, sizeof terms_s);
    bch_fixed_clear(par, sizeof par);
    return roots;
#else
    uint64_t planes[2][LORE_BCH_M] = {{0}};
    uint64_t *terms = planes[0], *next = planes[1];
    uint64_t step[LORE_BCH_M][LORE_BCH_M] = {{0}};
    uint32_t factor = 1;
    /* Each lane j holds a locator term. Advancing one Chien point multiplies
     * lane j by alpha^-j, a public linear map over the field's bits. */
    for (unsigned j = 0; j < LORE_BCH_T; ++j) {
        factor = bch_gf_mul(factor, V6_GF_PRIM >> 1);
        uint32_t image = factor;
        for (unsigned bit = 0; bit < LORE_BCH_M; ++bit) {
            terms[bit] |= (uint64_t)((locator[j+1] >> bit) & 1u) << j;
            for (unsigned out = 0; out < LORE_BCH_M; ++out)
                step[out][bit] |= (uint64_t)((image >> out) & 1u) << j;
            image = bch_gf_x(image);
        }
    }
    unsigned roots = 0;
    for (unsigned i = 8*LORE_MSG_BYTES + V6_ECC_BITS; i-- != 0;) {
        uint32_t at = locator[0];
        for (unsigned out = 0; out < LORE_BCH_M; ++out) {
            uint64_t x = terms[out], v = 0;
            x ^= x >> 32;
            x ^= x >> 16;
            x ^= x >> 8;
            x ^= x >> 4;
            at ^= ((UINT32_C(0x6996) >> (x & 15u)) & 1u) << out;
            for (unsigned in = 0; in < LORE_BCH_M; ++in)
                v ^= terms[in] & step[out][in];
            next[out] = v;
        }
        unsigned root = (at == 0);
        roots += root;
        corrected[i/8] ^= (unsigned char)(root << (7 - i%8));
        uint64_t *previous = terms;
        terms = next;
        next = previous;
    }
    bch_fixed_clear(planes, sizeof planes);
    return roots;
#endif
}

static inline unsigned bch_fixed_decode(unsigned char *msg, const unsigned char word[V6_BCH_BYTES])
{
    uint32_t syn[2*LORE_BCH_T], locator[LORE_BCH_T+1] = {0};
    unsigned char corrected[V6_BCH_BYTES], ecc[V6_ECC_BYTES];
    bch_fixed_syndromes(syn, word);
    unsigned degree = bch_fixed_locator(locator, syn);
    memcpy(corrected, word, sizeof corrected);
    unsigned roots = bch_chien(corrected, locator);
    bch_fixed_encode(ecc, corrected);
    unsigned diff = 0;
    for (unsigned i = 0; i < V6_ECC_BITS; ++i)
        diff |= ((ecc[i/8] ^ corrected[LORE_MSG_BYTES+i/8]) >> (7-i%8)) & 1u;
    unsigned char valid = (unsigned char)(0u - ((degree <= LORE_BCH_T) & (roots == degree) & (diff == 0)));
    for (unsigned i = 0; i < LORE_MSG_BYTES; ++i)
        msg[i] = corrected[i] & valid;
    bch_fixed_clear(corrected, sizeof corrected);
    bch_fixed_clear(ecc, sizeof ecc);
    bch_fixed_clear(locator, sizeof locator);
    bch_fixed_clear(syn, sizeof syn);
    return valid & 1u;
}
#endif
#endif
