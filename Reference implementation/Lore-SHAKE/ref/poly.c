#include <string.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
#include "poly.h"
#include "ntt.h"
#include "reduce.h"
#include "verify.h"
#include "bch_fixed.h"

static inline int16_t centered_t(uint32_t x)
{
    uint32_t v = x & (LORE_T - 1u);
    return (int16_t)((int32_t)v - (int32_t)(v > LORE_T/2)*LORE_T);
}

void poly_add_modt(poly *r, const poly *a, const poly *b)
{
    for (unsigned i = 0; i < LORE_N; ++i)
        r->coeffs[i] = centered_t((uint32_t)(a->coeffs[i] + b->coeffs[i]));
}

void poly_crt_decompose(poly_crt *pc, const poly *p)
{
    for (unsigned i = 0; i < LORE_N; ++i) {
        pc->q_poly.coeffs[i] = barrett_reduce(p->coeffs[i]);
        pc->t_poly.coeffs[i] = centered_t((uint32_t)p->coeffs[i]);
    }
}

void poly_add(poly *r, const poly *a, const poly *b)
{
#ifdef __AVX2__
    for (unsigned i = 0; i < LORE_N; i += 16) {
        __m256i x = _mm256_loadu_si256((const __m256i *)(a->coeffs+i));
        __m256i y = _mm256_loadu_si256((const __m256i *)(b->coeffs+i));
        _mm256_storeu_si256((__m256i *)(r->coeffs+i), reduce16(_mm256_add_epi16(x, y)));
    }
#else
    for (unsigned i = 0; i < LORE_N; ++i)
        r->coeffs[i] = barrett_reduce((int16_t)(a->coeffs[i] + b->coeffs[i]));
#endif
}

void poly_crt_add(poly_crt *r, const poly_crt *a, const poly_crt *b)
{
    poly_add(&r->q_poly, &a->q_poly, &b->q_poly);
    poly_add_modt(&r->t_poly, &a->t_poly, &b->t_poly);
}

void poly_crt_sub(poly_crt *r, const poly_crt *a, const poly_crt *b)
{
    for (unsigned i = 0; i < LORE_N; ++i) {
        r->q_poly.coeffs[i] = barrett_reduce((int16_t)(a->q_poly.coeffs[i] - b->q_poly.coeffs[i]));
        r->t_poly.coeffs[i] = centered_t((uint32_t)(a->t_poly.coeffs[i] - b->t_poly.coeffs[i]));
    }
}

void poly_ntt(poly *r)
{
    ntt(r->coeffs);
    poly_reduce(r);
}

void poly_invntt_tomont(poly *r)
{
    invntt_tomont(r->coeffs);
}

void poly_pointwise_montgomery(poly *r, const poly *a, const poly *b)
{
    poly_mul_ntt(r->coeffs, a->coeffs, b->coeffs);
}

#if LORE_R_BITS > 0
_Static_assert(LORE_R_BITS == 1, "one bit per even residue");
void pack_t_bits(unsigned char *r, const uint8_t *indices)
{
    memset(r, 0, LORE_N/8);
    for (unsigned i = 0; i < LORE_N; ++i)
        r[i/8] |= (unsigned char)((indices[i] & 1u) << (i%8));
}

void unpack_t_bits(uint8_t *indices, const unsigned char *r)
{
    for (unsigned i = 0; i < LORE_N; ++i)
        indices[i] = (uint8_t)((r[i/8] >> (i%8)) & 1u);
}

int16_t find_closest_r_idx(int16_t x)
{
    return (int16_t)((((unsigned)x + 1u) & (LORE_T-1u)) / 2u);
}
#endif

void poly_add_scaled_msg(poly_crt *r, const poly *msg)
{
    /* Both message symbols are zero modulo 257. */
    for (unsigned i = 0; i < LORE_N; ++i)
        r->t_poly.coeffs[i] = centered_t((uint32_t)(r->t_poly.coeffs[i] + msg->coeffs[i]));
}

void poly_decode_msg(unsigned char *msg, const poly *r)
{
    poly_crt value;
    poly_crt_decompose(&value, r);
    poly_decode_msg_crt(msg, &value);
    lore_memzero(&value, sizeof value);
}

#if LORE_T == 2 && defined(__AVX2__) && defined(__PCLMUL__)
/* In characteristic two, X^n = -1 is a cyclic wrap. Pack parity
 * into contiguous bits before convolution in 128-coefficient blocks. */
enum { CL_BLOCKS = LORE_N / 128 };
static inline void parity_bits(__m128i *out, const poly *p)
{
    uint16_t bits[LORE_N/16];
    const __m128i one = _mm_set1_epi16(1);
    for (unsigned i = 0; i < LORE_N; i += 16) {
        __m128i a = _mm_loadu_si128((const __m128i *)(p->coeffs+i));
        __m128i b = _mm_loadu_si128((const __m128i *)(p->coeffs+i+8));
        a = _mm_cmpeq_epi16(_mm_and_si128(a, one), one);
        b = _mm_cmpeq_epi16(_mm_and_si128(b, one), one);
        bits[i/16] = (uint16_t)_mm_movemask_epi8(_mm_packs_epi16(a,b));
    }
    memcpy(out, bits, sizeof bits);
    lore_memzero(bits, sizeof bits);
}

void poly_mul_modt(poly *r, const poly *a, const poly *b)
{
    __m128i x[CL_BLOCKS], y[CL_BLOCKS], c[CL_BLOCKS] = {0};
    parity_bits(x, a);
    parity_bits(y, b);
    for (unsigned i = 0; i < CL_BLOCKS; ++i) {
        for (unsigned j = 0; j < CL_BLOCKS; ++j) {
            unsigned k = (i+j) % CL_BLOCKS;
            unsigned h = (k+1) % CL_BLOCKS;
            __m128i lo = _mm_clmulepi64_si128(x[i], y[j], 0x00);
            __m128i hi = _mm_clmulepi64_si128(x[i], y[j], 0x11);
            __m128i mid = _mm_xor_si128(_mm_clmulepi64_si128(x[i], y[j], 0x01),
                                        _mm_clmulepi64_si128(x[i], y[j], 0x10));
            c[k] = _mm_xor_si128(c[k], _mm_xor_si128(lo, _mm_slli_si128(mid, 8)));
            c[h] = _mm_xor_si128(c[h], _mm_xor_si128(hi, _mm_srli_si128(mid, 8)));
        }
    }
    const __m256i masks = _mm256_setr_epi16(1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384,-32768);
    for (unsigned i = 0; i < LORE_N; i += 16) {
        int16_t w;
        memcpy(&w, (const unsigned char *)c+i/8, sizeof w);
        __m256i bits = _mm256_and_si256(_mm256_set1_epi16(w), masks);
        __m256i v = _mm256_srli_epi16(_mm256_cmpeq_epi16(bits, masks), 15);
        _mm256_storeu_si256((__m256i *)(r->coeffs+i), v);
    }
    lore_memzero(x, sizeof x);
    lore_memzero(y, sizeof y);
    lore_memzero(c, sizeof c);
}
#else
/* Bit j in word w holds coefficient j*LIMBS+w. Multiplication by X
 * rotates the words and shifts only the word crossing the boundary. */
enum { LIMBS = LORE_N / 64 };
_Static_assert(LORE_N % 64 == 0, "whole limbs required");
_Static_assert(LORE_T == 2 || LORE_T == 4, "unsupported small modulus");

#ifdef __AVX2__
static inline __m256i shift_up_1_u64(__m256i prev, __m256i cur)
{
    __m256i t = _mm256_permute2x128_si256(prev, cur, 0x21);
    return _mm256_alignr_epi8(cur, t, 8);
}
#endif

void poly_mul_modt(poly *r, const poly *a, const poly *b)
{
    uint64_t low[LIMBS], sum[LIMBS] = {0};
#if LORE_T == 4
    uint64_t high[LIMBS], carry[LIMBS] = {0};
#endif
    for (unsigned w = 0; w < LIMBS; ++w) {
        uint64_t lo = 0;
#if LORE_T == 4
        uint64_t hi = 0;
#endif
        for (unsigned j = 0; j < 64; ++j) {
            uint64_t c = (uint16_t)b->coeffs[LIMBS*j+w];
            lo |= (c & 1u) << j;
#if LORE_T == 4
            hi |= ((c >> 1) & 1u) << j;
#endif
        }
        low[w] = lo;
#if LORE_T == 4
        high[w] = hi;
#endif
    }

#ifdef __AVX2__
    enum { VEC_N = LIMBS / 4 };
    _Static_assert(LIMBS % 4 == 0, "AVX2 bit-sliced mul requires 4-limb vectors");
    __m256i vlo[VEC_N], vsum[VEC_N];
#if LORE_T == 4
    __m256i vhi[VEC_N], vcarry[VEC_N];
#endif
    for (unsigned v = 0; v < VEC_N; ++v) {
        vlo[v] = _mm256_loadu_si256((const __m256i *)(low + 4u * v));
        vsum[v] = _mm256_setzero_si256();
#if LORE_T == 4
        vhi[v] = _mm256_loadu_si256((const __m256i *)(high + 4u * v));
        vcarry[v] = _mm256_setzero_si256();
#endif
    }
    for (unsigned i = 0; i < LORE_N; ++i) {
        uint64_t c = (uint16_t)a->coeffs[i];
        __m256i m_vec = _mm256_set1_epi64x((long long)(0ULL - (c & 1u)));
#if LORE_T == 4
        __m256i h_vec = _mm256_set1_epi64x((long long)(0ULL - ((c >> 1) & 1u)));
#endif
        for (unsigned v = 0; v < VEC_N; ++v) {
            __m256i add = _mm256_and_si256(m_vec, vlo[v]);
#if LORE_T == 4
            __m256i t1 = _mm256_xor_si256(_mm256_and_si256(m_vec, vhi[v]),
                                          _mm256_and_si256(h_vec, vlo[v]));
            vcarry[v] = _mm256_xor_si256(vcarry[v],
                        _mm256_xor_si256(t1, _mm256_and_si256(vsum[v], add)));
#endif
            vsum[v] = _mm256_xor_si256(vsum[v], add);
        }
        __m256i wrap_lo = _mm256_or_si256(_mm256_slli_epi64(vlo[VEC_N - 1], 1),
                                          _mm256_srli_epi64(vlo[VEC_N - 1], 63));
#if LORE_T == 4
        __m256i wrap_hi = _mm256_or_si256(_mm256_slli_epi64(vhi[VEC_N - 1], 1),
                                          _mm256_srli_epi64(_mm256_xor_si256(vhi[VEC_N - 1], vlo[VEC_N - 1]), 63));
#endif
        for (unsigned v = VEC_N - 1; v > 0; --v) {
            vlo[v] = shift_up_1_u64(vlo[v - 1], vlo[v]);
#if LORE_T == 4
            vhi[v] = shift_up_1_u64(vhi[v - 1], vhi[v]);
#endif
        }
        vlo[0] = shift_up_1_u64(wrap_lo, vlo[0]);
#if LORE_T == 4
        vhi[0] = shift_up_1_u64(wrap_hi, vhi[0]);
#endif
    }
    for (unsigned v = 0; v < VEC_N; ++v) {
        _mm256_storeu_si256((__m256i *)(sum + 4u * v), vsum[v]);
#if LORE_T == 4
        _mm256_storeu_si256((__m256i *)(carry + 4u * v), vcarry[v]);
#endif
    }
    lore_memzero(vlo, sizeof vlo);
    lore_memzero(vsum, sizeof vsum);
#if LORE_T == 4
    lore_memzero(vhi, sizeof vhi);
    lore_memzero(vcarry, sizeof vcarry);
#endif
#else
    for (unsigned i = 0; i < LORE_N; ++i) {
        /* Multiply b by X for the next step. The wrapped bit represents
           -b[n-1], whose high bit modulo four is high XOR low. */
        uint64_t last = low[LIMBS-1];
        uint64_t prev = (last << 1) | (last >> 63);
#if LORE_T == 4
        uint64_t top = high[LIMBS-1];
        uint64_t prev_hi = (top << 1) | ((top ^ last) >> 63);
#endif
        uint64_t c = (uint16_t)a->coeffs[i];
        uint64_t m = 0 - (c & 1u);
#if LORE_T == 4
        uint64_t h = 0 - ((c >> 1) & 1u);
#endif
        for (unsigned w = 0; w < LIMBS; ++w) {
            uint64_t x = low[w];
            low[w] = prev;
            prev = x;
            uint64_t add = m & x;
#if LORE_T == 4
            uint64_t y = high[w];
            high[w] = prev_hi;
            prev_hi = y;
            carry[w] ^= (m & y) ^ (h & x) ^ (sum[w] & add);
#endif
            sum[w] ^= add;
        }
    }
#endif
    for (unsigned i = 0; i < LORE_N; ++i) {
        unsigned v = (unsigned)(sum[i%LIMBS] >> (i/LIMBS)) & 1u;
#if LORE_T == 4
        v |= ((unsigned)(carry[i%LIMBS] >> (i/LIMBS)) & 1u) << 1;
#endif
        r->coeffs[i] = centered_t(v);
    }
    lore_memzero(low, sizeof low);
    lore_memzero(sum, sizeof sum);
#if LORE_T == 4
    lore_memzero(high, sizeof high);
    lore_memzero(carry, sizeof carry);
#endif
}

#endif

/* Distance to zero on the CRT circle, subtracted from the distance to one. */
static int32_t crt_distance_difference(int32_t q, int32_t t)
{
    const int32_t modulus = LORE_T * LORE_Q;
    q = barrett_reduce((int16_t)q);
    int32_t val = q + LORE_Q * (int32_t)((uint32_t)(t-q) & (LORE_T-1));
    int32_t mask = -(int32_t)(val > modulus/2);
    int32_t d0 = val + ((modulus - 2*val) & mask);
    return modulus/2 - 2*d0;
}

void poly_decode_msg_crt(unsigned char *msg, const poly_crt *r_crt)
{
#if LORE_LEVEL == 1
    memset(msg, 0, LORE_MSG_BYTES);
    for (unsigned i = 0; i < 8*LORE_MSG_BYTES; ++i) {
        int32_t diff = 0;
        for (unsigned j = 0; j < LORE_K_VEC; ++j) {
            unsigned at = i*LORE_K_VEC+j;
            diff += crt_distance_difference(r_crt->q_poly.coeffs[at], r_crt->t_poly.coeffs[at]);
        }
        msg[i/8] |= (unsigned char)(((uint32_t)diff >> 31) << (i%8));
    }
#else
    unsigned char word[V6_BCH_BYTES] = {0};
    for (unsigned i = 0; i < 8*V6_BCH_BYTES; ++i) {
        int32_t diff = crt_distance_difference(r_crt->q_poly.coeffs[i], r_crt->t_poly.coeffs[i]);
        word[i/8] |= (unsigned char)(((uint32_t)diff >> 31) << (i%8));
    }
    bch_fixed_decode(msg, word);
    lore_memzero(word, sizeof word);
#endif
}

void poly_encode_msg(poly *r, const unsigned char *msg)
{
    const int32_t half = LORE_T * LORE_Q / 2;
    memset(r, 0, sizeof *r);
#if LORE_LEVEL == 1
    for (unsigned i = 0; i < 8*LORE_MSG_BYTES; ++i) {
        int16_t value = (int16_t)(half * ((msg[i/8] >> (i%8)) & 1u));
        for (unsigned j = 0; j < LORE_K_VEC; ++j)
            r->coeffs[i*LORE_K_VEC+j] = value;
    }
#else
    unsigned char word[V6_BCH_BYTES];
    memcpy(word, msg, LORE_MSG_BYTES);
    bch_fixed_encode(word+LORE_MSG_BYTES, msg);
    for (unsigned i = 0; i < 8*V6_BCH_BYTES; ++i)
        r->coeffs[i] = (int16_t)(half * ((word[i/8] >> (i%8)) & 1u));
    lore_memzero(word, sizeof word);
#endif
}
