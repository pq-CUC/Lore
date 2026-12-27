#include "ntt.h"
#include "reduce.h"

static const int16_t zetas[128] = {
       1,   -16,    64,     4,    -8,   128,     2,   -32,
    -121,  -120,   -34,    30,   -60,   -68,    15,    17,
      81,   -11,    44,    67,   123,    88,   -95,   -22,
     -35,    46,    73,   117,    23,  -111,   -70,    92,
       9,   113,    62,    36,   -72,   124,    18,   -31,
     -61,   -52,   -49,    13,   -26,   -98,  -122,  -104,
     -42,   -99,  -118,    89,    79,    21,   -84,    59,
     -58,  -100,  -114,    25,   -50,    29,  -116,    57,
       3,   -48,   -65,    12,   -24,   127,     6,   -96,
    -106,  -103,  -102,    90,    77,    53,    45,    51,
     -14,   -33,  -125,   -56,   112,     7,   -28,   -66,
    -105,  -119,   -38,    94,    69,   -76,    47,    19,
      27,    82,   -71,   108,    41,   115,    54,   -93,
      74,   101,   110,    39,   -78,   -37,  -109,   -55,
    -126,   -40,   -97,    10,   -20,    63,     5,   -80,
      83,   -43,   -85,    75,   107,    87,   -91,   -86,
};

enum { DEG = LORE_N / 128 };
_Static_assert(LORE_N == 512 || LORE_N == 1024, "unexpected transform size");

#ifdef __AVX2__
/* The two products have identical low halves, so subtraction of
 * signed high halves implements Montgomery reduction exactly. */
static inline __m256i mul16(__m256i a, __m256i b)
{
    __m256i lo = _mm256_mullo_epi16(a, b);
    __m256i v = _mm256_mullo_epi16(lo, _mm256_set1_epi16(-255));
    return _mm256_sub_epi16(_mm256_mulhi_epi16(a, b),
                            _mm256_mulhi_epi16(v, _mm256_set1_epi16(257)));
}

static inline __m256i load16x(const int16_t *p)
{
    return _mm256_loadu_si256((const __m256i *)p);
}

static inline void store16x(int16_t *p, __m256i x)
{
    _mm256_storeu_si256((__m256i *)p, x);
}

static inline void butterfly(__m256i *x, __m256i *y, __m256i z, int inverse)
{
    __m256i a = *x, b = *y;
    if (inverse) {
        *x = reduce16(_mm256_add_epi16(a, b));
        *y = mul16(z, _mm256_sub_epi16(b, a));
    } else {
        __m256i t = mul16(z, b);
        *x = _mm256_add_epi16(a, t);
        *y = _mm256_sub_epi16(a, t);
    }
}

static inline void transform(int16_t *r, int inverse)
{
    int k = inverse ? 127 : 1;
    int step = inverse ? -1 : 1;
    for (unsigned layer = 0; layer < 7; ++layer) {
        unsigned len = inverse ? DEG << layer : (LORE_N/2) >> layer;
        if (len >= 16) {
            for (unsigned i = 0; i < LORE_N; i += 2*len) {
                __m256i z = _mm256_set1_epi16(zetas[k]);
                k += step;
                for (unsigned j = i; j < i+len; j += 16) {
                    __m256i x = load16x(r+j), y = load16x(r+j+len);
                    butterfly(&x, &y, z, inverse);
                    store16x(r+j, x);
                    store16x(r+j+len, y);
                }
            }
        } else {
            /* One 8-pair or two 4-pair butterflies per register.
             * Duplicate each input half before blending the results. */
            for (unsigned i = 0; i < LORE_N; i += 16) {
                __m256i a = load16x(r+i);
                __m256i x, y, z;
                if (len == 8) {
                    x = _mm256_permute2x128_si256(a, a, 0x00);
                    y = _mm256_permute2x128_si256(a, a, 0x11);
                    z = _mm256_set1_epi16(zetas[k]);
                    k += step;
                } else {
                    x = _mm256_permute4x64_epi64(a, 0xa0);
                    y = _mm256_permute4x64_epi64(a, 0xf5);
                    z = _mm256_set_m128i(_mm_set1_epi16(zetas[k+step]),
                                         _mm_set1_epi16(zetas[k]));
                    k += 2*step;
                }
                butterfly(&x, &y, z, inverse);
                store16x(r+i, len == 8 ? _mm256_blend_epi32(x,y,0xf0)
                                        : _mm256_blend_epi32(x,y,0xcc));
            }
        }
    }
}

void ntt(int16_t r[LORE_N])
{
    transform(r, 0);
}

void invntt_tomont(int16_t r[LORE_N])
{
    transform(r, 1);
    for (unsigned j = 0; j < LORE_N; j += 16)
        store16x(r+j, mul16(load16x(r+j), _mm256_set1_epi16(255)));
}

/* Each 128-bit half holds one degree-8 or two degree-4 factors.
 * Wrapped coefficients use zeta*b. Reduce each term before summing
 * so that even eight products fit comfortably in signed lanes. */
void poly_mul_ntt(int16_t r[LORE_N], const int16_t a[LORE_N], const int16_t b[LORE_N])
{
    const __m256i idx = _mm256_setr_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
                                       0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    const __m256i mask = _mm256_set1_epi8(2*DEG-1);
    const __m256i pos = _mm256_and_si256(idx, mask);
    const __m256i group = _mm256_andnot_si256(mask, idx);
    for (unsigned i = 0; i < LORE_N; i += 16) {
        unsigned k = 64+i/(2*DEG);
        int16_t z = zetas[k];
#if LORE_N == 512
        int16_t w = zetas[k+1];
        __m256i roots = _mm256_setr_epi16(z,z,z,z,-z,-z,-z,-z,w,w,w,w,-w,-w,-w,-w);
#else
        __m256i roots = _mm256_set_m128i(_mm_set1_epi16(-z), _mm_set1_epi16(z));
#endif
        __m256i av = load16x(a+i), bv = load16x(b+i);
        __m256i wrapped = mul16(roots, bv);
        __m256i sum = _mm256_setzero_si256();
        for (unsigned j = 0; j < DEG; ++j) {
            __m256i shift = _mm256_set1_epi8((char)(2*j));
            __m256i aj = _mm256_or_si256(group, _mm256_or_si256(shift,
                         _mm256_and_si256(pos, _mm256_set1_epi8(1))));
            __m256i bj = _mm256_or_si256(group,
                         _mm256_and_si256(mask, _mm256_sub_epi8(pos, shift)));
            __m256i src = _mm256_blendv_epi8(bv, wrapped,
                          _mm256_cmpgt_epi8(pos, _mm256_sub_epi8(mask, shift)));
            sum = _mm256_add_epi16(sum, mul16(_mm256_shuffle_epi8(av, aj),
                                              _mm256_shuffle_epi8(src, bj)));
        }
        store16x(r+i, reduce16(sum));
    }
}
#else
static inline int16_t fqmul(int16_t a, int16_t b)
{
    return montgomery_reduce((int32_t)a * b);
}

/* The seven radix-2 layers leave 128 factors X^DEG - zeta. */
void ntt(int16_t r[LORE_N])
{
    unsigned k = 1;
    for (unsigned len = LORE_N / 2; len >= DEG; len >>= 1) {
        for (unsigned start = 0; start < LORE_N; start += 2*len) {
            int16_t zeta = zetas[k++];
            for (unsigned j = start; j < start + len; ++j) {
                int16_t t = fqmul(zeta, r[j+len]);
                r[j+len] = (int16_t)(r[j] - t);
                r[j] = (int16_t)(r[j] + t);
            }
        }
    }
}

void invntt_tomont(int16_t r[LORE_N])
{
    unsigned k = 127;
    for (unsigned len = DEG; len <= LORE_N / 2; len <<= 1) {
        for (unsigned start = 0; start < LORE_N; start += 2*len) {
            int16_t zeta = zetas[k--];
            for (unsigned j = start; j < start + len; ++j) {
                int16_t t = r[j];
                r[j] = barrett_reduce((int16_t)(t + r[j+len]));
                r[j+len] = fqmul(zeta, (int16_t)(r[j+len] - t));
            }
        }
    }
    /* 255 is the inverse of 128 modulo 257. */
    for (unsigned j = 0; j < LORE_N; ++j)
        r[j] = fqmul(r[j], 255);
}

static inline void basemul(int16_t *out, const int16_t *a, const int16_t *b, int16_t zeta)
{
    int32_t c[2*DEG-1] = {0};
    for (unsigned i = 0; i < DEG; ++i)
        for (unsigned j = 0; j < DEG; ++j)
            c[i+j] += (int32_t)a[i] * b[j];

    /* At most eight products of residues in [0,256], each weighted
     * by 1 or |zeta| <= 128. The folded sum has magnitude at most 2^26. */
    for (unsigned i = 0; i < DEG-1; ++i)
        out[i] = montgomery_reduce(c[i] + (int32_t)zeta * c[i+DEG]);
    out[DEG-1] = montgomery_reduce(c[DEG-1]);
}

void poly_mul_ntt(int16_t r[LORE_N], const int16_t a[LORE_N], const int16_t b[LORE_N])
{
    for (unsigned i = 0; i < 64; ++i) {
        unsigned j = 2*DEG*i;
        int16_t z = zetas[64+i];
        basemul(r+j, a+j, b+j, z);
        j += DEG;
        basemul(r+j, a+j, b+j, (int16_t)-z);
    }
}
#endif
