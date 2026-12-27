#ifndef REDUCE_H
#define REDUCE_H

#include <stdint.h>
#include "params.h"
#include "poly.h"

#ifdef __AVX2__
#include <immintrin.h>

/* 256 = -1 mod 257. The signed high byte gives a difference in
 * [-127,383]. Correct the sign before the final unsigned minimum. */
static inline __m256i reduce16(__m256i a)
{
    const __m256i q = _mm256_set1_epi16(257);
    __m256i lo = _mm256_and_si256(a, _mm256_set1_epi16(255));
    __m256i d = _mm256_sub_epi16(lo, _mm256_srai_epi16(a, 8));
    d = _mm256_add_epi16(d, _mm256_and_si256(_mm256_srai_epi16(d, 15), q));
    return _mm256_min_epu16(d, _mm256_sub_epi16(d, q));
}
#endif

#define montgomery_reduce LORE_NAMESPACE(montgomery_reduce)
int16_t montgomery_reduce(int32_t a);

#define barrett_reduce LORE_NAMESPACE(barrett_reduce)
int16_t barrett_reduce(int16_t a);

#define poly_reduce LORE_NAMESPACE(poly_reduce)
void poly_reduce(poly *r);

#endif
