#include "reduce.h"

_Static_assert(LORE_Q == 257, "reduction constants require q = 257");

/* R = 2^16 is 1 modulo 257. The low word of -255*a is the
 * multiplier that makes a - v*q exactly divisible by R.
 * Inputs satisfy |a| <= 2^30, including the folded base products. */
int16_t montgomery_reduce(int32_t a)
{
    uint32_t word = ((uint32_t)a * UINT32_C(65281)) & 65535u;
    int32_t v = (int32_t)(word ^ 32768u) - 32768;
    return (int16_t)((a - v * LORE_Q) / 65536);
}

int16_t barrett_reduce(int16_t a)
{
    /* Offset into a nonnegative interval before reducing. */
    return (int16_t)((uint32_t)(a + 128 * LORE_Q) % LORE_Q);
}

void poly_reduce(poly *r)
{
#ifdef __AVX2__
    for (unsigned i = 0; i < LORE_N; i += 16) {
        __m256i x = _mm256_loadu_si256((const __m256i *)(r->coeffs+i));
        _mm256_storeu_si256((__m256i *)(r->coeffs+i), reduce16(x));
    }
#else
    for (unsigned i = 0; i < LORE_N; ++i)
        r->coeffs[i] = barrett_reduce(r->coeffs[i]);
#endif
}
