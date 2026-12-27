#ifndef NTT_H
#define NTT_H

#include <stdint.h>
#include "params.h"

#define ntt LORE_NAMESPACE(ntt)
#define invntt_tomont LORE_NAMESPACE(invntt_tomont)
#define poly_mul_ntt LORE_NAMESPACE(poly_mul_ntt)

void ntt(int16_t r[LORE_N]);
void invntt_tomont(int16_t r[LORE_N]);
void poly_mul_ntt(int16_t r[LORE_N], const int16_t a[LORE_N], const int16_t b[LORE_N]);

#endif
