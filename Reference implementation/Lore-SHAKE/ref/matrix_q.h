#ifndef LORE_MATRIX_Q_H
#define LORE_MATRIX_Q_H

#include <stdint.h>

/* 253 * 257^3 = 4,294,572,029 < 2^32 (exact uniform, 0.0092% rejection). */
#define LORE_AQ32_LIMIT UINT32_C(4294572029)

static inline unsigned int sample_matrix_q(int16_t *r, unsigned int len,
                                    const uint8_t *buf, unsigned int buflen)
{
    unsigned int ctr = 0, pos = 0;
    while (ctr < len && buflen - pos >= 4u) {
        uint32_t x = (uint32_t)buf[pos]
                   | ((uint32_t)buf[pos + 1u] << 8)
                   | ((uint32_t)buf[pos + 2u] << 16)
                   | ((uint32_t)buf[pos + 3u] << 24);
        pos += 4u;
        if (x < LORE_AQ32_LIMIT) {
            uint32_t q1 = x / 257u;
            uint32_t d0 = x - 257u * q1;
            uint32_t q2 = q1 / 257u;
            uint32_t d1 = q1 - 257u * q2;
            uint32_t d2 = q2 % 257u;
            r[ctr++] = (int16_t)d0;
            if (ctr < len) r[ctr++] = (int16_t)d1;
            if (ctr < len) r[ctr++] = (int16_t)d2;
        }
    }
    return ctr;
}

#endif
