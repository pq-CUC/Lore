#include <stddef.h>
#include <stdint.h>
#include <string.h>
#if defined(_MSC_VER)
#include <windows.h>
#endif
#include "verify.h"

/* Constant-time byte array comparison. Returns 0 if equal, 1 otherwise. */
int verify(const uint8_t *a, const uint8_t *b, size_t len)
{
    uint8_t r = 0;
    for (size_t i = 0; i < len; i++) {
        r |= a[i] ^ b[i];
    }
    return (int)((-(uint64_t)r) >> 63);
}

/* Constant-time conditional copy: r = x if b == 1, unchanged if b == 0. */
void cmov(uint8_t *r, const uint8_t *x, size_t len, uint8_t b)
{
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(b));
#endif
    uint8_t mask = (uint8_t)(0u - b);
    for (size_t i = 0; i < len; i++) {
        r[i] ^= (uint8_t)(mask & (r[i] ^ x[i]));
    }
}

/* Constant-time conditional assignment for int16_t: *r = v if b == 1. */
void cmov_int16(int16_t *r, int16_t v, uint16_t b)
{
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(b));
#endif
    uint16_t mask = (uint16_t)(0u - b);
    uint16_t cur = (uint16_t)(*r);
    uint16_t val = (uint16_t)v;
    *r = (int16_t)(cur ^ (mask & (cur ^ val)));
}

/* Zero memory without dead-store elimination. */
void lore_memzero(void *ptr, size_t len)
{
    if (ptr == NULL || len == 0) {
        return;
    }
#if defined(_MSC_VER)
    SecureZeroMemory(ptr, len);
#elif defined(__GNUC__) || defined(__clang__)
    memset(ptr, 0, len);
    __asm__ __volatile__("" : : "r"(ptr) : "memory");
#else
    volatile uint8_t *p = (volatile uint8_t *)ptr;
    while (len--) {
        *p++ = 0;
    }
#endif
}
