#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "poly.h"
#include "reduce.h"
#include "polyvec.h"
#include "radix257.h"

static uint32_t state = 19;
static uint32_t draw(void)
{
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

static int residue(int64_t x, int m)
{
    return (int)((x % m + m) % m);
}

static void check_product(const poly *a, const poly *b)
{
    int64_t expected[2*LORE_N] = {0};
    poly u = *a, v = *b, r;
    for (unsigned i = 0; i < LORE_N; ++i)
        for (unsigned j = 0; j < LORE_N; ++j)
            expected[i+j] += (int32_t)a->coeffs[i] * b->coeffs[j];

    poly_mul_modt(&r, a, b);
    poly_mul_modt(&u, &u, b);
    poly_mul_modt(&v, a, &v);
    assert(!memcmp(u.coeffs, r.coeffs, sizeof r.coeffs));
    assert(!memcmp(v.coeffs, r.coeffs, sizeof r.coeffs));
    for (unsigned i = 0; i < LORE_N; ++i) {
        int t = residue(expected[i]-expected[i+LORE_N], LORE_T);
        assert(r.coeffs[i] == (t > LORE_T/2 ? t-LORE_T : t));
        u.coeffs[i] = (int16_t)residue(a->coeffs[i], 257);
        v.coeffs[i] = (int16_t)residue(b->coeffs[i], 257);
    }
    poly_add(&r, &u, &v);
    for (unsigned i = 0; i < LORE_N; ++i)
        assert(r.coeffs[i] == residue(u.coeffs[i]+v.coeffs[i],257));
    poly_ntt(&u);
    poly_ntt(&v);
    poly_pointwise_montgomery(&r, &u, &v);
    poly_invntt_tomont(&r);
    for (unsigned i = 0; i < LORE_N; ++i)
        assert(residue(r.coeffs[i],257) == residue(expected[i]-expected[i+LORE_N],257));
}

static void check_radix(void)
{
    poly_crt_vec a = {0}, b = {0};
    unsigned char bytes[LORE_Q_PACKED_BYTES];
    for (unsigned trial = 0; trial < 33; ++trial) {
        for (unsigned i = 0; i < LORE_K; ++i)
            for (unsigned j = 0; j < LORE_N; ++j)
                a.vec[i].q_poly.coeffs[j] = (int16_t)(trial ? draw()%257 : 256);
        radix257_pack(bytes, &a);
        assert(radix257_unpack(&b, bytes) == 0);
        for (unsigned i = 0; i < LORE_K; ++i)
            assert(!memcmp(&a.vec[i].q_poly, &b.vec[i].q_poly, sizeof(poly)));
        if (trial == 0) {
            /* All digits 256 encode 257^count - 1. Increment each
             * block in turn, including the shorter final block. */
            for (unsigned first = 0; first < LORE_K*LORE_N; first += RADIX257_BLOCK) {
                unsigned bit = 8*first + first/RADIX257_BLOCK;
                unsigned char bad[LORE_Q_PACKED_BYTES];
                memcpy(bad, bytes, sizeof bad);
                for (;;) {
                    assert(bit < 8*sizeof bad);
                    unsigned mask = 1u << (bit%8);
                    bad[bit/8] ^= (unsigned char)mask;
                    if (bad[bit/8] & mask) break;
                    ++bit;
                }
                assert(radix257_unpack(&b, bad) == -1);
            }
        }
    }
}

int main(void)
{
    check_radix();
    for (int base = -32768; base < 32768; base += LORE_N) {
        poly p;
        for (int i = 0; i < LORE_N; ++i)
            p.coeffs[i] = (int16_t)(base+i);
        poly_reduce(&p);
        for (int i = 0; i < LORE_N; ++i)
            assert(p.coeffs[i] == residue(base+i, 257));
    }
    for (int x = -32768; x <= 32767; ++x) {
        assert(barrett_reduce((int16_t)x) == residue(x,257));
        int32_t a = x * 32768;
        assert(residue(montgomery_reduce(a),257) == residue(a,257));
    }
    for (int i = 0; i < 64; ++i) {
        poly a = {0}, b = {0};
        for (unsigned j = 0; j < LORE_N; ++j) {
            a.coeffs[j] = (int16_t)((int)(draw() % 65536) - 32768);
            b.coeffs[j] = (int16_t)((int)(draw() % 65536) - 32768);
        }
        if (i < 6) {
            const unsigned indices[] = {0, 1, 63, 64, 65, LORE_N-1};
            memset(&a,0,sizeof a);
            a.coeffs[indices[i]] = -1;
        }
        check_product(&a, &b);
    }
    printf("PASS arithmetic N=%d t=%d\n", LORE_N, LORE_T);
    return 0;
}
