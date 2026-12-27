#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "../lore_xof.h"

/* Independent five-by-five Keccak reference, 511-byte input and
 * 3*rate+17-byte output. Standard rates were also checked with hashlib. */
static const struct {
    unsigned int rate;
    const char *digest;
} cases[] = {
    {168, "1aa51b3c8a211d90ecbae796bcc55ef6ac23a33da66785d46c013b7575cf3b23"},
    {136, "862cd9324b52386c7991a5e2b338bd5f40840b8020ae4b15a2925b8bf7054315"},
    {104, "5372e37b22c858b89cd14717cc1ac1d82e0cc10c080e7db712f9be1f6a015d19"},
    {72, "c50987a5f24f2b539ce8a0383629264619de0b08d76bfb516f80e4c08d970612"}
};

int main(void)
{
    const char digits[] = "0123456789abcdef";
    uint8_t input[1024], output[1024], split[1024], standard[1024], digest[32];
    char hex[65];
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        unsigned int rate = cases[i].rate;
        size_t lengths[] = {0, 1, rate - 1, rate, rate + 1,
                            2 * rate - 1, 2 * rate, 2 * rate + 1, 511, 1024};
        size_t outlen = 3 * rate + 17;
        for (size_t k = 0; k < sizeof lengths / sizeof lengths[0]; ++k) {
            size_t len = lengths[k];
            for (size_t j = 0; j < len; ++j) input[j] = (uint8_t)(31 * j + len);
            lore_xof(output, outlen, input, len, rate);
            keccak_state state;
            lore_xof_init(&state);
            for (size_t j = 0; j < len; ++j)
                lore_xof_absorb(&state, rate, input + j, 1);
            lore_xof_absorb(&state, rate, NULL, 0);
            lore_xof_finalize(&state, rate);
            lore_xof_squeeze(split, 0, &state, rate);
            for (size_t j = 0; j < outlen; ++j)
                lore_xof_squeeze(split + j, 1, &state, rate);
            if (memcmp(output, split, outlen)) return 1;
            if (rate == 168) shake128(standard, outlen, input, len);
            if (rate == 136) shake256(standard, outlen, input, len);
            if ((rate == 168 || rate == 136) && memcmp(output, standard, outlen)) return 1;
            if (len == 511) {
                sha3_256(digest, output, outlen);
                for (size_t j = 0; j < sizeof digest; ++j) {
                    hex[2 * j] = digits[digest[j] >> 4];
                    hex[2 * j + 1] = digits[digest[j] & 15];
                }
                hex[64] = '\0';
                if (strcmp(hex, cases[i].digest)) return 1;
            }
        }
    }
    puts("Keccak-XOF: standard equivalence, extended-rate fingerprints, and 40 stream cases passed");
    return 0;
}
