#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "api.h"
#include "fips202.h"

static void write_hex(FILE *out, const char *name, const unsigned char *data, size_t len)
{
    fprintf(out, "%s = ", name);
    for (size_t i = 0; i < len; ++i) fprintf(out, "%02X", data[i]);
    fputc('\n', out);
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "Usage: %s output.rsp\n", argv[0]);
        return 1;
    }
    FILE *out = fopen(argv[1], "wx");
    if (!out) { perror(argv[1]); return 1; }
    fprintf(out, "# %s deterministic KEM API vectors\n", CRYPTO_ALGNAME);
    fputs("# coins = SHAKE256(4C6F72654B415400 || uint32_le(count))\n\n", out);
    unsigned char pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES];
    unsigned char ct[CRYPTO_CIPHERTEXTBYTES], ss[CRYPTO_BYTES], recovered[CRYPTO_BYTES];
    unsigned char coins[CRYPTO_KEYPAIRCOINBYTES + CRYPTO_ENCCOINBYTES];
    for (unsigned int count = 0; count < 100; ++count) {
        unsigned char input[12] = {'L','o','r','e','K','A','T',0,0,0,0,0};
        for (unsigned int j = 0; j < 4; ++j) input[8+j] = (unsigned char)(count >> (8*j));
        shake256(coins, sizeof coins, input, sizeof input);
        if (crypto_kem_keypair_derand(pk, sk, coins) ||
            crypto_kem_enc_derand(ct, ss, pk, coins + CRYPTO_KEYPAIRCOINBYTES) ||
            crypto_kem_dec(recovered, ct, sk) || memcmp(ss, recovered, sizeof ss)) {
            fputs("KEM vector self-check failed\n", stderr);
            fclose(out);
            return 1;
        }
        fprintf(out, "count = %u\n", count);
        write_hex(out, "keypair_coins", coins, CRYPTO_KEYPAIRCOINBYTES);
        write_hex(out, "encapsulation_coins", coins + CRYPTO_KEYPAIRCOINBYTES, CRYPTO_ENCCOINBYTES);
        write_hex(out, "pk", pk, sizeof pk);
        write_hex(out, "sk", sk, sizeof sk);
        write_hex(out, "ct", ct, sizeof ct);
        write_hex(out, "ss", ss, sizeof ss);
        fputc('\n', out);
    }
    int failed = ferror(out);
    if (fclose(out)) failed = 1;
    if (failed) return 1;
    puts("100 deterministic KEM vectors generated and verified");
    return 0;
}
