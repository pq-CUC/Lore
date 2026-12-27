# LORE Integration Guide

Build one `(backend, level)` configuration per binary; both backends and all
four levels share the same exported C symbols. Peers must agree out-of-band on
the backend and parameter set (domain-separation frame version byte `8`), as
key and ciphertext lengths alone do not identify the wire format.

## CMake Build

From `Reference implementation/`:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DLORE_BACKEND=SHAKE -DLORE_LEVEL=1 -DLORE_BUILD_TESTS=ON
cmake --build build -j4
ctest --test-dir build --output-on-failure
```

- `LORE_BACKEND`: `SHAKE` or `SM3` (note: `SM3` links the ICCS/NGCC `auxfunc.c`
  evaluation primitives directly; see the root `README.md` for limitations).
- `LORE_LEVEL`: `1`, `2`, `3`, or `4`.
- Optional x86-64 flags: `-DLORE_USE_AVX2=ON` and `-DLORE_USE_PCLMUL=ON`
  (requires `-DLORE_USE_AVX2=ON` and GCC/Clang). Binaries compiled with these
  flags require matching CPU features at runtime (no dynamic dispatch).

In a host CMake project, set the cache variables above, call
`add_subdirectory("path/to/Reference implementation")`, and link
`target_link_libraries(my_app PRIVATE Lore::lore)`. Include `api.h` from the
selected backend directory.

## Buffer Sizes (Bytes)

| Level | Public Key | Secret Key (SHAKE) | Secret Key (SM3) | Ciphertext | Shared Secret |
|---|---:|---:|---:|---:|---:|
| 1 (`LORE-128`) | 545 | 1,891 | 1,891 | 630 | 32 |
| 2 (`LORE-256`) | 1,057 | 3,973 | 3,941 | 1,152 | 32 |
| 3 (`LORE-384`) | 1,778 | 6,656 | 6,608 | 1,921 | 48 |
| 4 (`LORE-512`) | 2,114 | 8,470 | 8,406 | 2,536 | 64 |

## API Contract

Allocate disjoint buffers using `CRYPTO_*BYTES` macros and validate lengths
before calling the fixed-size entry points:

1. `crypto_kem_keypair(pk, sk)`: generates a key pair. Key generation retries
   when a candidate fails the spectral norm bound (`f_spectral`).
2. `crypto_kem_enc(ct, ss, pk)`: the caller must authenticate `pk` out-of-band
   before calling.
3. `crypto_kem_dec(ss, ct, sk)`: for a valid `sk`, invalid or tampered
   ciphertexts yield the implicit rejection secret and return `0`. A nonzero
   return indicates a malformed secret key or internal error.
4. Erase secret buffers after use. `randombytes()` aborts on OS entropy failure,
   and in the `SM3` backend the `void` hash/KDF wrappers in `lore_sm3_wrapper.c`
   call `abort()` if an internal allocation or `auxfunc.c` call fails.
   The `_derand` entry points are for deterministic testing and KAT reproduction.
