# LORE: A Lattice-Based KEM with Variable Modulus and CRT Compression

This repository contains the C11 reference implementations (`Lore-SHAKE` and
`Lore-SM3`) and parameter/DFR verification scripts for the **LORE** Key
Encapsulation Mechanism (protocol revision `v8`, frame version byte `8`).

LORE combines a composite modulus $Q = t \cdot q$ (fixed $q = 257$, small
$t \in \{2, 4\}$) with Chinese Remainder Theorem (CRT) compression, fixed-weight
secret sampling with spectral filtering, randomized rounding, and compact
radix-257 packing across four parameter sets (128-, 256-, 384-, and 512-bit
targets).

## Directory Structure

```text
.
├── Reference implementation/
│   ├── CMakeLists.txt
│   ├── INTEGRATION.md
│   ├── Lore-SHAKE/ref/          # Keccak-XOF backend, tests, and KAT vectors
│   └── Lore-SM3/ref/            # Official ICCS/NGCC SM3 auxfunc.c backend, tests, and KAT vectors
├── Security estimation/
│   ├── Lore_failure/            # Rational DFR certificates (certificate.py, joint.py, twiddles.py)
│   └── Lore_security/           # Lattice Estimator and LORE parameter script
├── LICENSE
└── README.md
```

## Parameter Sets

| Level | Suite | Ring $n$ | Rank $k$ | $(q, t)$ | Code | PK (B) | CT (B) | PK+CT (B) | KEM SK SHAKE / SM3 (B) | SS (B) |
|---|---|---:|---:|---|---|---:|---:|---:|---:|---:|
| 1 | `v8-H-L1-G162` | 512 | 1 | `(257, 2)` | REP4 + G162 | 545 | 630 | 1,175 | 1,891 / 1,891 | 32 |
| 2 | `v8-K-C6-L2` | 512 | 2 | `(257, 2)` | BCH(508, 256, 30) | 1,057 | 1,152 | 2,209 | 3,973 / 3,941 | 32 |
| 3 | `v8-K-C6-L3` | 512 | 3 | `(257, 4)` | BCH(510, 384, 14) | 1,778 | 1,921 | 3,699 | 6,656 / 6,608 | 48 |
| 4 | `v8-K-C7-L4` | 1024 | 2 | `(257, 2)` | BCH(1022, 512, 57) | 2,114 | 2,536 | 4,650 | 8,470 / 8,406 | 64 |

## 1. Building and Testing (`Reference implementation/`)

### Makefile

Inside `Reference implementation/Lore-SHAKE/ref` or `Reference implementation/Lore-SM3/ref`:

```sh
make check                          # arithmetic and PKE/KEM regression tests (levels 1..4)
make check-all                      # full suite (BCH, sampler, API contract, call layer, threads)
make san                            # ASan + UBSan with -fno-sanitize-recover=all
make kat_api                        # build KAT_KEM_1..4
make speed                          # build test_speed_1..4
make AVX2=1 check kat_api           # optional x86-64 AVX2 build
make AVX2=1 PCLMUL=1 check kat_api  # optional x86-64 AVX2 + PCLMULQDQ build (t=2)
```

### CMake

From `Reference implementation/`:

```sh
cmake -S . -B build-shake-l1 -DCMAKE_BUILD_TYPE=Release \
  -DLORE_BACKEND=SHAKE -DLORE_LEVEL=1 -DLORE_BUILD_TESTS=ON
cmake --build build-shake-l1 -j
ctest --test-dir build-shake-l1 --output-on-failure
```

Pass `-DLORE_BACKEND=SM3` for the SM3 backend and `-DLORE_LEVEL=1..4` for the
parameter set. Optional x86-64 acceleration flags are `-DLORE_USE_AVX2=ON` and
`-DLORE_USE_PCLMUL=ON` (requiring matching CPU support at runtime). See
`Reference implementation/INTEGRATION.md` for host integration details.

### Known Answer Tests (KAT)

Running `./KAT_KEM_1` through `./KAT_KEM_4` writes the deterministic KAT files
under `output/`. The verified SHA-256 digests are:

| File | SHA-256 |
|---|---|
| `Lore-SHAKE/ref/output/KAT_KEM_Lore-SHAKE-v8-H-L1-G162.txt` | `7aaac0f7e4b17b0368c421c114980e45a79b7e94c2492504b25215f5dcfd250e` |
| `Lore-SHAKE/ref/output/KAT_KEM_Lore-SHAKE-v8-K-C6-L2.txt` | `3c27bc16de12229d57d81302f9a237bbb0e6b6069b11dff3d7ca2feac18592f3` |
| `Lore-SHAKE/ref/output/KAT_KEM_Lore-SHAKE-v8-K-C6-L3.txt` | `9abad8a2bee267ea1286915b8bf19b1c66a4c6f11e75fdf341b551e5ed626426` |
| `Lore-SHAKE/ref/output/KAT_KEM_Lore-SHAKE-v8-K-C7-L4.txt` | `5b369f662c8a84f12418bac1611a06d8d91f8b28b9515d11417a0e9731c35d1b` |
| `Lore-SM3/ref/output/KAT_KEM_Lore-SM3-v8-H-L1-G162.txt` | `80382e50e0bf48d4f47a63f3aaba9cc7d32d2bfb4d390e81b5a2dbdf0bb12643` |
| `Lore-SM3/ref/output/KAT_KEM_Lore-SM3-v8-K-C6-L2.txt` | `6044a414f27ac13f075a3193aad990475e05b7cda7bdce9d829ffc62bf07042d` |
| `Lore-SM3/ref/output/KAT_KEM_Lore-SM3-v8-K-C6-L3.txt` | `935f02595157a3bc80c69ce4bfb1369fa221e1bc5b87f01a97062d3389ee7765` |
| `Lore-SM3/ref/output/KAT_KEM_Lore-SM3-v8-K-C7-L4.txt` | `b654515e9c2f1e8482802f9e29285f3438d85967177e856e250d9a9ccb7a7b90` |

## 2. Important Notes and Known Limitations

### Official SM3 Evaluation Backend (`Lore-SM3/ref`)

`Lore-SM3/ref` directly calls the official ICCS/NGCC evaluation routines
(`sm3hash`, `pseudohash`, and `pseudoXOF`) provided in `auxfunc.c`:

- **Evaluation placeholder only**: ICCS/NGCC provides `pseudohash` and
  `pseudoXOF` as auxiliary routines for algorithm submission correctness and
  preliminary evaluation. Extending SM3 output lengths via these wrappers does
  **not** establish full 384-bit or 512-bit cryptographic security; do not
  deploy the SM3 backend as a production 384/512-bit instantiation without an
  audited hash backend.
- **Bit-oriented upstream implementation**: `auxfunc.c` operates bit-by-bit,
  allocates temporary buffers per call, and does not zeroize its internal
  buffers (only the wrapper layer in `lore_sm3_wrapper.c` calls `lore_memzero`).
  Consequently, `Lore-SM3/ref` is significantly slower than a byte-oriented or
  vectorized SM3 implementation and does not provide hardened secret erasure
  inside `auxfunc.c`.
- **Minimal upstream safety patches & error handling**: Two minimal safety
  fixes are applied to `Lore-SM3/ref/auxfunc.c` while keeping all outputs
  bit-identical to the official routine: (i) the upstream `L_SHIFT` macro
  shifted by 32 when the rotation count was 0 (undefined behavior in C11/UBSan)
  and is replaced by a safe `sm3_rotl32` helper; (ii) error branches in
  `pseudohash_*` and `pseudoXOF` free previously allocated buffers before
  returning on allocation or HMAC failure. Because the SM3 wrapper's
  fixed-return helpers (`lore_hash_h`, `lore_hash_g`, `lore_kdf`,
  `lore_expand_seed`) cannot propagate `malloc` failures to their `void`
  callers, they call `abort()` if an internal allocation or `auxfunc.c` call
  fails. `drng.c` is used only in the KAT harness (and likewise uses
  `sm3_rotl32`), and `Lore-SHAKE/ref/auxfunc.c` is used only by the SHAKE KAT
  harness rather than the `Lore-SHAKE` library.

### Keccak-XOF Backend (`Lore-SHAKE/ref`)

- L1 uses SHAKE128 (rate 168 B) for matrix expansion and SHAKE256 (rate 136 B)
  elsewhere; L2 uses SHAKE256 throughout.
- L3 (rate 104 B, capacity 768 bits) and L4 (rate 72 B, capacity 1024 bits) use
  extended-capacity Keccak-f[1600] sponges with domain suffix `0x1f`. They are
  parameterized Keccak extensions rather than standardized FIPS 202 SHAKE
  functions.

### Wire Compatibility, Side-Channel Scope, and DFR Bounds

- **Wire compatibility**: Revision `v8` uses frame version byte `8` across all
  levels and is not interoperable with earlier revisions (`1..7`), even when key
  and ciphertext byte lengths match. Peers must agree on backend, level, and
  revision out-of-band.
- **Side-channel scope**: Secret-dependent operations in `indcpa.c`, `kem.c`,
  `v6_sampler.h`, `bch_fixed.h`, `grid162.h`, `active.h`, `poly.c`, `ntt.c`, and
  `verify.c` avoid secret-dependent branches and secret memory indexing, and
  erase temporary secrets via `lore_memzero`. However, `crypto_kem_keypair`
  performs variable-time spectral-norm rejection (`f_spectral`) by design.
  Regression tests and disassembly checks do not constitute formal constant-time
  verification or physical side-channel evaluation.
- **DFR bounds**: Under an ideal independent-stream model without assuming
  independence across decoded coordinates, `Security estimation/Lore_failure/`
  certifies $\log_2 U \approx -130.58$ for L1 (`certificate.py`) and loose
  upper bounds of $-33.39$, $-107.94$, and $-37.66$ for L2, L3, and L4-A
  (`joint.py`).

## 3. Security and DFR Scripts (`Security estimation/`)

### DFR Certificates (`Lore_failure/`)

```sh
cd "Security estimation/Lore_failure"
python3 certificate.py   # L1 (G162 + REP4) rational DFR certificate (requires numpy)
python3 joint.py         # L2, L3, L4-A correlation-free BCH joint bounds
python3 twiddles.py      # interval verification of f_twiddles.h within 2^-30
```

### Lattice Security Estimation (`Lore_security/`)

```sh
cd "Security estimation/Lore_security"
sage ./my-lwe-tests/test_my_params_crt.py
```

## License and Third-Party Notices

Original LORE code is released under the [MIT License](LICENSE).

- **BCH codec**: The legacy GPLv2 `bch_codec.c`/`bch_codec.h` files have been
  removed and replaced by the self-contained fixed-time implementation in
  `bch_fixed.h`.
- **Keccak / FIPS 202**: `Lore-SHAKE/ref/fips202.c` and `fips202.h` are
  public-domain reference implementations.
- **ICCS / NGCC evaluation utilities**: `auxfunc.c`, `auxfunc.h`, `drng.c`,
  `drng.h`, `KAT_KEM.c`, and `KEM_AlgorithmInstance.h` retain their original
  ICCS notices.
- **NIST / SUPERCOP test utilities**: `kat/rng.c`, `kat/rng.h`,
  `kat/PQCgenKAT_pke.c`, and `test/cpucycles.c` are excluded from the
  `Lore::lore` static library target.
