CC ?= gcc
CFLAGS ?= -O3 -Wall -Wextra -Wpedantic -Wmissing-prototypes -Wredundant-decls -Wshadow -Wpointer-arith -fomit-frame-pointer
CFLAGS_SAN = -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -Wall -Wextra -Wpedantic -Wmissing-prototypes -Wredundant-decls -Wshadow -Wpointer-arith
ifeq ($(PCLMUL),1)
ifneq ($(AVX2),1)
$(error PCLMUL=1 requires AVX2=1)
endif
CFLAGS += -mpclmul
CFLAGS_SAN += -mpclmul
endif
ifeq ($(AVX2),1)
CFLAGS += -mavx2
CFLAGS_SAN += -mavx2
MODE_STAMP = .lore_build_avx2$(if $(filter 1,$(PCLMUL)),_pclmul)
else
MODE_STAMP = .lore_build_ref
endif
CPPFLAGS ?= -I. -DLORE_BACKEND_SM3
LDFLAGS ?=
LDLIBS ?=

ifeq ($(OS),Windows_NT)
LDLIBS += -lbcrypt
endif

CORE = kem.c pke.c indcpa.c polyvec.c poly.c ntt.c reduce.c \
       lore_symmetric.c lore_sm3_wrapper.c lore_frame.c auxfunc.c verify.c randombytes.c
KAT = KAT_KEM.c KEM_AlgorithmInstance.c drng.c
HEADERS = $(wildcard *.h test/*.h)

.PHONY: all kat_api test check check-all san speed clean

all: test
kat_api: KAT_KEM_1 KAT_KEM_2 KAT_KEM_3 KAT_KEM_4
test: test_lore_1 test_lore_2 test_lore_3 test_lore_4 test_arithmetic_1 test_arithmetic_2 test_arithmetic_3 test_arithmetic_4
speed: test_speed_1 test_speed_2 test_speed_3 test_speed_4

$(MODE_STAMP):
	@rm -f .lore_build_*
	@touch $@

KAT_KEM_%: $(CORE) $(KAT) $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=$* $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_lore_%: $(CORE) test/test_lore.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=$* $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_arithmetic_%: poly.c ntt.c reduce.c verify.c test/test_arithmetic.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=$* $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_speed_%: $(CORE) test/test_speed.c test/cpucycles.c test/speed_print.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=$* $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_l4_new: $(CORE) test/test_l4_new.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_sampler: $(CORE) test/test_sampler.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_api_contract: $(CORE) test/test_api_contract.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_call_layer: $(CORE) test/test_call_layer.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_bch_encoding: verify.c test/test_bch_encoding.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS)

test_threads: $(CORE) test/test_threads.c $(HEADERS) $(MODE_STAMP)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DLORE_LEVEL=4 $(filter %.c,$^) -o $@ $(LDFLAGS) $(LDLIBS) -pthread

check: test
	./test_arithmetic_1
	./test_arithmetic_2
	./test_arithmetic_3
	./test_arithmetic_4
	./test_lore_1
	./test_lore_2
	./test_lore_3
	./test_lore_4

check-all: check test_l4_new test_sampler test_api_contract test_bch_encoding test_threads test_call_layer
	./test_l4_new
	./test_sampler
	./test_api_contract
	./test_bch_encoding
	./test_threads
	./test_call_layer

san:
	set -e; \
	for lvl in 1 2 3 4; do \
		$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl poly.c ntt.c reduce.c verify.c test/test_arithmetic.c -o test_arith_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_arith_san_$$lvl; \
		$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(CORE) test/test_lore.c -o test_lore_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_lore_san_$$lvl; \
		$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(CORE) test/test_api_contract.c -o test_api_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_api_san_$$lvl; \
		$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(CORE) test/test_sampler.c -o test_sampler_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_sampler_san_$$lvl; \
	done; \
	for lvl in 2 3 4; do \
		$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl verify.c test/test_bch_encoding.c -o test_bch_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_bch_san_$$lvl; \
	done; \
	$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=4 $(CORE) test/test_l4_new.c -o test_l4_san $(LDFLAGS) $(LDLIBS); \
	./test_l4_san; \
	$(CC) $(CPPFLAGS) $(CFLAGS_SAN) -DLORE_LEVEL=4 $(CORE) test/test_call_layer.c -o test_call_san $(LDFLAGS) $(LDLIBS); \
	./test_call_san; \
	rm -f test_arith_san_* test_lore_san_* test_api_san_* test_sampler_san_* test_bch_san_* test_l4_san test_call_san

clean:
	rm -f .lore_build_* KAT_KEM_[1-4] test_lore_[1-4] test_arithmetic_[1-4] test_speed_[1-4] \
	      test_l4_new test_sampler test_api_contract test_bch_encoding test_threads test_call_layer \
	      test_arith_san_* test_lore_san_* test_api_san_* test_sampler_san_* test_bch_san_* \
	      test_l4_san test_call_san
