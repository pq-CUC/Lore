CC ?= gcc
CFLAGS_BASE = -O3 -Wall -Wextra -Wpedantic -Wmissing-prototypes -Wredundant-decls -Wshadow -Wpointer-arith -fomit-frame-pointer -I.
CFLAGS_SAN = -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -Wall -Wextra -Wpedantic -Wmissing-prototypes -Wredundant-decls -Wshadow -Wpointer-arith -I.
ifeq ($(PCLMUL),1)
ifneq ($(AVX2),1)
$(error PCLMUL=1 requires AVX2=1)
endif
CFLAGS_BASE += -mpclmul
CFLAGS_SAN += -mpclmul
endif
ifeq ($(AVX2),1)
CFLAGS_BASE += -mavx2
CFLAGS_SAN += -mavx2
OBJDIR = obj_avx2
MODE_STAMP = .lore_build_avx2$(if $(filter 1,$(PCLMUL)),_pclmul)
else
OBJDIR = obj
MODE_STAMP = .lore_build_ref
endif
LDFLAGS ?=
LDLIBS ?=

ifeq ($(OS),Windows_NT)
LDLIBS += -lbcrypt
endif

CFLAGS_1 = $(CFLAGS_BASE) -DLORE_LEVEL=1
CFLAGS_2 = $(CFLAGS_BASE) -DLORE_LEVEL=2
CFLAGS_3 = $(CFLAGS_BASE) -DLORE_LEVEL=3
CFLAGS_4 = $(CFLAGS_BASE) -DLORE_LEVEL=4

VPATH = .:test:kat

SOURCES_BASE = kem.c pke.c indcpa.c polyvec.c poly.c ntt.c reduce.c \
               lore_symmetric.c lore_hash.c lore_frame.c lore_xof.c verify.c
SOURCES_RANDOM_REAL = randombytes.c
SOURCES_RANDOM_KAT = rng.c
SOURCES_TEST_MAIN = test_lore.c
SOURCES_SPEED_MAIN = test_speed.c cpucycles.c speed_print.c
SOURCES_KAT_MAIN = PQCgenKAT_pke.c
SOURCES_API_KAT = KAT_KEM.c KEM_AlgorithmInstance.c drng.c auxfunc.c
COMMON_HEADERS = $(wildcard *.h test/*.h kat/*.h)

OBJECTS_BASE_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_BASE:.c=.o)))
OBJECTS_BASE_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_BASE:.c=.o)))
OBJECTS_BASE_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_BASE:.c=.o)))
OBJECTS_BASE_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_BASE:.c=.o)))

OBJECTS_RANDOM_REAL_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_REAL:.c=.o)))
OBJECTS_RANDOM_REAL_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_REAL:.c=.o)))
OBJECTS_RANDOM_REAL_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_REAL:.c=.o)))
OBJECTS_RANDOM_REAL_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_REAL:.c=.o)))

OBJECTS_RANDOM_KAT_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_KAT:.c=.o)))
OBJECTS_RANDOM_KAT_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_KAT:.c=.o)))
OBJECTS_RANDOM_KAT_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_KAT:.c=.o)))
OBJECTS_RANDOM_KAT_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_RANDOM_KAT:.c=.o)))

OBJECTS_TEST_MAIN_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_TEST_MAIN:.c=.o)))
OBJECTS_TEST_MAIN_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_TEST_MAIN:.c=.o)))
OBJECTS_TEST_MAIN_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_TEST_MAIN:.c=.o)))
OBJECTS_TEST_MAIN_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_TEST_MAIN:.c=.o)))

OBJECTS_SPEED_MAIN_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_SPEED_MAIN:.c=.o)))
OBJECTS_SPEED_MAIN_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_SPEED_MAIN:.c=.o)))
OBJECTS_SPEED_MAIN_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_SPEED_MAIN:.c=.o)))
OBJECTS_SPEED_MAIN_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_SPEED_MAIN:.c=.o)))

OBJECTS_KAT_MAIN_1 = $(addsuffix _1, $(addprefix $(OBJDIR)/, $(SOURCES_KAT_MAIN:.c=.o)))
OBJECTS_KAT_MAIN_2 = $(addsuffix _2, $(addprefix $(OBJDIR)/, $(SOURCES_KAT_MAIN:.c=.o)))
OBJECTS_KAT_MAIN_3 = $(addsuffix _3, $(addprefix $(OBJDIR)/, $(SOURCES_KAT_MAIN:.c=.o)))
OBJECTS_KAT_MAIN_4 = $(addsuffix _4, $(addprefix $(OBJDIR)/, $(SOURCES_KAT_MAIN:.c=.o)))

.PHONY: all check check-all san test speed kat kat_api clean

all: test

test: test_lore_1 test_lore_2 test_lore_3 test_lore_4 test_arithmetic_1 test_arithmetic_2 test_arithmetic_3 test_arithmetic_4
speed: test_speed_1 test_speed_2 test_speed_3 test_speed_4
kat: PQCgenKAT_pke_1 PQCgenKAT_pke_2 PQCgenKAT_pke_3 PQCgenKAT_pke_4
kat_api: KAT_KEM_1 KAT_KEM_2 KAT_KEM_3 KAT_KEM_4

KAT_KEM_1: $(OBJECTS_BASE_1) $(OBJECTS_RANDOM_REAL_1) $(addsuffix _1,$(addprefix $(OBJDIR)/,$(SOURCES_API_KAT:.c=.o)))
	$(CC) $(CFLAGS_1) $^ -o $@ $(LDFLAGS) $(LDLIBS)
KAT_KEM_2: $(OBJECTS_BASE_2) $(OBJECTS_RANDOM_REAL_2) $(addsuffix _2,$(addprefix $(OBJDIR)/,$(SOURCES_API_KAT:.c=.o)))
	$(CC) $(CFLAGS_2) $^ -o $@ $(LDFLAGS) $(LDLIBS)
KAT_KEM_3: $(OBJECTS_BASE_3) $(OBJECTS_RANDOM_REAL_3) $(addsuffix _3,$(addprefix $(OBJDIR)/,$(SOURCES_API_KAT:.c=.o)))
	$(CC) $(CFLAGS_3) $^ -o $@ $(LDFLAGS) $(LDLIBS)
KAT_KEM_4: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(addsuffix _4,$(addprefix $(OBJDIR)/,$(SOURCES_API_KAT:.c=.o)))
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_lore_1: $(OBJECTS_BASE_1) $(OBJECTS_RANDOM_REAL_1) $(OBJECTS_TEST_MAIN_1)
	$(CC) $(CFLAGS_1) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_lore_2: $(OBJECTS_BASE_2) $(OBJECTS_RANDOM_REAL_2) $(OBJECTS_TEST_MAIN_2)
	$(CC) $(CFLAGS_2) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_lore_3: $(OBJECTS_BASE_3) $(OBJECTS_RANDOM_REAL_3) $(OBJECTS_TEST_MAIN_3)
	$(CC) $(CFLAGS_3) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_lore_4: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJECTS_TEST_MAIN_4)
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_arithmetic_1: $(OBJDIR)/poly.o_1 $(OBJDIR)/ntt.o_1 $(OBJDIR)/reduce.o_1 $(OBJDIR)/verify.o_1 $(OBJDIR)/test_arithmetic.o_1
	$(CC) $(CFLAGS_1) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_arithmetic_2: $(OBJDIR)/poly.o_2 $(OBJDIR)/ntt.o_2 $(OBJDIR)/reduce.o_2 $(OBJDIR)/verify.o_2 $(OBJDIR)/test_arithmetic.o_2
	$(CC) $(CFLAGS_2) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_arithmetic_3: $(OBJDIR)/poly.o_3 $(OBJDIR)/ntt.o_3 $(OBJDIR)/reduce.o_3 $(OBJDIR)/verify.o_3 $(OBJDIR)/test_arithmetic.o_3
	$(CC) $(CFLAGS_3) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_arithmetic_4: $(OBJDIR)/poly.o_4 $(OBJDIR)/ntt.o_4 $(OBJDIR)/reduce.o_4 $(OBJDIR)/verify.o_4 $(OBJDIR)/test_arithmetic.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_l4_new: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJDIR)/test_l4_new.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_sampler: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJDIR)/test_sampler.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_bch_encoding: $(OBJDIR)/verify.o_4 $(OBJDIR)/test_bch_encoding.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_api_contract: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJDIR)/test_api_contract.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_call_layer: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJDIR)/test_call_layer.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_keccak_xof: $(OBJDIR)/verify.o_4 $(OBJDIR)/lore_xof.o_4 $(OBJDIR)/test_keccak_xof.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

test_threads: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJDIR)/test_threads.o_4
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS) -pthread

test_speed_1: $(OBJECTS_BASE_1) $(OBJECTS_RANDOM_REAL_1) $(OBJECTS_SPEED_MAIN_1)
	$(CC) $(CFLAGS_1) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_speed_2: $(OBJECTS_BASE_2) $(OBJECTS_RANDOM_REAL_2) $(OBJECTS_SPEED_MAIN_2)
	$(CC) $(CFLAGS_2) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_speed_3: $(OBJECTS_BASE_3) $(OBJECTS_RANDOM_REAL_3) $(OBJECTS_SPEED_MAIN_3)
	$(CC) $(CFLAGS_3) $^ -o $@ $(LDFLAGS) $(LDLIBS)
test_speed_4: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_REAL_4) $(OBJECTS_SPEED_MAIN_4)
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

PQCgenKAT_pke_1: $(OBJECTS_BASE_1) $(OBJECTS_RANDOM_KAT_1) $(OBJECTS_KAT_MAIN_1)
	$(CC) $(CFLAGS_1) $^ -o $@ $(LDFLAGS) $(LDLIBS)
PQCgenKAT_pke_2: $(OBJECTS_BASE_2) $(OBJECTS_RANDOM_KAT_2) $(OBJECTS_KAT_MAIN_2)
	$(CC) $(CFLAGS_2) $^ -o $@ $(LDFLAGS) $(LDLIBS)
PQCgenKAT_pke_3: $(OBJECTS_BASE_3) $(OBJECTS_RANDOM_KAT_3) $(OBJECTS_KAT_MAIN_3)
	$(CC) $(CFLAGS_3) $^ -o $@ $(LDFLAGS) $(LDLIBS)
PQCgenKAT_pke_4: $(OBJECTS_BASE_4) $(OBJECTS_RANDOM_KAT_4) $(OBJECTS_KAT_MAIN_4)
	$(CC) $(CFLAGS_4) $^ -o $@ $(LDFLAGS) $(LDLIBS)

$(MODE_STAMP):
	@rm -f .lore_build_*
	@touch $@

$(OBJDIR):
	@mkdir -p $(OBJDIR)

$(OBJDIR)/lore_xof.o_1 $(OBJDIR)/lore_xof.o_2 $(OBJDIR)/lore_xof.o_3 $(OBJDIR)/lore_xof.o_4: fips202.c

$(OBJDIR)/%.o_1: %.c $(COMMON_HEADERS) $(MODE_STAMP) | $(OBJDIR)
	$(CC) $(CFLAGS_1) -c $< -o $@
$(OBJDIR)/%.o_2: %.c $(COMMON_HEADERS) $(MODE_STAMP) | $(OBJDIR)
	$(CC) $(CFLAGS_2) -c $< -o $@
$(OBJDIR)/%.o_3: %.c $(COMMON_HEADERS) $(MODE_STAMP) | $(OBJDIR)
	$(CC) $(CFLAGS_3) -c $< -o $@
$(OBJDIR)/%.o_4: %.c $(COMMON_HEADERS) $(MODE_STAMP) | $(OBJDIR)
	$(CC) $(CFLAGS_4) -c $< -o $@

check: test
	./test_arithmetic_1
	./test_arithmetic_2
	./test_arithmetic_3
	./test_arithmetic_4
	./test_lore_1
	./test_lore_2
	./test_lore_3
	./test_lore_4

check-all: check test_l4_new test_sampler test_api_contract test_bch_encoding test_threads test_call_layer test_keccak_xof
	./test_l4_new
	./test_sampler
	./test_api_contract
	./test_bch_encoding
	./test_threads
	./test_call_layer
	./test_keccak_xof

san:
	set -e; \
	for lvl in 1 2 3 4; do \
		$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl poly.c ntt.c reduce.c verify.c test/test_arithmetic.c -o test_arith_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_arith_san_$$lvl; \
		$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(SOURCES_BASE) $(SOURCES_RANDOM_REAL) test/test_lore.c -o test_lore_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_lore_san_$$lvl; \
		$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(SOURCES_BASE) $(SOURCES_RANDOM_REAL) test/test_api_contract.c -o test_api_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_api_san_$$lvl; \
		$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl $(SOURCES_BASE) $(SOURCES_RANDOM_REAL) test/test_sampler.c -o test_sampler_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_sampler_san_$$lvl; \
	done; \
	for lvl in 2 3 4; do \
		$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=$$lvl verify.c test/test_bch_encoding.c -o test_bch_san_$$lvl $(LDFLAGS) $(LDLIBS); \
		./test_bch_san_$$lvl; \
	done; \
	$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=4 $(SOURCES_BASE) $(SOURCES_RANDOM_REAL) test/test_l4_new.c -o test_l4_san $(LDFLAGS) $(LDLIBS); \
	./test_l4_san; \
	$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=4 $(SOURCES_BASE) $(SOURCES_RANDOM_REAL) test/test_call_layer.c -o test_call_san $(LDFLAGS) $(LDLIBS); \
	./test_call_san; \
	$(CC) $(CFLAGS_SAN) -DLORE_LEVEL=4 verify.c lore_xof.c test/test_keccak_xof.c -o test_xof_san $(LDFLAGS) $(LDLIBS); \
	./test_xof_san; \
	rm -f test_arith_san_* test_lore_san_* test_api_san_* test_sampler_san_* test_bch_san_* test_l4_san test_call_san test_xof_san

clean:
	rm -rf obj obj_avx2 .lore_build_*
	rm -f test_lore_* test_arithmetic_* test_speed_* test_l4_new test_sampler test_threads test_bch_encoding \
	      test_api_contract test_call_layer test_keccak_xof PQCgenKAT_pke_* KAT_KEM_[1-4] \
	      test_arith_san_* test_lore_san_* test_api_san_* test_sampler_san_* test_bch_san_* \
	      test_l4_san test_call_san test_xof_san kat/*.req kat/*.rsp
