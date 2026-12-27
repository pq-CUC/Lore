/* Test-only build of the fallback backend, even on Linux with getrandom. */
#define _DEFAULT_SOURCE
#include <sys/syscall.h>
#undef SYS_getrandom
#include "../randombytes.c"
