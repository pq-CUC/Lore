#if !defined(_WIN32)
#define _DEFAULT_SOURCE
#endif

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#if defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <bcrypt.h>
#ifdef _MSC_VER
#pragma comment(lib, "bcrypt.lib")
#endif
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
/* arc4random_buf is declared in <stdlib.h> */
#else
#include <errno.h>
#include <fcntl.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif

#include "randombytes.h"

#if !defined(_WIN32) && !defined(__APPLE__) && !defined(__FreeBSD__) && \
    !defined(__OpenBSD__) && !defined(__NetBSD__)
static void randombytes_urandom(uint8_t *out, size_t outlen)
{
    int fd = -1;
    while (fd == -1) {
        fd = open("/dev/urandom", O_RDONLY | O_CLOEXEC);
        if (fd == -1 && errno == EINTR) {
            continue;
        }
        if (fd == -1) {
            abort();
        }
    }

    while (outlen > 0) {
        ssize_t ret = read(fd, out, outlen);
        if (ret == -1 && errno == EINTR) {
            continue;
        }
        if (ret <= 0) {
            close(fd);
            abort();
        }
        out += (size_t)ret;
        outlen -= (size_t)ret;
    }
    close(fd);
}
#endif

void randombytes(uint8_t *out, size_t outlen)
{
    if (outlen == 0) {
        return;
    }
    if (out == NULL) {
        abort();
    }

#if defined(_WIN32)
    while (outlen > 0) {
        ULONG chunk = outlen > 0x7fffffffUL ? 0x7fffffffUL : (ULONG)outlen;
        if (BCryptGenRandom(NULL, out, chunk, BCRYPT_USE_SYSTEM_PREFERRED_RNG) != 0) {
            abort();
        }
        out += chunk;
        outlen -= chunk;
    }
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    arc4random_buf(out, outlen);
#elif defined(SYS_getrandom)
    while (outlen > 0) {
        ssize_t ret = syscall(SYS_getrandom, out, outlen, 0);
        if (ret == -1 && errno == EINTR) {
            continue;
        }
        if (ret == -1 && errno == ENOSYS) {
            randombytes_urandom(out, outlen);
            return;
        }
        if (ret <= 0) {
            abort();
        }
        out += (size_t)ret;
        outlen -= (size_t)ret;
    }
#else
    randombytes_urandom(out, outlen);
#endif
}
