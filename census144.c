/* Erdős #144: exact census of integers with no close divisor pair.
 *
 * n is "good" if it has divisors d < e < 2d, else an "exception".
 * Lemma: n is good iff some "kernel" k = a*b divides n, where
 * a < b < 2a and gcd(a,b) = 1.
 *   (=>) Given d < e < 2d dividing n, put g = gcd(d,e), a = d/g,
 *        b = e/g. Then a < b < 2a, gcd(a,b)=1, and a*b = lcm(d,e)/g
 *        ... in fact lcm(d,e) = g*a*b divides n, so a*b divides n.
 *   (<=) If a*b | n with a < b < 2a, then a and b are themselves
 *        divisors of n forming a close pair.
 * Hence it suffices to mark multiples of the minimal kernels
 * (kernels with no proper divisor that is also a kernel): every
 * kernel is a multiple of a minimal one by finite descent.
 *
 * Usage: ./census144 N   (exact census for 1 <= n <= N)
 * Memory: about 2 bytes per integer up to N plus the kernel list.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}
static long lgcd(long a, long b) {
    while (b) { long t = a % b; a = b; b = t; }
    return a;
}

int main(int argc, char **argv) {
    if (argc != 2) { fprintf(stderr, "usage: %s N\n", argv[0]); return 1; }
    long N = atol(argv[1]);
    if (N < 10) { fprintf(stderr, "N too small\n"); return 1; }
    double t0 = now_s();

    /* 1. Enumerate all kernels k = a*b <= N, a < b < 2a, gcd(a,b)=1.
          a^2 < a*b <= N, so a < sqrt(N). */
    unsigned char *is_kernel = calloc((size_t)N + 1, 1);
    if (!is_kernel) { fprintf(stderr, "oom\n"); return 1; }
    for (long a = 2; a * a < N; a++) {
        long bmax = 2 * a - 1;
        if (bmax > N / a) bmax = N / a;
        for (long b = a + 1; b <= bmax; b++)
            if (lgcd(a, b) == 1) is_kernel[a * b] = 1;
    }
    printf("kernels enumerated: %.2f s\n", now_s() - t0);
    fflush(stdout);

    /* 2. Minimal kernels, in increasing order: a kernel is minimal
          iff no earlier minimal kernel divides it. */
    unsigned char *redundant = calloc((size_t)N + 1, 1);
    uint32_t *mins = malloc(sizeof(uint32_t) * 64000000u);
    if (!redundant || !mins) { fprintf(stderr, "oom\n"); return 1; }
    long nmins = 0;
    for (long k = 6; k <= N; k++) {
        if (is_kernel[k] && !redundant[k]) {
            if (nmins >= 64000000L) { fprintf(stderr, "kernel list overflow\n"); return 1; }
            mins[nmins++] = (uint32_t)k;
            for (long m = 2 * k; m <= N; m += k) redundant[m] = 1;
        }
    }
    free(is_kernel);
    free(redundant);
    printf("minimal kernels <= %ld: %ld (%.2f s)\n", N, nmins, now_s() - t0);
    fflush(stdout);

    /* 3. Mark multiples of minimal kernels, in parallel over
          disjoint ranges of n (no shared writes). */
    unsigned char *good = calloc((size_t)N + 1, 1);
    if (!good) { fprintf(stderr, "oom\n"); return 1; }
    long nchunks = 64;
    #pragma omp parallel for schedule(dynamic, 1)
    for (long c = 0; c < nchunks; c++) {
        long lo = 1 + (N * c) / nchunks;
        long hi = (N * (c + 1)) / nchunks;
        for (long i = 0; i < nmins; i++) {
            long k = mins[i];
            long m = (lo + k - 1) / k * k;
            for (; m <= hi; m += k) good[m] = 1;
        }
    }
    free(mins);

    /* 4. Count exceptions at checkpoints; FNV-1a hash of the
          good/exception indicator bytes for 1..N. */
    static const long checkpoints[] = {
        10L, 100L, 1000L, 10000L, 100000L, 1000000L, 10000000L,
        100000000L, 200000000L, 500000000L, 1000000000L
    };
    long exc = 0, largest = 0;
    uint64_t hash = 1469598103934665603ULL;
    size_t ci = 0;
    for (long n = 1; n <= N; n++) {
        hash ^= good[n];
        hash *= 1099511628211ULL;
        if (!good[n]) { exc++; largest = n; }
        while (ci < sizeof(checkpoints) / sizeof(long) &&
               checkpoints[ci] == n) {
            printf("E(%ld) = %ld\n", n, exc);
            ci++;
        }
    }
    printf("exceptions <= %ld: %ld\n", N, exc);
    printf("largest exception <= %ld: %ld\n", N, largest);
    printf("fnv1a64 indicator hash: %016llx\n", (unsigned long long)hash);
    printf("total: %.2f s\n", now_s() - t0);
    free(good);
    return 0;
}
