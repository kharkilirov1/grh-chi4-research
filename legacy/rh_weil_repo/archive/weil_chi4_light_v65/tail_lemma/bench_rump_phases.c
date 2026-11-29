#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <time.h>
#include <immintrin.h>

static double wall_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
/* Test bench_6x8 WITH -frounding-math vs WITHOUT */
