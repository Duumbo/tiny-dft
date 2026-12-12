/* test_util.h -- minimal helpers for plain-C test programs (no framework, rule R6).
 *
 * Each test program counts failures and returns them from main(); `make test`
 * runs every program and stops at the first one that fails.
 * Every CHECK_CLOSE states its tolerance; the justification goes in a comment
 * next to the call (rule R6: "Tolerances are stated and justified").
 */
#ifndef TINYDFT_TEST_UTIL_H
#define TINYDFT_TEST_UTIL_H

#include <math.h>
#include <stdio.h>

static int test_failures = 0;

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);  \
            test_failures++;                                                   \
        }                                                                      \
    } while (0)

#define CHECK_CLOSE(got, want, tol)                                            \
    do {                                                                       \
        double g_ = (got), w_ = (want), t_ = (tol);                            \
        if (!(fabs(g_ - w_) <= t_)) {                                          \
            fprintf(stderr, "  FAIL %s:%d: %s = %.17g, expected %.17g "        \
                    "(diff %.3e > tol %.3e)\n", __FILE__, __LINE__, #got,      \
                    g_, w_, fabs(g_ - w_), t_);                                \
            test_failures++;                                                   \
        }                                                                      \
    } while (0)

/* Call at the end of main(): prints the result and returns the exit status. */
#define TEST_REPORT(name)                                                      \
    (printf("%-32s %s (%d failure%s)\n", (name),                               \
            test_failures ? "FAIL" : "ok", test_failures,                      \
            test_failures == 1 ? "" : "s"), test_failures ? 1 : 0)

#endif /* TINYDFT_TEST_UTIL_H */
