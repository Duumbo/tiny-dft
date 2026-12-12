/* check.h -- invariant checks that are always active.
 *
 * Project rule R6: functions assert their invariants in the code, not only in tests.
 * Unlike assert() from <assert.h>, TD_ASSERT is NOT removed when NDEBUG is defined:
 * a broken physical invariant (e.g. a density that does not integrate to the electron
 * count) must stop the run in every build.
 *
 * Usage:  TD_ASSERT(n > 0, "grid needs at least one point");
 *         TD_ASSERT_CLOSE(norm, 1.0, 1e-10, "orbital not normalised");
 */
#ifndef TINYDFT_CHECK_H
#define TINYDFT_CHECK_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define TD_ASSERT(cond, msg)                                                   \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "%s:%d: %s: invariant failed: %s\n  (%s)\n",       \
                    __FILE__, __LINE__, __func__, #cond, (msg));               \
            abort();                                                           \
        }                                                                      \
    } while (0)

/* |a - b| <= tol. The caller states the tolerance and justifies it in a comment. */
#define TD_ASSERT_CLOSE(a, b, tol, msg)                                        \
    do {                                                                       \
        double td_a_ = (a), td_b_ = (b), td_tol_ = (tol);                      \
        if (!(fabs(td_a_ - td_b_) <= td_tol_)) {                               \
            fprintf(stderr, "%s:%d: %s: invariant failed: |%s - %s| <= %s\n"   \
                    "  values: %.17g vs %.17g (diff %.3e, tol %.3e)\n  (%s)\n",\
                    __FILE__, __LINE__, __func__, #a, #b, #tol, td_a_, td_b_,  \
                    fabs(td_a_ - td_b_), td_tol_, (msg));                      \
            abort();                                                           \
        }                                                                      \
    } while (0)

#endif /* TINYDFT_CHECK_H */
