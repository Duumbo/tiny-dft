/* test_layout.c -- the column-major index helper, and the data-structure headers.
 *
 * Including every header here makes the compiler check their structs on each
 * `make test`: the build uses -Werror=padded, so a struct with padding fails
 * to compile. */
#include "atom/atom.h"
#include "atom/radial_grid.h"
#include "common/layout.h"
#include "common/xc_lda.h"
#include "test_util.h"

int main(void)
{
    /* 2 x 3 matrix, nrow = 2:  | a00 a01 a02 |
     *                          | a10 a11 a12 |
     * column-major memory: a00 a10 a01 a11 a02 a12 */
    CHECK(idx_cm(0, 0, 2) == 0);
    CHECK(idx_cm(1, 0, 2) == 1);
    CHECK(idx_cm(0, 1, 2) == 2);
    CHECK(idx_cm(1, 1, 2) == 3);
    CHECK(idx_cm(0, 2, 2) == 4);
    CHECK(idx_cm(1, 2, 2) == 5);

    /* Columns are contiguous: consecutive rows of one column are neighbours. */
    for (size_t j = 0; j < 4; j++)
        for (size_t i = 0; i + 1 < 5; i++)
            CHECK(idx_cm(i + 1, j, 5) == idx_cm(i, j, 5) + 1);

    /* Initializer order of shell (occ first, then n, l), as documented in atom.h. */
    shell s = {6.0, 2, 1};
    CHECK(s.occ == 6.0 && s.n == 2 && s.l == 1);

    return TEST_REPORT("test_layout");
}
