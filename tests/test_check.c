/* test_check.c -- the invariant macros of src/common/check.h:
 * they pass silently when the invariant holds, abort when it is broken,
 * and stay active even when NDEBUG is defined. */
#define _POSIX_C_SOURCE 200809L
#define NDEBUG /* TD_ASSERT must survive this */

#include "common/check.h"
#include "test_util.h"

#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>

/* Run f in a child process; return 1 if the child was killed by SIGABRT. */
static int aborts(void (*f)(void))
{
    fflush(NULL);
    pid_t pid = fork();
    if (pid == 0) {
        freopen("/dev/null", "w", stderr); /* hide the expected message */
        f();
        _exit(0);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
}

static void ok_assert(void)  { TD_ASSERT(1 + 1 == 2, "arithmetic"); }
static void bad_assert(void) { TD_ASSERT(1 + 1 == 3, "arithmetic"); }
/* Tolerances below are arbitrary test values: only the comparison logic is tested. */
static void ok_close(void)   { TD_ASSERT_CLOSE(1.0, 1.0 + 1e-12, 1e-10, "close"); }
static void bad_close(void)  { TD_ASSERT_CLOSE(1.0, 1.1, 1e-10, "not close"); }
static void nan_close(void)  { TD_ASSERT_CLOSE(NAN, 1.0, 1e-10, "NaN must fail"); }

int main(void)
{
    CHECK(!aborts(ok_assert));
    CHECK(aborts(bad_assert));
    CHECK(!aborts(ok_close));
    CHECK(aborts(bad_close));
    CHECK(aborts(nan_close));
    return TEST_REPORT("test_check");
}
