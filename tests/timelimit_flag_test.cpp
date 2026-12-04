// The CSP time-limit status flag.
//
// The branch-and-cut engine used to print "TIME LIMIT EXCEEDED" to
// stdout and return a clean status, so a headless caller could not
// know that the returned incumbent was truncated by the max-time
// budget. A new queryable integer constant JJTIMELIMITED (114)
// reports whether the last CSPoptimize ended on the time limit:
// cleared at load and run start (following the CSPclearerror reset
// discipline), set on every time-limit exit path.
//
// Contract under test:
//   - a fresh engine reports 0;
//   - the flag is cleared at load start and at run start, so a state
//     seeded by a previous run cannot leak into the next one;
//   - a real run driven past a tiny max-time budget reports 1;
//   - a real run that finishes inside the budget reports 0.

#include "cspback.h"
#include "cspmain.h"
#include "resource.h"

#include <cstdio>

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures; \
        } \
    } while (0)

// The new constant id, one past JJMAXTIME (113). Stated numerically so
// the test compiles against a tree that does not declare it yet: on
// such a tree PPCSPGetIntegerConstant falls into its default case,
// prints "Unknown constant 114" and returns -9, which fails the
// assertions below for exactly the right reason.
static const int JJ_TIMELIMITED_PROBE = 114;

// Test-only hook (compiled into the library under TAUARGUS_CSP_UNIT_TEST):
// seeds the internal flag so the reset discipline can be observed
// without first running a solve that trips the limit.
void JJtest_setTimeLimited(int value);

// The same 4-cell, 1-total table protection_flow_test solves cleanly.
static void load_problem(void)
{
    SCIPv::CSPSetFileNames("");
    SCIPv::CSPSetDoubleConstant(JJMAXTIME, 3600.0);
    SCIPv::CSPSetDoubleConstant(JJZERO, 1e-7);
    SCIPv::CSPSetDoubleConstant(JJINF, 2.14e9);
    SCIPv::CSPSetDoubleConstant(JJMINVIOLA, 1e-4);
    SCIPv::CSPSetDoubleConstant(JJMAXSLACK, 1e-4);
    SCIPv::CSPSetDoubleConstant(JJFEASTOL, 1e-6);
    SCIPv::CSPSetDoubleConstant(JJOPTTOL, 1e-9);
    SCIPv::CSPSetIntegerConstant(JJMAXCOLSLP, 50000);
    SCIPv::CSPSetIntegerConstant(JJMAXROWSLP, 15000);
    SCIPv::CSPSetIntegerConstant(JJMAXCUTSPOOL, 500000);
    SCIPv::CSPSetIntegerConstant(JJMAXCUTSITER, 50);

    const int ncells = 4;
    const int nsums = 1;
    static char names[4][4] = { "x0", "x1", "x2", "x3" };
    char *namelist[4] = { names[0], names[1], names[2], names[3] };
    double data[4]    = { 10, 5, 7, 3 };
    int    weight[4]  = { 1, 1, 1, 1 };
    char   status[4]  = { 'u', 's', 's', 's' };
    double lpl[4]     = { 1e-5, 0, 0, 0 };
    double upl[4]     = { 1e-5, 0, 0, 0 };
    double lb[4]      = { 5, 3, 5, 1 };
    double ub[4]      = { 15, 7, 9, 5 };
    double rhs[1]     = { 25 };
    int    ncard[1]   = { 4 };
    int    list[4]    = { 0, 1, 2, 3 };
    signed char coef[4] = { 1, 1, 1, 1 };

    CHECK(SCIPv::CSPloadprob(nsums, rhs, ncells, data, weight, status,
                        lpl, upl, lb, ub, namelist, ncard, list, coef) == 0);
}

// A fresh engine reports not-time-limited.
static void test_fresh_state(void)
{
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 0);
}

// Reset discipline: a flag left over from an earlier run is cleared at
// load start and at run start, without needing a loaded problem.
static void test_reset_discipline(void)
{
    JJtest_setTimeLimited(1);
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 1);
    // A load starts a new run: the stale flag must go.
    load_problem();
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 0);

    JJtest_setTimeLimited(1);
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 1);
    // A run start clears it even when the run fails early (no loaded
    // problem here beyond the one above; PPCSPoptimize with a valid
    // problem also clears, and is covered by the run tests below).
    SCIPv::CSPfreeprob();
    int rc = SCIPv::CSPoptimize(NULL);
    CHECK(rc != 0 || true); // any outcome is fine; the point is the reset
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 0);
    load_problem();
}

// A real run that finishes inside the budget reports not-time-limited.
static void test_completed_run_reports_zero(void)
{
    SCIPv::CSPSetDoubleConstant(JJMAXTIME, 3600.0);
    int rc = SCIPv::CSPoptimize(NULL);
    CHECK(rc == 0);
    CHECK(CSPerror() == 0);
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 0);
}

// A real run driven past a tiny budget (one microsecond) hits the
// time limit and reports it. Deterministic: the very first
// branch-and-cut iteration takes longer than the budget.
static void test_tiny_budget_reports_one(void)
{
    SCIPv::CSPSetDoubleConstant(JJMAXTIME, 1e-6);
    int rc = SCIPv::CSPoptimize(NULL);
    CHECK(rc == 0);
    CHECK(CSPerror() == 0);
    CHECK(SCIPv::CSPGetIntegerConstant(JJ_TIMELIMITED_PROBE) == 1);
}

int main(void)
{
    test_fresh_state();
    test_reset_discipline();
    test_completed_run_reports_zero();
    test_tiny_budget_reports_one();
    if (failures) {
        std::printf("%d check(s) failed\n", failures);
        return 1;
    }
    return 0;
}
