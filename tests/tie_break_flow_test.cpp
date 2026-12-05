// End-to-end tie-break test for secondary suppression (issue #60).
//
// The three candidate cells are structurally identical (same data,
// weight, bounds, coefficient), so the problem is exactly symmetric
// under any permutation of them: every optimal marked set is tied
// with all its permutations at the same cost. Which cell the engine
// suppresses is therefore decided purely by the sort comparators'
// handling of tied elements.
//
// Before the total-order fix (e434542) the comparators returned 0 for
// tied distinct cells and qsort's implementation-defined order
// decided the pick: this macOS build picked x1, glibc and MinGW qsort
// could each pick differently, and the Linux-vs-Windows Status
// divergence in trygu/rtauargus.native#60 followed. With the
// identity tie-break the selection is a deterministic function of the
// input and this test pins it: exactly x3 is marked 'm', at the
// unique optimal cost (lcost == ucost).
//
// Contract under test: on a tie-degenerate table the secondary
// suppression selection is the pinned one, the optimal value is
// unique, and no cell receives a garbage status.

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

// One sensitive cell (x0) and three identical candidates (x1..x3)
// under a single total; the forced protection flow must be rerouted
// through exactly one candidate, and all three are equal-cost.
static void load_tie_problem(void)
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
    static char names[4][4] = { "x0", "x1", "x2", "x3" };
    char *namelist[4] = { names[0], names[1], names[2], names[3] };
    double data[4]    = { 10, 5, 5, 5 };
    int    weight[4]  = { 1, 1, 1, 1 };
    char   status[4]  = { 'u', 's', 's', 's' };
    double lpl[4]     = { 1e-5, 0, 0, 0 };
    double upl[4]     = { 1e-5, 0, 0, 0 };
    double lb[4]      = { 5, 3, 3, 3 };
    double ub[4]      = { 15, 7, 7, 7 };
    double rhs[1]     = { 25 };
    int    ncard[1]   = { 4 };
    int    list[4]    = { 0, 1, 2, 3 };
    signed char coef[4] = { 1, 1, 1, 1 };

    CHECK(SCIPv::CSPloadprob(1, rhs, ncells, data, weight, status,
                        lpl, upl, lb, ub, namelist, ncard, list, coef) == 0);
}

int main(void)
{
    load_tie_problem();
    CHECK(SCIPv::CSPoptimize(NULL) == 0);
    CHECK(CSPerror() == 0);
    int lcost = 0, ucost = 0;
    char st[4] = { 'u', 's', 's', 's' };
    CHECK(SCIPv::CSPsolution(&lcost, &ucost, st) == 0);
    /* A unique optimal value: the tie is real, not a bound artifact. */
    CHECK(lcost == ucost);
    /* The pinned total-order selection: exactly x3, nothing else. */
    CHECK(st[0] == 'u');
    CHECK(st[1] == 's');
    CHECK(st[2] == 's');
    CHECK(st[3] == 'm');
    SCIPv::CSPfreeprob();
    SCIPv::CSPFreeFileNames();
    if (failures == 0) {
        std::printf("tie_break_flow_test: all checks passed\n");
        return 0;
    }
    std::printf("tie_break_flow_test: %d failures\n", failures);
    return 1;
}
