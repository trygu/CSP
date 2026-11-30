// Legacy addrows contract: duplicate column indices within a row are
// summed, not rejected.
//
// Legacy tau-ARGUS ran the CSP B&B on CPLEX 7.5 via CPXaddrows, which
// accepts rows whose packed vectors repeat a column index (the entries
// are summed). The cut generators in cspsolve.c (branch cuts, covers,
// Gomory rows built from stacked constraint entries) can emit such
// rows, and a real datatest1 batch hit a row with duplicate index 573
// (see the orchestration record). HiGHS rejects duplicate entries in
// Highs_addRows with kHighsStatusError, so the HiGHS adapter must sum
// duplicates itself to preserve the legacy input contract.
//
// Discriminator: x0 fixed in [0,1], objective max x0, row x0 + x0 = 2.
// Summed duplicates: x0 = 1, objective 1. Dropped duplicates:
// infeasible (x0 = 2 > ub).

#include <cstdio>
#include "Jjsolver.h"

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures; \
        } \
    } while (0)

int main(void)
{
    const int mac = 2, mar = 1;
    double o[2]    = { 1.0, 0.0 };      // max x0
    double rhs[1]  = { 0.0 };
    char sense[1]  = { 'E' };
    int matbeg[2]  = { 0, 0 };
    int matcnt[2]  = { 0, 0 };
    int dummyind[1] = { 0 };
    double dummyval[1] = { 0.0 };
    double lb[2]   = { 0.0, 0.0 };
    double ub[2]   = { 1.0, 1.0 };

    JJLPptr lp = JJloadprob(
        (char*)"t", mac, mar, 0, 1,
        o, rhs, sense,
        matbeg, matcnt, dummyind, dummyval, lb, ub, (double*)0,
        (int*)0, (int*)0, (int*)0, (int*)0, (int*)0, (double*)0,
        (char*)"d", (char*)"o", (char*)"r", (char*)"n", (char*)"b",
        (char**)0, (char*)"cns", (char**)0, (char*)"rns", (char**)0,
        (char*)"nns", 0, 0, 0, 0, 0, 0, 0, 0);
    CHECK(lp != (JJLPptr)0);
    if (lp == (JJLPptr)0) return 1;

    /* One new row: 1*x0 + 1*x0 = 2 (duplicate index 0, as CPLEX
       accepted from the cut generators). */
    int nzcnt = 2;
    int rbeg[1] = { 0 };
    int rind[2] = { 0, 0 };
    double rval[2] = { 1.0, 1.0 };
    double rrhs[1] = { 2.0 };
    char rsense[1] = { 'E' };

    int rc = JJaddrows(lp, 0, 1, nzcnt, rrhs, rsense, rbeg, rind, rval,
                       (char**)0, (char**)0);
    CHECK(rc == 0);
    if (rc != 0) { JJfreeprob(&lp); return 1; }

    rc = JJdualopt(lp);
    CHECK(rc == 0);
    CHECK(JJgetstat(lp) == JJ_OPTIMAL);
    double obj = 0.0;
    CHECK(JJgetobjval(lp, &obj) == 0);
    CHECK(obj > 0.999 && obj < 1.001);

    JJfreeprob(&lp);

    if (failures == 0) {
        std::printf("adapter_addrows_dup_test: all checks passed\n");
        return 0;
    }
    std::printf("adapter_addrows_dup_test: %d failures\n", failures);
    return 1;
}
