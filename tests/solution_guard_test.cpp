// PPCSPsolution no-incumbent guard test.
//
// PPCSPsolution dereferenced better[0] whenever upperb == INF, even
// when nbetter == 0. That state is reachable when the time limit fires
// before any incumbent was found (Cspmain.c: bad_heuristic path and the
// MAX_TIME exit at the branch-and-cut loop): the unguarded
// `status_[oldcellname[better[0]->index]] = 'x'` read uninitialized
// state and could mark a garbage cell 'x', which hitas then reports as
// an x-status error (Suppress case 5, HiTaSCtrl.cpp). With no incumbent
// the correct result is: no status is changed. The normal path (an
// incumbent exists) must be unchanged: incumbent cells are marked 'm',
// upperb == INF with an incumbent still marks the culprit cell 'x'.

#include <cstdio>
#include <cstdlib>
#include "Cspdefns.h"

// Exported from the library (non-static in Cspmain.c).
int PPCSPsolution(int *, int *, char *);
void PPCSPSetFileNames(const char *);
void PPCSPFreeFileNames();

// Test-only hooks (compiled into the library under TAUARGUS_CSP_UNIT_TEST).
// The state PPCSPsolution reads (better, nbetter, upperb, bestLB,
// oldcellname, INF, Rncells, Rnsums, nsensitive) lives in Cspmain.c as
// statics or data symbols a Windows DLL test binary cannot address, so
// the test seeds it through this setter.
void JJtest_seedSolutionState(int nbetter, int upperb, double bestLB,
                              VARIABLE **better_cells, int *oldcellname_map,
                              double inf, int rncells, int rnsums);

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures; \
        } \
    } while (0)

static const double TEST_INF = 1.0E9;

// No incumbent (nbetter == 0), upperb == INF: nothing may be marked,
// not even the cell oldcellname points at through the "poison" slot
// that the pre-fix code dereferenced as better[0].
static void test_no_incumbent_inf(void)
{
    static VARIABLE cells[4];
    static VARIABLE *better_slots[1];
    static int name_map[4] = {0, 1, 2, 3};
    for (int i = 0; i < 4; i++) {
        cells[i].index = i;
        cells[i].sensitive = 0;
    }
    // The poison slot mimics the uninitialized better[0] the pre-fix
    // code dereferenced: with it present, a regression here marks
    // cells[2] 'x' instead of crashing.
    better_slots[0] = &cells[2];
    char status[4] = {'s', 'u', 'u', 's'};

    // write_heu prints an "ERROR: weight=0 upperb=..." line for this
    // shape (an incumbent whose weight sum cannot match INF); that is
    // the production symptom of a no-incumbent solve and is not
    // silenced here. CSPexit only sets an error flag in the test TU.

    JJtest_seedSolutionState(0, (int)TEST_INF, 0.0, better_slots,
                             name_map, TEST_INF, 4, 3);
    int lb = -1, ub = -1;
    PPCSPsolution(&lb, &ub, status);
    CHECK(ub == (int)TEST_INF);
    CHECK(lb == 0);
    CHECK(status[0] == 's');
    CHECK(status[1] == 'u');
    CHECK(status[2] == 'u');
    CHECK(status[3] == 's');
}

// No incumbent, finite upperb (the auto-protected shape): nothing to
// mark either.
static void test_no_incumbent_finite(void)
{
    static VARIABLE cells[2];
    static VARIABLE *better_slots[1];
    static int name_map[2] = {0, 1};
    for (int i = 0; i < 2; i++) {
        cells[i].index = i;
        cells[i].sensitive = 0;
    }
    better_slots[0] = &cells[1];
    char status[2] = {'u', 'u'};

    // upperb == 0 with no incumbent is the auto-protected shape
    // (PPCSPoptimize res_prep == 0 with nsensitive == 0); the
    // write_heu weight check passes (0 == 0) so the log stays clean.
    JJtest_seedSolutionState(0, 0, 0.0, better_slots, name_map,
                             TEST_INF, 2, 2);
    int lb = -1, ub = -1;
    PPCSPsolution(&lb, &ub, status);
    CHECK(ub == 0);
    CHECK(status[0] == 'u');
    CHECK(status[1] == 'u');
}

// Normal path unchanged: incumbent cells are marked 'm' and the
// returned bounds are the seeded ones.
static void test_with_incumbent(void)
{
    static VARIABLE cells[3];
    static VARIABLE *better_slots[2];
    static int name_map[3] = {0, 1, 2};
    for (int i = 0; i < 3; i++) {
        cells[i].index = i;
        cells[i].sensitive = 0;
    }
    better_slots[0] = &cells[0];
    better_slots[1] = &cells[2];
    // Incumbent weights must sum to upperb so write_heu's weight check
    // passes (3 + 4 == 7).
    cells[0].weight = 3;
    cells[2].weight = 4;
    char status[3] = {'s', 's', 's'};

    JJtest_seedSolutionState(2, 7, 5.0, better_slots, name_map,
                             TEST_INF, 3, 2);
    int lb = -1, ub = -1;
    PPCSPsolution(&lb, &ub, status);
    CHECK(ub == 7);
    CHECK(lb == 5); // ceil(5.0 - ZERO) with ZERO = 0 in the test TU
    CHECK(status[0] == 'm');
    CHECK(status[2] == 'm');
    CHECK(status[1] == 's');
}

// upperb == INF *with* an incumbent still marks the culprit cell 'x'
// (the "no feasible solution" signal hitas expects).
static void test_inf_with_incumbent(void)
{
    static VARIABLE cells[2];
    static VARIABLE *better_slots[1];
    static int name_map[2] = {0, 1};
    for (int i = 0; i < 2; i++) {
        cells[i].index = i;
        cells[i].sensitive = 0;
    }
    better_slots[0] = &cells[1];
    // weight sum == upperb so write_heu's weight check passes.
    cells[1].weight = (int)TEST_INF;
    char status[2] = {'s', 's'};

    JJtest_seedSolutionState(1, (int)TEST_INF, 0.0, better_slots,
                             name_map, TEST_INF, 2, 2);
    int lb = -1, ub = -1;
    PPCSPsolution(&lb, &ub, status);
    CHECK(ub == (int)TEST_INF);
    CHECK(status[1] == 'x');
    CHECK(status[0] == 's');
}

int main()
{
    // PPCSPsolution ends in write_heu(fheuristi); the file-name setter
    // gives it a writable path in the test working directory.
    PPCSPSetFileNames("./");
    test_no_incumbent_inf();
    test_no_incumbent_finite();
    test_with_incumbent();
    test_inf_with_incumbent();
    PPCSPFreeFileNames();
    if (failures) {
        std::printf("%d check(s) failed\n", failures);
        return 1;
    }
    return 0;
}
