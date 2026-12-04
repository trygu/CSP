// Total-order tests for the csp qsort comparators.
//
// Legacy comparators returned 0 for distinct elements that tie on the
// primary key (weight, |val-0.5|, protection level, val/coef ratio).
// qsort is not stable and its behaviour for equal keys is
// implementation-defined, so glibc (release-floor Linux builds) and the
// MinGW/UCRT qsort (Windows Rtools builds) can order the tied elements
// differently. That order drives branching candidates and cut
// generation, so it changes which cells end up suppressed
// (trygu/rtauargus.native#60). Every comparator now carries a
// deterministic final tie-break on the element identity, which makes
// the comparator a total order: these tests feed all-tied inputs in a
// shuffled order and assert the output is exactly the tie-break order,
// independent of the qsort implementation.

#include <cstdio>
#include <cstdlib>
#include "Cspdefns.h"

// ITEM lives in cspcover.c, not in a header; mirror its layout here so
// the test can build an array for sort_item.
typedef struct {
    VARIABLE *var;
    double coef;
    double val;
} ITEM;

int sort_pl(const void *, const void *);
int sort_var(const void *, const void *);
int sort_cols(const void *, const void *);
int sort_cells(const void *, const void *);
int sort_item(const void *, const void *);

// Test-only hook: sort_cells reads the library-global `columns` array
// (a data symbol, not addressable from a Windows DLL test binary), so
// the test seeds it through this setter.
void JJtest_seedColumns(VARIABLE *cols);

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures; \
        } \
    } while (0)

// Deterministic LCG shuffle so the pre-sort order is neither the
// identity nor anything a particular qsort could "want".
static unsigned int lcg_state = 12345;
static unsigned int lcg_next(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return (lcg_state >> 16) & 0x7fff;
}

static void shuffle(int *a, int n)
{
    for (int i = n - 1; i > 0; i--) {
        int j = (int)(lcg_next() % (unsigned int)(i + 1));
        int t = a[i]; a[i] = a[j]; a[j] = t;
    }
}

static const int N = 256; // large enough that qsort must permute ties

// sort_cells: list of cell indices, all columns with equal weight.
// The tie-break is the cell index itself: the output must be 0..N-1
// ascending regardless of the input order.
static void test_sort_cells(void)
{
    static VARIABLE cols[N];
    for (int i = 0; i < N; i++) {
        cols[i].index = i;
        cols[i].weight = 7; // every element ties on the primary key
    }
    JJtest_seedColumns(cols);

    int list[N];
    for (int i = 0; i < N; i++) list[i] = i;
    shuffle(list, N);

    qsort((void *)list, N, sizeof(int), sort_cells);

    for (int i = 0; i < N; i++)
        CHECK(list[i] == i);
}

// sort_var / sort_cols: stacks of VARIABLE*, all tied on |val-0.5| and
// weight; the tie-break is the variable's cell index ascending.
static void test_sort_var_and_cols(void)
{
    static VARIABLE vars[N];
    static VARIABLE *stack[N];
    for (int i = 0; i < N; i++) {
        vars[i].index = i;
        vars[i].val = 0.5;   // fabs(val - 0.5) ties at 0
        vars[i].weight = 3;  // secondary key ties too
        stack[i] = &vars[i];
    }
    // Shuffle the pointer stack, sort, and check both comparators.
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(lcg_next() % (unsigned int)(i + 1));
        VARIABLE *t = stack[i]; stack[i] = stack[j]; stack[j] = t;
    }
    qsort((void *)stack, N, sizeof(VARIABLE *), sort_var);
    for (int i = 0; i < N; i++)
        CHECK(stack[i]->index == i);

    for (int i = N - 1; i > 0; i--) {
        int j = (int)(lcg_next() % (unsigned int)(i + 1));
        VARIABLE *t = stack[i]; stack[i] = stack[j]; stack[j] = t;
    }
    qsort((void *)stack, N, sizeof(VARIABLE *), sort_cols);
    for (int i = 0; i < N; i++)
        CHECK(stack[i]->index == i);
}

// sort_item: ITEM array with val/coef ratio all equal; the tie-break is
// the item's variable index ascending.
static void test_sort_item(void)
{
    static VARIABLE vars[N];
    static ITEM items[N];
    for (int i = 0; i < N; i++) {
        vars[i].index = i;
        items[i].var = &vars[i];
        items[i].coef = 2.0;
        items[i].val = 3.0; // ratio 1.5 for every element
    }
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(lcg_next() % (unsigned int)(i + 1));
        ITEM t = items[i]; items[i] = items[j]; items[j] = t;
    }
    qsort((void *)items, N, sizeof(ITEM), sort_item);
    for (int i = 0; i < N; i++)
        CHECK(items[i].var->index == i);
}

// sort_pl: PROT_LEVEL array with level all equal and sense all equal;
// the tie-break is the sensitive cell's index ascending.
static void test_sort_pl(void)
{
    static VARIABLE vars[N];
    static SENSITIVE sens[N];
    static PROT_LEVEL levels[N];
    for (int i = 0; i < N; i++) {
        vars[i].index = i;
        sens[i].var = &vars[i];
        levels[i].sen = &sens[i];
        levels[i].sense = 1;
        levels[i].level = 5.0; // every element ties on the primary key
        levels[i].study = 1;
    }
    for (int i = N - 1; i > 0; i--) {
        int j = (int)(lcg_next() % (unsigned int)(i + 1));
        PROT_LEVEL t = levels[i]; levels[i] = levels[j]; levels[j] = t;
    }
    qsort((void *)levels, N, sizeof(PROT_LEVEL), sort_pl);
    for (int i = 0; i < N; i++)
        CHECK(levels[i].sen->var->index == i);
}

// The comparators must also remain a strict weak ordering when primary
// keys differ: sanity-check an ascending sort on the primary key with
// the tie-break not interfering.
static void test_primary_key_ordering(void)
{
    static VARIABLE vars[4];
    static VARIABLE *stack[4];
    const double vals[4] = {0.1, 0.4, 0.6, 0.9}; // |val-0.5|: .4,.1,.1,.4
    const int idx[4] = {30, 10, 20, 40};
    for (int i = 0; i < 4; i++) {
        vars[i].index = idx[i];
        vars[i].val = vals[i];
        stack[i] = &vars[i];
    }
    qsort((void *)stack, 4, sizeof(VARIABLE *), sort_var);
    // |val-0.5| ascending: 10 (0.1), 20 (0.1), 30 (0.4), 40 (0.4);
    // ties broken by index ascending.
    CHECK(stack[0]->index == 10);
    CHECK(stack[1]->index == 20);
    CHECK(stack[2]->index == 30);
    CHECK(stack[3]->index == 40);
}

int main()
{
    test_sort_cells();
    test_sort_var_and_cols();
    test_sort_item();
    test_sort_pl();
    test_primary_key_ordering();
    if (failures) {
        std::printf("%d check(s) failed\n", failures);
        return 1;
    }
    return 0;
}
