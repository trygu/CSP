// Monotonic wall-clock behaviour of the csp timing helpers.
//
// seconds()/elapsed() (My_time.c) are the clock behind every
// MAX_TIME check in the branch-and-cut engine (Cspmain.c:510, 528,
// 594) and the stats columns written to JJ.OUT. The portable fallback
// used clock(), which is process CPU time on POSIX but wall time on
// Windows, so the same max-time parameter meant a CPU budget on Linux
// and a wall budget on Windows (trygu/rtauargus.native#60). The
// helpers now return monotonic wall time on every platform.
//
// The distinguishing assertion: a thread that sleeps does not consume
// CPU, so under POSIX clock() the delta over a sleep is ~0; under a
// wall clock it advances with the sleep.

#include <chrono>
#include <cstdio>
#include <thread>

float seconds(void);
float elapsed(void);

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures; \
        } \
    } while (0)

// Monotonic: repeated calls never go backwards.
static void test_monotonic(void)
{
    float prev = seconds();
    for (int i = 0; i < 1000; i++) {
        float now = seconds();
        CHECK(now >= prev);
        prev = now;
    }
    float e1 = elapsed();
    float e2 = elapsed();
    CHECK(e2 >= e1);
}

// Wall clock: a sleeping thread (no CPU work) still advances the
// clock by about the sleep duration. Under POSIX clock() CPU-time
// semantics this delta is ~0 and the test fails.
static void test_sleep_advances(void)
{
    for (int round = 0; round < 2; round++) {
        float (*clockfn)(void) = (round == 0) ? seconds : elapsed;
        float t1 = clockfn();
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
        float t2 = clockfn();
        double delta = (double) t2 - (double) t1;
        // At least half the sleep must show up: CPU-time clocks fail
        // this; wall clocks pass with a wide margin.
        CHECK(delta >= 0.05);
        // Sanity upper bound: 2 s of wall time for a 0.1 s sleep is
        // already a broken clock (scheduling hiccups are far below).
        CHECK(delta <= 2.0);
    }
}

// The clock keeps a small magnitude (anchored at library start, like
// the legacy "time since program start" contract), so float
// precision stays well below the second scale the MAX_TIME checks
// compare at.
static void test_small_magnitude(void)
{
    CHECK(seconds() < 3600.0f);
    CHECK(elapsed() < 3600.0f);
}

int main()
{
    test_monotonic();
    test_sleep_advances();
    test_small_magnitude();
    if (failures) {
        std::printf("%d check(s) failed\n", failures);
        return 1;
    }
    return 0;
}
