/***********************************************************
 *                                                         *
 *   cputime.c                          J.J.Salazar        *
 *                                                         *
 *   Different functions for getting time since            *
 *   the program start for different computers with        *
 *   different C compilers:                                *
 *                                                         *
 *      BORLAND    for PC with DOS and Borland C           *
 *      WATCOM     for PC with DOS and Watcom C            *
 *      HPUX       for HP with HP-UX                       *
 *      SUN        for SUN with UNIX                       *
 *      ULTRIX     for DEC Station with ULTRIX             *
 *      VAX        for DEC Station with VMS                *
 *                                                         *
 *   float seconds(void)     return monotonic wall time    *
 *                           since the first call          *
 *   float elapsed(void)     return monotonic wall time    *
 *                           since the first call          *
 *                                                         *
 *   Deliberate deviation from the legacy POSIX semantics: *
 *   the portable clock is monotonic WALL time, not        *
 *   process CPU time. Legacy tau-ARGUS enforced its       *
 *   max-time limit with clock(), which is process CPU     *
 *   time on POSIX but wall time on Windows, so the same   *
 *   "max time in minutes" parameter meant a CPU budget    *
 *   on Linux and a wall budget on Windows                 *
 *   (trygu/rtauargus.native#60). The documented parameter *
 *   meaning is wall minutes (and legacy Windows already   *
 *   behaved that way), so the port standardizes on wall   *
 *   time on every platform. The dead legacy #ifdef        *
 *   branches below are preserved as-is.                   *
 *                                                         *
 ***********************************************************/

#include <time.h>


#if defined(MICROSOFT2) || defined(_WIN32) || defined(__WIN32__) || defined(__CYGWIN__)
/* Active branch for the Windows builds (csp/CMakeLists.txt defines
 * MICROSOFT2 for WIN32). Monotonic wall time through the performance
 * counter; the anchored epoch keeps the returned magnitude at the
 * legacy "time since program start" scale, so float precision stays
 * well below the second scale the MAX_TIME checks compare at. */
#include <windows.h>
    static double anchored_seconds(void)
    {
        static const double start = []() {
            LARGE_INTEGER f, c;
            QueryPerformanceFrequency(&f);
            QueryPerformanceCounter(&c);
            return (double) c.QuadPart / (double) f.QuadPart;
        }();
        LARGE_INTEGER f, c;
        QueryPerformanceFrequency(&f);
        QueryPerformanceCounter(&c);
        return( (double) c.QuadPart / (double) f.QuadPart - start );
    }
    float seconds(void)
    {
         return( (float)anchored_seconds() );
    }
    float elapsed()
    {
         return( (float)anchored_seconds() );
    }
#endif

#ifdef WATCOM
    float seconds()
    {
         return( (float)clock()/CLOCKS_PER_SEC );
    }
    float elapsed()
    {
         return( (float)clock()/CLOCKS_PER_SEC );
    }
#endif

#ifdef BORLAND
    float seconds()
    {
         return( (float)clock()/CLK_TCK );
    }
    float elapsed()
    {
         return( (float)clock()/CLK_TCK );
    }
#endif

#ifdef HPUX
#include <sys/times.h>
    float   seconds()
    {
        clock_t times();
        struct tms tt;
        times(&tt);
        return( (float)tt.tms_utime/CLK_TCK );
    }
    float   elapsed()
    {
        clock_t times();
        struct tms tt;
        return( (float)times(&tt)/CLK_TCK );
    }
#endif

#ifdef SUN
#include <sys/times.h>
    float   seconds()
    {
        clock_t times();
        struct tms tt;
        times(&tt);
        return( (float)tt.tms_utime/CLK_TCK );
    }
    float   elapsed()
    {
        clock_t times();
        struct tms tt;
        return( (float)times(&tt)/CLK_TCK );
    }
#endif

#ifdef ULTRIX
#include <sys/times.h>
#define    HZ  60.0
    float   seconds()
    {
        clock_t times();
        struct tms tt;
        times(&tt);
        return( (float)tt.tms_utime/HZ );
    }
    float   elapsed()
    {
        clock_t times();
        struct tms tt;
        return( (float)times(&tt)/HZ );
    }
    float   _seconds()
    {
        clock_t times();
        struct tms tt;
        times(&tt);
        return( (float)tt.tms_utime/HZ );
    }
    float   _elapsed()
    {
        clock_t times();
        struct tms tt;
        return( (float)times(&tt)/HZ );
    }
#endif

#ifdef VAX
    float seconds(void)
    {
         return( (float)clock()/CLK_TCK );
    }
    float elapsed()
    {
         return( (float)clock()/CLK_TCK );
    }
#endif

/* Portable fallback for modern compilers (macOS, Linux, etc.) where
 * none of the legacy platform macros above is defined. Monotonic wall
 * time through CLOCK_MONOTONIC; the anchored epoch keeps the returned
 * magnitude at the legacy "time since program start" scale. The
 * Windows branch above covers the _WIN32 toolchains, including MinGW
 * with MICROSOFT2 undefined. */
#if !defined(MICROSOFT2) && !defined(_WIN32) && !defined(__WIN32__) && \
    !defined(__CYGWIN__) && !defined(WATCOM) && !defined(BORLAND) && \
    !defined(HPUX) && !defined(SUN) && !defined(ULTRIX) && !defined(VAX)
    static double anchored_seconds(void)
    {
        static const double start = []() {
            struct timespec ts;
            clock_gettime(CLOCK_MONOTONIC, &ts);
            return (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec;
        }();
        struct timespec ts;
        clock_gettime(CLOCK_MONOTONIC, &ts);
        return( (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec - start );
    }
    float seconds(void)
    {
         return( (float)anchored_seconds() );
    }
    float elapsed()
    {
         return( (float)anchored_seconds() );
    }
#endif

