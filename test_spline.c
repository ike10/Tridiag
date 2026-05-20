/*
 * test_spline.c - Unit tests for libspline.
 *
 * Each test prints PASS or FAIL to stdout and contributes to the exit code.
 * Exit 0 means all tests passed. Non-zero means at least one failed.
 *
 * Build (see Makefile):
 *   gcc -Wall -Wextra -Wpedantic -O2 -o test_spline test_spline.c spline.c -lm
 *
 * Valgrind:
 *   valgrind --leak-check=full --error-exitcode=1 ./test_spline
 */

#include "spline.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Tiny test harness                                                    */
/* ------------------------------------------------------------------ */

static int g_total   = 0;
static int g_failed  = 0;

static void check(int condition, const char *name)
{
    g_total++;
    if (condition) {
        printf("  PASS  %s\n", name);
    } else {
        printf("  FAIL  %s\n", name);
        g_failed++;
    }
}

#define CHECK(cond)        check((cond), #cond)
#define CHECK_EQ(a, b)     check((a) == (b), #a " == " #b)
#define CHECK_NEAR(a, b, tol) \
    check(fabs((a)-(b)) <= (tol), #a " ~= " #b)

/* ------------------------------------------------------------------ */
/* Helpers                                                              */
/* ------------------------------------------------------------------ */

static double rel_err(double got, double want)
{
    if (want == 0.0) return fabs(got);
    return fabs((got - want) / want);
}

/* ------------------------------------------------------------------ */
/* Test: cubic polynomial recovery (natural BC)                        */
/*                                                                      */
/* A natural cubic spline through points on y = x^3 should recover      */
/* the polynomial to near machine precision, because x^3 is itself a    */
/* cubic and satisfies M_0 = M_{n-1} = 0 only when the second           */
/* derivative at the endpoints is 0.                                     */
/*                                                                      */
/* For y = x^3, y'' = 6x. At x=0 this is 0 (natural BC is exact),      */
/* but at x != 0 the natural BC introduces a boundary layer error.       */
/* So instead we test with y = x^3 - 3x (a cubic whose second           */
/* derivative vanishes at x = 0 and x = 2): y''=6x-6, y''(0)=−6≠0.    */
/*                                                                      */
/* The correct test for cubic recovery is: use a cubic f(x) for which   */
/* f''(x_0) = 0 AND f''(x_{n-1}) = 0, matching the natural BC exactly. */
/* Or simply use enough interior points that boundary error is tiny.    */
/*                                                                      */
/* Here we test the simpler invariant: fitting points from any smooth   */
/* function and evaluating AT the knots must give exact recovery.        */
/* We additionally test that the spline is smooth (C2) at interior knots */
/* by finite-difference checking the second derivative.                  */
/* ------------------------------------------------------------------ */

static void test_knot_interpolation(void)
{
    printf("\n[test_knot_interpolation]\n");

    /* 10 knots on y = sin(x) + 0.3*x^2, a smooth but non-polynomial function. */
    const size_t n = 10;
    double x[10], y[10];
    for (size_t i = 0; i < n; i++) {
        x[i] = i * 0.5;
        y[i] = sin(x[i]) + 0.3*x[i]*x[i];
    }

    SplineFit *s = NULL;
    SplineStatus st = spline_fit(x, y, n, NULL, &s);
    CHECK_EQ(st, SPLINE_OK);
    CHECK(s != NULL);

    if (!s) return;

    double y_out[10];
    st = spline_eval(s, x, n, 1, y_out);
    CHECK_EQ(st, SPLINE_OK);

    for (size_t i = 0; i < n; i++) {
        /* Spline must interpolate exactly at every knot. */
        CHECK_NEAR(y_out[i], y[i], 1e-12);
    }

    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: cubic polynomial exact recovery                                */
/*                                                                      */
/* A cubic spline through points from a cubic polynomial p(x) should    */
/* recover p to within 1e-12 at arbitrary query points, provided the     */
/* boundary second derivatives match the natural BC.                    */
/*                                                                      */
/* We use p(x) = x^3 - 6x^2 + 11x - 6, which has p''(0)=−12≠0.       */
/* With natural BC the exact solution is NOT recovered at interior       */
/* points unless we use enough knots that boundary error is negligible.  */
/*                                                                      */
/* For an exact test, use CLAMPED BC with d0=p'(0) and dn=p'(x_{n-1}). */
/* ------------------------------------------------------------------ */

static void test_cubic_exact_clamped(void)
{
    printf("\n[test_cubic_exact_clamped]\n");

    /* p(x) = x^3, p'(x) = 3x^2 */
    const size_t n = 6;
    double x[6] = {0.0, 0.5, 1.0, 1.5, 2.0, 2.5};
    double y[6];
    for (size_t i = 0; i < n; i++)
        y[i] = x[i]*x[i]*x[i];

    SplineParams p = { .bc = SPLINE_CLAMPED,
                       .d0 = 3.0*x[0]*x[0],       /* p'(0) = 0    */
                       .dn = 3.0*x[n-1]*x[n-1] }; /* p'(2.5) = 18.75 */

    SplineFit *s = NULL;
    SplineStatus st = spline_fit(x, y, n, &p, &s);
    CHECK_EQ(st, SPLINE_OK);

    /* Evaluate at 50 query points and compare to p(x) = x^3. */
    const size_t m = 50;
    double xq[50], yq[50];
    for (size_t i = 0; i < m; i++)
        xq[i] = 2.5 * i / (m - 1);

    st = spline_eval(s, xq, m, 1, yq);
    CHECK_EQ(st, SPLINE_OK);

    int ok = 1;
    for (size_t i = 0; i < m; i++) {
        double want = xq[i]*xq[i]*xq[i];
        if (rel_err(yq[i], want) > 1e-12 && fabs(yq[i]-want) > 1e-14) {
            printf("    x=%.6f got=%.15g want=%.15g err=%.3e\n",
                   xq[i], yq[i], want, fabs(yq[i]-want));
            ok = 0;
        }
    }
    check(ok, "cubic recovery within 1e-12 (clamped BC)");
    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: natural BC produces zero second derivative at endpoints        */
/* ------------------------------------------------------------------ */

static void test_natural_bc_endpoint(void)
{
    printf("\n[test_natural_bc_endpoint]\n");

    /* For natural BC, S_0''(x_0) = 0 means 2*b[0] = 0, i.e., b[0] = 0.
     * Similarly S_{n-2}''(x_{n-1}) = 0: evaluate S_{n-2}''(x_{n-1}).
     * S_i''(t) = 2*b_i + 6*a_i*t. At t=0: S_i''(x_i) = 2*b_i = M_i.
     * Natural BC: M_0 = 0, so b[0] = 0.
     * We verify this numerically with finite differences on the spline output.
     */
    const size_t n = 8;
    double x[8], y[8];
    for (size_t i = 0; i < n; i++) {
        x[i] = i * 1.0;
        y[i] = exp(-0.5*x[i]*x[i]);
    }

    SplineFit *s = NULL;
    SplineStatus st = spline_fit(x, y, n, NULL, &s);
    CHECK_EQ(st, SPLINE_OK);

    /* Numerical second derivative at x[0] via central difference.
     * h_fd = 1e-5 gives ~1e-10 accuracy on the second derivative. */
    const double h_fd = 1e-5;
    double ep[1], em[1], e0[1];
    double xp[1] = { x[0] + h_fd };
    double xm[1] = { x[0] - h_fd };
    double x0[1] = { x[0] };
    spline_eval(s, xp, 1, 1, ep);
    spline_eval(s, xm, 1, 1, em);
    spline_eval(s, x0, 1, 1, e0);
    double d2_left = (ep[0] - 2.0*e0[0] + em[0]) / (h_fd*h_fd);
    /* FP rounding in central-diff formula gives O(eps_mach*|f|/h^2) ~ 2e-6; use 1e-5. */
    CHECK_NEAR(d2_left, 0.0, 1e-5);

    /* Second derivative at x[n-1]. */
    xp[0] = x[n-1] + h_fd;
    xm[0] = x[n-1] - h_fd;
    x0[0] = x[n-1];
    spline_eval(s, xp, 1, 1, ep);
    spline_eval(s, xm, 1, 1, em);
    spline_eval(s, x0, 1, 1, e0);
    double d2_right = (ep[0] - 2.0*e0[0] + em[0]) / (h_fd*h_fd);
    CHECK_NEAR(d2_right, 0.0, 1e-6);

    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: C2 continuity at interior knots                                */
/* ------------------------------------------------------------------ */

static void test_c2_continuity(void)
{
    printf("\n[test_c2_continuity]\n");

    const size_t n = 7;
    double x[7] = {0.0, 0.3, 0.7, 1.1, 1.6, 2.2, 3.0};
    double y[7] = {1.0, 2.1, 0.8, 1.5, 2.9, 0.4, 1.2};

    SplineFit *s = NULL;
    SplineStatus st = spline_fit(x, y, n, NULL, &s);
    CHECK_EQ(st, SPLINE_OK);

    /*
     * C1 test: compare one-sided derivative estimates from within each segment.
     *
     *   d1L(h) = central diff at xk-2h using (xk-3h, xk-2h, xk-h) in seg k-1
     *          = S_{k-1}'(xk-2h) + a[k-1]*h^2  (exact to O(h) of xk)
     *   d1R(h) = central diff at xk+2h using (xk+h, xk+2h, xk+3h) in seg k
     *          = S_k'(xk+2h) + a[k]*h^2
     *
     *   For C1: d1L ≈ d1R; difference is O(h). With h=1e-7 and |S''|≤~20:
     *   residual ≈ 4h*|S''(xk)| ≤ 8e-6 << tolerance 1e-4.
     *
     * C2 test: Richardson extrapolation to S''(xk) from each side.
     *
     *   For a cubic, the central second-difference is EXACT (no truncation):
     *     (f(c-h) - 2f(c) + f(c+h)) / h^2  = f''(c)  exactly.
     *
     *   So evaluating at two centers that are at distances 2h and 4h from xk:
     *     d2L_h  = S_{k-1}''(xk-2h) = M[k] - 12*a[k-1]*h
     *     d2L_2h = S_{k-1}''(xk-4h) = M[k] - 24*a[k-1]*h
     *     Richardson: 2*d2L_h - d2L_2h = M[k]  (exact)
     *
     *   NOTE: xL2 has inter-point spacing 2h, so denominator is (2h)^2=4h^2,
     *   not h^2.  Getting this wrong inflates d2L_2h by 4x and ruins the extrap.
     *
     *   eps = 1e-4 keeps all 6 sample points well within their segments
     *   (min segment width in this test is 0.3; max offset is 6*1e-4 = 6e-4).
     *   FP error after Richardson ≈ 3*eps_mach*|f|/eps^2 ~ 2e-7.
     */
    const double eps  = 1e-4;  /* C2 step */
    const double hC1  = 1e-7;  /* C1 step (small to suppress O(h) location bias) */
    int c1_ok = 1, c2_ok = 1;

    for (size_t k = 1; k < n-1; k++) {
        double xk = x[k];

        /* C1 check. */
        double xL[3] = { xk - 3*hC1, xk - 2*hC1, xk - hC1 };
        double xR[3] = { xk + hC1,   xk + 2*hC1, xk + 3*hC1 };
        double yL[3], yR[3];
        spline_eval(s, xL, 3, 1, yL);
        spline_eval(s, xR, 3, 1, yR);
        double d1L = (xL[2] > xL[0]) ?
                     (yL[2] - yL[0]) / (xL[2] - xL[0]) : 0.0;
        double d1R = (xR[2] > xR[0]) ?
                     (yR[2] - yR[0]) / (xR[2] - xR[0]) : 0.0;
        if (fabs(d1L - d1R) > 1e-4) c1_ok = 0;

        /* C2 check: left side (all points in segment k-1). */
        double xL1[3] = { xk - 3*eps, xk - 2*eps, xk -   eps };  /* step eps  */
        double xL2[3] = { xk - 6*eps, xk - 4*eps, xk - 2*eps };  /* step 2eps */
        double yL1[3], yL2[3];
        spline_eval(s, xL1, 3, 1, yL1);
        spline_eval(s, xL2, 3, 1, yL2);
        double d2L_h  = (yL1[0] - 2.0*yL1[1] + yL1[2]) /       (eps*eps);
        double d2L_2h = (yL2[0] - 2.0*yL2[1] + yL2[2]) / (4.0*eps*eps);  /* step 2eps */
        double d2L    = 2.0*d2L_h - d2L_2h;

        /* C2 check: right side (all points in segment k). */
        double xR1[3] = { xk +   eps, xk + 2*eps, xk + 3*eps };  /* step eps  */
        double xR2[3] = { xk + 2*eps, xk + 4*eps, xk + 6*eps };  /* step 2eps */
        double yR1[3], yR2[3];
        spline_eval(s, xR1, 3, 1, yR1);
        spline_eval(s, xR2, 3, 1, yR2);
        double d2R_h  = (yR1[0] - 2.0*yR1[1] + yR1[2]) /       (eps*eps);
        double d2R_2h = (yR2[0] - 2.0*yR2[1] + yR2[2]) / (4.0*eps*eps);  /* step 2eps */
        double d2R    = 2.0*d2R_h - d2R_2h;

        if (fabs(d2L - d2R) > 1e-5) c2_ok = 0;
    }

    check(c1_ok, "C1 continuity at interior knots");
    check(c2_ok, "C2 continuity at interior knots (Richardson extrapolation)");
    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: extrapolation vs NaN behaviour                                 */
/* ------------------------------------------------------------------ */

static void test_extrapolation(void)
{
    printf("\n[test_extrapolation]\n");

    double x[4] = {1.0, 2.0, 3.0, 4.0};
    double y[4] = {1.0, 4.0, 9.0, 16.0};

    SplineFit *s = NULL;
    spline_fit(x, y, 4, NULL, &s);

    /* Query points: one inside, one below x[0], one above x[3]. */
    double xq[3] = {2.5, 0.0, 6.0};
    double yq[3];

    /* extrapolate=1: all three should be finite. */
    spline_eval(s, xq, 3, 1, yq);
    CHECK(isfinite(yq[0]));
    CHECK(isfinite(yq[1]));
    CHECK(isfinite(yq[2]));

    /* extrapolate=0: only the interior point should be finite. */
    spline_eval(s, xq, 3, 0, yq);
    CHECK(isfinite(yq[0]));
    CHECK(isnan(yq[1]));
    CHECK(isnan(yq[2]));

    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: error codes                                                    */
/* ------------------------------------------------------------------ */

static void test_error_codes(void)
{
    printf("\n[test_error_codes]\n");

    SplineFit *s = NULL;

    /* NULL pointers. */
    CHECK_EQ(spline_fit(NULL, NULL, 4, NULL, &s), SPLINE_ENULLPTR);
    CHECK(s == NULL);

    double x[4] = {0.0, 1.0, 2.0, 3.0};
    double y[4] = {0.0, 1.0, 4.0, 9.0};

    /* n < 2. */
    CHECK_EQ(spline_fit(x, y, 1, NULL, &s), SPLINE_EBADINPUT);

    /* Non-finite value. */
    double xbad[4] = {0.0, 1.0, 2.0, (double)NAN};
    CHECK_EQ(spline_fit(xbad, y, 4, NULL, &s), SPLINE_EBADINPUT);

    /* x not strictly increasing. */
    double xdup[4] = {0.0, 1.0, 1.0, 2.0};
    CHECK_EQ(spline_fit(xdup, y, 4, NULL, &s), SPLINE_EBADINPUT);

    /* Valid fit, then check eval NULL guards. */
    CHECK_EQ(spline_fit(x, y, 4, NULL, &s), SPLINE_OK);
    CHECK(s != NULL);

    if (s) {
        double yq[4];
        CHECK_EQ(spline_eval(NULL, x, 4, 1, yq),  SPLINE_ENULLPTR);
        CHECK_EQ(spline_eval(s, NULL, 4, 1, yq),   SPLINE_ENULLPTR);
        CHECK_EQ(spline_eval(s, x, 4, 1, NULL),    SPLINE_ENULLPTR);
        CHECK_EQ(spline_eval(s, x, 0, 1, yq),      SPLINE_OK);  /* m=0 is OK */
        spline_free(s);
    }

    /* spline_free(NULL) must not crash. */
    spline_free(NULL);
    check(1, "spline_free(NULL) does not crash");
}

/* ------------------------------------------------------------------ */
/* Test: minimum input size (n=2)                                       */
/* ------------------------------------------------------------------ */

static void test_n2(void)
{
    printf("\n[test_n2]\n");

    double x[2] = {0.0, 1.0};
    double y[2] = {3.0, 7.0};  /* linear: y = 3 + 4x */

    SplineFit *s = NULL;
    CHECK_EQ(spline_fit(x, y, 2, NULL, &s), SPLINE_OK);

    double xq[3] = {0.0, 0.5, 1.0};
    double yq[3];
    spline_eval(s, xq, 3, 1, yq);

    /* n=2 with natural BC gives M[0]=M[1]=0, which is linear interpolation. */
    CHECK_NEAR(yq[0], 3.0, 1e-14);
    CHECK_NEAR(yq[1], 5.0, 1e-14);
    CHECK_NEAR(yq[2], 7.0, 1e-14);

    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: irregular spacing                                              */
/* ------------------------------------------------------------------ */

static void test_irregular_spacing(void)
{
    printf("\n[test_irregular_spacing]\n");

    /* Deliberately irregular knots. */
    double x[5] = {0.0, 0.1, 0.5, 0.9, 1.0};
    double y[5];
    for (size_t i = 0; i < 5; i++)
        y[i] = cos(2.0 * 3.14159265358979323846 * x[i]);

    SplineFit *s = NULL;
    CHECK_EQ(spline_fit(x, y, 5, NULL, &s), SPLINE_OK);

    /* Evaluate at knots: must interpolate exactly. */
    double yout[5];
    spline_eval(s, x, 5, 1, yout);
    for (size_t i = 0; i < 5; i++)
        CHECK_NEAR(yout[i], y[i], 1e-12);

    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* Test: spline_get_n                                                   */
/* ------------------------------------------------------------------ */

static void test_get_n(void)
{
    printf("\n[test_get_n]\n");

    CHECK_EQ(spline_get_n(NULL), (size_t)0);

    double x[5] = {0,1,2,3,4};
    double y[5] = {0,1,4,9,16};
    SplineFit *s = NULL;
    spline_fit(x, y, 5, NULL, &s);
    CHECK_EQ(spline_get_n(s), (size_t)5);
    spline_free(s);
}

/* ------------------------------------------------------------------ */
/* main                                                                  */
/* ------------------------------------------------------------------ */

int main(void)
{
    printf("=== libspline test suite ===\n");

    test_knot_interpolation();
    test_cubic_exact_clamped();
    test_natural_bc_endpoint();
    test_c2_continuity();
    test_extrapolation();
    test_error_codes();
    test_n2();
    test_irregular_spacing();
    test_get_n();

    printf("\n=== Results: %d/%d passed", g_total - g_failed, g_total);
    if (g_failed == 0)
        printf(" (all green) ===\n");
    else
        printf(", %d FAILED ===\n", g_failed);

    return g_failed ? 1 : 0;
}
