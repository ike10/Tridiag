/*
 * spline.c - Cubic spline interpolation via the Thomas algorithm.
 *
 * ==========================================================================
 * MATHEMATICAL DERIVATION
 * ==========================================================================
 *
 * SETUP
 * -----
 * Given n knots (x_0,y_0),...,(x_{n-1},y_{n-1}) with x strictly increasing,
 * define interval widths:
 *
 *   h_i = x_{i+1} - x_i,   i = 0, ..., n-2
 *
 * We seek n-1 cubics S_i(x) on [x_i, x_{i+1}] satisfying:
 *   (1) Interpolation:  S_i(x_i)=y_i, S_i(x_{i+1})=y_{i+1}
 *   (2) C1 continuity: S_{i-1}'(x_i)  = S_i'(x_i),  i=1..n-2
 *   (3) C2 continuity: S_{i-1}''(x_i) = S_i''(x_i), i=1..n-2
 *   (4) Natural BCs:   S_0''(x_0) = 0 and S_{n-2}''(x_{n-1}) = 0
 *       Clamped BCs:   S_0'(x_0) = d0  and S_{n-2}'(x_{n-1}) = dn
 *
 * SECOND-DERIVATIVE PARAMETERISATION
 * ------------------------------------
 * Let M_i = S_i''(x_i). Since S_i is cubic, S_i'' is linear:
 *
 *   S_i''(x) = M_i*(x_{i+1}-x)/h_i + M_{i+1}*(x-x_i)/h_i
 *
 * Integrating twice and applying (1):
 *
 *   S_i(x) = M_i*(x_{i+1}-x)^3/(6h_i)  +  M_{i+1}*(x-x_i)^3/(6h_i)
 *           + [y_i/h_i   - M_i*h_i/6] * (x_{i+1}-x)
 *           + [y_{i+1}/h_i - M_{i+1}*h_i/6] * (x-x_i)
 *
 * C1 CONTINUITY EQUATIONS (the tridiagonal system)
 * -------------------------------------------------
 * Differentiating and imposing S_{i-1}'(x_i) = S_i'(x_i) for i=1..n-2:
 *
 *   h_{i-1}*M_{i-1} + 2*(h_{i-1}+h_i)*M_i + h_i*M_{i+1}
 *       = 6 * [ (y_{i+1}-y_i)/h_i  -  (y_i-y_{i-1})/h_{i-1} ]
 *
 * Written as an n x n tridiagonal system A*M = r:
 *
 *   NATURAL BC rows:
 *     Row 0:   1*M[0] = 0
 *     Row n-1: 1*M[n-1] = 0
 *
 *   CLAMPED BC rows (from S_0'(x_0)=d0 and S_{n-2}'(x_{n-1})=dn):
 *     Row 0:   2h[0]*M[0] + h[0]*M[1] = 6*((y[1]-y[0])/h[0] - d0)
 *     Row n-1: h[n-2]*M[n-2] + 2h[n-2]*M[n-1] = 6*(dn-(y[n-1]-y[n-2])/h[n-2])
 *
 *   Interior rows (i=1..n-2):
 *     lo[i]*M[i-1] + diag[i]*M[i] + up[i]*M[i+1] = rhs[i]
 *     lo[i]=h[i-1], diag[i]=2*(h[i-1]+h[i]), up[i]=h[i]
 *
 * THOMAS ALGORITHM (O(n), no pivoting needed - matrix is diag. dominant)
 * -----------------------------------------------------------------------
 * Forward sweep (i = 1..n-1):
 *   factor  = lo[i] / w[i-1]      (w is the modified diagonal)
 *   w[i]   -= factor * up[i-1]
 *   rhs[i] -= factor * rhs[i-1]
 *
 * Back substitution (i = n-1 down to 0):
 *   M[n-1] = rhs[n-1] / w[n-1]
 *   M[i]   = (rhs[i] - up[i]*M[i+1]) / w[i]
 *
 * POLYNOMIAL COEFFICIENTS
 * -----------------------
 * In local coordinates t = x - x_i, each piece is:
 *
 *   S_i(t) = a_i*t^3 + b_i*t^2 + c_i*t + d_i
 *
 *   d_i = y_i
 *   c_i = (y_{i+1}-y_i)/h_i - h_i*(2*M_i + M_{i+1})/6
 *   b_i = M_i / 2
 *   a_i = (M_{i+1} - M_i) / (6*h_i)
 *
 * Horner evaluation: S_i(t) = d_i + t*(c_i + t*(b_i + t*a_i))
 * Cost: 3 multiplies + 3 adds per query point.
 * ==========================================================================
 */

#include "spline.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Private struct (opaque to callers)                                   */
/* ------------------------------------------------------------------ */

struct SplineFit {
    double *x;   /* knot abscissae,      length n   */
    double *a;   /* cubic    coefficients, length n-1 */
    double *b;   /* quadratic coefficients, length n-1 */
    double *c;   /* linear   coefficients, length n-1 */
    double *d;   /* constant coefficients, length n-1 */
    size_t  n;   /* number of knots                   */
};

/* ------------------------------------------------------------------ */
/* Internal helpers                                                     */
/* ------------------------------------------------------------------ */

static void splinefit_destroy(SplineFit *s)
{
    if (!s) return;
    free(s->x);
    free(s->a);
    free(s->b);
    free(s->c);
    free(s->d);
    free(s);
}

/*
 * Binary search for the segment index i such that x[i] <= target < x[i+1].
 * Returns a value in [0, n-2]; clamped at both ends for extrapolation.
 * Preconditions: x strictly increasing, n >= 2.
 */
static size_t bisect(const double *x, size_t n, double target)
{
    if (target <= x[0])   return 0;
    if (target >= x[n-1]) return n - 2;

    size_t lo = 0;
    size_t hi = n - 1;
    while (hi - lo > 1) {
        size_t mid = lo + (hi - lo) / 2;
        if (x[mid] <= target) lo = mid;
        else                  hi = mid;
    }
    return lo;
}

/* ------------------------------------------------------------------ */
/* spline_fit                                                           */
/* ------------------------------------------------------------------ */

SplineStatus spline_fit(const double       *x,
                        const double       *y,
                        size_t              n,
                        const SplineParams *params,
                        SplineFit         **out)
{
    if (!x || !y || !out) return SPLINE_ENULLPTR;
    *out = NULL;

    if (n < 2) return SPLINE_EBADINPUT;

    for (size_t i = 0; i < n; i++) {
        if (!isfinite(x[i]) || !isfinite(y[i])) return SPLINE_EBADINPUT;
    }
    for (size_t i = 0; i < n - 1; i++) {
        if (x[i+1] <= x[i]) return SPLINE_EBADINPUT;
    }

    SplineBC bc = SPLINE_NATURAL;
    double   d0 = 0.0;
    double   dn = 0.0;
    if (params) { bc = params->bc; d0 = params->d0; dn = params->dn; }

    const size_t m = n - 1;  /* number of segments */

    /* Allocate the opaque handle and its coefficient arrays. */
    SplineFit *s = (SplineFit *)malloc(sizeof(SplineFit));
    if (!s) return SPLINE_ENOMEM;
    s->x = s->a = s->b = s->c = s->d = NULL;
    s->n = n;

    s->x = (double *)malloc(n * sizeof(double));
    s->a = (double *)malloc(m * sizeof(double));
    s->b = (double *)malloc(m * sizeof(double));
    s->c = (double *)malloc(m * sizeof(double));
    s->d = (double *)malloc(m * sizeof(double));

    if (!s->x || !s->a || !s->b || !s->c || !s->d) {
        splinefit_destroy(s);
        return SPLINE_ENOMEM;
    }
    memcpy(s->x, x, n * sizeof(double));

    /*
     * Workspace layout (one allocation, 5*n doubles):
     *   h[n]   - interval widths (indices 0..n-2 meaningful)
     *   lo[n]  - sub-diagonal of tridiagonal system
     *   up[n]  - super-diagonal of tridiagonal system
     *   w[n]   - diagonal (modified in-place by Thomas sweep)
     *   rhs[n] - right-hand side (becomes M[] after back substitution)
     */
    double *work = (double *)malloc(5 * n * sizeof(double));
    if (!work) { splinefit_destroy(s); return SPLINE_ENOMEM; }

    double *h   = work + 0*n;
    double *lo  = work + 1*n;
    double *up  = work + 2*n;
    double *w   = work + 3*n;
    double *rhs = work + 4*n;  /* rhs[i] becomes M[i] after solve */

    /* Interval widths. */
    for (size_t i = 0; i < m; i++)
        h[i] = x[i+1] - x[i];

    /* Interior rows (i = 1..n-2). For n==2 this loop body never executes. */
    for (size_t i = 1; i < n-1; i++) {
        lo[i]  = h[i-1];
        w[i]   = 2.0 * (h[i-1] + h[i]);
        up[i]  = h[i];
        rhs[i] = 6.0 * ((y[i+1]-y[i])/h[i] - (y[i]-y[i-1])/h[i-1]);
    }

    /* Boundary rows. */
    if (bc == SPLINE_NATURAL) {
        lo[0]   = 0.0;  w[0]   = 1.0;        up[0]   = 0.0;  rhs[0]   = 0.0;
        lo[n-1] = 0.0;  w[n-1] = 1.0;        up[n-1] = 0.0;  rhs[n-1] = 0.0;
    } else {
        lo[0]   = 0.0;      w[0]   = 2.0*h[0];    up[0]   = h[0];
        rhs[0]  = 6.0 * ((y[1]-y[0])/h[0] - d0);

        lo[n-1] = h[m-1];   w[n-1] = 2.0*h[m-1];  up[n-1] = 0.0;
        rhs[n-1]= 6.0 * (dn - (y[n-1]-y[n-2])/h[m-1]);
    }

    /* Thomas forward sweep: eliminate sub-diagonal. */
    for (size_t i = 1; i < n; i++) {
        double factor = lo[i] / w[i-1];
        w[i]   -= factor * up[i-1];
        rhs[i] -= factor * rhs[i-1];
    }

    /* Back substitution: rhs[i] -> M[i]. */
    rhs[n-1] /= w[n-1];
    for (size_t i = n-1; i-- > 0; ) {
        rhs[i] = (rhs[i] - up[i] * rhs[i+1]) / w[i];
    }
    /* rhs[i] now holds M[i] for i = 0..n-1. */

    /* Compute polynomial coefficients in local coordinates t = x - x_i. */
    for (size_t i = 0; i < m; i++) {
        double Mi  = rhs[i];
        double Mi1 = rhs[i+1];
        s->d[i] = y[i];
        s->c[i] = (y[i+1]-y[i])/h[i] - h[i]*(2.0*Mi + Mi1)/6.0;
        s->b[i] = Mi / 2.0;
        s->a[i] = (Mi1 - Mi) / (6.0*h[i]);
    }

    free(work);
    *out = s;
    return SPLINE_OK;
}

/* ------------------------------------------------------------------ */
/* spline_eval                                                          */
/* ------------------------------------------------------------------ */

SplineStatus spline_eval(const SplineFit *s,
                         const double    *x_new,
                         size_t           m,
                         int              extrapolate,
                         double          *y_out)
{
    if (!s)               return SPLINE_ENULLPTR;
    if (!s->x || !s->a)  return SPLINE_ENOTFITTED;
    if (m == 0)           return SPLINE_OK;
    if (!x_new || !y_out) return SPLINE_ENULLPTR;

    const size_t n  = s->n;
    const double x0 = s->x[0];
    const double xn = s->x[n-1];

    for (size_t j = 0; j < m; j++) {
        double xq = x_new[j];

        if (!extrapolate && (xq < x0 || xq > xn)) {
            y_out[j] = (double)NAN;
            continue;
        }

        size_t i = bisect(s->x, n, xq);
        double t = xq - s->x[i];
        y_out[j] = s->d[i] + t*(s->c[i] + t*(s->b[i] + t*s->a[i]));
    }

    return SPLINE_OK;
}

/* ------------------------------------------------------------------ */
/* spline_free                                                          */
/* ------------------------------------------------------------------ */

void spline_free(SplineFit *s)
{
    splinefit_destroy(s);
}

/* ------------------------------------------------------------------ */
/* spline_get_n                                                         */
/* ------------------------------------------------------------------ */

size_t spline_get_n(const SplineFit *s)
{
    return s ? s->n : 0;
}

/* ------------------------------------------------------------------ */
/* spline_status_str                                                    */
/* ------------------------------------------------------------------ */

const char *spline_status_str(SplineStatus status)
{
    switch (status) {
        case SPLINE_OK:         return "OK";
        case SPLINE_ENOMEM:     return "memory allocation failed";
        case SPLINE_EBADINPUT:  return "bad input: n<2, non-finite values, or x not strictly increasing";
        case SPLINE_ENOTFITTED: return "spline handle not fitted";
        case SPLINE_ENULLPTR:   return "required pointer argument was NULL";
        default:                return "unknown status";
    }
}
