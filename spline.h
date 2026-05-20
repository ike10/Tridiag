/**
 * @file spline.h
 * @brief Public API for libspline: natural and clamped cubic spline interpolation.
 *
 * libspline fits a C2-continuous piecewise cubic polynomial through
 * irregularly-sampled (x, y) data. The tridiagonal system arising from
 * C2 continuity conditions is solved in O(n) via the Thomas algorithm.
 *
 * SplineFit is an opaque handle. Callers never touch its internals.
 * All allocation is owned by the library; release with spline_free().
 *
 * Error handling: every function returns a SplineStatus. SPLINE_OK == 0,
 * so `if (status) { handle_error; }` is always correct.
 *
 * Thread safety: spline_eval() is safe to call from multiple threads on
 * the same const SplineFit *. spline_free() must not be called
 * concurrently with any other operation on the same handle.
 */

#ifndef SPLINE_H
#define SPLINE_H

#include <stddef.h>  /* size_t */

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* Status codes                                                         */
/* ------------------------------------------------------------------ */

/**
 * @brief Return codes for all libspline functions.
 */
typedef enum SplineStatus {
    SPLINE_OK          = 0,  /**< Success.                                   */
    SPLINE_ENOMEM      = 1,  /**< malloc returned NULL.                      */
    SPLINE_EBADINPUT   = 2,  /**< n < 2, non-finite values, or x not
                                   strictly increasing.                       */
    SPLINE_ENOTFITTED  = 3,  /**< spline_eval called on unfitted handle.     */
    SPLINE_ENULLPTR    = 4   /**< Required pointer argument was NULL.        */
} SplineStatus;

/* ------------------------------------------------------------------ */
/* Boundary condition selector                                          */
/* ------------------------------------------------------------------ */

/**
 * @brief Boundary condition type for spline_fit().
 *
 * SPLINE_NATURAL: M_0 = M_{n-1} = 0 (zero second derivative at endpoints).
 *   Minimises the bending energy integral. Default for most use cases.
 *
 * SPLINE_CLAMPED: first derivatives at both endpoints are provided by
 *   the caller via SplineParams.d0 and SplineParams.dn.
 */
typedef enum SplineBC {
    SPLINE_NATURAL = 0,
    SPLINE_CLAMPED = 1
} SplineBC;

/* ------------------------------------------------------------------ */
/* Fit parameters                                                       */
/* ------------------------------------------------------------------ */

/**
 * @brief Parameters controlling spline_fit() behaviour.
 *
 * Zero-initialise and set only the fields relevant to your BC.
 * For SPLINE_NATURAL, all fields are ignored.
 * Pass NULL to spline_fit() to use SPLINE_NATURAL with default values.
 *
 * @param bc   Boundary condition selector.
 * @param d0   First derivative at x[0]    (SPLINE_CLAMPED only).
 * @param dn   First derivative at x[n-1]  (SPLINE_CLAMPED only).
 */
typedef struct SplineParams {
    SplineBC bc;
    double   d0;
    double   dn;
} SplineParams;

/* ------------------------------------------------------------------ */
/* Opaque handle                                                        */
/* ------------------------------------------------------------------ */

/**
 * @brief Opaque handle for a fitted cubic spline.
 *
 * The struct definition is private to spline.c. Callers hold and pass
 * pointers only. Allocate via spline_fit(); release via spline_free().
 */
typedef struct SplineFit SplineFit;

/* ------------------------------------------------------------------ */
/* Public API                                                           */
/* ------------------------------------------------------------------ */

/**
 * @brief Fit a cubic spline through n data points.
 *
 * Allocates a new SplineFit handle, solves the C2 tridiagonal system
 * via the Thomas algorithm in O(n) time and O(n) space, and stores the
 * piecewise cubic coefficients.
 *
 * @param x      Strictly increasing abscissae, length n.
 * @param y      Ordinate values, length n.
 * @param n      Number of data points. Must be >= 2.
 * @param params Boundary condition parameters. NULL means SPLINE_NATURAL.
 * @param out    On success, *out is set to a freshly allocated SplineFit *.
 *               On failure, *out is set to NULL.
 *               Must not be NULL itself.
 *
 * @return SPLINE_OK on success.
 *         SPLINE_ENULLPTR if x, y, or out is NULL.
 *         SPLINE_EBADINPUT if n < 2, any x[i] or y[i] is non-finite,
 *           or x is not strictly increasing.
 *         SPLINE_ENOMEM if any heap allocation fails (no partial handles
 *           are returned; *out is NULL on this path).
 */
SplineStatus spline_fit(const double       *x,
                        const double       *y,
                        size_t              n,
                        const SplineParams *params,
                        SplineFit         **out);

/**
 * @brief Evaluate the fitted spline at m query points.
 *
 * Interval location uses binary search: O(m log n) total.
 * Evaluation uses Horner's method: 3 multiplies + 3 adds per point.
 *
 * @param s           Fitted spline from spline_fit(). Must not be NULL.
 * @param x_new       Query abscissae, length m. Need not be sorted.
 * @param m           Number of query points. 0 is a valid no-op.
 * @param extrapolate Non-zero: evaluate using the boundary polynomial for
 *                    x_new[i] outside [x[0], x[n-1]] (matches SciPy default).
 *                    Zero: write NAN into y_out[i] for out-of-range points.
 * @param y_out       Output buffer, length m. Caller-allocated.
 *
 * @return SPLINE_OK on success.
 *         SPLINE_ENULLPTR if s, x_new, or y_out is NULL (when m > 0).
 *         SPLINE_ENOTFITTED if s was not successfully fitted.
 */
SplineStatus spline_eval(const SplineFit *s,
                         const double    *x_new,
                         size_t           m,
                         int              extrapolate,
                         double          *y_out);

/**
 * @brief Release all memory owned by a fitted spline handle.
 *
 * Safe to call with NULL (no-op). After this call the pointer is invalid;
 * the caller should set it to NULL.
 *
 * @param s  Handle to release. May be NULL.
 */
void spline_free(SplineFit *s);

/**
 * @brief Return the number of knots in a fitted spline.
 *
 * @param s  Fitted spline. Must not be NULL.
 * @return   Number of knots passed to spline_fit(), or 0 if s is NULL.
 */
size_t spline_get_n(const SplineFit *s);

/**
 * @brief Return a static human-readable string for a status code.
 *
 * Never returns NULL. The pointer is to a string literal; do not free it.
 *
 * @param status  Any SplineStatus value.
 * @return        Null-terminated ASCII description.
 */
const char *spline_status_str(SplineStatus status);

#ifdef __cplusplus
}
#endif

#endif /* SPLINE_H */
