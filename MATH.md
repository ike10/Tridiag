# Cubic Spline Derivation

This document derives the tridiagonal system that `spline_fit()` solves.
The same text appears as a comment block at the top of `spline.c`.

---

## Setup

Given n knots (x_0, y_0), ..., (x_{n-1}, y_{n-1}) with
x_0 < x_1 < ... < x_{n-1}, define interval widths:

    h_i = x_{i+1} - x_i,   i = 0, ..., n-2

We seek n-1 cubic polynomials S_i(x), one per interval [x_i, x_{i+1}],
that together satisfy:

1. **Interpolation**: S_i(x_i) = y_i and S_i(x_{i+1}) = y_{i+1}
2. **C1 continuity**: S_{i-1}'(x_i) = S_i'(x_i) for i = 1, ..., n-2
3. **C2 continuity**: S_{i-1}''(x_i) = S_i''(x_i) for i = 1, ..., n-2
4. **Natural BCs**: S_0''(x_0) = 0 and S_{n-2}''(x_{n-1}) = 0

## Second-Derivative Parameterisation

Let M_i = S_i''(x_i) (the second derivative at knot i). Because S_i is
a cubic, S_i'' is linear on [x_i, x_{i+1}], so:

    S_i''(x) = M_i * (x_{i+1} - x)/h_i + M_{i+1} * (x - x_i)/h_i

Integrating twice and applying the interpolation conditions:

    S_i(x) = M_i   * (x_{i+1} - x)^3 / (6 h_i)
           + M_{i+1} * (x - x_i)^3   / (6 h_i)
           + (y_i / h_i   - M_i   * h_i / 6) * (x_{i+1} - x)
           + (y_{i+1}/h_i - M_{i+1} * h_i / 6) * (x - x_i)

## C1 Continuity Equations

Differentiating S_i and S_{i-1} and demanding S_{i-1}'(x_i) = S_i'(x_i)
for i = 1, ..., n-2 yields one equation per interior knot:

    h_{i-1} * M_{i-1}  +  2(h_{i-1} + h_i) * M_i  +  h_i * M_{i+1}
        = 6 * [ (y_{i+1} - y_i)/h_i  -  (y_i - y_{i-1})/h_{i-1} ]

This is the key equation. It relates three consecutive second derivatives
via the divided-difference on the right-hand side.

## Tridiagonal System

Collecting the n-2 interior equations for i = 1, ..., n-2, together
with the natural boundary conditions M_0 = 0 and M_{n-1} = 0, gives an
n x n tridiagonal system A * M = r where:

- Main diagonal:   a_i = 2(h_{i-1} + h_i)  for i = 1, ..., n-2
                   a_0 = a_{n-1} = 1  (from natural BCs: M_0 = 0, M_{n-1} = 0)
- Sub-diagonal:    l_i = h_{i-1}  for i = 1, ..., n-2
- Super-diagonal:  u_i = h_i      for i = 1, ..., n-2
- RHS:             r_i = 6 * [(y_{i+1}-y_i)/h_i - (y_i-y_{i-1})/h_{i-1}]
                   r_0 = r_{n-1} = 0

## Thomas Algorithm (O(n) Solution)

The Thomas algorithm solves a tridiagonal system in two passes:

**Forward sweep** (eliminate lower diagonal):

    w_0 = a_0
    For i = 1, ..., n-1:
        factor = l_i / w_{i-1}
        w_i    = a_i - factor * u_{i-1}
        r_i    = r_i - factor * r_{i-1}

**Back substitution**:

    M_{n-1} = r_{n-1} / w_{n-1}
    For i = n-2, ..., 0:
        M_i = (r_i - u_i * M_{i+1}) / w_i

Because A is strictly diagonally dominant for any set of distinct knots,
no pivoting is required and the algorithm is numerically stable.

## Polynomial Coefficients

Once M_i are known, each piece S_i(x) can be rewritten in local
coordinates t = x - x_i as:

    S_i(t) = a_i * t^3  +  b_i * t^2  +  c_i * t  +  d_i

where:

    d_i = y_i
    c_i = (y_{i+1} - y_i)/h_i  -  h_i * (2*M_i + M_{i+1}) / 6
    b_i = M_i / 2
    a_i = (M_{i+1} - M_i) / (6 * h_i)

These four arrays (a, b, c, d) of length n-1 are what `spline_fit`
stores in the SplineFit struct. Evaluation is then Horner's method:

    S_i(t) = d_i + t*(c_i + t*(b_i + t*a_i))

which is 3 multiplies and 3 additions per query point.
