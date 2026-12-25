/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2026                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace Splines
{

  namespace
  {
    //! Horner evaluation of sum_{k=0}^{deg} c[k] t^k
    inline real_type poly_eval( real_type const c[], integer const deg, real_type const t )
    {
      real_type v = c[deg];
      for ( integer k = deg - 1; k >= 0; --k ) v = v * t + c[k];
      return v;
    }

    /**
     * Roots in the open interval (0,1) of the polynomial sum_{k=0}^{deg} c[k] t^k
     * with deg <= 3 (sorted, at most 3).  Roots are isolated using the roots of the
     * derivative (monotone pieces) and refined by bisection, so that no closed form
     * for the cubic is needed.  Roots of even multiplicity are not reported (they do
     * not change the sign, hence they are not needed to locate a minimum).
     */
    integer poly_roots_01( real_type const c[], integer const deg, real_type roots[3] )
    {
      if ( deg <= 0 ) return 0;
      if ( deg == 1 )
      {
        if ( c[1] == 0 ) return 0;
        real_type const t = -c[0] / c[1];
        if ( t > 0 && t < 1 )
        {
          roots[0] = t;
          return 1;
        }
        return 0;
      }
      if ( deg == 2 )
      {
        if ( c[2] == 0 ) return poly_roots_01( c, 1, roots );
        real_type const disc = c[1] * c[1] - 4 * c[2] * c[0];
        if ( !( disc >= 0 ) ) return 0;
        real_type const sq = std::sqrt( disc );
        real_type const q  = -( c[1] + ( c[1] >= 0 ? sq : -sq ) ) / 2;
        real_type       t1 = q / c[2];
        real_type       t2 = q != 0 ? c[0] / q : t1;
        if ( t1 > t2 ) std::swap( t1, t2 );
        integer nr = 0;
        if ( t1 > 0 && t1 < 1 ) roots[nr++] = t1;
        if ( t2 > 0 && t2 < 1 && t2 != t1 ) roots[nr++] = t2;
        return nr;
      }
      // deg == 3: split [0,1] at the critical points
      real_type dc[3] = { c[1], 2 * c[2], 3 * c[3] };
      real_type crit[3];
      integer   nc = poly_roots_01( dc, 2, crit );
      real_type pts[4];
      integer   np = 0;
      pts[np++]    = 0;
      for ( integer i = 0; i < nc; ++i ) pts[np++] = crit[i];
      pts[np++] = 1;
      integer nr = 0;
      for ( integer i = 0; i + 1 < np; ++i )
      {
        real_type lo = pts[i], hi = pts[i + 1];
        real_type flo = poly_eval( c, 3, lo ), fhi = poly_eval( c, 3, hi );
        // A root sitting exactly on an interior split point (a root of the
        // derivative, e.g. a triple root) gives no strict sign change on either
        // neighbouring piece: report it here, otherwise it would be missed.
        if ( i > 0 && flo == 0 && nr < 3 ) roots[nr++] = lo;
        if ( !( ( flo < 0 && fhi > 0 ) || ( flo > 0 && fhi < 0 ) ) ) continue;
        for ( integer it = 0; it < 200; ++it )
        {
          real_type const mid = ( lo + hi ) / 2;
          if ( mid <= lo || mid >= hi ) break;
          real_type const fm = poly_eval( c, 3, mid );
          if ( fm == 0 )
          {
            lo = hi = mid;
            break;
          }
          if ( ( fm < 0 ) == ( flo < 0 ) )
          {
            lo  = mid;
            flo = fm;
          }
          else
          {
            hi = mid;
          }
        }
        real_type const t = ( lo + hi ) / 2;
        if ( t > 0 && t < 1 ) roots[nr++] = t;
      }
      return nr;
    }

    //! Smallest values of the derivative polynomial q on [0,1]
    struct DerivMin
    {
      real_type v0;      // q(0)
      real_type v1;      // q(1)
      real_type v_crit;  // min of q at its critical points in the interior (+inf if none)
      real_type scale;   // sum |c_k|, bound of the rounding error scale of q on [0,1]
    };

    /**
     * Exact (up to rounding) minimum data of q(t) = sum_{k<=deg} c[k] t^k, deg <= 4,
     * on [0,1]: values at the end points and at the interior critical points
     * (real roots of q', a polynomial of degree <= 3).
     */
    DerivMin deriv_min_01( real_type const c[], integer const deg )
    {
      DerivMin res;
      res.v0     = c[0];
      res.v1     = poly_eval( c, deg, 1 );
      res.v_crit = std::numeric_limits<real_type>::infinity();
      res.scale  = 0;
      for ( integer k = 0; k <= deg; ++k ) res.scale += std::abs( c[k] );

      real_type dc[4] = { 0, 0, 0, 0 };
      for ( integer k = 1; k <= deg; ++k ) dc[k - 1] = k * c[k];
      real_type crit[3];
      integer const nc = poly_roots_01( dc, deg - 1, crit );
      // critical points closer than this to an end point are the end point itself
      constexpr real_type END_TOL = 1e-8;
      for ( integer i = 0; i < nc; ++i )
      {
        if ( crit[i] <= END_TOL || crit[i] >= 1 - END_TOL ) continue;
        res.v_crit = std::min( res.v_crit, poly_eval( c, deg, crit[i] ) );
      }
      return res;
    }

    /**
     * Classify the derivative polynomial of an interval.
     *
     * @return -1 if q < 0 somewhere in [0,1] (beyond rounding), 0 if q >= 0 but it vanishes
     *         (beyond rounding) at an interior critical point or at an end node that is an
     *         interior node of the spline (`left_inner`, `right_inner`), 1 otherwise.
     */
    integer classify_deriv( real_type const c[], integer const deg, bool const left_inner, bool const right_inner )
    {
      // relative tolerances w.r.t. the size of the coefficients
      constexpr real_type NEG_TOL    = 1e-12;
      constexpr real_type STRICT_TOL = 1e-10;

      DerivMin const  dm  = deriv_min_01( c, deg );
      real_type const neg = -NEG_TOL * dm.scale;
      if ( !( dm.v0 >= neg ) || !( dm.v1 >= neg ) || !( dm.v_crit >= neg ) ) return -1;

      real_type const pos = STRICT_TOL * dm.scale;
      if ( dm.v_crit <= pos ) return 0;
      if ( left_inner && dm.v0 <= pos ) return 0;
      if ( right_inner && dm.v1 <= pos ) return 0;
      return 1;
    }
  }  // namespace

  integer check_cubic_spline_monotonicity(
    real_type const X[],
    real_type const Y[],
    real_type const Yp[],
    integer const   npts )
  {
    integer flag = 1;  // Assume strictly monotone initially

    // Check data monotonicity (X is assumed monotonically increasing, Y non-decreasing)
    for ( integer i = 1; i < npts; ++i )
    {
      if ( Y[i] < Y[i - 1] ) return -2;  // Non-monotone data detected

      // Check for flat regions (non-strict monotonicity)
      if ( flag > 0 && Utils::is_zero( Y[i] - Y[i - 1] ) && X[i] > X[i - 1] )
      {
        flag = 0;  // Monotone but not strictly
      }
    }

    // On [X[i-1],X[i]], with t=(x-X[i-1])/dx, m0=Yp[i-1], m1=Yp[i], dd=dy/dx, the derivative of
    // the cubic Hermite interpolant is the quadratic
    //   p'(t) = m0 (1-t)(1-3t) + m1 t (3t-2) + 6 dd t (1-t)
    //         = m0 + ( 6 dd - 4 m0 - 2 m1 ) t + ( 3 m0 + 3 m1 - 6 dd ) t^2
    // The spline is monotone iff p' >= 0 on [0,1]; this is checked directly on the minimum
    // of p' (equivalent to the Fritsch-Carlson region, but without dividing by dd, so that
    // flat intervals are handled: dd = 0 requires m0 = m1 = 0).
    for ( integer i = 1; i < npts; ++i )
    {
      real_type const dx = X[i] - X[i - 1];
      if ( dx <= real_type( 0 ) ) continue;  // Skip duplicate or invalid x-values

      real_type const dd = ( Y[i] - Y[i - 1] ) / dx;  // Average slope of the interval
      real_type const m0 = Yp[i - 1];
      real_type const m1 = Yp[i];

      real_type const c[3] = { m0, 6 * dd - 4 * m0 - 2 * m1, 3 * m0 + 3 * m1 - 6 * dd };

      integer const cls = classify_deriv( c, 2, i > 1, i < npts - 1 );
      if ( cls < 0 ) return -1;  // Monotonicity violation
      if ( cls == 0 ) flag = 0;  // Non-strict monotonicity
    }

    return flag;
  }

  integer check_quintic_spline_monotonicity(
    real_type const X[],
    real_type const Y[],
    real_type const Yp[],
    real_type const Ypp[],
    integer const   npts )
  {
    integer flag = 1;  // Assume strictly monotone initially

    // Check data monotonicity (X is assumed monotonically increasing, Y non-decreasing)
    for ( integer i = 1; i < npts; ++i )
    {
      if ( Y[i] < Y[i - 1] ) return -2;  // Non-monotone data

      // Check for flat regions
      if ( flag > 0 && Utils::is_zero( Y[i] - Y[i - 1] ) && X[i] > X[i - 1] )
      {
        flag = 0;  // Non-strict monotonicity
      }
    }

    // On [X[i-1],X[i]], with t=(x-X[i-1])/dx and P(t) the quintic Hermite interpolant, let
    //   d0 = dx Yp[i-1],  d1 = dx Yp[i],  e0 = dx^2 Ypp[i-1],  e1 = dx^2 Ypp[i],  dy = Y[i]-Y[i-1].
    // Then q = P' is the quartic with q(0)=d0, q'(0)=e0, q(1)=d1, q'(1)=e1, int_0^1 q = dy:
    //   q(t) = d0 + e0 t + A t^2 + B t^3 + C t^4,   R1 = d1-d0-e0, R2 = e1-e0, R3 = dy-d0-e0/2
    //   A = -12 R1 + 3/2 R2 + 30 R3,  B = 28 R1 - 4 R2 - 60 R3,  C = -15 R1 + 5/2 R2 + 30 R3.
    // The spline is monotone iff q >= 0 on [0,1]: it is checked on the end points and on the
    // real roots of the cubic q' (exact, no sufficient-only box conditions).
    for ( integer i = 1; i < npts; ++i )
    {
      real_type const dx = X[i] - X[i - 1];
      if ( dx <= real_type( 0 ) ) continue;  // Skip invalid intervals

      real_type const dy = Y[i] - Y[i - 1];
      real_type const d0 = dx * Yp[i - 1];
      real_type const d1 = dx * Yp[i];
      real_type const e0 = dx * dx * Ypp[i - 1];
      real_type const e1 = dx * dx * Ypp[i];

      real_type const R1 = d1 - d0 - e0;
      real_type const R2 = e1 - e0;
      real_type const R3 = dy - d0 - e0 / 2;

      real_type const c[5] = {
        d0,
        e0,
        -12 * R1 + real_type( 1.5 ) * R2 + 30 * R3,
        28 * R1 - 4 * R2 - 60 * R3,
        -15 * R1 + real_type( 2.5 ) * R2 + 30 * R3 };

      integer const cls = classify_deriv( c, 4, i > 1, i < npts - 1 );
      if ( cls < 0 ) return -1;  // Derivative negative somewhere
      if ( cls == 0 ) flag = 0;  // Non-strict monotonicity
    }

    return flag;
  }

}  // namespace Splines

//
// EOF: SplineUtils.cc
//
