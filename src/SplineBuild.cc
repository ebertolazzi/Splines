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

namespace Splines
{

  void check_X_nondecreasing( real_type const X[], integer const npts, string_view const where )
  {
    for ( integer i = 1; i < npts; ++i )
    {
      SPLINE_assert(
        X[i - 1] <= X[i],
        "{} X must be non-decreasing (duplicate knots allowed): X[{}] = {:.17g} > X[{}] = {:.17g}\n",
        where,
        i - 1,
        X[i - 1],
        i,
        X[i] );
    }
  }

  void Akima_build(
    real_type const X[],  // pointers to data
    real_type const Y[],
    real_type       Yp[],
    real_type       m[],
    int             N )
  {
    // Nodo isolato (segmento di un solo punto tra nodi doppi): nessun intervallo
    // di lunghezza positiva, la derivata non viene mai usata, si pone a zero.
    if ( N == 1 )
    {
      Yp[0] = 0;
      return;
    }
    SPLINE_assert( N >= 2, "Akima_build: N={} >= 1 required\n", N );

    if ( N == 2 )
    {
      Yp[0] = Yp[1] = ( Y[1] - Y[0] ) / ( X[1] - X[0] );
      return;
    }

    const int n = N - 1;

    for ( integer i = 0; i < n; ++i ) m[i] = ( Y[i + 1] - Y[i] ) / ( X[i + 1] - X[i] );

    auto slope = [&]( int i ) -> real_type
    {
      // left extrapolation, mirror of the right end:
      //   m_{-1} = 2 m_0 - m_1,   m_{-2} = 2 m_{-1} - m_0 = 3 m_0 - 2 m_1
      if ( i == -1 ) return 2 * m[0] - m[1];
      if ( i == -2 ) return 2 * ( 2 * m[0] - m[1] ) - m[0];
      if ( i >= 0 && i <= n - 1 ) return m[i];
      if ( i == n ) return 2 * m[n - 1] - m[n - 2];
      if ( i == n + 1 ) return 2 * ( 2 * m[n - 1] - m[n - 2] ) - m[n - 1];
      return 0.0;
    };

    real_type m_i   = slope( 0 );
    real_type m_im1 = slope( 0 - 1 );
    real_type m_im2 = slope( 0 - 2 );
    real_type m_ip1 = slope( 0 + 1 );
    for ( integer i = 0; i <= n; ++i )
    {
      real_type w1    = std::abs( m_ip1 - m_i ) + 0.5 * std::abs( m_ip1 + m_i );
      real_type w2    = std::abs( m_im1 - m_im2 ) + 0.5 * std::abs( m_im1 + m_im2 );
      real_type sum_w = w1 + w2;

      // modified Akima (MATLAB makima): the average is used only when both weights vanish. The weighted formula
      // is homogeneous in the weights, so no absolute threshold (which would depend on the scale of Y) is needed.
      if ( sum_w > 0 )
        Yp[i] = ( w1 * m_im1 + w2 * m_i ) / sum_w;
      else
        Yp[i] = 0.5 * ( m_im1 + m_i );
      m_im2 = m_im1;
      m_im1 = m_i;
      m_i   = m_ip1;
      m_ip1 = slope( i + 2 );
    }
  }

  void VanLeer_build( real_type const X[], real_type const Y[], real_type Yp[], integer const npts )
  {
    if ( npts == 1 )
    {  // isolated node between duplicate knots: derivative never used
      Yp[0] = 0;
      return;
    }
    SPLINE_assert( npts >= 1, "VanLeer_build: npts={} >= 1 required\n", npts );

    if ( npts == 2 )
    {  // only 2 points, linear interpolation
      Yp[0] = Yp[1] = ( Y[1] - Y[0] ) / ( X[1] - X[0] );
      return;
    }

    auto vanLeer = []( real_type a, real_type b, real_type c ) -> real_type
    {
      if ( ( a > 0 && b > 0 && c > 0 ) || ( a < 0 && b < 0 && c < 0 ) ) return 3 / ( 1 / a + 1 / b + 1 / c );
      return 0;
    };

    // ---- left boundary ----
    {
      real_type L  = ( Y[1] - Y[0] ) / ( X[1] - X[0] );
      real_type LL = Utils::first_derivative_3p( X[0], Y[0], X[1], Y[1], X[2], Y[2] );
      Yp[0]        = vanLeer( L, L, LL );
    }

    // ---- interior points ----
    for ( integer i = 1; i < npts - 1; ++i )
    {
      real_type L = ( Y[i] - Y[i - 1] ) / ( X[i] - X[i - 1] );
      real_type C = Utils::first_derivative_3p( X[i], Y[i], X[i - 1], Y[i - 1], X[i + 1], Y[i + 1] );
      real_type R = ( Y[i + 1] - Y[i] ) / ( X[i + 1] - X[i] );
      Yp[i]       = vanLeer( L, C, R );
    }

    // ---- right boundary ----
    {
      real_type R = ( Y[npts - 1] - Y[npts - 2] ) / ( X[npts - 1] - X[npts - 2] );
      real_type RR =
        Utils::first_derivative_3p( X[npts - 1], Y[npts - 1], X[npts - 2], Y[npts - 2], X[npts - 3], Y[npts - 3] );
      Yp[npts - 1] = vanLeer( RR, R, R );
    }
  }

  void Hyman_filter( real_type const X[], real_type const Y[], real_type Yp[], integer const npts )
  {
    auto minmod = []( real_type a, real_type b ) -> real_type
    {
      if ( a > 0 && b > 0 ) return std::min( a, b );
      if ( a < 0 && b < 0 ) return std::max( a, b );
      return 0;
    };

    integer const n = npts - 1;

    for ( integer i = 1; i < n; ++i )
    {
      real_type const hL = X[i] - X[i - 1];
      real_type const hR = X[i + 1] - X[i];

      real_type const delL = ( Y[i] - Y[i - 1] ) / hL;
      real_type const delR = ( Y[i + 1] - Y[i] ) / hR;

      if ( delL * delR <= 0 )
      {
        Yp[i] = 0;
        continue;
      }

      // Hyman bounds
      real_type const dmin = 3 * minmod( delL, delR );
      real_type const dmax = dmin;

      // clamp derivative
      Yp[i] = minmod( Yp[i], dmax );
    }
  }

  void Pchip_build( real_type const X[], real_type const Y[], real_type Yp[], integer const npts )
  {
    if ( npts == 1 )
    {  // isolated node between duplicate knots: derivative never used
      Yp[0] = 0;
      return;
    }
    SPLINE_assert( npts >= 1, "Pchip_build: npts must be >= 1" );

    integer const n = npts - 1;

    // --- Special case: only two points → linear interpolation
    if ( npts == 2 )
    {
      real_type const h = X[1] - X[0];
      real_type const d = ( Y[1] - Y[0] ) / h;
      Yp[0]             = d;
      Yp[1]             = d;
      return;
    }

    // ------------------------------------------------------------
    // 1. Compute secant slopes
    // ------------------------------------------------------------
    std::vector<real_type> h( n ), delta( n );

    for ( integer i = 0; i < n; ++i )
    {
      h[i]     = X[i + 1] - X[i];
      delta[i] = ( Y[i + 1] - Y[i] ) / h[i];
    }

    // ------------------------------------------------------------
    // 2. Derivatives at interior points (Fritsch–Butland, as MATLAB pchip and SciPy PchipInterpolator)
    //    d_k = 0 if the adjacent secants have opposite signs (or one vanishes), otherwise
    //    d_k = (w1 + w2) / ( w1/delta_{k-1} + w2/delta_k ),  w1 = 2 h_k + h_{k-1},  w2 = h_k + 2 h_{k-1}
    //    where h_{k-1} is the left and h_k the right interval.
    // ------------------------------------------------------------
    for ( integer i = 1; i < n; ++i )
    {
      real_type const delL = delta[i - 1];
      real_type const delR = delta[i];

      if ( delL == 0 || delR == 0 || ( delL > 0 ) != ( delR > 0 ) ) { Yp[i] = 0; }
      else
      {
        real_type const hL = h[i - 1];
        real_type const hR = h[i];
        real_type const w1 = 2 * hR + hL;
        real_type const w2 = hR + 2 * hL;

        Yp[i] = ( w1 + w2 ) / ( w1 / delL + w2 / delR );
      }
    }

    // ------------------------------------------------------------
    // 3. End points: shape preserving three-point formula (Moler, Numerical Computing with MATLAB, ch. 3)
    // ------------------------------------------------------------
    auto sgn = []( real_type x ) -> int { return ( x > 0 ) - ( x < 0 ); };

    auto edge_derivative = [&sgn]( real_type h0, real_type h1, real_type d0, real_type d1 ) -> real_type
    {
      real_type const d = ( ( 2 * h0 + h1 ) * d0 - h0 * d1 ) / ( h0 + h1 );
      if ( sgn( d ) != sgn( d0 ) ) return 0;
      if ( sgn( d0 ) != sgn( d1 ) && std::abs( d ) > 3 * std::abs( d0 ) ) return 3 * d0;
      return d;
    };

    Yp[0] = edge_derivative( h[0], h[1], delta[0], delta[1] );
    Yp[n] = edge_derivative( h[n - 1], h[n - 2], delta[n - 1], delta[n - 2] );

    // no Hyman_filter here: with the formulas above the result is already the reference one
    // (the filter would be mathematically redundant; it stays available as public API)
  }

  void Quintic_build(
    Spline_sub_type const q_sub_type,
    real_type const       X[],
    real_type const       Y[],
    real_type             Yp[],
    real_type             Ypp[],
    integer const         npts )
  {
    if ( npts == 1 )
    {  // isolated node between duplicate knots: derivatives never used
      Yp[0] = Ypp[0] = 0;
      return;
    }
    SPLINE_assert( npts >= 1, "Quintic_build, npts={} must be >= 1\n", npts );

    // ========================================================================
    // PHASE 1: First derivative estimation
    // ========================================================================
    switch ( q_sub_type )
    {
      case Spline_sub_type::CUBIC:
        CubicSpline_build( X, Y, Yp, Ypp, npts, CubicSpline_BC::EXTRAPOLATE, CubicSpline_BC::EXTRAPOLATE );
        break;
      case Spline_sub_type::PCHIP: Pchip_build( X, Y, Yp, npts ); break;
      case Spline_sub_type::AKIMA:
      {
        EigenVector work( npts );
        Akima_build( X, Y, Yp, work.data(), npts );
      }
      break;
      case Spline_sub_type::VANLEER: VanLeer_build( X, Y, Yp, npts ); break;
      default: SPLINE_error( "Unknown QuinticSpline_sub_type value\n" );
    }

    // ========================================================================
    // TRIVIAL CASE: 2 points
    // ========================================================================
    if ( npts == 2 )
    {
      Ypp[0] = Ypp[1] = 0;
      return;
    }

    integer const n = npts - 1;

    // ========================================================================
    // OPTIMIZATION 2: Single allocation for all interval data
    // ========================================================================
    Malloc_real mem_intervals( "QuinticSpline::intervals" );
    real_type * interval_data = mem_intervals.malloc( 4 * n );  // h, h2, h3, inv_h

    real_type * h     = interval_data;
    real_type * h2    = interval_data + n;
    real_type * h3    = interval_data + 2 * n;
    real_type * inv_h = interval_data + 3 * n;

    // Compute all interval terms in one pass (improves cache locality)
    for ( integer i = 0; i < n; ++i )
    {
      h[i] = X[i + 1] - X[i];
      SPLINE_assert( h[i] > 0, "X must be strictly increasing" );

      inv_h[i] = 1.0 / h[i];
      h2[i]    = h[i] * h[i];
      h3[i]    = h2[i] * h[i];
    }

    // ========================================================================
    // OPTIMIZATION 3: Tridiagonal system with optimized allocation
    // ========================================================================
    Utils::TridiagonalSolver<real_type> solver;
    solver.resize( npts );

    // Contiguous allocation for system vectors (improves cache performance)
    Malloc_real mem_system( "QuinticSpline::system" );
    real_type * system_data = mem_system.malloc( 3 * npts - 2 );

    // Direct mapping to allocated arrays (zero overhead)
    MapVector a{ system_data, npts - 1 };
    MapVector b{ system_data + npts - 1, npts };
    MapVector c{ system_data + 2 * npts - 1, npts - 1 };

    // d maps directly to Ypp (zero-copy!)
    MapVector d{ Ypp, npts };

    // ========================================================================
    // LEFT BOUNDARY (i=0)
    // ========================================================================
    {
      real_type const h0_inv = inv_h[0];
      real_type const dY     = Y[1] - Y[0];

      d( 0 ) = -10.0 * dY * h0_inv + 6.0 * Yp[0] + 4.0 * Yp[1];
      b( 0 ) = 2.0 * h[0];
      c( 0 ) = h[0];
    }

    // ========================================================================
    // INTERNAL EQUATIONS (i=1..n-1)
    // OPTIMIZATION 4: Reduced operations and variable reuse
    // ========================================================================
    for ( integer i = 1; i < n; ++i )
    {
      integer const iL = i - 1;

      real_type const hL_inv  = inv_h[iL];
      real_type const hR_inv  = inv_h[i];
      real_type const hL2_inv = hL_inv * hL_inv;
      real_type const hR2_inv = hR_inv * hR_inv;
      real_type const hL3_inv = hL2_inv * hL_inv;
      real_type const hR3_inv = hR2_inv * hR_inv;

      // Matrix coefficients
      a( iL ) = -hL_inv;
      b( i )  = 3.0 * ( hL_inv + hR_inv );
      c( i )  = -hR_inv;

      // RHS: factorize common calculations
      real_type const dY_L = Y[i] - Y[iL];
      real_type const dY_R = Y[i + 1] - Y[i];

      real_type const termY = 20.0 * ( dY_R * hR3_inv - dY_L * hL3_inv );

      // Compute derivative terms with fewer operations
      real_type const termYp_R = ( 3.0 * Yp[i] + 2.0 * Yp[i + 1] ) * hR2_inv;
      real_type const termYp_L = ( 2.0 * Yp[iL] + 3.0 * Yp[i] ) * hL2_inv;

      d( i ) = termY - 4.0 * ( termYp_R - termYp_L );
    }

    // ========================================================================
    // RIGHT BOUNDARY (i=n)
    // ========================================================================
    {
      real_type const hn_inv = inv_h[n - 1];
      real_type const dY     = Y[n] - Y[n - 1];

      a( n - 1 ) = h[n - 1];
      b( n )     = 2.0 * h[n - 1];
      d( n )     = 10.0 * dY * hn_inv - 4.0 * Yp[n - 1] - 6.0 * Yp[n];
    }

    // ========================================================================
    // SOLUTION: solve_inplace modifies d which is already mapped to Ypp
    // ========================================================================
    solver.factorize( a, b, c );
    solver.solve_inplace( a, b, d );
  }

  void WENO5_build( real_type const X[], real_type const Y[], real_type Yp[], integer const npts )
  {
    SPLINE_assert( npts >= 2, "WENO_build requires at least 2 points" );

    // Nonuniform grid WENO derivative at the node x_i. Notation: h_k = X[k+1]-X[k], delta_k = secant of the
    // interval k, f[.,.,.] = second divided difference.
    //
    //  - candidates D_0, D_1, D_2: derivative at x_i of the quadratic interpolants on the nodes {i-2,i-1,i},
    //    {i-1,i,i+1}, {i,i+1,i+2} (exact for quadratics on any grid)
    //  - linear weights gamma_k such that sum_k gamma_k D_k is the derivative at x_i of the quartic interpolant on
    //    the 5 nodes. Both sides are linear functionals of the data, exact on 1, t, t^2 (t = x - x_i), so it is
    //    enough to match t^3 and t^4. For the quadratic on the nodes {0,u,v} (t-coordinates) D(t^3) = -u v and
    //    D(t^4) = -u v (u+v). With p_k = u v, S_k = u+v the conditions are
    //        sum gamma_k = 1,   sum gamma_k p_k = 0,   sum gamma_k p_k S_k = 0
    //    whose solution is gamma_k proportional to c_k/p_k, c = (S_2-S_1, S_0-S_2, S_1-S_0). With
    //    a2 = x_i-x_{i-2}, a1 = x_i-x_{i-1}, b1 = x_{i+1}-x_i, b2 = x_{i+2}-x_i
    //        q_0 = (a1+b2)/(a2 a1),  q_1 = (a2+a1+b1+b2)/(a1 b1),  q_2 = (a2+b1)/(b1 b2),  gamma_k = q_k/sum q.
    //    All q_k are positive on any strictly increasing grid, hence gamma_k > 0 (no negative weights).
    //    Uniform grid: gamma = (1/6, 2/3, 1/6).
    //  - Jiang-Shu smoothness indicators beta_k = (w_k^2 f_k)^2, w_k = width of the stencil k, f_k = second
    //    divided difference of the quadratic k (w_k^2 f_k = w_k * (difference of the two secants)), nonlinear
    //    weights alpha_k = gamma_k/(eps+beta_k)^2. Everything is divided by sigma = max|delta| * (x_{i+2}-x_{i-2}),
    //    which has the units of Y: beta_k/sigma^2 <= 4 is dimensionless, eps is relative, and the result is
    //    invariant with respect to the scaling of X and Y.
    //  - near the ends (and npts < 5) 3-point quadratic formulas: one-sided at the ends, central at the second
    //    and the last but one node. Every node is exact for quadratic data. npts == 2: the secant.
    //  - at the interior nodes the result is clamped between the two adjacent secants (Hyman-type clamp, exact for
    //    quadratic data because the derivative of a quadratic at x_i lies between the derivatives at the midpoints
    //    of the two adjacent intervals); the end nodes are not clamped.
    // eps is large with respect to the usual WENO-JS 1e-6 on purpose: these beta_k contain only the second
    // derivative term (no (f' h)^2 term common to the three stencils), so beta_k/sigma^2 ~ (h f''/f')^2 is already
    // small on resolved smooth data, and with a tiny eps the nonlinear weights would move away from gamma and
    // degrade the order to about 2. With eps = 1e-2 the weights stay close to gamma on smooth data (observed order
    // 3-4) while a stencil crossing a jump (beta_k/sigma^2 of order 1) still gets a weight of order 1e-4*gamma.
    constexpr real_type eps = 1e-2;

    std::vector<real_type> h( npts - 1 ), delta( npts - 1 );
    for ( integer k = 0; k < npts - 1; ++k )
    {
      h[k]     = X[k + 1] - X[k];
      delta[k] = ( Y[k + 1] - Y[k] ) / h[k];
    }

    if ( npts == 2 )
    {
      Yp[0] = Yp[1] = delta[0];
      return;
    }

    // central three-point formula (derivative at x_i of the quadratic on i-1,i,i+1)
    auto central = [&]( integer i ) -> real_type
    { return ( delta[i - 1] * h[i] + delta[i] * h[i - 1] ) / ( h[i - 1] + h[i] ); };

    // full 5-point WENO at the node i, 2 <= i <= npts-3
    auto weno = [&]( integer i ) -> real_type
    {
      real_type const dm2 = delta[i - 2], dm1 = delta[i - 1], dp0 = delta[i], dp1 = delta[i + 1];
      real_type const hL = h[i - 1], hR = h[i];

      real_type const sigma =
        std::max( std::max( std::abs( dm2 ), std::abs( dm1 ) ), std::max( std::abs( dp0 ), std::abs( dp1 ) ) );
      real_type const W = X[i + 2] - X[i - 2];
      if ( sigma == 0 ) return 0;  // constant data

      // candidates (derivative at x_i of the three quadratics)
      real_type const w0 = X[i] - X[i - 2], w1 = X[i + 1] - X[i - 1], w2 = X[i + 2] - X[i];
      real_type const D0 = dm1 + ( dm1 - dm2 ) / w0 * hL;
      real_type const D1 = central( i );
      real_type const D2 = dp0 - ( dp1 - dp0 ) / w2 * hR;

      // linear weights from the grid (stencil widths normalized by W)
      real_type const a2 = w0 / W, a1 = hL / W, b1 = hR / W, b2 = w2 / W;
      real_type const q0 = ( a1 + b2 ) / ( a2 * a1 );
      real_type const q1 = ( a2 + a1 + b1 + b2 ) / ( a1 * b1 );
      real_type const q2 = ( a2 + b1 ) / ( b1 * b2 );
      real_type const qs = q0 + q1 + q2;

      // smoothness indicators relative to sigma^2
      real_type const s    = sigma * W;
      real_type const r0   = w0 * ( dm1 - dm2 ) / s;
      real_type const r1   = w1 * ( dp0 - dm1 ) / s;
      real_type const r2   = w2 * ( dp1 - dp0 ) / s;
      real_type const e0   = eps + r0 * r0;
      real_type const e1   = eps + r1 * r1;
      real_type const e2   = eps + r2 * r2;
      real_type const al0  = q0 / ( qs * e0 * e0 );
      real_type const al1  = q1 / ( qs * e1 * e1 );
      real_type const al2  = q2 / ( qs * e2 * e2 );
      return ( al0 * D0 + al1 * D1 + al2 * D2 ) / ( al0 + al1 + al2 );
    };

    for ( integer i = 0; i < npts; ++i )
    {
      real_type d;
      if ( i == 0 )
      {  // one-sided quadratic: delta_0 - f[0,1,2] h_0
        d = delta[0] - ( delta[1] - delta[0] ) / ( X[2] - X[0] ) * h[0];
      }
      else if ( i == npts - 1 )
      {  // one-sided quadratic: delta_{n-2} + f[n-3,n-2,n-1] h_{n-2}
        integer const k = npts - 2;
        d               = delta[k] + ( delta[k] - delta[k - 1] ) / ( X[k + 1] - X[k - 1] ) * h[k];
      }
      else if ( npts < 5 || i < 2 || i > npts - 3 ) { d = central( i ); }
      else { d = weno( i ); }

      if ( i > 0 && i < npts - 1 )
      {  // Hyman clamp between the two adjacent secants
        real_type const dmin = std::min( delta[i - 1], delta[i] );
        real_type const dmax = std::max( delta[i - 1], delta[i] );
        d                    = std::min( std::max( d, dmin ), dmax );
      }
      Yp[i] = d;
    }
  }

  void WENO5_build2( real_type const X[], real_type const Y[], real_type Ypp[], integer const npts )
  {
    SPLINE_assert( npts >= 2, "Need at least 2 points" );

    constexpr real_type eps = 1e-12;

    auto second_derivative_candidate = []( real_type x[3], real_type y[3] ) -> real_type
    {
      return 2.0 * ( y[0] / ( ( x[0] - x[1] ) * ( x[0] - x[2] ) ) + y[1] / ( ( x[1] - x[0] ) * ( x[1] - x[2] ) ) +
                     y[2] / ( ( x[2] - x[0] ) * ( x[2] - x[1] ) ) );
    };

    auto beta_func = []( real_type d, real_type dx ) -> real_type { return d * d * dx * dx; };

    auto fallback = [&]( integer i ) -> real_type
    {
      if ( npts == 2 ) return 0;  // solo due punti: seconda derivata ignota
      if ( npts == 3 )
      {
        integer im1 = std::max<integer>( 0, i - 1 );
        integer ip1 = std::min<integer>( npts - 1, i + 1 );
        return 2.0 * ( Y[im1] - 2 * Y[i] + Y[ip1] ) / ( ( X[ip1] - X[im1] ) * ( X[ip1] - X[im1] ) );
      }
      if ( npts == 4 )
      {
        integer im1 = std::max<integer>( 0, i - 1 );
        integer ip1 = std::min<integer>( npts - 1, i + 1 );
        return 2.0 * ( Y[im1] - 2 * Y[i] + Y[ip1] ) / ( ( X[ip1] - X[im1] ) * ( X[ip1] - X[im1] ) );
      }
      // bordi
      integer im1 = std::max<integer>( 0, i - 1 );
      integer ip1 = std::min<integer>( npts - 1, i + 1 );
      return 2.0 * ( Y[im1] - 2 * Y[i] + Y[ip1] ) / ( ( X[ip1] - X[im1] ) * ( X[ip1] - X[im1] ) );
    };

    // Hyman clamp per seconda derivata (concavità)
    auto hyman_clamp = [&]( integer i, real_type d ) -> real_type
    {
      integer   im1 = std::max<integer>( 0, i - 1 );
      integer   ip1 = std::min<integer>( npts - 1, i + 1 );
      real_type dL  = ( Y[i] - Y[im1] ) / ( X[i] - X[im1] );
      real_type dR  = ( Y[ip1] - Y[i] ) / ( X[ip1] - X[i] );
      // preserva concavità tra punti
      if ( dL * dR >= 0 )
      {
        real_type sign = ( dL > 0 ? 1.0 : -1.0 );
        real_type dmax = 2.0 * std::max( std::abs( dL ), std::abs( dR ) );
        return std::min( std::abs( d ), dmax ) * sign;
      }
      return d;
    };

    for ( integer i = 0; i < npts; ++i )
    {
      real_type d;
      if ( npts < 5 || i < 2 || i > npts - 3 ) { d = fallback( i ); }
      else
      {
        real_type x0[3] = { X[i - 2], X[i - 1], X[i] };
        real_type x1[3] = { X[i - 1], X[i], X[i + 1] };
        real_type x2[3] = { X[i], X[i + 1], X[i + 2] };
        real_type y0[3] = { Y[i - 2], Y[i - 1], Y[i] };
        real_type y1[3] = { Y[i - 1], Y[i], Y[i + 1] };
        real_type y2[3] = { Y[i], Y[i + 1], Y[i + 2] };

        real_type d0 = second_derivative_candidate( x0, y0 );
        real_type d1 = second_derivative_candidate( x1, y1 );
        real_type d2 = second_derivative_candidate( x2, y2 );

        real_type beta0 = beta_func( d0, X[i] - X[i - 2] );
        real_type beta1 = beta_func( d1, X[i + 1] - X[i - 1] );
        real_type beta2 = beta_func( d2, X[i + 2] - X[i] );

        constexpr real_type g0 = 0.1, g1 = 0.6, g2 = 0.3;
        real_type           a0  = g0 / ( ( eps + beta0 ) * ( eps + beta0 ) );
        real_type           a1  = g1 / ( ( eps + beta1 ) * ( eps + beta1 ) );
        real_type           a2  = g2 / ( ( eps + beta2 ) * ( eps + beta2 ) );
        real_type           sum = a0 + a1 + a2;
        a0 /= sum;
        a1 /= sum;
        a2 /= sum;

        d = a0 * d0 + a1 * d1 + a2 * d2;
      }
      Ypp[i] = hyman_clamp( i, d );
    }
  }

  void Quintic_build2(
    Spline_sub_type const q_sub_type,
    real_type const       X[],
    real_type const       Y[],
    real_type             Yp[],
    real_type             Ypp[],
    integer const         npts )
  {
    if ( npts == 1 )
    {  // isolated node between duplicate knots: derivatives never used
      Yp[0] = Ypp[0] = 0;
      return;
    }
    SPLINE_assert( npts >= 1, "Quintic_build2, npts={} must be >= 1\n", npts );

    // ========================================================================
    // PHASE 1: First derivative estimation
    // ========================================================================
    switch ( q_sub_type )
    {
      case Spline_sub_type::CUBIC:
        CubicSpline_build( X, Y, Yp, Ypp, npts, CubicSpline_BC::EXTRAPOLATE, CubicSpline_BC::EXTRAPOLATE );
        break;
      case Spline_sub_type::PCHIP: Pchip_build( X, Y, Yp, npts ); break;
      case Spline_sub_type::AKIMA:
      {
        EigenVector work( npts );
        Akima_build( X, Y, Yp, work.data(), npts );
      }
      break;
      case Spline_sub_type::VANLEER: VanLeer_build( X, Y, Yp, npts ); break;
      default: SPLINE_error( "Unknown QuinticSpline_sub_type value\n" );
    }
    // WENO5_build2( X, Y, Ypp, npts );
    WENO5_build( X, Yp, Ypp, npts );
  }


}  // namespace Splines

//
// EOF: SplineBuild.cc
//
