/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test23: regression checks                                               |
 |    - cubic spline NOT_A_KNOT (and the other end conditions)              |
 |    - 2/3 point segments, duplicate knots, isolated nodes                 |
 |    - check_cubic_spline_monotonicity / check_quintic_spline_monotonicity |
 |      against brute-force sampling of the derivative                      |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>
#include <random>
#include <vector>
using namespace Splines;

static int fails = 0;

static void check( bool ok, char const * what )
{
  std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what );
  if ( !ok ) ++fails;
}

namespace
{
  //! cubic polynomial  c0 + c1 x + c2 x^2 + c3 x^3
  struct Poly3
  {
    double c[4];
    double f( double x ) const { return c[0] + x * ( c[1] + x * ( c[2] + x * c[3] ) ); }
    double d1( double x ) const { return c[1] + x * ( 2 * c[2] + x * 3 * c[3] ); }
    double d2( double x ) const { return 2 * c[2] + 6 * c[3] * x; }
    double d3( double ) const { return 6 * c[3]; }
  };

  std::vector<double> make_X( std::mt19937 & g, int n )
  {
    std::uniform_real_distribution<double> u( 0.3, 2.0 );
    std::vector<double>                    X( n );
    X[0] = u( g ) - 1;
    for ( int i = 1; i < n; ++i ) X[i] = X[i - 1] + u( g );
    return X;
  }

  // max relative error of value, D, DD, DDD of spline `s` against polynomial P on [X0,Xn]
  double poly_error( CubicSpline const & s, Poly3 const & P, std::vector<double> const & X )
  {
    int const NP = 25;
    double    err = 0, scale = 1;
    int const n = int( X.size() );
    for ( int i = 0; i + 1 < n; ++i )
      for ( int k = 0; k <= NP; ++k )
      {
        double x = X[i] + ( X[i + 1] - X[i] ) * ( 0.01 + 0.98 * k / NP );
        scale = std::max( { scale, std::abs( P.f( x ) ), std::abs( P.d1( x ) ), std::abs( P.d2( x ) ), std::abs( P.d3( x ) ) } );
        err   = std::max( err, std::abs( s( x ) - P.f( x ) ) );
        err   = std::max( err, std::abs( s.D( x ) - P.d1( x ) ) );
        err   = std::max( err, std::abs( s.DD( x ) - P.d2( x ) ) );
        err   = std::max( err, std::abs( s.DDD( x ) - P.d3( x ) ) );
      }
    return err / scale;
  }

  std::unique_ptr<CubicSpline> build_spline( std::vector<double> const & X, std::vector<double> const & Y, CubicSpline_BC b0, CubicSpline_BC bn )
  {
    auto cs = std::make_unique<CubicSpline>();
    cs->set_initial_BC( b0 );
    cs->set_final_BC( bn );
    cs->build( X, Y );
    return cs;
  }

  // ---- reference derivatives of the Hermite interpolants (basis derivatives) ----

  // cubic: p'(x) at t in [0,1]
  double cubic_deriv( double t, double dx, double y0, double y1, double m0, double m1 )
  {
    double const h00 = 6 * t * t - 6 * t, h10 = 3 * t * t - 4 * t + 1;
    double const h01 = -h00, h11 = 3 * t * t - 2 * t;
    return ( h00 * y0 + h01 * y1 ) / dx + h10 * m0 + h11 * m1;
  }

  // quintic: p'(x) at t in [0,1], standard quintic Hermite basis (derivatives w.r.t. t)
  double quintic_deriv( double t, double dx, double y0, double y1, double m0, double m1, double c0, double c1 )
  {
    double const t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    double const H0 = -30 * t2 + 60 * t3 - 30 * t4;      // d/dt ( 1 - 10t^3 + 15t^4 - 6t^5 )
    double const H1 = -H0;                               // d/dt ( 10t^3 - 15t^4 + 6t^5 )
    double const H2 = 1 - 18 * t2 + 32 * t3 - 15 * t4;   // d/dt ( t - 6t^3 + 8t^4 - 3t^5 )
    double const H3 = -12 * t2 + 28 * t3 - 15 * t4;      // d/dt ( -4t^3 + 7t^4 - 3t^5 )
    double const H4 = t - 4.5 * t2 + 6 * t3 - 2.5 * t4;  // d/dt ( t^2/2 - 3t^3/2 + 3t^4/2 - t^5/2 )
    double const H5 = 1.5 * t2 - 4 * t3 + 2.5 * t4;      // d/dt ( t^3/2 - t^4 + t^5/2 )
    return ( H0 * y0 + H1 * y1 ) / dx + H2 * m0 + H3 * m1 + dx * ( H4 * c0 + H5 * c1 );
  }
}  // namespace

int main()
{
  std::mt19937                           gen( 20260101 );
  std::uniform_real_distribution<double> U( -1, 1 );
  char                                   msg[256];

  using BC = CubicSpline_BC;

  try
  {
    // ===================== 1. NOT_A_KNOT reproduces cubics ===================
    {
      // the cases reported as wrong: x^3 on {0,1,2,3} and {0,1,2,4}
      Poly3 const         P{ { 0, 0, 0, 1 } };
      std::vector<double> X1{ 0, 1, 2, 3 }, X2{ 0, 1, 2, 4 };
      for ( auto const * X : { &X1, &X2 } )
      {
        std::vector<double> Y;
        for ( double x : *X ) Y.push_back( P.f( x ) );
        auto cs_p = build_spline( *X, Y, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
        auto & cs = *cs_p;
        double e  = poly_error( cs, P, *X );
        std::snprintf( msg, sizeof msg, "NOT_A_KNOT x^3 on X={%g,%g,%g,%g}: rel err %.2e", ( *X )[0], ( *X )[1], ( *X )[2], ( *X )[3], e );
        check( e < 1e-10, msg );
      }
      {
        double Xa[4] = { 0, 1, 2, 4 }, Ya[4] = { 0, 1, 8, 64 }, Yp[4], Ypp[4];
        CubicSpline_build( Xa, Ya, Yp, Ypp, 4, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
        double const e = std::max( { std::abs( Ypp[0] ), std::abs( Ypp[1] - 6 ), std::abs( Ypp[2] - 12 ), std::abs( Ypp[3] - 24 ) } );
        std::snprintf( msg, sizeof msg, "CubicSpline_build NAK x^3 on {0,1,2,4}: M={%g,%g,%g,%g}", Ypp[0], Ypp[1], Ypp[2], Ypp[3] );
        check( e < 1e-12, msg );
      }
      for ( int n : { 4, 5, 10 } )
      {
        double worst = 0;
        for ( int trial = 0; trial < 20; ++trial )
        {
          auto                X = make_X( gen, n );
          Poly3               Q{ { U( gen ), U( gen ), U( gen ), U( gen ) } };
          std::vector<double> Y;
          for ( double x : X ) Y.push_back( Q.f( x ) );
          worst = std::max( worst, poly_error( *build_spline( X, Y, BC::NOT_A_KNOT, BC::NOT_A_KNOT ), Q, X ) );
        }
        std::snprintf( msg, sizeof msg, "NOT_A_KNOT reproduces random cubics (value,D,DD,DDD), n=%d, 20 trials: worst rel err %.2e", n, worst );
        check( worst < 1e-10, msg );
      }
      // one-sided not-a-knot with EXTRAPOLATE at the other end (exact for cubics from 5 points)
      {
        double worst = 0;
        for ( int trial = 0; trial < 20; ++trial )
        {
          auto                X = make_X( gen, 8 );
          Poly3               Q{ { U( gen ), U( gen ), U( gen ), U( gen ) } };
          std::vector<double> Y;
          for ( double x : X ) Y.push_back( Q.f( x ) );
          worst = std::max( worst, poly_error( *build_spline( X, Y, BC::NOT_A_KNOT, BC::EXTRAPOLATE ), Q, X ) );
          worst = std::max( worst, poly_error( *build_spline( X, Y, BC::EXTRAPOLATE, BC::NOT_A_KNOT ), Q, X ) );
          worst = std::max( worst, poly_error( *build_spline( X, Y, BC::EXTRAPOLATE, BC::EXTRAPOLATE ), Q, X ) );
        }
        std::snprintf( msg, sizeof msg, "NAK/EXTRAPOLATE mixed ends reproduce cubics, n=8: worst rel err %.2e", worst );
        check( worst < 1e-10, msg );
      }
      // random data: 3rd derivative continuity at X[1] / X[n-1], interpolation, C2 at nodes
      struct Combo
      {
        BC          b0, bn;
        char const *lab;
      };
      Combo const combos[] = {
        { BC::NOT_A_KNOT, BC::NOT_A_KNOT, "NAK,NAK" },
        { BC::NATURAL, BC::NOT_A_KNOT, "NATURAL,NAK" },
        { BC::NOT_A_KNOT, BC::PARABOLIC_RUNOUT, "NAK,PARABOLIC_RUNOUT" } };
      for ( auto const & cb : combos )
      {
        double worst = 0;
        for ( int trial = 0; trial < 20; ++trial )
        {
          int  n = 4 + trial % 7;
          auto X = make_X( gen, n );
          std::vector<double> Y( n );
          for ( auto & y : Y ) y = U( gen );
          auto cs_p = build_spline( X, Y, cb.b0, cb.bn );
          auto & cs = *cs_p;
          auto   mid = [&]( int i ) { return 0.5 * ( X[i] + X[i + 1] ); };
          double sc  = 1;
          for ( int i = 0; i + 1 < n; ++i ) sc = std::max( sc, std::abs( cs.DDD( mid( i ) ) ) );
          if ( cb.b0 == BC::NOT_A_KNOT ) worst = std::max( worst, std::abs( cs.DDD( mid( 0 ) ) - cs.DDD( mid( 1 ) ) ) / sc );
          if ( cb.bn == BC::NOT_A_KNOT ) worst = std::max( worst, std::abs( cs.DDD( mid( n - 2 ) ) - cs.DDD( mid( n - 3 ) ) ) / sc );
          for ( int i = 0; i < n; ++i ) worst = std::max( worst, std::abs( cs( X[i] ) - Y[i] ) );
          for ( int i = 1; i + 1 < n; ++i )
          {
            double d = 1e-9;
            worst    = std::max( worst, std::abs( cs.DD( X[i] - d ) - cs.DD( X[i] + d ) ) / sc );
          }
        }
        std::snprintf( msg, sizeof msg, "random data, BC=%s: DDD continuity at NAK end, interpolation, C2 nodes: worst %.2e", cb.lab, worst );
        check( worst < 1e-6, msg );
      }
    }

    // ===================== 2. other end conditions ===========================
    {
      double worst_nat = 0, worst_par = 0, worst_ext = 0;
      for ( int trial = 0; trial < 20; ++trial )
      {
        int  n = 3 + trial % 8;
        auto X = make_X( gen, n );
        std::vector<double> Y( n );
        for ( auto & y : Y ) y = U( gen );
        auto nat_p = build_spline( X, Y, BC::NATURAL, BC::NATURAL );
        auto & nat = *nat_p;
        worst_nat = std::max( worst_nat, std::max( std::abs( nat.DD( X[0] ) ), std::abs( nat.DD( X[n - 1] ) ) ) );
        auto par_p = build_spline( X, Y, BC::PARABOLIC_RUNOUT, BC::PARABOLIC_RUNOUT );
        auto & par = *par_p;
        double sc  = 1;
        for ( int i = 0; i + 1 < n; ++i ) sc = std::max( sc, std::abs( par.DDD( 0.5 * ( X[i] + X[i + 1] ) ) ) );
        worst_par = std::max( worst_par, std::abs( par.DDD( 0.5 * ( X[0] + X[1] ) ) ) / sc );
        worst_par = std::max( worst_par, std::abs( par.DDD( 0.5 * ( X[n - 2] + X[n - 1] ) ) ) / sc );
      }
      std::snprintf( msg, sizeof msg, "NATURAL: |DD| at both ends, worst %.2e", worst_nat );
      check( worst_nat < 1e-12, msg );
      std::snprintf( msg, sizeof msg, "PARABOLIC_RUNOUT: DDD of end intervals vanishes, worst %.2e", worst_par );
      check( worst_par < 1e-10, msg );
      // EXTRAPOLATE: exact for quadratics from 3 points, for cubics from 5 points
      for ( int n = 3; n <= 9; ++n )
      {
        auto                X = make_X( gen, n );
        Poly3               Q{ { U( gen ), U( gen ), U( gen ), n >= 5 ? U( gen ) : 0.0 } };
        std::vector<double> Y;
        for ( double x : X ) Y.push_back( Q.f( x ) );
        worst_ext = std::max( worst_ext, poly_error( *build_spline( X, Y, BC::EXTRAPOLATE, BC::EXTRAPOLATE ), Q, X ) );
      }
      std::snprintf( msg, sizeof msg, "EXTRAPOLATE reproduces quadratics (n=3,4) and cubics (n>=5): worst %.2e", worst_ext );
      check( worst_ext < 1e-10, msg );
    }

    // ===================== 3. short segments ==================================
    {
      // 3 points, NOT_A_KNOT both ends: the interpolating parabola
      double worst = 0;
      for ( int trial = 0; trial < 20; ++trial )
      {
        auto                X = make_X( gen, 3 );
        Poly3               Q{ { U( gen ), U( gen ), U( gen ), 0.0 } };
        std::vector<double> Y;
        for ( double x : X ) Y.push_back( Q.f( x ) );
        worst = std::max( worst, poly_error( *build_spline( X, Y, BC::NOT_A_KNOT, BC::NOT_A_KNOT ), Q, X ) );
      }
      std::snprintf( msg, sizeof msg, "3 points NOT_A_KNOT = interpolating parabola: worst rel err %.2e", worst );
      check( worst < 1e-12, msg );

      // 3 points, NAK at one end only: single cubic, interpolating, finite
      bool ok = true;
      for ( auto other : { BC::NATURAL, BC::PARABOLIC_RUNOUT, BC::EXTRAPOLATE } )
      {
        std::vector<double> X{ 0, 1, 3 }, Y{ 1, -1, 2 };
        for ( int side = 0; side < 2; ++side )
        {
          auto cs_p = side ? build_spline( X, Y, other, BC::NOT_A_KNOT ) : build_spline( X, Y, BC::NOT_A_KNOT, other );
          auto & cs = *cs_p;
          for ( int i = 0; i < 3; ++i ) ok = ok && std::abs( cs( X[i] ) - Y[i] ) < 1e-12 && std::isfinite( cs.D( X[i] ) );
          ok = ok && std::abs( cs.DDD( 0.5 ) - cs.DDD( 2 ) ) < 1e-10;
        }
      }
      check( ok, "3 points, NOT_A_KNOT at one end + NATURAL/PARABOLIC/EXTRAPOLATE at the other: single cubic, interpolating" );

      // 2 points: the line, for every end condition
      ok = true;
      for ( auto b0 : { BC::NOT_A_KNOT, BC::NATURAL, BC::PARABOLIC_RUNOUT, BC::EXTRAPOLATE } )
        for ( auto bn : { BC::NOT_A_KNOT, BC::NATURAL, BC::PARABOLIC_RUNOUT, BC::EXTRAPOLATE } )
        {
          std::vector<double> X{ 1, 3 }, Y{ 2, 8 };
          auto cs_p = build_spline( X, Y, b0, bn );
          auto & cs = *cs_p;
          for ( double x : { 1.0, 1.5, 2.0, 2.9, 3.0 } )
            ok = ok && std::abs( cs( x ) - ( 2 + 3 * ( x - 1 ) ) ) < 1e-13 && std::abs( cs.D( x ) - 3 ) < 1e-13 && std::abs( cs.DD( x ) ) < 1e-13;
        }
      check( ok, "2 points: the line for all 16 end-condition pairs" );

      // free function, 2 and 3 points, second derivative output
      double X2[2] = { 0, 2 }, Y2[2] = { 1, 5 }, Yp2[2] = { -9, -9 }, Ypp2[2] = { 9, 9 };
      CubicSpline_build( X2, Y2, Yp2, Ypp2, 2, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
      check( Yp2[0] == 2 && Yp2[1] == 2 && Ypp2[0] == 0 && Ypp2[1] == 0, "CubicSpline_build, 2 points NOT_A_KNOT: slope 2, Ypp = 0" );
      double X3[3] = { 0, 1, 3 }, Y3[3] = { 0, 1, 9 }, Yp3[3], Ypp3[3];  // y = x^2
      CubicSpline_build( X3, Y3, Yp3, Ypp3, 3, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
      check(
        std::abs( Ypp3[0] - 2 ) + std::abs( Ypp3[1] - 2 ) + std::abs( Ypp3[2] - 2 ) + std::abs( Yp3[0] ) + std::abs( Yp3[1] - 2 ) + std::abs( Yp3[2] - 6 ) < 1e-13,
        "CubicSpline_build, 3 points NOT_A_KNOT on x^2: Ypp = 2, Yp = 2x" );
    }

    // ===================== 4. duplicate knots =================================
    {
      // X = {0,1,2,3,3,4,5,6}: two 4-point segments, each a NAK cubic
      Poly3 const         PA{ { 1, -2, 0.5, 0.25 } }, PB{ { -3, 1, 0.3, -0.1 } };
      std::vector<double> X{ 0, 1, 2, 3, 3, 4, 5, 6 }, Y;
      for ( int i = 0; i < 8; ++i ) Y.push_back( i < 4 ? PA.f( X[i] ) : PB.f( X[i] ) );
      auto cs_p = build_spline( X, Y, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
      auto & cs = *cs_p;
      double e  = 0;
      for ( double x : { 0.2, 0.9, 1.5, 2.7, 2.99 } ) e = std::max( { e, std::abs( cs( x ) - PA.f( x ) ), std::abs( cs.D( x ) - PA.d1( x ) ), std::abs( cs.DDD( x ) - PA.d3( x ) ) } );
      for ( double x : { 3.01, 3.5, 4.5, 5.9 } ) e = std::max( { e, std::abs( cs( x ) - PB.f( x ) ), std::abs( cs.D( x ) - PB.d1( x ) ), std::abs( cs.DDD( x ) - PB.d3( x ) ) } );
      std::snprintf( msg, sizeof msg, "duplicate knot X={0,1,2,3,3,4,5,6}: each side reproduces its cubic, err %.2e", e );
      check( e < 1e-10, msg );

      // short segments next to duplicate knots: 2 points (line), 3 points (parabola), 2 points (line)
      std::vector<double> X2{ 0, 1, 1, 2, 3, 3, 4 }, Y2{ 0, 2, 5, 5.25, 6, 0, 1 };
      auto c2_p = build_spline( X2, Y2, BC::NOT_A_KNOT, BC::NOT_A_KNOT );
      auto & c2 = *c2_p;
      double              e2 = std::abs( c2( 0.5 ) - 1 ) + std::abs( c2.D( 0.5 ) - 2 );
      auto                par = [&]( double x ) { return 5 + 0.25 * ( x - 1 ) + 0.25 * ( x - 1 ) * ( x - 2 ); };
      for ( double x : { 1.2, 1.7, 2.5, 2.9 } ) e2 += std::abs( c2( x ) - par( x ) ) + std::abs( c2.DDD( x ) );
      e2 += std::abs( c2( 3.5 ) - 0.5 ) + std::abs( c2.D( 3.5 ) - 1 );
      std::snprintf( msg, sizeof msg, "duplicate knots with 2-point/3-point segments: line/parabola/line, err %.2e", e2 );
      check( e2 < 1e-10, msg );

      // isolated node between two duplicate knots (1-point segment): no throw, finite values
      bool ok = true;
      try
      {
        std::vector<double> X3{ 0, 1, 2, 2, 2, 3, 4, 5 }, Y3{ 0, 1, 2, 7, 3, 4, 5, 7 };
        auto c3_p = build_spline( X3, Y3, BC::NOT_A_KNOT, BC::EXTRAPOLATE );
        auto & c3 = *c3_p;
        ok                     = std::isfinite( c3( 0.5 ) ) && std::isfinite( c3( 3.5 ) ) && std::isfinite( c3.D( 3.5 ) );
      }
      catch ( std::exception const & ex )
      {
        std::printf( "   exception: %s\n", ex.what() );
        ok = false;
      }
      check( ok, "isolated node between duplicate knots builds (finite values)" );
    }

    // ===================== 5. monotonicity checkers ===========================
    {
      auto cub = []( double y0, double y1, double m0, double m1, double dx = 1 )
      {
        double X[2] = { 0, dx }, Y[2] = { y0, y1 }, Yp[2] = { m0, m1 };
        return int( check_cubic_spline_monotonicity( X, Y, Yp, 2 ) );
      };
      auto qui = []( double y0, double y1, double m0, double m1, double c0, double c1, double dx = 1 )
      {
        double X[2] = { 0, dx }, Y[2] = { y0, y1 }, Yp[2] = { m0, m1 }, Ypp[2] = { c0, c1 };
        return int( check_quintic_spline_monotonicity( X, Y, Yp, Ypp, 2 ) );
      };

      // counterexamples
      check( cub( 0, 1, 3.5, 1 ) == 1, "cubic: (alpha,beta)=(3.5,1) strictly monotone (p' = 3.5-10t+7.5t^2 > 0)" );
      check( cub( 0, 1, 3.1, 3.1 ) == -1, "cubic: (3.1,3.1) not monotone (p'(1/2) = -0.05)" );
      check( cub( 0, 1, 3, 3 ) == 0, "cubic: (3,3) monotone, p'(1/2) = 0 -> class 0" );
      check( cub( 0, 1, 1, 1 ) == 1, "cubic: (1,1) strictly monotone" );
      check( cub( 0, 1, -0.1, 1 ) == -1, "cubic: negative end slope -> -1" );
      check( cub( 0, 0, 1, 1 ) == -1, "cubic: flat interval with nonzero slopes -> -1 (no NaN pass)" );
      check( cub( 0, 0, 0, 1 ) == -1, "cubic: flat interval with one nonzero slope -> -1" );
      check( cub( 0, 0, 0, 0 ) == 0, "cubic: flat interval with zero slopes -> 0 (monotone, not strict)" );
      check( cub( 1, 0, 1, 1 ) == -2, "cubic: decreasing data -> -2" );
      check( cub( 0, 1, std::nan( "" ), 1 ) == -1, "cubic: NaN slope is not accepted as monotone" );
      check( cub( 0, 1, 3, 0 ) >= 0 && cub( 0, 1, 0, 3 ) >= 0, "cubic: box corners (3,0),(0,3) monotone" );
      check( qui( 0, 1, 3, 3, 0, 0 ) == -1, "quintic: Yp={3,3}, Ypp={0,0}, Y 0->1 is NOT monotone (p'(1/2) < 0)" );
      check( qui( 0, 1, 1, 1, 0, 0 ) == 1, "quintic: line (Yp=1, Ypp=0) strictly monotone" );
      // p'(t) = 5(t-1/2)^4 - 1/32 (all coefficients exact in binary): q' = 20(t-1/2)^3 has a
      // triple root exactly at the split point t = 1/2, where p'(1/2) = -1/32 < 0
      check( qui( 0, 1.0 / 32, 9.0 / 32, 9.0 / 32, -2.5, 2.5 ) == -1,
             "quintic: p' = 5(t-1/2)^4-1/32 (critical point on a triple root of p'') is NOT monotone" );
      check( qui( 0, 0, 0, 0, 0, 0 ) == 0, "quintic: flat interval all zero -> 0" );
      check( qui( 0, 0, 0, 0, 1, 0 ) == -1, "quintic: flat interval with Ypp != 0 -> -1" );
      check( qui( 1, 0, 1, 1, 0, 0 ) == -2, "quintic: decreasing data -> -2" );
      check( qui( 0, 1, 0, 0, 0, 0 ) >= 0, "quintic: smoothstep (Yp=0,Ypp=0) is monotone" );

      // multi-interval cases
      {
        double X[3] = { 0, 1, 2 }, Y[3] = { 0, 1, 2 }, Yp[3] = { 1, 0, 1 };
        check( check_cubic_spline_monotonicity( X, Y, Yp, 3 ) == 0, "cubic 3 pts: zero slope at an interior node of a straight line is monotone (3,0 box corner), not strict -> 0" );
        double Yp2[3] = { 1, 1, 1 };
        check( check_cubic_spline_monotonicity( X, Y, Yp2, 3 ) == 1, "cubic 3 pts: straight line strictly monotone" );
        double Y3[3] = { 0, 0, 1 }, Yp3[3] = { 0, 0, 1 };
        check( check_cubic_spline_monotonicity( X, Y3, Yp3, 3 ) == -1 || check_cubic_spline_monotonicity( X, Y3, Yp3, 3 ) == 0, "cubic 3 pts with a flat first interval is never strict" );
      }

      // brute force against dense sampling of the derivative
      std::mt19937                           g( 424242 );
      std::uniform_real_distribution<double> u01( 0, 1 );
      int const                              NS = 10000;
      {
        int cnt[3] = { 0, 0, 0 }, bad = 0;
        for ( int trial = 0; trial < 20000; ++trial )
        {
          double dx = 0.1 + 3 * u01( g ), dd = 0.1 + 3 * u01( g );
          double al = -1 + 7 * u01( g ), be = -1 + 7 * u01( g );
          if ( trial % 4 == 0 ) al = 3 * u01( g ), be = 3 * u01( g );  // inside the box
          if ( trial % 4 == 1 ) al = 3 + 3 * u01( g ), be = 0.5 * u01( g );
          double m0 = al * dd, m1 = be * dd, y1 = dd * dx;
          double mn = 1e300;
          for ( int k = 0; k <= NS; ++k ) mn = std::min( mn, cubic_deriv( double( k ) / NS, dx, 0, y1, m0, m1 ) );
          double sc = std::max( { std::abs( m0 ), std::abs( m1 ), dd } );
          int    r  = cub( 0, y1, m0, m1, dx );
          if ( mn < -1e-4 * sc )
          {
            ++cnt[0];
            if ( r != -1 ) ++bad;
          }
          else if ( mn > 1e-4 * sc )
          {
            ++cnt[2];
            if ( r != 1 ) ++bad;
          }
          else
            ++cnt[1];
        }
        std::snprintf( msg, sizeof msg, "cubic vs brute force (20000 samples; %d violating, %d monotone, %d ambiguous skipped): %d mismatches", cnt[0], cnt[2], cnt[1], bad );
        check( bad == 0 && cnt[0] > 500 && cnt[2] > 500, msg );
      }
      {
        int cnt[3] = { 0, 0, 0 }, bad = 0;
        for ( int trial = 0; trial < 20000; ++trial )
        {
          double dx = 0.1 + 3 * u01( g ), dd = 0.1 + 3 * u01( g );
          double al = 6 * u01( g ), be = 6 * u01( g );
          double ga = -12 * u01( g ) + 4, de = -12 * u01( g ) + 4;  // normalized Ypp*dx/dd
          if ( trial % 3 == 0 ) al = 3 * u01( g ), be = 3 * u01( g ), ga = 4 * U( g ), de = 4 * U( g );
          if ( trial % 3 == 1 ) al = 1 + u01( g ), be = 1 + u01( g ), ga = 2 * U( g ), de = 2 * U( g );
          double m0 = al * dd, m1 = be * dd, c0 = ga * dd / dx, c1 = de * dd / dx, y1 = dd * dx;
          double mn = 1e300;
          for ( int k = 0; k <= NS; ++k ) mn = std::min( mn, quintic_deriv( double( k ) / NS, dx, 0, y1, m0, m1, c0, c1 ) );
          double sc = std::max( { std::abs( m0 ), std::abs( m1 ), dd, std::abs( c0 * dx ), std::abs( c1 * dx ) } );
          int    r  = qui( 0, y1, m0, m1, c0, c1, dx );
          if ( mn < -1e-4 * sc )
          {
            ++cnt[0];
            if ( r != -1 ) ++bad;
          }
          else if ( mn > 1e-4 * sc )
          {
            ++cnt[2];
            if ( r != 1 ) ++bad;
          }
          else
            ++cnt[1];
        }
        std::snprintf( msg, sizeof msg, "quintic vs brute force (20000 samples; %d violating, %d monotone, %d ambiguous skipped): %d mismatches", cnt[0], cnt[2], cnt[1], bad );
        check( bad == 0 && cnt[0] > 500 && cnt[2] > 500, msg );
      }
      // sanity of the test oracle: the quintic basis derivative has the right end values and integral
      {
        double dx = 1.7, y0 = 0.3, y1 = 2.1, m0 = 0.4, m1 = 1.3, c0 = 0.9, c1 = -0.7;
        double e  = std::abs( quintic_deriv( 0, dx, y0, y1, m0, m1, c0, c1 ) - m0 ) + std::abs( quintic_deriv( 1, dx, y0, y1, m0, m1, c0, c1 ) - m1 );
        double h  = 1e-6;
        double d0 = ( quintic_deriv( h, dx, y0, y1, m0, m1, c0, c1 ) - m0 ) / h / dx;
        double d1 = ( m1 - quintic_deriv( 1 - h, dx, y0, y1, m0, m1, c0, c1 ) ) / h / dx;
        double I  = 0;
        for ( int k = 0; k < 20000; ++k ) I += quintic_deriv( ( k + 0.5 ) / 20000, dx, y0, y1, m0, m1, c0, c1 ) / 20000 * dx;
        check(
          e < 1e-14 && std::abs( d0 - c0 ) < 1e-4 && std::abs( d1 - c1 ) < 1e-4 && std::abs( I - ( y1 - y0 ) ) < 1e-7,
          "test oracle: quintic Hermite basis derivative matches p'(0), p'(1), p''(0), p''(1), int p'" );
      }
    }
  }
  catch ( std::exception const & ex )
  {
    std::printf( "FAIL uncaught exception: %s\n", ex.what() );
    return 2;
  }

  std::printf( "%s (%d failures)\n", fails ? "test23 FAILED" : "test23 passed", fails );
  return fails ? 1 : 0;
}
