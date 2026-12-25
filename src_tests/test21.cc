/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test21: regression checks                                               |
 |    - SplineSurf build from transposed z data (C/Fortran, nx != ny)       |
 |    - CubicSplineBase/QuinticSplineBase monotonicity() and is_monotone()  |
 |    - SplineSet monotonicity classification                               |
 |    - SplineVec chord-length / centripetal knots (repeated calls)         |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include <cmath>
#include <cstdio>
#include <vector>
#include <utility>
using namespace Splines;
static int fails = 0;
static void check( bool ok, char const * what ) { std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what ); if ( !ok ) ++fails; }
static bool near( double a, double b ) { return std::abs( a - b ) < 1e-12; }

int main()
{
  // 1. SplineSurf: transposed data, all four storages, nx != ny both ways.
  for ( int shape = 0; shape < 2; ++shape )
  {
    integer nx = shape ? 4 : 3, ny = shape ? 3 : 4;
    std::vector<real_type> x( nx ), y( ny );
    for ( integer i = 0; i < nx; ++i ) x[i] = i;
    for ( integer j = 0; j < ny; ++j ) y[j] = 10 * j;
    auto Zf = [&]( integer i, integer j ) { return real_type( 100 * i + j * j + 1 ); };
    for ( int fs = 0; fs < 2; ++fs )
      for ( int tr = 0; tr < 2; ++tr )
      {
        // stored map: rows = tr ? ny : nx, cols = tr ? nx : ny
        integer nr = tr ? ny : nx, nc = tr ? nx : ny;
        std::vector<real_type> z( nx * ny );
        for ( integer i = 0; i < nx; ++i )
          for ( integer j = 0; j < ny; ++j )
          {
            integer r = tr ? j : i, c = tr ? i : j;
            z[fs ? r + c * nr : r * nc + c] = Zf( i, j );
          }
        BiCubicSpline bc;
        bc.build( std::as_const( x ), std::as_const( y ), std::as_const( z ), fs != 0, tr != 0 );
        bool ok = true;
        for ( integer i = 0; i < nx; ++i )
          for ( integer j = 0; j < ny; ++j ) ok = ok && near( bc( x[i], y[j] ), Zf( i, j ) );
        char msg[128];
        std::snprintf( msg, sizeof msg, "SplineSurf nodes nx=%d ny=%d fortran=%d transposed=%d", int( nx ), int( ny ), fs, tr );
        check( ok, msg );
      }
  }

  // 2. Monotonicity: non-monotone data must not count as monotone.
  {
    CubicSpline cs;
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 2, 1 };
    cs.build( X, Y );
    check( cs.monotonicity() < 0, "CubicSpline monotonicity() < 0 on {0,2,1}" );
    check( !cs.is_monotone(), "CubicSpline is_monotone() false on {0,2,1}" );
    QuinticSpline qs;
    qs.build( X, Y );
    check( !qs.is_monotone(), "QuinticSpline is_monotone() false on {0,2,1}" );
    CubicSpline cm;
    std::vector<real_type> Ym{ 0, 1, 3 };
    cm.build( X, Ym );
    check( cm.is_monotone() == ( cm.monotonicity() > 0 ), "is_monotone() == (monotonicity() > 0)" );

    char const * const      headers[] = { "s", "y" };
    SplineType1D const      types[]   = { SplineType1D::CUBIC, SplineType1D::CUBIC };
    real_type const         xs[]      = { 0, 1, 2 };
    real_type const         y0[]      = { 0, 2, 1 };
    real_type const         y1[]      = { 5, 6, 7 };
    real_type const * const yp[]      = { y0, y1 };
    SplineSet ss;
    ss.build( 2, 3, headers, types, xs, yp );
    check( ss.is_monotone( 0 ) < 0, "SplineSet stores negative class for non-monotone cubic" );
  }

  // 3. SplineVec knots: collinear equispaced points, called twice.
  {
    real_type const px[] = { 0, 1, 2 }, py[] = { 0, 0, 0 };
    real_type const * const P[] = { px, py };
    SplineVec sv;
    sv.setup( 2, 3, P );
    sv.set_knots_chord_length();
    sv.set_knots_chord_length();
    check( near( sv.x_node( 0 ), 0 ) && near( sv.x_node( 1 ), 0.5 ) && near( sv.x_node( 2 ), 1 ), "chord length knots {0,1/2,1} (2nd call)" );
    sv.set_knots_centripetal();
    sv.set_knots_centripetal();
    check( near( sv.x_node( 1 ), 0.5 ) && near( sv.x_node( 2 ), 1 ), "centripetal knots {0,1/2,1} (2nd call)" );
    real_type const qx[] = { 0, 1, 5 };
    real_type const * const Q[] = { qx, py };
    sv.setup( 2, 3, Q );
    sv.set_knots_chord_length();
    check( near( sv.x_node( 1 ), 0.2 ), "chord length knots on uneven chords (1/5)" );
    sv.set_knots_centripetal();
    check( near( sv.x_node( 1 ), 1.0 / 3.0 ), "centripetal knots on uneven chords (1/3)" );
  }
  std::printf( "%d failure(s)\n", fails );
  return fails ? 1 : 0;
}
