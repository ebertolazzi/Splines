/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test25: regression checks for SplineSet / SplineVec / Spline2D /        |
 |          SplineSurf / C interface                                        |
 |    - SplineSet::eval2 value, D, DD, DDD against analytic formulas        |
 |    - eval2 with dual1st / dual2nd (mixed seeds) against eval2_D/DD       |
 |    - GenericContainer eval2_D/DD/DDD equal to the array overloads        |
 |    - dual2nd eval of SplineSet / SplineVec against finite differences    |
 |    - SplineVec Foley-Nielson knots, 2 points Catmull-Rom                 |
 |    - SplineSet exception safety, name lookup, duplicated headers         |
 |    - SPLINE_new with invalid type, unbuilt Spline2D, flags on rebuild    |
 |    - SplineSurf: vector build overload, load_Z block, nested zdata       |
 |                                                                          |
 |  Every check prints one line; the exit status is non-zero on failure.    |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include "Splines/SplinesCinterface.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <string_view>
#include <vector>
using namespace Splines;

static int fails = 0;

static void check( bool ok, char const * what )
{
  std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what );
  if ( !ok ) ++fails;
}

// GC and array overloads follow different code paths; compilers may contract
// a*b+c into FMA differently in each (e.g. GCC on arm64), so compare to a few
// ulp of the data scale instead of bit for bit.
static bool same_value( double a, double b )
{
  return std::abs( a - b ) <= 1e-14 * std::max( 1.0, std::max( std::abs( a ), std::abs( b ) ) );
}

static void check_near( double got, double expected, double tol, char const * what )
{
  double const err = std::abs( got - expected ) / std::max( 1.0, std::abs( expected ) );
  bool const   ok  = err <= tol;  // false for NaN
  std::printf( "%s %s (got %.15g expected %.15g relerr %.2e)\n", ok ? "ok  " : "FAIL", what, got, expected, err );
  if ( !ok ) ++fails;
}

template <typename F> static bool throws( F && f )
{
  try
  {
    f();
  }
  catch ( std::exception const & )
  {
    return true;
  }
  return false;
}

template <typename F> static std::string what_of( F && f )
{
  try
  {
    f();
  }
  catch ( std::exception const & e )
  {
    return e.what();
  }
  return {};
}

// ---------------------------------------------------------------------------
// fixture: S(x) = 2x + x^3 (strictly increasing), y(x) = x^2, w(x) = sin(x) (cubic)
// ---------------------------------------------------------------------------
namespace
{
  constexpr int NPTS = 5;

  struct Data
  {
    double X[NPTS], S[NPTS], Sp[NPTS], Y[NPTS], Yp[NPTS], W[NPTS];
    Data()
    {
      for ( int i = 0; i < NPTS; ++i )
      {
        double const x = 0.5 * i;
        X[i]           = x;
        S[i]           = 2 * x + x * x * x;
        Sp[i]          = 2 + 3 * x * x;
        Y[i]           = x * x;
        Yp[i]          = 2 * x;
        W[i]           = std::sin( x );
      }
    }
  };

  void build_set( SplineSet & ss, Data const & d )
  {
    char const *       headers[] = { "S", "y", "w" };
    SplineType1D const stype[]   = { SplineType1D::HERMITE, SplineType1D::HERMITE, SplineType1D::CUBIC };
    real_type const *  Y[]       = { d.S, d.Y, d.W };
    real_type const *  Yp[]      = { d.Sp, d.Yp, nullptr };
    ss.build( 3, NPTS, headers, stype, d.X, Y, Yp );
  }

  // analytic dy/dzeta etc. for S = 2x+x^3, y = x^2, at x
  double an_D( double x ) { return 2 * x / ( 2 + 3 * x * x ); }
  double an_DD( double x ) { return ( 4 - 6 * x * x ) / std::pow( 2 + 3 * x * x, 3 ); }
  double an_DDD( double x ) { return ( 72 * x * x * x - 96 * x ) / std::pow( 2 + 3 * x * x, 5 ); }

  double a_zeta( double x ) { return 2 * x + x * x * x; }

  void test_eval2_real()
  {
    std::puts( "-- SplineSet::eval2 (real)" );
    Data      d;
    SplineSet ss( "set" );
    build_set( ss, d );
    double const x0 = 0.7, zeta = a_zeta( x0 );
    double       x;
    check_near( ss.eval2( zeta, integer( 0 ), x, integer( 1 ) ), x0 * x0, 1e-12, "eval2 value" );
    check_near( x, x0, 1e-12, "eval2 returned x" );
    check_near( ss.eval2_D( zeta, integer( 0 ), x, integer( 1 ) ), an_D( x0 ), 1e-10, "eval2_D index" );
    check_near( ss.eval2_DD( zeta, integer( 0 ), x, integer( 1 ) ), an_DD( x0 ), 1e-10, "eval2_DD index" );
    check_near( ss.eval2_DDD( zeta, integer( 0 ), x, integer( 1 ) ), an_DDD( x0 ), 1e-9, "eval2_DDD index" );
    check_near( ss.eval2_D( zeta, "S", x, "y" ), an_D( x0 ), 1e-10, "eval2_D names" );
    check_near( ss.eval2_DD( zeta, "S", x, "y" ), an_DD( x0 ), 1e-10, "eval2_DD names" );

    // zeta exactly on every node of the independent spline
    bool ok = true;
    for ( int i = 0; i < NPTS; ++i )
    {
      double xx = -1;
      try
      {
        ss.eval2( d.S[i], integer( 0 ), xx, integer( 1 ) );
      }
      catch ( std::exception const & )
      {
        ok = false;
      }
      ok = ok && std::abs( xx - d.X[i] ) < 1e-9;
    }
    check( ok, "eval2 with zeta on every node of the independent spline" );

    // array overloads
    double vals[3];
    ss.eval2_D( integer( 0 ), zeta, x, vals, 1 );
    check_near( vals[1], an_D( x0 ), 1e-10, "eval2_D array" );
    ss.eval2_DD( integer( 0 ), zeta, x, vals, 1 );
    check_near( vals[1], an_DD( x0 ), 1e-10, "eval2_DD array" );
    ss.eval2_DDD( integer( 0 ), zeta, x, vals, 1 );
    check_near( vals[1], an_DDD( x0 ), 1e-9, "eval2_DDD array" );
  }

#ifdef AUTODIFF_SUPPORT
  void test_eval2_dual()
  {
    std::puts( "-- SplineSet::eval2 (autodiff)" );
    Data      d;
    SplineSet ss( "set" );
    build_set( ss, d );
    double const x0 = 0.7, zeta = a_zeta( x0 );
    double       x;
    double const D  = ss.eval2_D( zeta, integer( 0 ), x, integer( 1 ) );
    double const DD = ss.eval2_DD( zeta, integer( 0 ), x, integer( 1 ) );

    autodiff::dual1st z1;
    z1.val  = zeta;
    z1.grad = 1.7;
    autodiff::dual1st r1 = ss.eval2( z1, integer( 0 ), integer( 1 ) );
    check_near( r1.val, x0 * x0, 1e-12, "dual1st eval2 value (index)" );
    check_near( r1.grad, D * 1.7, 1e-13, "dual1st eval2 grad = D * seed (index)" );
    autodiff::dual1st r1s = ss.eval2( z1, std::string_view( "S" ), std::string_view( "y" ) );
    check_near( r1s.grad, D * 1.7, 1e-13, "dual1st eval2 grad = D * seed (names)" );
    check_near( r1s.grad, an_D( x0 ) * 1.7, 1e-10, "dual1st eval2 grad analytic" );

    double const b = 0.7, c = -1.3, dd = 0.4;
    autodiff::dual2nd z2;
    z2.val.val   = zeta;
    z2.val.grad  = b;
    z2.grad.val  = c;
    z2.grad.grad = dd;
    autodiff::dual2nd r2 = ss.eval2( z2, integer( 0 ), integer( 1 ) );
    check_near( r2.val.val, x0 * x0, 1e-12, "dual2nd eval2 value (index)" );
    check_near( r2.val.grad, D * b, 1e-13, "dual2nd eval2 val.grad = D b" );
    check_near( r2.grad.val, D * c, 1e-13, "dual2nd eval2 grad.val = D c" );
    check_near( r2.grad.grad, DD * b * c + D * dd, 1e-12, "dual2nd eval2 grad.grad = DD b c + D d" );
    check_near( r2.grad.grad, an_DD( x0 ) * b * c + an_D( x0 ) * dd, 1e-9, "dual2nd eval2 grad.grad analytic" );
    autodiff::dual2nd r2s = ss.eval2( z2, std::string_view( "S" ), std::string_view( "y" ) );
    check_near( r2s.grad.grad, DD * b * c + D * dd, 1e-12, "dual2nd eval2 grad.grad (names)" );
    check_near( r2s.val.grad, D * b, 1e-13, "dual2nd eval2 val.grad (names)" );

    // unit seed: d2y/dzeta2 must equal eval2_DD
    autodiff::dual2nd u2;
    u2.val.val   = zeta;
    u2.val.grad  = 1;
    u2.grad.val  = 1;
    u2.grad.grad = 0;
    autodiff::dual2nd ru = ss.eval2( u2, integer( 0 ), integer( 1 ) );
    check_near( ru.grad.grad, DD, 1e-13, "dual2nd eval2 unit seed == eval2_DD" );
  }

  // F(x(s,t)) with x = a + b s + c t + d s t: mixed central difference for the (s,t) cross derivative
  template <typename F> double fd_cross( F && f, double a, double b, double c, double d, double h )
  {
    auto g = [&]( double s, double t ) { return f( a + b * s + c * t + d * s * t ); };
    return ( g( h, h ) - g( h, -h ) - g( -h, h ) + g( -h, -h ) ) / ( 4 * h * h );
  }

  void test_dual2nd_eval()
  {
    std::puts( "-- dual2nd eval with mixed seeds vs finite differences" );
    double const a = 0.83, b = 0.7, c = -1.3, dd = 0.4, h = 1e-3;
    autodiff::dual2nd x;
    x.val.val   = a;
    x.val.grad  = b;
    x.grad.val  = c;
    x.grad.grad = dd;

    {
      Data      d;
      SplineSet ss( "set" );
      build_set( ss, d );
      autodiff::dual2nd r = ss.eval( x, std::string_view( "w" ) );
      auto const        F = [&]( double t ) { return ss.eval( t, "w" ); };
      check_near( r.val.val, F( a ), 1e-14, "SplineSet dual2nd value" );
      check_near( r.val.grad, ss.eval_D( a, "w" ) * b, 1e-13, "SplineSet dual2nd val.grad = f' b" );
      check_near( r.grad.val, ss.eval_D( a, "w" ) * c, 1e-13, "SplineSet dual2nd grad.val = f' c" );
      check_near( r.grad.grad, fd_cross( F, a, b, c, dd, h ), 1e-5, "SplineSet dual2nd grad.grad vs finite differences" );
    }
    {
      real_type const T[]  = { 0, 0.4, 1.0, 1.5, 2.2, 3.0 };
      real_type       Y0[] = { 0, 0.4, 1.0, 1.5, 2.2, 3.0 };
      real_type       Y1[6];
      for ( int i = 0; i < 6; ++i ) Y1[i] = std::sin( T[i] );
      real_type const * Y[] = { Y0, Y1 };
      SplineVec         sv( "vec" );
      sv.setup( 2, 6, Y );
      sv.set_knots( T );
      sv.catmull_rom();
      for ( integer comp = 0; comp < 2; ++comp )
      {
        autodiff::dual2nd r = sv.eval( x, comp );
        auto const        F = [&]( double t ) { return sv.eval( t, comp ); };
        check_near( r.val.val, F( a ), 1e-14, "SplineVec dual2nd value" );
        check_near( r.val.grad, sv.eval_D( a, comp ) * b, 1e-13, "SplineVec dual2nd val.grad = f' b" );
        check_near( r.grad.val, sv.eval_D( a, comp ) * c, 1e-13, "SplineVec dual2nd grad.val = f' c" );
        check_near(
          r.grad.grad,
          fd_cross( F, a, b, c, dd, h ),
          1e-5,
          "SplineVec dual2nd grad.grad vs finite differences" );
      }
    }
  }
#endif

  void test_eval2_gc()
  {
    std::puts( "-- GenericContainer eval2_D/DD/DDD == array overloads (dy/dzeta)" );
    Data      d;
    SplineSet ss( "set" );
    build_set( ss, d );
    double const x0 = 0.7, zeta = a_zeta( x0 );
    double       x, xg;
    double       vals[3];
    for ( int order = 1; order <= 3; ++order )
    {
      if ( order == 1 ) ss.eval2_D( integer( 0 ), zeta, x, vals, 1 );
      if ( order == 2 ) ss.eval2_DD( integer( 0 ), zeta, x, vals, 1 );
      if ( order == 3 ) ss.eval2_DDD( integer( 0 ), zeta, x, vals, 1 );

      GenericContainer gc;
      if ( order == 1 ) ss.eval2_D( zeta, integer( 0 ), xg, gc );
      if ( order == 2 ) ss.eval2_DD( zeta, integer( 0 ), xg, gc );
      if ( order == 3 ) ss.eval2_DDD( zeta, integer( 0 ), xg, gc );
      auto const & m   = gc.get_map();
      bool         ok  = same_value( m.at( "S" ).get_number(), vals[0] ) && same_value( m.at( "y" ).get_number(), vals[1] ) && same_value( m.at( "w" ).get_number(), vals[2] );
      std::string  msg = "GC eval2_D" + std::string( order - 1, 'D' ) + " (all splines) equals array version";
      check( ok, msg.c_str() );

      // by name, selected columns
      GenericContainer gc2;
      vec_string_type  cols = { "y", "w" };
      if ( order == 1 ) ss.eval2_D( zeta, "S", xg, cols, gc2 );
      if ( order == 2 ) ss.eval2_DD( zeta, "S", xg, cols, gc2 );
      if ( order == 3 ) ss.eval2_DDD( zeta, "S", xg, cols, gc2 );
      auto const & m2   = gc2.get_map();
      bool         ok2  = same_value( m2.at( "y" ).get_number(), vals[1] ) && same_value( m2.at( "w" ).get_number(), vals[2] );
      std::string  msg2 = "GC eval2_D" + std::string( order - 1, 'D' ) + " (columns) equals array version";
      check( ok2, msg2.c_str() );

      // vector of zetas
      vec_real_type    zs = { zeta, a_zeta( 1.1 ) };
      GenericContainer gc3;
      if ( order == 1 ) ss.eval2_D( zs, integer( 0 ), gc3 );
      if ( order == 2 ) ss.eval2_DD( zs, integer( 0 ), gc3 );
      if ( order == 3 ) ss.eval2_DDD( zs, integer( 0 ), gc3 );
      auto const & v3   = gc3.get_map().at( "y" ).get_vec_real();
      std::string  msg3 = "GC eval2_D" + std::string( order - 1, 'D' ) + " (vector zeta) equals array version";
      check( v3.size() == 2 && same_value( v3[0], vals[1] ), msg3.c_str() );
    }
    GenericContainer gcD;
    ss.eval2_D( zeta, integer( 0 ), xg, gcD );
    check_near( gcD.get_map().at( "y" ).get_number(), an_D( x0 ), 1e-10, "GC eval2_D is dy/dzeta (analytic)" );
  }

  void test_eval2_zero_derivative()
  {
    std::puts( "-- eval2_D where the independent spline has zero slope" );
    double const X[]  = { 0, 1, 2 };
    double const S[]  = { 0, 1, 8 };  // x^3
    double const Sp[] = { 0, 3, 12 };
    double const Y[]  = { 0, 1, 4 };
    double const Yp[] = { 0, 2, 4 };
    char const * h[]  = { "S", "y" };
    SplineType1D st[] = { SplineType1D::HERMITE, SplineType1D::HERMITE };
    real_type const * YY[]  = { S, Y };
    real_type const * YYp[] = { Sp, Yp };
    SplineSet         ss( "cubic" );
    ss.build( 2, 3, h, st, X, YY, YYp );
    double x;
    check( std::isfinite( ss.eval2( 1.0, integer( 0 ), x, integer( 1 ) ) ), "eval2 value where S' != 0" );
    check( std::isfinite( ss.eval2_D( 1.0, integer( 0 ), x, integer( 1 ) ) ), "eval2_D where S' != 0 is finite" );
    bool         ok = false;
    double       r  = 0;
    std::string  m;
    try
    {
      r = ss.eval2_D( 0.0, integer( 0 ), x, integer( 1 ) );
    }
    catch ( std::exception const & e )
    {
      ok = true;
      m  = e.what();
    }
    // either the spline is rejected as not strictly monotone, or the zero slope is reported:
    // a silent inf/NaN is the failure
    check( ok || std::isfinite( r ), "eval2_D at S'(x)=0 throws instead of returning inf/NaN" );
    std::printf( "     (message: %.100s)\n", m.c_str() );
  }

  void test_set_safety()
  {
    std::puts( "-- SplineSet exception safety, lookup, duplicated headers" );
    Data      d;
    SplineSet ss( "set" );
    build_set( ss, d );

    // string_view that is a prefix of a longer buffer (not NUL terminated at the view end)
    std::string_view longer = "S_extra";
    bool             found  = false;
    try
    {
      found = ss.get_position( longer.substr( 0, 1 ) ) == 0;
    }
    catch ( std::exception const & )
    {
    }
    check( found, "get_position( string_view substring ) uses the view length" );
    check( ss.get_position( std::string_view( "y" ) ) == 1, "get_position( \"y\" )" );
    std::string msg = what_of( [&] { (void) ss.get_position( "missing" ); } );
    check( msg.find( "missing" ) != std::string::npos && msg.find( "not found" ) != std::string::npos, "get_position unknown name gives the clear message" );
    bool is_runtime_error = false;
    try
    {
      (void) ss.get_position( "missing" );
    }
    catch ( std::runtime_error const & )
    {
      is_runtime_error = true;
    }
    catch ( ... )
    {
    }
    check( is_runtime_error, "get_position unknown name throws std::runtime_error (not out_of_range)" );

    // duplicated headers
    {
      SplineSet    dup( "dup" );
      char const * h[]   = { "a", "a" };
      SplineType1D st[]  = { SplineType1D::LINEAR, SplineType1D::LINEAR };
      real_type const * Y[] = { d.Y, d.W };
      check( throws( [&] { dup.build( 2, NPTS, h, st, d.X, Y ); } ), "build with duplicated headers is rejected" );
      check( dup.num_splines() == 0, "set stays empty after a rejected duplicated-header build" );
    }

    // a failing build must leave the previous content intact
    {
      char const *        h[]  = { "a", "a" };
      SplineType1D        st[] = { SplineType1D::LINEAR, SplineType1D::LINEAR };
      real_type const *   Y[]  = { d.Y, d.W };
      double const        before = ss.eval( 0.83, "w" );
      check( throws( [&] { ss.build( 2, NPTS, h, st, d.X, Y ); } ), "build with duplicated headers on a built set throws" );
      check( ss.num_splines() == 3 && ss.num_points() == NPTS, "failed build leaves num_splines/num_points unchanged" );
      check( ss.eval( 0.83, "w" ) == before, "failed build leaves the splines usable and unchanged" );

      char const *       h2[]  = { "a", "b" };
      SplineType1D       st2[] = { SplineType1D::LINEAR, SplineType1D::HERMITE };
      check( throws( [&] { ss.build( 2, NPTS, h2, st2, d.X, Y, nullptr ); } ), "HERMITE without derivatives throws" );
      check( ss.num_splines() == 3 && ss.eval( 0.83, "w" ) == before, "set unchanged after missing-derivative failure" );
    }

    // failing setup(gc) on a fresh set
    {
      SplineSet fresh( "fresh" );
      GenericContainer gc;
      gc["spline_type"] = vec_string_type{ "cubic", "cubic" };
      gc["headers"]     = vec_string_type{ "p", "q" };
      gc["xdata"]       = vec_real_type{ 0, 1, 2, 3 };
      vector_type & yd  = gc["ydata"].set_vector( 2 );
      yd[0].set_vec_real( vec_real_type{ 0, 1, 2, 3 } );
      yd[1].set_vec_real( vec_real_type{ 0, 1, 2 } );  // wrong size
      check( throws( [&] { fresh.setup( gc ); } ), "setup with wrong ydata size throws" );
      check( fresh.num_splines() == 0 && fresh.num_points() == 0, "failed setup leaves num_splines == num_points == 0" );
      check( throws( [&] { (void) fresh.get_spline( integer( 0 ) ); } ), "get_spline(0) on the empty set throws instead of reading out of bounds" );
      check( throws( [&] { (void) fresh.eval( 0.5, "p" ) ; } ), "eval by name on the empty set throws" );

      yd[1].set_vec_real( vec_real_type{ 0, 1, 4, 9 } );
      fresh.setup( gc );
      check( fresh.num_splines() == 2 && std::abs( fresh.eval( 2.0, "q" ) - 4.0 ) < 1e-12, "the same set is usable after a failed setup" );

      // bad boundary block must not leave a built set behind
      SplineSet fresh2( "fresh2" );
      gc["boundary"] = vec_real_type{ 1.0 };  // wrong size / type
      check( throws( [&] { fresh2.setup( gc ); } ), "setup with malformed boundary throws" );
      check( fresh2.num_splines() == 0, "setup with malformed boundary leaves the set empty" );
    }

    // rebuild with more data (buffers are reallocated): old splines must not dangle
    {
      SplineSet rb( "rb" );
      double    X1[]  = { 0, 1, 2 };
      double    Y1[]  = { 0, 1, 4 };
      char const * h[] = { "u" };
      SplineType1D st[] = { SplineType1D::LINEAR };
      real_type const * Y[] = { Y1 };
      rb.build( 1, 3, h, st, X1, Y );
      std::vector<double> X2( 2000 ), Y2( 2000 );
      for ( int i = 0; i < 2000; ++i ) X2[i] = i, Y2[i] = 2 * i;
      real_type const * YY[] = { Y2.data() };
      rb.build( 1, 2000, h, st, X2.data(), YY );
      check_near( rb.eval( 1000.5, "u" ), 2001.0, 1e-12, "rebuild with larger data evaluates the new data" );
    }
  }

  // ---------------------------------------------------------------------
  // SplineVec: knots and 2 points
  // ---------------------------------------------------------------------
  // independent Foley-Nielson reference, all components
  std::vector<double> foley_ref( std::vector<std::vector<double>> const & P )
  {
    int const           n = int( P.size() ) - 1;  // intervals
    int const           D = int( P[0].size() );
    std::vector<double> d( n ), th( n + 1, 0.0 );
    for ( int i = 0; i < n; ++i )
    {
      double s = 0;
      for ( int k = 0; k < D; ++k ) s += ( P[i + 1][k] - P[i][k] ) * ( P[i + 1][k] - P[i][k] );
      d[i] = std::sqrt( s );
    }
    for ( int i = 1; i < n; ++i )
    {
      double n1 = 0, n2 = 0, dot = 0;
      for ( int k = 0; k < D; ++k )
      {
        double const v1 = P[i][k] - P[i - 1][k], v2 = P[i + 1][k] - P[i][k];
        n1 += v1 * v1;
        n2 += v2 * v2;
        dot += v1 * v2;
      }
      double const c = std::max( -1.0, std::min( 1.0, dot / std::sqrt( n1 * n2 ) ) );
      th[i]          = std::min( std::acos( c ), M_PI / 2 );  // min( pi - interior angle, pi/2 )
    }
    std::vector<double> t( n + 1, 0.0 );
    for ( int i = 0; i < n; ++i )
    {
      double w = 1;
      if ( i > 0 ) w += 1.5 * th[i] * d[i - 1] / ( d[i - 1] + d[i] );
      if ( i + 1 < n ) w += 1.5 * th[i + 1] * d[i + 1] / ( d[i] + d[i + 1] );
      t[i + 1] = t[i] + d[i] * w;
    }
    for ( int i = 0; i <= n; ++i ) t[i] /= t[n];
    return t;
  }

  std::vector<double> sv_foley( std::vector<std::vector<double>> const & P )
  {
    int const                n = int( P.size() ), D = int( P[0].size() );
    std::vector<double>      store( size_t( n ) * D );
    std::vector<double const *> Y( D );
    for ( int k = 0; k < D; ++k )
    {
      for ( int i = 0; i < n; ++i ) store[size_t( k ) * n + i] = P[i][k];
      Y[k] = store.data() + size_t( k ) * n;
    }
    SplineVec sv( "foley" );
    sv.setup( D, n, Y.data() );
    sv.set_knots_foley();
    std::vector<double> t( n );
    for ( int i = 0; i < n; ++i ) t[i] = sv.x_node( i );
    return t;
  }

  void test_foley()
  {
    std::puts( "-- SplineVec Foley-Nielson knots" );
    {
      auto t = sv_foley( { { 0, 0 }, { 1, 0 }, { 2, 0 } } );
      check_near( t[0], 0, 1e-15, "Foley collinear 3 points: t0 = 0" );
      check_near( t[1], 0.5, 1e-14, "Foley collinear equispaced: t1 = 1/2" );
      check_near( t[2], 1, 1e-15, "Foley collinear 3 points: t2 = 1" );
    }
    {
      auto t = sv_foley( { { 0, 0 }, { 1, 0 }, { 3, 0 } } );
      check_near( t[1], 1.0 / 3.0, 1e-14, "Foley collinear unequal chords: t1 = chord ratio" );
    }
    std::vector<std::vector<std::vector<double>>> curves = {
      { { 0, 0 }, { 1, 0.2 }, { 1.5, 1.3 }, { 3, 1.0 }, { 3.2, -0.5 }, { 5, 0 } },
      { { 0, 0, 0 }, { 1, 0.5, 0.2 }, { 1.2, 1.5, 1.0 }, { 2.5, 1.7, 0.1 }, { 3.0, 0.2, -1.0 }, { 4.5, 0.0, 0.4 } },
      { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 2 }, { 0.2, 1, 2.5 } },       // components 3+ matter
      { { 0, 0 }, { 1, 0 }, { 0.001, 0.0005 }, { 0.5, 3 } },                       // near-reversal: clamp to pi/2
    };
    int k = 0;
    for ( auto const & P : curves )
    {
      ++k;
      auto const  t   = sv_foley( P );
      auto const  ref = foley_ref( P );
      bool        inc = true;
      double      err = 0;
      for ( size_t i = 0; i < t.size(); ++i )
      {
        if ( i > 0 && !( t[i] > t[i - 1] ) ) inc = false;
        err = std::max( err, std::abs( t[i] - ref[i] ) );
      }
      char buf[128];
      std::snprintf( buf, sizeof buf, "Foley curve %d: strictly increasing, t0=0, tn=1", k );
      check( inc && t.front() == 0 && t.back() == 1, buf );
      std::snprintf( buf, sizeof buf, "Foley curve %d: matches the Foley-Nielson formula (maxerr %.1e)", k, err );
      check( err < 1e-13, buf );

      // reversal symmetry: t(reversed)[i] = 1 - t[n-i]
      auto Pr = P;
      std::reverse( Pr.begin(), Pr.end() );
      auto const tr   = sv_foley( Pr );
      double     serr = 0;
      for ( size_t i = 0; i < t.size(); ++i ) serr = std::max( serr, std::abs( tr[i] - ( 1 - t[t.size() - 1 - i] ) ) );
      std::snprintf( buf, sizeof buf, "Foley curve %d: invariant under point reversal (err %.1e)", k, serr );
      check( serr < 1e-13, buf );
    }
  }

  void test_vec_two_points()
  {
    std::puts( "-- SplineVec with 2 points" );
    real_type const   Y0[] = { 0, 1 };
    real_type const   Y1[] = { 2, 5 };
    real_type const * Y[]  = { Y0, Y1 };
    {
      SplineVec sv( "two" );
      sv.setup( 2, 2, Y );
      sv.set_knots_chord_length();
      sv.catmull_rom();
      check_near( sv.eval( 0.5, 0 ), 0.5, 1e-14, "2 points: midpoint x" );
      check_near( sv.eval( 0.5, 1 ), 3.5, 1e-14, "2 points: midpoint y" );
      check_near( sv.eval_D( 0.3, 0 ), 1.0, 1e-14, "2 points: dx/dt = chord slope" );
      check_near( sv.eval_D( 0.3, 1 ), 3.0, 1e-14, "2 points: dy/dt = chord slope" );
      check_near( sv.eval_DD( 0.3, 1 ), 0.0, 1e-13, "2 points: curve is a straight segment" );
    }
    {
      // all points coincide: chord and centripetal knots have no length to
      // normalise by and must fall back to uniform knots (not 0/0 = NaN)
      real_type const   C0[] = { 1, 1, 1, 1 };
      real_type const   C1[] = { 2, 2, 2, 2 };
      real_type const * C[]  = { C0, C1 };
      SplineVec         sv( "coincident" );
      sv.setup( 2, 4, C );
      sv.set_knots_chord_length();
      check( sv.x_node( 0 ) == 0 && sv.x_node( 1 ) == 1.0 / 3.0 && sv.x_node( 2 ) == 2.0 / 3.0 && sv.x_node( 3 ) == 1,
             "coincident points: chord-length knots fall back to uniform" );
      sv.set_knots_centripetal();
      check( sv.x_node( 0 ) == 0 && sv.x_node( 1 ) == 1.0 / 3.0 && sv.x_node( 2 ) == 2.0 / 3.0 && sv.x_node( 3 ) == 1,
             "coincident points: centripetal knots fall back to uniform" );
    }
    {
      SplineVec sv( "two_t" );
      real_type const T[] = { 0, 2 };
      sv.setup( 2, 2, Y );
      sv.set_knots( T );
      sv.catmull_rom();
      check_near( sv.eval( 1.0, 1 ), 3.5, 1e-14, "2 points, knots [0,2]: midpoint" );
      check_near( sv.eval_D( 1.0, 1 ), 1.5, 1e-14, "2 points, knots [0,2]: slope" );
    }
    {
      SplineVec sv( "two_f" );
      sv.setup( 2, 2, Y );
      sv.set_knots_foley();
      sv.catmull_rom();
      check_near( sv.eval( 0.5, 0 ), 0.5, 1e-14, "2 points + Foley knots: midpoint" );
    }
  }

  // ---------------------------------------------------------------------
  // C interface
  // ---------------------------------------------------------------------
  void test_c_interface()
  {
    std::puts( "-- C interface" );
    double const x[] = { 0, 1, 2, 3 };
    double const y[] = { 0, 1, 2, 3 };
    check( SPLINE_new( "keep", "linear" ) == 0, "SPLINE_new linear" );
    check( SPLINE_build2( x, y, 4 ) == 0, "SPLINE_build2" );
    check( SPLINE_new( "keep", "no_such_type" ) == -1, "SPLINE_new with an invalid type fails" );
    check( SPLINE_select( "keep" ) == 0, "the old spline with the same id still exists" );
    check_near( SPLINE_eval( 1.5 ), 1.5, 1e-14, "the old spline is intact and evaluates" );
    check( SPLINE_new( "keep", "cubic" ) == 0, "SPLINE_new with a valid type replaces the spline" );
    check( std::string( SPLINE_get_type_name() ) == "SPLINE_CUBIC", "replacement spline is the new head" );
    check( SPLINE_delete( "keep" ) == 0, "SPLINE_delete" );
  }

  // ---------------------------------------------------------------------
  // Spline2D / SplineSurf
  // ---------------------------------------------------------------------
  void test_spline2d_unbuilt()
  {
    std::puts( "-- Spline2D default constructed" );
    Spline2D s( "unbuilt" );
    check( s.name() == "unbuilt", "unbuilt Spline2D::name() works" );
    check( throws( [&] { (void) s.num_point_x(); } ), "unbuilt Spline2D::num_point_x throws" );
    check( throws( [&] { (void) s.is_x_closed(); } ), "unbuilt Spline2D::is_x_closed throws" );
    check( throws( [&] { (void) s.x_min(); } ), "unbuilt Spline2D::x_min throws" );
    check( throws( [&] { (void) s.eval( 0.0, 0.0 ); } ), "unbuilt Spline2D::eval throws" );
    check( throws( [&] { s.make_x_closed(); } ), "unbuilt Spline2D::make_x_closed throws" );
    std::string const m = what_of( [&] { (void) s.z_node( 0, 0 ); } );
    check( m.find( "unbuilt" ) != std::string::npos && m.find( "not built" ) != std::string::npos, "unbuilt Spline2D message names the surface" );
  }

  void test_spline2d_flags()
  {
    std::puts( "-- Spline2D flags survive a rebuild" );
    std::vector<double> x = { 0, 1, 2 }, y = { 0, 1, 2 }, z( 9, 1.0 );
    Spline2D            s( "flags" );
    s.build( SplineType2D::BILINEAR, x, y, z );
    s.make_x_unbounded();
    s.make_y_unbounded();
    check( !s.is_x_bounded() && !s.is_y_bounded(), "flags set: unbounded" );
    s.build( SplineType2D::BILINEAR, x, y, z );
    check( !s.is_x_bounded() && !s.is_y_bounded(), "unbounded flags are kept by the next build" );
    s.make_x_bounded();
    s.build( SplineType2D::BICUBIC_PCHIP, x, y, z );
    check( s.is_x_bounded() && !s.is_y_bounded(), "bounded/unbounded flags are kept across a type change" );
  }

  void test_surf_build_overloads()
  {
    std::puts( "-- SplineSurf::build overloads" );
    // non-const lvalue vectors: must pick the vector overload, not the callable template
    std::vector<double> x = { 0, 1, 2 }, y = { 0, 1 }, z = { 0, 1, 10, 11, 20, 21 };  // z(i,j) = 10 i + j
    BilinearSpline      surf( "vec" );
#ifndef TEST25_SKIP_VECBUILD
    surf.build( x, y, z, false, false );
    check( surf.num_point_x() == 3 && surf.num_point_y() == 2, "build( x, y, z, bool, bool ) with non-const vectors compiles and builds" );
    check_near( surf.eval( 1.5, 0.5 ), 15.5, 1e-13, "vector build evaluates z(x,y) = 10 x + y" );
#else
    std::puts( "skip (TEST25_SKIP_VECBUILD) vector build" );
#endif

    // callable build keeps working
    BilinearSpline fsurf( "fun" );
    fsurf.build( []( integer i ) { return double( i ); }, []( integer j ) { return double( j ); }, []( integer i, integer j ) { return 10.0 * i + j; }, 3, 2 );
    check_near( fsurf.eval( 1.5, 0.5 ), 15.5, 1e-13, "callable build (lambdas) still works" );

    // load_Z: only the used block contributes to z_min / z_max
    Eigen::VectorXd xv( 3 ), yv( 2 );
    xv << 0, 1, 2;
    yv << 0, 1;
    Eigen::MatrixXd Z = Eigen::MatrixXd::Constant( 5, 4, 1000.0 );
    Z.topLeftCorner( 3, 2 ) << 1, 2, 3, 4, 5, 6;
    Z( 4, 3 ) = -1000;
    BilinearSpline s1( "block" );
    s1.build( xv, yv, Z, false );
    check_near( s1.z_max(), 6.0, 1e-15, "load_Z z_max uses only the nx x ny block" );
    check_near( s1.z_min(), 1.0, 1e-15, "load_Z z_min uses only the nx x ny block" );
    Eigen::MatrixXd Zt = Eigen::MatrixXd::Constant( 4, 5, 1000.0 );
    Zt.topLeftCorner( 2, 3 ) = Z.topLeftCorner( 3, 2 ).transpose();
    Zt( 3, 4 )               = -1000;
    BilinearSpline s2( "blockT" );
    s2.build( xv, yv, Zt, true );
    check_near( s2.z_max(), 6.0, 1e-15, "load_Z (transposed) z_max uses only the used block" );
    check_near( s2.z_min(), 1.0, 1e-15, "load_Z (transposed) z_min uses only the used block" );
  }

  void test_gc_zdata_nested()
  {
    std::puts( "-- GenericContainer nested zdata, nx != ny" );
    int const nx = 4, ny = 3;
    for ( int variant = 0; variant < 4; ++variant )
    {
      // variant 0: nested zdata[j][i] (ny rows of nx, the layout of the JSON samples),
      // 1: flat C order, 2: flat Fortran order, 3: nested zdata[i][j] with transposed = true
      GenericContainer gc;
      gc["spline_type"] = std::string( "bilinear" );
      vec_real_type xs  = { 0, 1, 2, 3 };
      vec_real_type ys  = { 0, 10, 20 };
      gc["xdata"]       = xs;
      gc["ydata"]       = ys;
      auto zv           = []( int i, int j ) { return 100.0 * i + j; };
      if ( variant == 0 )
      {
        vector_type & zz = gc["zdata"].set_vector( ny );
        for ( int j = 0; j < ny; ++j )
        {
          vec_real_type & row = zz[j].set_vec_real( nx );
          for ( int i = 0; i < nx; ++i ) row[i] = zv( i, j );
        }
      }
      else if ( variant == 3 )
      {
        vector_type & zz = gc["zdata"].set_vector( nx );
        for ( int i = 0; i < nx; ++i )
        {
          vec_real_type & row = zz[i].set_vec_real( ny );
          for ( int j = 0; j < ny; ++j ) row[j] = zv( i, j );
        }
        gc["transposed"] = true;
      }
      else
      {
        vec_real_type & zz = gc["zdata"].set_vec_real( nx * ny );
        for ( int i = 0; i < nx; ++i )
          for ( int j = 0; j < ny; ++j )
            if ( variant == 1 )
              zz[i * ny + j] = zv( i, j );
            else
              zz[i + j * nx] = zv( i, j );
        if ( variant == 2 ) gc["fortran_storage"] = true;
      }
      Spline2D    s( "gcz" );
      bool        built = true;
      std::string msg;
      try
      {
        s.setup( gc );
      }
      catch ( std::exception const & e )
      {
        built = false;
        msg   = e.what();
      }
      char buf[160];
      std::snprintf( buf, sizeof buf, "zdata variant %d (%s) builds", variant, variant == 0 ? "nested z[j][i]" : variant == 1 ? "flat C" : variant == 2 ? "flat Fortran" : "nested z[i][j] transposed" );
      check( built, buf );
      if ( !built )
      {
        std::printf( "     (%.150s)\n", msg.c_str() );
        continue;
      }
      bool ok = s.num_point_x() == nx && s.num_point_y() == ny;
      for ( int i = 0; ok && i < nx; ++i )
        for ( int j = 0; ok && j < ny; ++j )
          ok = std::abs( s.z_node( i, j ) - zv( i, j ) ) < 1e-14 &&
               std::abs( s.eval( xs[i], ys[j] ) - zv( i, j ) ) < 1e-12;
      std::snprintf( buf, sizeof buf, "zdata variant %d: z(x_i, y_j) is correct for every node", variant );
      check( ok, buf );
    }
  }
}  // namespace

int main( int argc, char ** argv )
{
  // optional argument: run only the sections whose name contains it
  struct Section
  {
    char const * name;
    void ( *fun )();
  };
  static Section const sections[] = {
    { "eval2_real", test_eval2_real },
#ifdef AUTODIFF_SUPPORT
    { "eval2_dual", test_eval2_dual },
    { "dual2nd_eval", test_dual2nd_eval },
#endif
    { "eval2_gc", test_eval2_gc },
    { "zero_derivative", test_eval2_zero_derivative },
    { "set_safety", test_set_safety },
    { "foley", test_foley },
    { "vec_two_points", test_vec_two_points },
    { "c_interface", test_c_interface },
    { "spline2d_unbuilt", test_spline2d_unbuilt },
    { "spline2d_flags", test_spline2d_flags },
    { "surf_build_overloads", test_surf_build_overloads },
    { "gc_zdata_nested", test_gc_zdata_nested },
  };
  for ( auto const & sec : sections )
  {
    if ( argc > 1 && std::string( sec.name ).find( argv[1] ) == std::string::npos ) continue;
    try
    {
      sec.fun();
    }
    catch ( std::exception const & e )
    {
      std::printf( "FAIL unexpected exception in section %s: %s\n", sec.name, e.what() );
      ++fails;
    }
  }
  std::printf( "\ntest25: %s (%d failed)\n", fails == 0 ? "ALL PASSED" : "FAILURES", fails );
  return fails == 0 ? 0 : 1;
}
