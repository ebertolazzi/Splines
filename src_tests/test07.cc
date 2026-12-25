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

#ifdef __clang__
#pragma clang diagnostic ignored "-Wglobal-constructors"
#pragma clang diagnostic ignored "-Wpoison-system-directories"
#endif

#include "Splines.hh"
#include "Utils_fmt.hh"

#include <GenericContainer/GenericContainer.hh>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace SplinesLoad;
using namespace std;
using namespace GenericContainerNamespace;
using Splines::integer;
using Splines::real_type;

// ============================================================================
// Color definitions for fmt output
// ============================================================================

#define HEADER_COLOR fmt::fg( fmt::color::steel_blue ) | fmt::emphasis::bold
#define SUCCESS_COLOR fmt::fg( fmt::color::lime_green ) | fmt::emphasis::bold
#define WARNING_COLOR fmt::fg( fmt::color::gold ) | fmt::emphasis::bold
#define ERROR_COLOR fmt::fg( fmt::color::red ) | fmt::emphasis::bold
#define DATA_COLOR fmt::fg( fmt::color::cornflower_blue )
#define VALUE_COLOR fmt::fg( fmt::color::light_green )
#define SPLINE_COLOR fmt::fg( fmt::color::light_sky_blue ) | fmt::emphasis::bold

// ============================================================================
// Checks (pass/fail bookkeeping, same pattern as test21.cc)
// ============================================================================

static int fails  = 0;
static int checks = 0;

static void check( bool ok, char const * what )
{
  ++checks;
  fmt::print( "{} {}\n", ok ? "ok  " : "FAIL", what );
  if ( !ok ) ++fails;
}

// ratio = worst (error / tolerance) over a sweep, the check passes when ratio <= 1
static void check_ratio( real_type ratio, real_type where, string const & what )
{
  bool const   ok  = ratio <= 1;
  string const msg = fmt::format( "{} (max error/tolerance = {:.2e})", what, ratio );
  check( ok, msg.c_str() );
  if ( !ok ) fmt::print( "     worst error/tolerance = {:.3e} near x = {:.12g}\n", ratio, where );
}

struct Worst
{
  real_type ratio = 0;
  real_type where = 0;
  void update( real_type err, real_type tol, real_type x )
  {
    // a NaN error must fail
    real_type const r = std::isnan( err ) ? std::numeric_limits<real_type>::infinity() : err / tol;
    if ( r > ratio )
    {
      ratio = r;
      where = x;
    }
  }
};

static real_type ipow( real_type dx, int k )
{
  real_type r = 1;
  for ( int i = 0; i < k; ++i ) r *= dx;
  return r;
}

// k-th derivative (k=0 is the value) of a 1D spline
static real_type deriv_k( Spline const & S, int k, real_type x )
{
  switch ( k )
  {
    case 0: return S.eval( x );
    case 1: return S.D( x );
    case 2: return S.DD( x );
    default: return S.DDD( x );
  }
}

// 5-point central difference of the (k-1)-th derivative: approximates the k-th derivative.
// Exact (up to roundoff) when the (k-1)-th derivative is a polynomial of degree <= 4; for the quintic pieces
// the truncation error of k = 1 is 4 h^4 a (a = leading coefficient).
static real_type fd_of_lower( Spline const & S, int k, real_type x, real_type h )
{
  return ( -deriv_k( S, k - 1, x + 2 * h ) + 8 * deriv_k( S, k - 1, x + h ) - 8 * deriv_k( S, k - 1, x - h ) +
           deriv_k( S, k - 1, x - 2 * h ) ) /
         ( 12 * h );
}

// Class of continuity at the knots (highest continuous derivative)
static int continuity_class( SplineType1D t )
{
  switch ( t )
  {
    case SplineType1D::CONSTANT: return -1;  // discontinuous
    case SplineType1D::LINEAR: return 0;
    case SplineType1D::CUBIC: return 2;
    case SplineType1D::AKIMA:
    case SplineType1D::VANLEER:
    case SplineType1D::PCHIP: return 1;
    default: return 2;  // quintic Hermite pieces: value, 1st and 2nd derivative are nodal data
  }
}

// Rigorous checks of a 1D spline built from the data (x,y):
//  - interpolation at the nodes (constant spline: value of the interval starting at the node)
//  - D, DD, DDD against 5-point finite differences taken inside ONE interval (h = dx/200)
//  - continuity of the value/D/DD across the knots up to the class of the spline
//  - monotone data: constant, linear, PCHIP and VANLEER must give a nondecreasing function
static void spline_checks( Spline const & S, string const & nm, real_type const * x, real_type const * y, integer n )
{
  check( S.num_points() == n, ( nm + ": number of nodes" ).c_str() );
  real_type ymax = 0, ymin = y[0], ymaxv = y[0];
  for ( integer i = 0; i < n; ++i )
  {
    ymax  = std::max( ymax, std::abs( y[i] ) );
    ymin  = std::min( ymin, y[i] );
    ymaxv = std::max( ymaxv, y[i] );
  }
  real_type const yr = ymaxv - ymin;  // scale of the variation of the data
  SplineType1D const tp = S.type();

  {
    Worst w;
    for ( integer i = 0; i < n; ++i )
    {
      if ( tp == SplineType1D::CONSTANT && i == n - 1 ) continue;
      w.update( std::abs( S.eval( x[i] ) - y[i] ), 1e-12 * ymax, x[i] );
    }
    check_ratio( w.ratio, w.where, nm + ": interpolates the nodes" );
  }

  for ( int k = 1; k <= 3; ++k )
  {
    Worst w;
    for ( integer i = 0; i < n - 1; ++i )
    {
      real_type const dx = x[i + 1] - x[i];
      if ( dx <= 0 ) continue;
      real_type const h = dx / 200;
      for ( real_type f : { 0.2, 0.5, 0.8 } )
      {
        real_type const xe = x[i] + f * dx;
        w.update( std::abs( deriv_k( S, k, xe ) - fd_of_lower( S, k, xe, h ) ), 1e-6 * yr / ipow( dx, k ), xe );
      }
    }
    check_ratio( w.ratio, w.where, nm + fmt::format( ": derivative of order {} vs finite differences", k ) );
  }

  for ( int j = 0; j <= continuity_class( tp ) && j <= 2; ++j )
  {
    Worst w;
    for ( integer i = 1; i < n - 1; ++i )
    {
      real_type const dl = x[i] - x[i - 1], dr = x[i + 1] - x[i];
      if ( dl <= 0 || dr <= 0 ) continue;
      real_type const dm = std::min( dl, dr ), delta = 1e-9 * dm;
      w.update( std::abs( deriv_k( S, j, x[i] + delta ) - deriv_k( S, j, x[i] - delta ) ), 1e-7 * yr / ipow( dm, j ), x[i] );
    }
    check_ratio( w.ratio, w.where, nm + fmt::format( ": derivative {} is continuous at the knots", j ) );
  }

  bool nondecreasing = true;
  for ( integer i = 0; i + 1 < n; ++i ) nondecreasing = nondecreasing && y[i + 1] >= y[i];
  if ( nondecreasing && ( tp == SplineType1D::CONSTANT || tp == SplineType1D::LINEAR || tp == SplineType1D::PCHIP ||
                          tp == SplineType1D::VANLEER ) )
  {
    Worst w;
    for ( integer i = 0; i < n - 1; ++i )
    {
      real_type const dx = x[i + 1] - x[i];
      if ( dx <= 0 ) continue;
      real_type prev = S.eval( x[i] );
      for ( int m = 1; m <= 50; ++m )
      {
        real_type const xe  = x[i] + dx * m / 50;
        real_type const cur = S.eval( xe );
        w.update( std::max( prev - cur, real_type( 0 ) ), 1e-12 * ymax, xe );
        w.update( std::max( -S.D( xe ), real_type( 0 ) ), 1e-10 * yr / dx, xe );
        prev = cur;
      }
    }
    check_ratio( w.ratio, w.where, nm + ": preserves monotone data" );
  }
}

// ============================================================================
// Test 1: Spline evaluation with automatic differentiation
// ============================================================================

static real_type test1_xx[] = { 0, 0.9, 2.1, 3, 4.5 };
static real_type test1_yy[] = { 0, 1, 1.1, 2.0, 2.1 };
static integer   test1_npt  = 5;

void test_autodiff_spline( const string & name, Spline * S )
{
  using namespace autodiff::detail;

  S->build( test1_xx, test1_yy, test1_npt );

  autodiff::dual2nd t;
  t.val                 = 1.1;
  t.grad                = 1;
  autodiff::dual2nd ttt = t * t - t / 2;
  autodiff::dual2nd v   = S->eval( ttt );

  // Create a table for results
  fmt::print(
    HEADER_COLOR,
    "\n┌{0:─^{2}}┐\n"
    "│{1: ^{2}}│\n"
    "└{0:─^{2}}┘\n",
    "",
    name,
    60 );

  fmt::print( "  {} = {}\n", fmt::styled( "t", DATA_COLOR ), fmt::styled( val( ttt ), VALUE_COLOR ) );
  fmt::print( "  {} = {}\n", fmt::styled( "t'", DATA_COLOR ), fmt::styled( val( ttt.grad ), VALUE_COLOR ) );
  fmt::print( "  {} = {}\n", fmt::styled( "S(t)", DATA_COLOR ), fmt::styled( val( v ), VALUE_COLOR ) );
  fmt::print(
    "  {} = {} (analytic: {})\n",
    fmt::styled( "S'(t)", DATA_COLOR ),
    fmt::styled( val( v.grad ), VALUE_COLOR ),
    fmt::styled( val( ttt.grad ) * S->D( val( ttt ) ), VALUE_COLOR ) );
  fmt::print(
    "  {} = {} (analytic: {})\n",
    fmt::styled( "S''(t)", DATA_COLOR ),
    fmt::styled( val( v.grad.grad ), VALUE_COLOR ),
    fmt::styled(
      val( ttt.grad.grad ) * S->D( val( ttt ) ) + val( ttt.grad * ttt.grad ) * S->DD( val( ttt ) ),
      VALUE_COLOR ) );

  // ---- checks
  // u = t^2 - t/2 at t = 1.1 is 0.66 (inside the first interval [0,0.9]) and du/dt = 2t - 1/2 = 1.7
  real_type const u  = val( ttt );
  real_type const d1 = S->D( u ), d2 = S->DD( u );
  check( std::abs( u - 0.66 ) < 1e-14 && std::abs( val( ttt.grad ) - 1.7 ) < 1e-14, ( name + " autodiff: inner function t^2-t/2" ).c_str() );

  // value and chain rule of the first derivative.
  // NOTE: t above is seeded in one direction only (t.grad = 1), hence v.grad.grad is a mixed derivative wrt a
  // direction that is not seeded and it is 0: it is NOT S''(u) u'^2 + S'(u) u'' as the "analytic" line above suggests.
  {
    Worst w;
    w.update( std::abs( val( v ) - S->eval( u ) ), 1e-13 * ( 1 + std::abs( S->eval( u ) ) ), u );
    real_type const ex1 = val( ttt.grad ) * d1;
    w.update( std::abs( val( v.grad ) - ex1 ), 1e-12 * ( 1 + std::abs( ex1 ) ), u );
    check_ratio( w.ratio, w.where, name + " autodiff: value and chain rule of d/dt" );
  }

  // second derivative with t seeded in both directions: d2/dt2 S(t^2 - t/2) = S''(u) u'^2 + S'(u) u'', u' = 1.7, u'' = 2
  {
    autodiff::dual2nd t2;
    t2.val.val  = 1.1;
    t2.val.grad = 1;
    t2.grad.val = 1;
    t2.grad.grad = 0;
    autodiff::dual2nd const u2 = t2 * t2 - t2 / 2;
    autodiff::dual2nd const v2 = S->eval( u2 );
    real_type const         ex = d2 * 1.7 * 1.7 + d1 * 2;
    Worst                   w;
    w.update( std::abs( v2.val.val - S->eval( u ) ), 1e-13 * ( 1 + std::abs( S->eval( u ) ) ), u );
    w.update( std::abs( v2.grad.val - 1.7 * d1 ), 1e-12 * ( 1 + std::abs( d1 ) ), u );
    w.update( std::abs( v2.grad.grad - ex ), 1e-12 * ( 1 + std::abs( ex ) ), u );
    check_ratio( w.ratio, w.where, name + " autodiff: second derivative of S(t^2-t/2) with full seeding" );
  }

  // D, DD against 5-point finite differences (stencil +-2e-3 around 0.66 stays in the first polynomial piece)
  {
    Worst w;
    real_type const h = 1e-3;
    real_type const fd1 = ( -S->eval( u + 2 * h ) + 8 * S->eval( u + h ) - 8 * S->eval( u - h ) + S->eval( u - 2 * h ) ) / ( 12 * h );
    real_type const fd2 = ( -S->D( u + 2 * h ) + 8 * S->D( u + h ) - 8 * S->D( u - h ) + S->D( u - 2 * h ) ) / ( 12 * h );
    w.update( std::abs( d1 - fd1 ), 1e-8 * ( 1 + std::abs( d1 ) ), u );
    w.update( std::abs( d2 - fd2 ), 1e-8 * ( 1 + std::abs( d2 ) ), u );
    check_ratio( w.ratio, w.where, name + " D, DD vs finite differences at u = 0.66" );
  }

  // dual numbers seeded for the derivatives wrt to the spline argument: S(x), S'(x), S''(x)
  {
    Worst w;
    autodiff::dual1st x1 = u;
    x1.grad              = 1;
    autodiff::dual1st v1 = S->eval( x1 );
    w.update( std::abs( val( v1 ) - S->eval( u ) ), 1e-13 * ( 1 + std::abs( S->eval( u ) ) ), u );
    w.update( std::abs( val( v1.grad ) - d1 ), 1e-12 * ( 1 + std::abs( d1 ) ), u );

    autodiff::dual2nd x2;
    x2.val.val  = u;
    x2.val.grad = 1;
    x2.grad.val = 1;
    x2.grad.grad = 0;
    autodiff::dual2nd v2 = S->eval( x2 );
    w.update( std::abs( v2.val.val - S->eval( u ) ), 1e-13 * ( 1 + std::abs( S->eval( u ) ) ), u );
    w.update( std::abs( v2.val.grad - d1 ), 1e-12 * ( 1 + std::abs( d1 ) ), u );
    w.update( std::abs( v2.grad.val - d1 ), 1e-12 * ( 1 + std::abs( d1 ) ), u );
    w.update( std::abs( v2.grad.grad - d2 ), 1e-12 * ( 1 + std::abs( d2 ) ), u );
    check_ratio( w.ratio, w.where, name + " autodiff: dual1st/dual2nd evaluation = value, D, DD" );
  }
}

// ============================================================================
// Test 2: Various spline constructions
// ============================================================================

template <typename STYPE> void test_spline_construction( const string & name, STYPE & sp )
{
  fmt::print(
    HEADER_COLOR,
    "\n┌{0:─^{2}}┐\n"
    "│{1: ^{2}}│\n"
    "└{0:─^{2}}┘\n",
    "",
    name + " Construction Test",
    70 );

  // First dataset
  fmt::print( DATA_COLOR, "\n  Dataset 1 (push_back method):\n" );
  sp.clear();

  vector<pair<real_type, real_type>> dataset1 = { { 595, 0.644 }, { 635, 0.652 }, { 695, 0.644 },  { 795, 0.694 },
                                                  { 855, 0.907 }, { 875, 1.336 }, { 895, 2.169 },  { 915, 1.598 },
                                                  { 935, 0.916 }, { 985, 0.607 }, { 1035, 0.603 }, { 1075, 0.608 } };

  // Print dataset table
  fmt::print( "  ┌────────────┬────────────┐\n" );
  fmt::print( "  │     x      │     y      │\n" );
  fmt::print( "  ├────────────┼────────────┤\n" );
  for ( const auto & p : dataset1 ) { fmt::print( "  │ {:10.3f} │ {:10.3f} │\n", p.first, p.second ); }
  fmt::print( "  └────────────┴────────────┘\n" );

  for ( const auto & p : dataset1 ) { sp.push_back( p.first, p.second ); }
  sp.build();
  {
    vector<real_type> x1, y1;
    for ( const auto & p : dataset1 )
    {
      x1.push_back( p.first );
      y1.push_back( p.second );
    }
    spline_checks( sp, name + " (push_back + build)", x1.data(), y1.data(), static_cast<integer>( x1.size() ) );
  }

  // Second dataset
  fmt::print( DATA_COLOR, "\n  Dataset 2 (array build method):\n" );
  integer   npts = 12;
  real_type xx[] = { -10, -9, -6, -1, 2, 3, 5, 6, 7, 9, 10, 11 };
  real_type yy[] = { 595, 635, 695, 795, 855, 875, 895, 915, 935, 985, 1035, 1075 };

  fmt::print( "  ┌────────────┬────────────┐\n" );
  fmt::print( "  │     x      │     y      │\n" );
  fmt::print( "  ├────────────┼────────────┤\n" );
  for ( integer i = 0; i < npts; ++i ) { fmt::print( "  │ {:10.3f} │ {:10.3f} │\n", xx[i], yy[i] ); }
  fmt::print( "  └────────────┴────────────┘\n" );

  sp.build( xx, yy, npts );
  spline_checks( sp, name + " (array build)", xx, yy, npts );

  // values and derivatives of the array build, to be compared with the GenericContainer build of the same data
  vector<real_type> before;
  for ( integer i = 0; i < npts - 1; ++i )
    for ( int m = 0; m <= 10; ++m )
    {
      real_type const xe = xx[i] + ( xx[i + 1] - xx[i] ) * m / 10;
      before.push_back( sp.eval( xe ) );
      before.push_back( sp.D( xe ) );
      before.push_back( sp.DD( xe ) );
    }

  // Third dataset using GenericContainer
  fmt::print( DATA_COLOR, "\n  Dataset 3 (GenericContainer method):\n" );
  GenericContainer gc;
  vec_real_type &  x = gc["xdata"].set_vec_real( npts );
  vec_real_type &  y = gc["ydata"].set_vec_real( npts );
  copy_n( xx, npts, x.begin() );
  copy_n( yy, npts, y.begin() );
  sp.build( gc );
  {
    Worst  w;
    size_t pos = 0;
    for ( integer i = 0; i < npts - 1; ++i )
      for ( int m = 0; m <= 10; ++m )
      {
        real_type const xe = xx[i] + ( xx[i + 1] - xx[i] ) * m / 10;
        w.update( std::abs( sp.eval( xe ) - before[pos++] ), 1e-12 * 1075, xe );
        w.update( std::abs( sp.D( xe ) - before[pos++] ), 1e-10 * 1075, xe );
        w.update( std::abs( sp.DD( xe ) - before[pos++] ), 1e-9 * 1075, xe );
      }
    check_ratio( w.ratio, w.where, name + " GenericContainer build = array build (value, D, DD)" );
  }
  spline_checks( sp, name + " (GenericContainer build)", xx, yy, npts );

  // Display spline information
  fmt::print( SPLINE_COLOR, "\n  Spline Information:\n" );
  stringstream info_stream;
  sp.info( info_stream );
  fmt::print( "{}\n", info_stream.str() );
}

// ============================================================================
// Test 3: SplineSet construction
// ============================================================================

void test_spline_set()
{
  fmt::print(
    HEADER_COLOR,
    "\n┌{0:─^{2}}┐\n"
    "│{1: ^{2}}│\n"
    "└{0:─^{2}}┘\n",
    "",
    "SplineSet Construction Test",
    70 );

  constexpr unsigned npts = 10;
  constexpr unsigned nspl = 4;

  GenericContainer  gc;
  vec_real_type &   X           = gc["xdata"].set_vec_real();
  vec_string_type & spline_type = gc["spline_type"].set_vec_string();
  vec_string_type & headers     = gc["headers"].set_vec_string();
  mat_real_type &   Y           = gc["ydata"].set_mat_real( npts, nspl );
  map_type &        Yp          = gc["ypdata"].set_map();

  // Headers
  headers.emplace_back( "sp1" );
  headers.emplace_back( "sp2" );
  headers.emplace_back( "sp3" );
  headers.emplace_back( "sp4" );

  // Spline types
  spline_type.emplace_back( "cubic" );
  spline_type.emplace_back( "akima" );
  spline_type.emplace_back( "vanleer" );
  spline_type.emplace_back( "hermite" );

  // X values
  real_type x_vals[] = { 0, 1, 2, 3, 4, 4.1, 4.2, 5, 6, 7 };
  for ( const auto & val : x_vals ) { X.emplace_back( val ); }

  // Y values (random data for demonstration)
  fmt::print(
    DATA_COLOR,
    "\n"
    "  Dataset Configuration:\n"
    "  ┌────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "  │     x      │   sp1 (y)  │   sp2 (y)  │   sp3 (y)  │   sp4 (y)  │\n"
    "  ├────────────┼────────────┼────────────┼────────────┼────────────┤\n" );

  for ( unsigned i = 0; i < npts; ++i )
  {
    Y( i, 0 ) = sin( x_vals[i] );
    Y( i, 1 ) = cos( x_vals[i] );
    Y( i, 2 ) = exp( -0.1 * x_vals[i] );
    Y( i, 3 ) = log( 1 + x_vals[i] );

    fmt::print(
      "  │ {:10.3f} │ {:10.3f} │ {:10.3f} │ {:10.3f} │ {:10.3f} │\n",
      x_vals[i],
      Y( i, 0 ),
      Y( i, 1 ),
      Y( i, 2 ),
      Y( i, 3 ) );
  }
  fmt::print( "  └────────────┴────────────┴────────────┴────────────┴────────────┘\n" );

  // Derivative data for sp4 (hermite)
  vec_real_type & yp = Yp["sp4"].set_vec_real();
  for ( const auto & val : x_vals )
  {
    yp.emplace_back( 1.0 / ( 1.0 + val ) );  // derivative of log(1+x)
  }

  // Build SplineSet
  fmt::print( SPLINE_COLOR, "\n  Building SplineSet...\n" );
  SplineSet ss;
  ss.build( gc );

  fmt::print( SUCCESS_COLOR, "  ✓ SplineSet successfully built with {} splines\n", nspl );

  // ---- checks
  check( ss.num_splines() == static_cast<integer>( nspl ) && ss.num_points() == static_cast<integer>( npts ), "SplineSet from GC: sizes" );
  {
    bool ok = true;
    for ( unsigned j = 0; j < nspl; ++j )
    {
      string const h = std::format( "sp{}", j + 1 );
      ok             = ok && ss.header( static_cast<integer>( j ) ) == h && ss.get_position( h ) == static_cast<integer>( j );
    }
    for ( unsigned i = 0; i < npts; ++i ) ok = ok && ss.x_node( static_cast<integer>( i ) ) == x_vals[i];
    check( ok, "SplineSet from GC: headers, positions and x nodes" );
  }

  SplineType1D const tps[] = { SplineType1D::CUBIC, SplineType1D::AKIMA, SplineType1D::VANLEER, SplineType1D::HERMITE };
  {
    bool ok = true;
    for ( unsigned j = 0; j < nspl; ++j ) ok = ok && ss.get_spline( static_cast<integer>( j ) )->type() == tps[j];
    check( ok, "SplineSet from GC: spline types from the strings cubic, akima, vanleer, hermite" );
  }

  // interpolation of the data columns, Hermite derivatives, 1D splines built from the same columns
  vector<real_type> xv( x_vals, x_vals + npts ), yp4;
  vector<vector<real_type>> col( nspl, vector<real_type>( npts ) );
  for ( unsigned j = 0; j < nspl; ++j )
    for ( unsigned i = 0; i < npts; ++i ) col[j][i] = Y( i, j );
  for ( unsigned i = 0; i < npts; ++i ) yp4.push_back( 1.0 / ( 1.0 + x_vals[i] ) );

  {
    Worst w;
    for ( unsigned j = 0; j < nspl; ++j )
      for ( unsigned i = 0; i < npts; ++i )
        w.update( std::abs( ss( x_vals[i], static_cast<integer>( j ) ) - col[j][i] ), 1e-12 * ( 1 + std::abs( col[j][i] ) ), x_vals[i] );
    check_ratio( w.ratio, w.where, "SplineSet from GC: every column interpolates its data" );
  }
  {
    Worst w;
    for ( unsigned i = 0; i < npts; ++i )
      w.update( std::abs( ss.D( x_vals[i], 3 ) - yp4[i] ), 1e-12 * ( 1 + std::abs( yp4[i] ) ), x_vals[i] );
    check_ratio( w.ratio, w.where, "SplineSet from GC: Hermite spline has the given derivatives at the nodes" );
  }
  {
    // Hermite interpolation error: |f - s| <= max|f| h^4 / 384 on every interval, f = log(1+x), f = -6/(1+x)^4
    Worst w;
    for ( unsigned i = 0; i + 1 < npts; ++i )
    {
      real_type const h = x_vals[i + 1] - x_vals[i], M4 = 6 / ipow( 1 + x_vals[i], 4 );
      for ( int m = 0; m <= 20; ++m )
      {
        real_type const xe = x_vals[i] + h * m / 20;
        w.update( std::abs( ss( xe, 3 ) - std::log( 1 + xe ) ), M4 * ipow( h, 4 ) / 384 + 1e-13, xe );
      }
    }
    check_ratio( w.ratio, w.where, "SplineSet from GC: Hermite spline within the interpolation error bound of log(1+x)" );
  }

  CubicSpline   c1;
  AkimaSpline   a1;
  VanLeerSpline v1;
  Splines::HermiteSpline h1;
  c1.build( xv.data(), col[0].data(), static_cast<integer>( npts ) );
  a1.build( xv.data(), col[1].data(), static_cast<integer>( npts ) );
  v1.build( xv.data(), col[2].data(), static_cast<integer>( npts ) );
  h1.build( xv.data(), col[3].data(), yp4.data(), static_cast<integer>( npts ) );
  Spline const * S1[] = { &c1, &a1, &v1, &h1 };
  for ( unsigned j = 0; j < nspl; ++j )
  {
    Worst w;
    for ( unsigned i = 0; i + 1 < npts; ++i )
    {
      real_type const dx = x_vals[i + 1] - x_vals[i];
      for ( int m = 0; m <= 10; ++m )
      {
        real_type const xe = x_vals[i] + dx * m / 10;
        integer const   jj = static_cast<integer>( j );
        w.update( std::abs( ss( xe, jj ) - S1[j]->eval( xe ) ), 1e-13, xe );
        w.update( std::abs( ss.D( xe, jj ) - S1[j]->D( xe ) ), 1e-12 / dx, xe );
        w.update( std::abs( ss.DD( xe, jj ) - S1[j]->DD( xe ) ), 1e-11 / ( dx * dx ), xe );
      }
    }
    check_ratio( w.ratio, w.where, std::format( "SplineSet column sp{} = 1D spline built from the same column", j + 1 ) );
  }
}

// ============================================================================
// Main test runner
// ============================================================================

int main()
{
  // Banner
  fmt::print(
    fmt::emphasis::bold | fmt::fg( fmt::color::royal_blue ),
    "\n"
    "╔══════════════════════════════════════════════════════════════════╗\n"
    "║                 SPLINE LIBRARY TEST SUITE                        ║\n"
    "║                    Combined Version                              ║\n"
    "╚══════════════════════════════════════════════════════════════════╝\n\n" );

  // Test 2: Spline construction
  fmt::print(
    HEADER_COLOR,
    "\n"
    "┌────────────────────────────────────────────────────────────┐\n"
    "│                     TEST 1: Construction                   │\n"
    "└────────────────────────────────────────────────────────────┘\n" );

  CubicSpline    cs;
  AkimaSpline    ak;
  VanLeerSpline  vl;
  PchipSpline    pc;
  LinearSpline   ls;
  ConstantSpline csts;
  QuinticSpline  qs_cubic( Splines::Spline_sub_type::CUBIC );
  QuinticSpline  qs_akima( Splines::Spline_sub_type::AKIMA );
  QuinticSpline  qs_vanleer( Splines::Spline_sub_type::VANLEER );
  QuinticSpline  qs_pchip( Splines::Spline_sub_type::PCHIP );

  test_spline_construction( "Constant", csts );
  test_spline_construction( "Linear", ls );
  test_spline_construction( "Cubic", cs );
  test_spline_construction( "Akima", ak );
  test_spline_construction( "VanLeer", vl );
  test_spline_construction( "Pchip", pc );
  test_spline_construction( "Quintic", qs_cubic );
  test_spline_construction( "Quintic_akima", qs_akima );
  test_spline_construction( "Quintic_vanleer", qs_vanleer );
  test_spline_construction( "Quintic_pchip", qs_pchip );

  // Test 2: AutoDiff spline evaluation
  fmt::print(
    HEADER_COLOR,
    "┌────────────────────────────────────────────────────────────┐\n"
    "│                     TEST 2: AutoDiff                       │\n"
    "└────────────────────────────────────────────────────────────┘\n" );

  test_autodiff_spline( "Constant", &csts );
  test_autodiff_spline( "Linear", &ls );
  test_autodiff_spline( "Cubic", &cs );
  test_autodiff_spline( "Akima", &ak );
  test_autodiff_spline( "VanLeer", &vl );
  test_autodiff_spline( "Pchip", &pc );
  test_autodiff_spline( "Quintic", &qs_cubic );
  test_autodiff_spline( "Quintic_akima", &qs_akima );
  test_autodiff_spline( "Quintic_vanleer", &qs_vanleer );
  test_autodiff_spline( "Quintic_pchip", &qs_pchip );

  // Test 3: SplineSet
  fmt::print(
    HEADER_COLOR,
    "\n"
    "┌────────────────────────────────────────────────────────────┐\n"
    "│                     TEST 3: SplineSet                      │\n"
    "└────────────────────────────────────────────────────────────┘\n" );

  test_spline_set();

  // Completion message
  fmt::print(
    SUCCESS_COLOR,
    "\n┌{0:─^{2}}┐\n"
    "│{1: ^{2}}│\n"
    "└{0:─^{2}}┘\n",
    "",
    "✓ ALL TESTS COMPLETED SUCCESSFULLY ✓",
    60 );

  fmt::print( "{} check(s), {} failure(s)\n", checks, fails );
  return fails ? 1 : 0;
}
