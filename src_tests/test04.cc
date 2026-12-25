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
#pragma clang diagnostic ignored "-Wc++98-compat-pedantic"
#pragma clang diagnostic ignored "-Wc++98-compat"
#pragma clang diagnostic ignored "-Wdocumentation-unknown-command"
#pragma clang diagnostic ignored "-Wglobal-constructors"
#pragma clang diagnostic ignored "-Wpoison-system-directories"
#pragma clang diagnostic ignored "-Wundefined-func-template"
#endif

#include "Splines.hh"
#include "Utils_fmt.hh"

#include <fstream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>

#ifdef __clang__
#pragma clang diagnostic ignored "-Wc++98-compat"
#endif

using namespace SplinesLoad;
using namespace std;
using Splines::integer;
using Splines::real_type;

// Test problem for Akima interpolation
// Ref. : Hiroshi Akima, Journal of the ACM, Vol. 17, No. 4, October 1970, pages 589-602.

static real_type xx0[] = { 0, 1, 2, 3, 4, 5, 5, 6, 7, 8, 9, 10 };
static real_type yy0[] = { 10, 10, 10, 10, 10, 10, 10, 10.5, 15, 50, 60, 85 };

static real_type xx1[] = { 0, 1, 3, 4, 6, 7, 7, 9, 10, 12, 13, 15 };
static real_type yy1[] = { 10, 10, 10, 10, 10, 10, 10, 10.5, 15, 50, 60, 85 };

static real_type xx2[] = { 0, 2, 3, 5, 6, 8, 8, 9, 11, 12, 14, 15 };
static real_type yy2[] = { 10, 10, 10, 10, 10, 10, 10, 10.5, 15, 50, 60, 85 };

// RPN 14
static real_type xx3[] = { 7.99, 8.09, 8.19, 8.7, 8.7, 9.2, 10, 12, 15, 20 };
static real_type yy3[] = { 0,        2.76429e-5, 4.37498e-2, 0.169183, 0.169183,
                           0.469428, 0.943740,   0.998636,   0.999919, 0.999994 };

// Titanium
static real_type xx4[] = { 595, 635, 695, 795, 855, 875, 875, 895, 915, 935, 985, 1035, 1075 };
static real_type yy4[] = { 0.644, 0.652, 0.644, 0.694, 0.907, 1.336, 1.336, 2.169, 1.598, 0.916, 0.607, 0.603, 0.608 };

// toolpath
static real_type xx5[] = { 0.11, 0.12, 0.15, 0.16 };
static real_type yy5[] = { 0.0003, 0.0003, 0.0004, 0.0004 };

static integer nn[] = { 12, 12, 12, 10, 13, 4 };

// ===========================================================================
// IMPROVED SUPPORT FUNCTIONS
// ===========================================================================

// Function for central finite differences
real_type finite_diff_central( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{ return ( ss( x + h, i ) - ss( x - h, i ) ) / ( 2 * h ); }

// Function for forward/backward finite differences
real_type finite_diff_forward( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{ return ( ss( x + h, i ) - ss( x, i ) ) / h; }

real_type finite_diff_backward( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{ return ( ss( x, i ) - ss( x - h, i ) ) / h; }

// Adaptive finite difference function
real_type finite_diff_adaptive(
  SplineSet const & ss,
  real_type         x,
  integer           i,
  real_type         xmin,
  real_type         xmax,
  real_type         h = 1e-6 )
{
  if ( x <= xmin + h ) { return finite_diff_forward( ss, x, i, h ); }
  else if ( x >= xmax - h ) { return finite_diff_backward( ss, x, i, h ); }
  else
  {
    return finite_diff_central( ss, x, i, h );
  }
}

// Compute error robustly
pair<real_type, real_type> compute_error( real_type exact, real_type approx, real_type abs_tol = 1e-12 )
{
  real_type abs_err = abs( exact - approx );
  real_type rel_err = 0.0;

  if ( abs( exact ) < abs_tol && abs( approx ) < abs_tol ) { rel_err = 0.0; }
  else
  {
    real_type denom = max( abs( exact ), abs( approx ) );
    if ( denom > abs_tol ) { rel_err = 100.0 * abs_err / denom; }
    else
    {
      rel_err = ( abs_err > abs_tol ) ? 100.0 : 0.0;
    }
  }

  return make_pair( abs_err, min( rel_err, 100.0 ) );
}

// ===========================================================================
// TABLE FUNCTIONS
// ===========================================================================

void print_table_header( vector<string> const & headers )
{
  fmt::print( "┌{}", fmt::format( "{:─^{}}", "", 12 ) );
  for ( size_t i = 1; i < headers.size() - 1; ++i ) { fmt::print( "┬{}", fmt::format( "{:─^{}}", "", 16 ) ); }
  fmt::print( "┬{:─^{}}┐\n", "", 25 );

  fmt::print( "│{:^12}", headers[0] );
  for ( size_t i = 1; i < headers.size() - 1; ++i ) { fmt::print( "│{:^16}", headers[i] ); }
  fmt::print( "│{:^25}│\n", headers.back() );

  fmt::print( "├{}", fmt::format( "{:─^{}}", "", 12 ) );
  for ( size_t i = 1; i < headers.size() - 1; ++i ) { fmt::print( "┼{}", fmt::format( "{:─^{}}", "", 16 ) ); }
  fmt::print( "┼{:─^{}}┤\n", "", 25 );
}

template <typename COLOR> void print_table_row( vector<string> const & values, COLOR color )
{
  size_t i = 0;
  fmt::print( "│{:^12}", values[i] );
  for ( ++i; i < values.size() - 2; ++i ) { fmt::print( "│{:^16}", values[i] ); }
  fmt::print( "│" );
  fmt::print( fg( color ), "{:^16}", values[i] );
  fmt::print( "│{:^25}│\n", values.back() );
}

void print_table_footer( size_t ncols )
{
  fmt::print( "└{}", fmt::format( "{:─^{}}", "", 12 ) );
  for ( size_t i = 1; i < ncols - 1; ++i ) { fmt::print( "┴{}", fmt::format( "{:─^{}}", "", 16 ) ); }
  fmt::print( "┴{:─^{}}┘\n", "", 25 );
}

// ===========================================================================
// CHECKS (pass/fail bookkeeping, same pattern as test21.cc)
// ===========================================================================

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

// k-th derivative (k=0 is the value) of spline s of the set
static real_type deriv_k( SplineSet const & ss, integer s, int k, real_type x )
{
  switch ( k )
  {
    case 0: return ss( x, s );
    case 1: return ss.D( x, s );
    case 2: return ss.DD( x, s );
    default: return ss.DDD( x, s );
  }
}

// 5-point central difference of the (k-1)-th derivative: approximates the k-th derivative.
// It is exact (up to roundoff) when the (k-1)-th derivative is a polynomial of degree <= 4,
// i.e. for k >= 2 on every spline of degree <= 5 and for k = 1 on cubic/linear/constant ones;
// for quintic pieces the truncation error is 4 h^4 a (a = leading coefficient).
static real_type fd_of_lower( SplineSet const & ss, integer s, int k, real_type x, real_type h )
{
  return ( -deriv_k( ss, s, k - 1, x + 2 * h ) + 8 * deriv_k( ss, s, k - 1, x + h ) -
           8 * deriv_k( ss, s, k - 1, x - h ) + deriv_k( ss, s, k - 1, x - 2 * h ) ) /
         ( 12 * h );
}

// Class of continuity at the knots (highest continuous derivative) from the SplineType1D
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

static real_type max_abs( real_type const * y, integer n )
{
  real_type m = 0;
  for ( integer i = 0; i < n; ++i ) m = std::max( m, std::abs( y[i] ) );
  return m;
}

static real_type ipow( real_type dx, int k )
{
  real_type r = 1;
  for ( int i = 0; i < k; ++i ) r *= dx;
  return r;
}

// Rigorous checks on a SplineSet built from (x,y) with the 10 spline types of this test.
//  - interpolation at the nodes (constant spline: value of the interval on its left end)
//  - constant/linear spline: exact value inside the intervals
//  - D, DD, DDD against finite differences taken strictly inside ONE interval (a single polynomial)
//  - continuity of value/D/DD across the interior knots up to the class of the spline
static void rigorous_checks( SplineSet const & ss, string const & ds, real_type const * x, real_type const * y, integer n )
{
  real_type const ysc = max_abs( y, n );

  for ( integer s = 0; s < ss.num_splines(); ++s )
  {
    string const    nm = fmt::format( "{} [{}]", ss.header( s ), ds );
    SplineType1D    tp = ss.get_spline( s )->type();
    int const       cc = continuity_class( tp );

    // ---- interpolation at the nodes. Roundoff of the Hermite evaluation: a few eps * |y|, 1e-12 is generous.
    {
      Worst w;
      for ( integer i = 0; i < n; ++i )
      {
        if ( tp == SplineType1D::CONSTANT && i == n - 1 ) continue;
        w.update( std::abs( ss( x[i], s ) - y[i] ), 1e-12 * ysc, x[i] );
      }
      check_ratio( w.ratio, w.where, nm + " interpolates the nodes" );
    }

    // ---- exact behaviour of the lowest order splines inside the intervals
    if ( tp == SplineType1D::CONSTANT || tp == SplineType1D::LINEAR )
    {
      Worst w;
      for ( integer i = 0; i < n - 1; ++i )
      {
        real_type const dx = x[i + 1] - x[i];
        if ( dx <= 0 ) continue;
        for ( real_type f : { 0.1, 0.5, 0.9 } )
        {
          real_type const xe = x[i] + f * dx;
          real_type const ex = ( tp == SplineType1D::CONSTANT ) ? y[i] : y[i] + f * ( y[i + 1] - y[i] );
          w.update( std::abs( ss( xe, s ) - ex ), 1e-12 * ysc, xe );
          real_type const slope = ( tp == SplineType1D::CONSTANT ) ? 0.0 : ( y[i + 1] - y[i] ) / dx;
          w.update( std::abs( ss.D( xe, s ) - slope ), 1e-10 * ysc / dx, xe );
          w.update( std::abs( ss.DD( xe, s ) ), 1e-10 * ysc / ( dx * dx ), xe );
          w.update( std::abs( ss.DDD( xe, s ) ), 1e-10 * ysc / ( dx * dx * dx ), xe );
        }
      }
      check_ratio( w.ratio, w.where, nm + " exact value, D, DD, DDD inside the intervals" );
    }

    // ---- D, DD, DDD against 5-point FD of the lower derivative inside every non degenerate interval.
    // h = dx/200 keeps the stencil (+-2h) at 1% of the interval, away from the knots.
    // Truncation (quintic eval only): 4 h^4 a <~ 1e-7 ysc/dx.  Roundoff: ~ 4 eps |f_{k-1}| / h << 1e-6 ysc/dx^k.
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
          real_type const xe  = x[i] + f * dx;
          real_type const ref = fd_of_lower( ss, s, k, xe, h );
          w.update( std::abs( deriv_k( ss, s, k, xe ) - ref ), 1e-6 * ysc / ipow( dx, k ), xe );
        }
      }
      check_ratio( w.ratio, w.where, nm + fmt::format( " derivative of order {} vs finite differences", k ) );
    }

    // ---- continuity across the interior knots (both adjacent intervals non degenerate)
    // jump of the j-th derivative <= 2 delta |(j+1)-th derivative| ~ 2e-9 C ysc / dx^(j+1)-ish, tolerance 1e-7.
    for ( int j = 0; j <= cc && j <= 2; ++j )
    {
      Worst w;
      for ( integer i = 1; i < n - 1; ++i )
      {
        real_type const dl = x[i] - x[i - 1], dr = x[i + 1] - x[i];
        if ( dl <= 0 || dr <= 0 ) continue;
        real_type const dm    = std::min( dl, dr );
        real_type const delta = 1e-9 * dm;
        real_type const jump  = std::abs( deriv_k( ss, s, j, x[i] + delta ) - deriv_k( ss, s, j, x[i] - delta ) );
        w.update( jump, 1e-7 * ysc / ipow( dm, j ), x[i] );
      }
      check_ratio( w.ratio, w.where, nm + fmt::format( " derivative {} is continuous at the knots", j ) );
    }
  }
}

// Exact reproduction of polynomials: data sampled from p(t), t in [-1,1] along the x grid.
//  linear data -> LINEAR, CUBIC, AKIMA, VANLEER, PCHIP and the QUINTIC family reproduce it (value, D, DD)
//  quadratic data -> CUBIC (the end conditions are exact for quadratics with >= 3 points)
//  cubic data -> CUBIC with >= 5 points (the 4/5-point end conditions are exact for cubics)
static void reproduction_checks( string const & ds, real_type const * x, integer n )
{
  real_type const xm = ( x[0] + x[n - 1] ) / 2, L = ( x[n - 1] - x[0] ) / 2;

  auto poly = [&]( int deg, real_type xx, int der ) -> real_type
  {
    // p(t) = 2 + 3 t - 4 t^2 + 5 t^3,  truncated at the requested degree
    real_type const t = ( xx - xm ) / L;
    real_type const c[4] = { 2, 3, -4, 5 };
    real_type v = 0;
    for ( int p = der; p <= deg; ++p )
    {
      real_type fall = 1;
      for ( int q = 0; q < der; ++q ) fall *= real_type( p - q );
      real_type tp = 1;
      for ( int q = 0; q < p - der; ++q ) tp *= t;
      v += c[p] * fall * tp;
    }
    return v / ipow( L, der );
  };

  char const *         hdr[] = { "SPLINE_CONSTANT", "SPLINE_LINEAR",  "SPLINE_CUBIC",    "SPLINE_AKIMA",  "SPLINE_VANLEER",
                                 "SPLINE_PCHIP",    "QUINTIC_CUBIC",  "QUINTIC_AKIMA",   "QUINTIC_VANLEER", "QUINTIC_PCHIP" };
  SplineType1D const   typ[] = { SplineType1D::CONSTANT, SplineType1D::LINEAR,       SplineType1D::CUBIC,
                                 SplineType1D::AKIMA,    SplineType1D::VANLEER,      SplineType1D::PCHIP,
                                 SplineType1D::QUINTIC_CUBIC, SplineType1D::QUINTIC_AKIMA,
                                 SplineType1D::QUINTIC_VANLEER, SplineType1D::QUINTIC_PCHIP };

  // shortest run of strictly increasing nodes (the splines are built separately between duplicated knots)
  integer minseg = n, run = 1;
  for ( integer i = 1; i < n; ++i )
  {
    if ( x[i] > x[i - 1] ) ++run;
    else
    {
      minseg = std::min( minseg, run );
      run    = 1;
    }
  }
  minseg = std::min( minseg, run );

  for ( int deg = 1; deg <= 3; ++deg )
  {
    if ( deg == 3 && minseg < 5 ) continue;  // 4-point end condition is exact only up to quadratics when n = 4
    if ( deg == 2 && minseg < 3 ) continue;

    vector<real_type> yv( static_cast<size_t>( n ) );
    for ( integer i = 0; i < n; ++i ) yv[static_cast<size_t>( i )] = poly( deg, x[i], 0 );
    vector<real_type const *> Y( 10, yv.data() );
    SplineSet                 pr;
    pr.build( 10, n, hdr, typ, x, Y.data() );

    for ( integer s = 1; s < 10; ++s )  // 0 is the constant spline
    {
      SplineType1D const tp = typ[s];
      if ( deg > 1 && tp != SplineType1D::CUBIC ) continue;

      Worst w;
      for ( integer i = 0; i < n - 1; ++i )
      {
        real_type const dx = x[i + 1] - x[i];
        if ( dx <= 0 ) continue;
        for ( real_type f : { 0.0, 0.3, 0.5, 0.9 } )
        {
          real_type const xe = x[i] + f * dx;
          // values: tolerance 1e-9 * |p| scale (ysc ~ 14); derivatives scaled by 1/L
          w.update( std::abs( pr( xe, s ) - poly( deg, xe, 0 ) ), 1e-9 * 14, xe );
          w.update( std::abs( pr.D( xe, s ) - poly( deg, xe, 1 ) ), 1e-8 * 14 / L, xe );
          if ( tp != SplineType1D::LINEAR )
            w.update( std::abs( pr.DD( xe, s ) - poly( deg, xe, 2 ) ), 1e-7 * 14 / ( L * L ), xe );
        }
      }
      check_ratio( w.ratio, w.where, fmt::format( "{} [{}] reproduces polynomials of degree {}", hdr[s], ds, deg ) );
    }
  }
}

// Monotone data must give monotone interpolants for PCHIP (Fritsch-Carlson) and VANLEER (harmonic mean slopes,
// always inside the Fritsch-Carlson region). Akima is NOT guaranteed to be monotone, so it is not tested here.
static void monotone_checks( SplineSet const & ss, string const & ds, real_type const * x, real_type const * y, integer n )
{
  for ( integer i = 0; i + 1 < n; ++i )
    if ( y[i + 1] < y[i] ) return;  // data are not monotone
  real_type const ysc = max_abs( y, n );
  for ( integer s : { 5, 4 } )  // PCHIP, VANLEER
  {
    Worst w;
    for ( integer i = 0; i < n - 1; ++i )
    {
      real_type const dx = x[i + 1] - x[i];
      if ( dx <= 0 ) continue;
      real_type prev = ss( x[i], s );
      for ( int m = 1; m <= 50; ++m )
      {
        real_type const xe  = x[i] + dx * m / 50;
        real_type const cur = ss( xe, s );
        w.update( std::max( prev - cur, real_type( 0 ) ), 1e-12 * ysc, xe );
        w.update( std::max( -ss.D( xe, s ), real_type( 0 ) ), 1e-10 * ysc / dx, xe );
        prev = cur;
      }
    }
    check_ratio( w.ratio, w.where, fmt::format( "{} [{}] preserves monotone data", ss.header( s ), ds ) );
  }
}


// At a duplicated knot (same y on both copies) the interpolant must be continuous (derivatives may jump):
// |s(x+delta) - s(x-delta)| <= 2 delta |s'| ~ 2e-9 * ysc * C, tolerance 1e-7 ysc.  Skips the constant spline.
static void duplicate_knot_checks( SplineSet const & ss, string const & ds, real_type const * x, real_type const * y, integer n )
{
  real_type const ysc = max_abs( y, n );
  for ( integer s = 0; s < ss.num_splines(); ++s )
  {
    if ( ss.get_spline( s )->type() == SplineType1D::CONSTANT ) continue;
    Worst w;
    integer ngroups = 0;
    for ( integer i = 0; i + 1 < n; ++i )
    {
      if ( !( x[i] == x[i + 1] ) || ( i > 0 && x[i - 1] == x[i] ) ) continue;  // first copy of a duplicated knot
      integer k = i + 1;
      while ( k + 1 < n && x[k + 1] == x[i] ) ++k;
      if ( i == 0 || k == n - 1 ) continue;  // duplicated end point: nothing on one side
      ++ngroups;
      real_type const dm    = std::min( x[i] - x[i - 1], x[k + 1] - x[k] );
      real_type const delta = 1e-9 * dm;
      w.update( std::abs( ss( x[i] + delta, s ) - ss( x[i] - delta, s ) ), 1e-7 * ysc, x[i] );
      w.update( std::abs( ss( x[i], s ) - y[i] ), 1e-12 * ysc, x[i] );
    }
    if ( ngroups > 0 )
      check_ratio( w.ratio, w.where, fmt::format( "{} [{}] is continuous at the duplicated knots", ss.header( s ), ds ) );
  }
}

// ===========================================================================
// DUPLICATE KNOT HANDLING
// ===========================================================================

bool is_duplicate_knot( real_type const * xx, integer npts, real_type x, integer & first_index, real_type eps = 1e-12 )
{
  first_index   = -1;
  integer count = 0;
  for ( integer i = 0; i < npts; ++i )
  {
    if ( abs( xx[i] - x ) < eps )
    {
      if ( first_index == -1 ) first_index = i;
      ++count;
      if ( count > 1 ) return true;
    }
  }
  return false;
}

bool too_close_to_duplicate( real_type const * xx, integer npts, real_type x, real_type safety_margin = 1e-4 )
{
  for ( integer i = 0; i < npts; ++i )
  {
    if ( i > 0 && abs( xx[i] - xx[i - 1] ) < 1e-12 )
    {
      if ( abs( x - xx[i] ) < safety_margin ) { return true; }
    }
  }
  return false;
}

bool is_near_knot( real_type x, real_type const * knots, integer n, real_type eps = 1e-10 )
{
  for ( integer i = 0; i < n; ++i )
  {
    if ( abs( x - knots[i] ) <= eps ) return true;
  }
  return false;
}

bool is_spline_differentiable_at_knots( string const & spline_name )
{ return !( spline_name == "CONSTANT" || spline_name == "LINEAR" ); }

// ===========================================================================
// MAIN FUNCTION
// ===========================================================================

int main()
{
  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n"
    "╔══════════════════════════════════════════════════════════╗\n"
    "║                         TEST N.4                         ║\n"
    "║                  (with duplicate knots)                  ║\n"
    "╚══════════════════════════════════════════════════════════╝\n\n" );

  SplineSet ss;
  ofstream  file, file_D;

  // Configuration parameters
  const real_type h_fd           = 1e-6;
  const real_type abs_tol        = 1e-8;
  const real_type rel_tol        = 1e-4;
  const real_type knot_tolerance = 1e-10;

  for ( integer k = 0; k < 6; ++k )
  {
    real_type const * xx{ nullptr };
    real_type const * yy{ nullptr };
    string            dataset_name;
    switch ( k )
    {
      case 0:
        xx           = xx0;
        yy           = yy0;
        dataset_name = "Akima Test 0 (with duplicate)";
        break;
      case 1:
        xx           = xx1;
        yy           = yy1;
        dataset_name = "Akima Test 1 (with duplicate)";
        break;
      case 2:
        xx           = xx2;
        yy           = yy2;
        dataset_name = "Akima Test 2 (with duplicate)";
        break;
      case 3:
        xx           = xx3;
        yy           = yy3;
        dataset_name = "RPN 14 (with duplicate)";
        break;
      case 4:
        xx           = xx4;
        yy           = yy4;
        dataset_name = "Titanium (with duplicate)";
        break;
      case 5:
        xx           = xx5;
        yy           = yy5;
        dataset_name = "Toolpath";
        break;
    }

    fmt::print(
      fg( fmt::color::yellow ) | fmt::emphasis::bold,
      "\n"
      "┌──────────────────────────────────────────────────────────┐\n"
      "│ Dataset {}: {:45} │\n"
      "└──────────────────────────────────────────────────────────┘\n",
      k,
      dataset_name );

    string const fname{ fmt::format( "out/SplineSet{}.txt", k ) };
    file.open( fname.data() );

    string const fname_D{ fmt::format( "out/SplineSet{}_D.txt", k ) };
    file_D.open( fname_D.data() );

    real_type const xmin{ xx[0] };
    real_type const xmax{ xx[nn[k] - 1] };
    integer const   npts{ nn[k] };

    // Define 10 splines including all quintic subtypes
    constexpr integer nspl      = 10;
    char const *      headers[] = { "CONSTANT", "LINEAR",        "CUBIC",         "AKIMA",           "VANLEER",
                                    "PCHIP",    "QUINTIC_CUBIC", "QUINTIC_AKIMA", "QUINTIC_VANLEER", "QUINTIC_PCHIP" };

    SplineType1D const stype[] = { SplineType1D::CONSTANT,        SplineType1D::LINEAR,
                                   SplineType1D::CUBIC,           SplineType1D::AKIMA,
                                   SplineType1D::VANLEER,         SplineType1D::PCHIP,
                                   SplineType1D::QUINTIC_CUBIC,   SplineType1D::QUINTIC_AKIMA,
                                   SplineType1D::QUINTIC_VANLEER, SplineType1D::QUINTIC_PCHIP };

    // Prepare data for all splines
    vector<real_type const *> Y( nspl );
    for ( integer i = 0; i < nspl; ++i ) Y[i] = yy;

    // Build spline set
    ss.build( nspl, npts, headers, stype, xx, Y.data() );

    // Rigorous pass/fail checks (the tables below are informative only)
    rigorous_checks( ss, dataset_name, xx, yy, npts );
    duplicate_knot_checks( ss, dataset_name, xx, yy, npts );
    monotone_checks( ss, dataset_name, xx, yy, npts );
    reproduction_checks( dataset_name, xx, npts );

    // Write spline values file
    file << "x";
    for ( integer i = 0; i < nspl; ++i ) file << '\t' << ss.header( i );
    file << '\n';
    for ( real_type x{ xmin }; x <= xmax; x += ( xmax - xmin ) / 1000 )
    {
      file << x;
      for ( integer i = 0; i < nspl; ++i ) file << '\t' << ss( x, i );
      file << '\n';
    }
    file.close();

    // Write spline derivatives file
    file_D << "x";
    for ( integer i = 0; i < nspl; ++i ) file_D << '\t' << ss.header( i );
    file_D << '\n';
    for ( real_type x{ xmin }; x <= xmax; x += ( xmax - xmin ) / 1000 )
    {
      file_D << x;
      for ( integer i = 0; i < nspl; ++i ) file_D << '\t' << ss.D( x, i );
      file_D << '\n';
    }
    file_D.close();

    // ========== DERIVATIVE CHECK WITH FINITE DIFFERENCES ==========

    // Identify valid intervals (where x[i] != x[i+1])
    vector<pair<real_type, real_type>> valid_intervals;
    for ( integer i = 0; i < npts - 1; ++i )
    {
      if ( abs( xx[i + 1] - xx[i] ) > 1e-12 ) { valid_intervals.emplace_back( xx[i], xx[i + 1] ); }
    }

    // Generate test points in valid intervals
    vector<real_type> test_points;
    for ( const auto & interval : valid_intervals )
    {
      real_type x1 = interval.first;
      real_type x2 = interval.second;
      real_type dx = ( x2 - x1 ) / 10.0;

      for ( integer j = 1; j < 10; ++j )
      {
        real_type x = x1 + j * dx;
        test_points.push_back( x );
      }
    }

    // Add single knots (not duplicates) if not too close to duplicates
    for ( integer i = 0; i < npts; ++i )
    {
      integer first_index;
      if ( !is_duplicate_knot( xx, npts, xx[i], first_index ) && !too_close_to_duplicate( xx, npts, xx[i] ) )
      {
        test_points.push_back( xx[i] );
      }
    }

    // Sort and remove approximate duplicates
    sort( test_points.begin(), test_points.end() );
    test_points.erase(
      unique( test_points.begin(), test_points.end(), []( real_type a, real_type b ) { return abs( a - b ) < 1e-12; } ),
      test_points.end() );

    // Table for derivative check
    fmt::print(
      fg( fmt::color::green ),
      "\nDerivative check - Dataset {} ({} valid test points)\n",
      k,
      test_points.size() );

    vector<string> table_headers = { "x", "Spline", "D(x)", "FinDiff", "AbsErr", "Note" };
    print_table_header( table_headers );

    integer total_points_tested = 0;
    integer points_with_error   = 0;
    integer points_skipped      = 0;

    for ( integer spline_idx = 0; spline_idx < nspl; ++spline_idx )
    {
      string spline_name    = string( ss.header( spline_idx ) );
      bool   differentiable = is_spline_differentiable_at_knots( spline_name );

      for ( size_t pt_idx = 0; pt_idx < test_points.size(); ++pt_idx )
      {
        real_type x = test_points[pt_idx];

        // Check for duplicate knots
        integer first_index;
        bool    is_dup_knot = is_duplicate_knot( xx, npts, x, first_index );
        bool    is_knot     = is_near_knot( x, xx, npts, knot_tolerance );

        // Skip duplicate knots and points too close to them
        if ( is_dup_knot || too_close_to_duplicate( xx, npts, x ) )
        {
          ++points_skipped;
          continue;
        }

        // Skip non-differentiable splines at knots
        if ( !differentiable && is_knot )
        {
          ++points_skipped;
          continue;
        }

        // Calculate spline derivative
        real_type D_spline = ss.D( x, spline_idx );

        // Calculate finite difference derivative
        real_type D_fd;
        string    note = is_knot ? "knot" : "interior";

        try
        {
          D_fd = finite_diff_adaptive( ss, x, spline_idx, xmin, xmax, h_fd );
        }
        catch ( ... )
        {
          if ( x <= xmin + h_fd ) { D_fd = finite_diff_forward( ss, x, spline_idx, h_fd ); }
          else if ( x >= xmax - h_fd ) { D_fd = finite_diff_backward( ss, x, spline_idx, h_fd ); }
          else
          {
            D_fd = finite_diff_central( ss, x, spline_idx, h_fd );
          }
        }

        // Calculate error
        auto [abs_err, rel_err] = compute_error( D_spline, D_fd, abs_tol );

        ++total_points_tested;
        // informational only: knot-straddling FD is not accurate for C1-only splines (see rigorous_checks())
        if ( abs_err > abs_tol && rel_err > rel_tol ) ++points_with_error;

        // Print only: knots, significant errors, or sampled points
        bool should_print = ( is_knot || abs_err > abs_tol || pt_idx % 5 == 0 );

        if ( should_print )
        {
          vector<string> row_values = { fmt::format( "{:.6f}", x ),        spline_name,
                                        fmt::format( "{:.6e}", D_spline ), fmt::format( "{:.6e}", D_fd ),
                                        fmt::format( "{:.2e}", abs_err ),  note };

          // Color coding based on absolute error
          fmt::color color_code;
          if ( abs_err < abs_tol || rel_err < rel_tol ) { color_code = fmt::color::green; }
          else if ( abs_err < 10.0 * abs_tol && rel_err < 10.0 * rel_tol ) { color_code = fmt::color::yellow; }
          else
          {
            color_code = fmt::color::red;
          }

          print_table_row( row_values, color_code );
        }
      }

      // Separator between different splines
      if ( spline_idx < nspl - 1 )
      {
        fmt::print(
          "├{}┼{}┼{}┼{}┼{}┼{}┤\n",
          fmt::format( "{:─^{}}", "", 12 ),
          fmt::format( "{:─^{}}", "", 16 ),
          fmt::format( "{:─^{}}", "", 16 ),
          fmt::format( "{:─^{}}", "", 16 ),
          fmt::format( "{:─^{}}", "", 16 ),
          fmt::format( "{:─^{}}", "", 25 ) );
      }
    }

    print_table_footer( table_headers.size() );

    // Statistics
    fmt::print(
      fg( fmt::color::blue ),
      "\n📊 Statistics Dataset {}:\n"
      "   • Valid test points: {}\n"
      "   • Skipped points: {}\n"
      "   • Points with error > tolerance: {} ({:.1f}%)\n\n",
      k,
      total_points_tested,
      points_skipped,
      points_with_error,
      total_points_tested > 0 ? 100.0 * points_with_error / total_points_tested : 0.0 );
  }

  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n"
    "╔══════════════════════════════════════════════════════════╗\n"
    "║                    ALL TESTS COMPLETED                   ║\n"
    "╚══════════════════════════════════════════════════════════╝\n\n" );

  fmt::print( "{} check(s), {} failure(s)\n", checks, fails );
  return fails ? 1 : 0;
}
