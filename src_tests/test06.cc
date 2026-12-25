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
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

#include "Splines.hh"
#include "Utils_fmt.hh"

#include <GenericContainer/GenericContainer.hh>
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

// monotone
static real_type xx[] = { 0, 0.9, 2.1, 3, 4.5 };
static real_type yy[] = { 0, 1, 1.99, 2.0, 2.1 };

static integer npt = 5;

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


// Inverse evaluation eval2(spl, y, x, vals): x solves spline_spl(x) = y and vals[i] = spline_i(x).
// Checked properties (all independent of the root finder):
//  - is_monotone(s) > 0 implies a nondecreasing spline; LINEAR, VANLEER and PCHIP on increasing data must be flagged
//  - spline_s(x(y)) = y within 1e-9 |y|max, x(y) nondecreasing, x inside the range, x(y_i) = x_i (strictly increasing spline)
//  - eval2_D / eval2_DD / eval2_DDD against the inverse function theorem applied to the forward derivatives
static void inverse_checks( SplineSet const & ss, string const & ds, real_type const * x, real_type const * y, integer n )
{
  real_type const ysc = max_abs( y, n ), xr = x[n - 1] - x[0];
  integer const   ns  = ss.num_splines();
  real_type       val[16], valD[16];

  for ( integer s = 1; s < ns; ++s )  // 0 is the constant spline: not invertible
  {
    string const nm   = fmt::format( "{} [{}]", ss.header( s ), ds );
    int const    mono = ss.is_monotone( s );

    // classification versus brute force sampling
    bool sampled_nondecreasing = true;
    for ( integer i = 0; i < n - 1; ++i )
    {
      real_type prev = ss( x[i], s );
      for ( int m = 1; m <= 100; ++m )
      {
        real_type const cur = ss( x[i] + ( x[i + 1] - x[i] ) * m / 100, s );
        if ( cur < prev - 1e-12 * ysc ) sampled_nondecreasing = false;
        prev = cur;
      }
    }
    if ( mono > 0 ) check( sampled_nondecreasing, ( nm + " is_monotone() > 0 implies a nondecreasing spline" ).c_str() );
    if ( s == 1 || s == 4 || s == 5 )  // LINEAR, VANLEER, PCHIP
      check( mono > 0, ( nm + " is flagged monotone on increasing data" ).c_str() );
    if ( mono <= 0 ) continue;

    // round trip
    {
      Worst w_rt, w_rng, w_node, w_inc;
      real_type xprev = x[0];
      for ( integer i = 0; i < n - 1; ++i )
        for ( int m = 0; m < 20; ++m )
        {
          real_type const yq = y[i] + ( y[i + 1] - y[i] ) * m / 20;
          real_type       xq = 0;
          ss.eval2( s, yq, xq, val );
          w_rt.update( std::abs( val[s] - yq ), 1e-9 * ysc, yq );
          w_rng.update( std::max( { x[0] - xq, xq - x[n - 1], real_type( 0 ) } ), 1e-12 * xr, yq );
          w_inc.update( std::max( xprev - xq, real_type( 0 ) ), 1e-9 * xr, yq );
          xprev = xq;
          if ( m == 0 ) w_node.update( std::abs( xq - x[i] ), 1e-9 * xr, yq );
        }
      real_type xq = 0;
      ss.eval2( s, y[n - 1], xq, val );
      w_node.update( std::abs( xq - x[n - 1] ), 1e-9 * xr, y[n - 1] );
      w_rt.update( std::abs( val[s] - y[n - 1] ), 1e-9 * ysc, y[n - 1] );
      check_ratio( w_rt.ratio, w_rt.where, nm + " inverse: spline(x(y)) = y" );
      check_ratio( w_rng.ratio, w_rng.where, nm + " inverse: x(y) inside the range" );
      check_ratio( w_inc.ratio, w_inc.where, nm + " inverse: x(y) is nondecreasing" );
      check_ratio( w_node.ratio, w_node.where, nm + " inverse: x(y_i) = x_i" );
    }

    // chain rule derivatives. With g(y) = S_i(x(y)) and s the independent spline (inverse function theorem):
    //   g'   = S_i1 / s1
    //   g''  = (S_i2 s1 - S_i1 s2) / s1^3
    //   g''' = (S_i3 s1 - S_i1 s3) / s1^4 - 3 (S_i2 s1 - S_i1 s2) s2 / s1^5
    // (Sk = k-th derivative at x(y)). Both sides use the x returned by the solver, so the check is not polluted
    // by the root finder accuracy: only the formulas are tested.
    // Tolerance 1e-10 times the sum of the magnitudes of the terms (cancellation safe).
    for ( int k = 1; k <= 3; ++k )
    {
      Worst w;
      for ( integer j = 0; j < n - 1; ++j )
      {
        real_type const dx = x[j + 1] - x[j];
        for ( real_type f : { 0.1, 0.3, 0.5, 0.7, 0.9 } )
        {
          real_type const xc = x[j] + f * dx, yc = ss( xc, s );
          if ( !( ss.D( xc, s ) > 0 ) ) continue;
          real_type xq = 0;
          if ( k == 1 ) ss.eval2_D( s, yc, xq, valD );
          else if ( k == 2 ) ss.eval2_DD( s, yc, xq, valD );
          else ss.eval2_DDD( s, yc, xq, valD );
          real_type const s1 = ss.D( xq, s ), s2 = ss.DD( xq, s ), s3 = ss.DDD( xq, s );
          for ( integer i = 0; i < ns; ++i )
          {
            real_type const a1 = ss.D( xq, i ), a2 = ss.DD( xq, i ), a3 = ss.DDD( xq, i );
            real_type       ref, scale;
            if ( k == 1 )
            {
              ref   = a1 / s1;
              scale = std::abs( ref );
            }
            else if ( k == 2 )
            {
              real_type const t1 = a2 * s1, t2 = a1 * s2, d3 = s1 * s1 * s1;
              ref   = ( t1 - t2 ) / d3;
              scale = ( std::abs( t1 ) + std::abs( t2 ) ) / std::abs( d3 );
            }
            else
            {
              real_type const t1 = a3 * s1, t2 = a1 * s3, t3 = a2 * s1, t4 = a1 * s2;
              real_type const d4 = s1 * s1 * s1 * s1, d5 = d4 * s1;
              ref   = ( t1 - t2 ) / d4 - 3 * ( t3 - t4 ) * s2 / d5;
              scale = ( std::abs( t1 ) + std::abs( t2 ) ) / d4 +
                      3 * ( std::abs( t3 ) + std::abs( t4 ) ) * std::abs( s2 ) / std::abs( d5 );
            }
            w.update( std::abs( valD[i] - ref ), 1e-10 * scale + 1e-14, yc );
          }
        }
      }
      check_ratio( w.ratio, w.where, nm + fmt::format( " inverse: eval2 derivative of order {} follows the inverse function rule", k ) );
    }
  }
}


// SplineSet built from a GenericContainer must be the same as the 1D splines built from the same columns.
// Same algorithm and same data: the values agree to a few ulp; D, DD, DDD scale with 1/dx^k.
static void consistency_checks( SplineSet const & ss, real_type const * x, real_type const * y, integer n )
{
  real_type const ysc = max_abs( y, n );

  ConstantSpline c1;
  LinearSpline   l1;
  CubicSpline    cu;
  AkimaSpline    ak;
  VanLeerSpline  vl;
  PchipSpline    pc;
  QuinticSpline  qp( Splines::Spline_sub_type::PCHIP );
  Spline *       S1[] = { &c1, &l1, &cu, &ak, &vl, &pc, &qp };

  check( ss.num_splines() == 7, "SplineSet from GC has 7 splines" );
  check( ss.num_points() == n, "SplineSet from GC has the right number of nodes" );
  {
    bool ok = true;
    for ( integer i = 0; i < n; ++i ) ok = ok && ss.x_node( i ) == x[i];
    check( ok, "SplineSet from GC has the x nodes of xdata" );
  }

  for ( integer s = 0; s < 7; ++s )
  {
    S1[s]->build( x, y, n );
    string const nm = fmt::format( "SplineSet '{}' vs 1D spline {}", ss.header( s ), S1[s]->type_name() );
    check( ss.get_position( ss.header( s ) ) == s, ( nm + ": get_position(header) = index" ).c_str() );
    check( ss.get_spline( s )->type() == S1[s]->type(), ( nm + ": same spline type" ).c_str() );
    for ( int k = 0; k <= 3; ++k )
    {
      Worst w;
      for ( integer i = 0; i < n - 1; ++i )
      {
        real_type const dx = x[i + 1] - x[i];
        for ( int m = 0; m <= 20; ++m )
        {
          real_type const xe = x[i] + dx * m / 20;
          real_type       a, b;
          switch ( k )
          {
            case 0: a = ss( xe, s ); b = S1[s]->eval( xe ); break;
            case 1: a = ss.D( xe, s ); b = S1[s]->D( xe ); break;
            case 2: a = ss.DD( xe, s ); b = S1[s]->DD( xe ); break;
            default: a = ss.DDD( xe, s ); b = S1[s]->DDD( xe ); break;
          }
          w.update( std::abs( a - b ), 1e-13 * ysc / ipow( dx, k ), xe );
        }
      }
      check_ratio( w.ratio, w.where, nm + fmt::format( ": derivative of order {} agree", k ) );
    }
  }
}

// Function for central finite differences
real_type finite_diff_central( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{ return ( ss( x + h, i ) - ss( x - h, i ) ) / ( 2 * h ); }

// Function for forward/backward finite differences
real_type finite_diff_forward( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{
  real_type si   = ss( x, i );
  real_type hh   = h * 0.5;
  real_type D_h  = ( ss( x + h, i ) - si ) / h;
  real_type D_h2 = ( ss( x + hh, i ) - si ) / hh;
  return 2.0 * D_h2 - D_h;
}

real_type finite_diff_backward( SplineSet const & ss, real_type x, integer i, real_type h = 1e-6 )
{
  real_type si   = ss( x, i );
  real_type hh   = h * 0.5;
  real_type D_h  = ( si - ss( x - h, i ) ) / h;
  real_type D_h2 = ( si - ss( x - hh, i ) ) / hh;
  return 2.0 * D_h2 - D_h;
}

// Print table with Unicode borders and colors
void print_table_header( vector<string> const & headers )
{
  // Top line
  fmt::print( "┌{}", fmt::format( "{:─^{}}", "", 12 ) );
  for ( size_t i = 1; i < headers.size() - 1; ++i ) { fmt::print( "┬{}", fmt::format( "{:─^{}}", "", 16 ) ); }
  fmt::print( "┬{:─^{}}┐\n", "", 25 );

  // Headers
  fmt::print( "│{:^12}", headers[0] );
  for ( size_t i = 1; i < headers.size() - 1; ++i ) { fmt::print( "│{:^16}", headers[i] ); }
  fmt::print( "│{:^25}│\n", headers.back() );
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

// Check derivative for constant spline (should be 0 in interior)
void check_constant_spline_derivative(
  SplineSet const & ss,
  real_type         x,
  integer           spline_idx,
  real_type const * knots,
  integer           npts,
  real_type &       D_spline,
  real_type &       D_fd,
  string &          note )
{
  // For constant spline, derivative should be 0 everywhere except at knots (undefined)
  D_spline = ss.D( x, spline_idx );
  // D_fd was left uninitialized when x is a knot (the table then printed stack garbage, e.g. 3e-307, that changed
  // from run to run): the reference derivative of a piecewise constant function is 0 also there (one sided).
  D_fd = 0.0;

  // Check if x is exactly at a knot
  bool is_knot = false;
  for ( integer i = 0; i < npts; ++i )
  {
    if ( abs( knots[i] - x ) < 1e-12 )
    {
      is_knot = true;
      break;
    }
  }

  if ( is_knot )
  {
    // At knots, derivative of constant spline is undefined
    note = "knot (undefined)";
  }
  else
  {
    // In interior, derivative should be 0
    D_fd = 0.0;  // Expected derivative
    note = "interior (should be 0)";
  }
}

int main()
{
  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n"
    "╔══════════════════════════════════════════════════════════╗\n"
    "║                         TEST N.6                         ║\n"
    "║              (GenericContainer Spline Test)              ║\n"
    "╚══════════════════════════════════════════════════════════╝\n\n" );

  SplineSet ss;
  ofstream  file, file_D, fileR, fileR_D;

  file.open( "out/SplineSet.txt" );
  file_D.open( "out/SplineSet_D.txt" );
  fileR.open( "out/SplineSetR.txt" );
  fileR_D.open( "out/SplineSetR_D.txt" );

  real_type xmin = xx[0];
  real_type xmax = xx[npt - 1];

  integer   nspl = 7;
  integer   npts = npt;
  real_type val[7], val_D[7];

  char const * headers[] = { "constant", "linear", "cubic", "akima", "vanleer", "pchip", "quintic_pchip" };

  real_type const * Y[] = { yy, yy, yy, yy, yy, yy, yy, yy };

  GC::GenericContainer gc;

  GC::vec_string_type & t    = gc["spline_type"].set_vec_string();
  GC::vec_string_type & hvec = gc["headers"].set_vec_string();  // Changed name from h to hvec
  t.resize( static_cast<size_t>( nspl ) );
  hvec.resize( static_cast<size_t>( nspl ) );
  std::copy_n( headers, nspl, hvec.begin() );
  std::copy_n( headers, nspl, t.begin() );

  GC::vector_type & data = gc["ydata"].set_vector();
  data.resize( static_cast<size_t>( nspl ) );
  for ( integer i = 0; i < nspl; ++i )
  {
    GC::GenericContainer & di = data[i];
    GC::vec_real_type &    v  = di.set_vec_real();
    if ( i == 0 )
    {
      // constant spline has 1 less point
      v.resize( static_cast<size_t>( npts - 1 ) );
      std::copy_n( Y[i], npts - 1, v.begin() );
    }
    else
    {
      v.resize( static_cast<size_t>( npts ) );
      std::copy_n( Y[i], npts, v.begin() );
    }
  }

  GC::vec_real_type & xdata = gc["xdata"].set_vec_real();
  xdata.resize( static_cast<size_t>( npts ) );
  std::copy_n( xx, npts, xdata.begin() );

  fmt::print( fg( fmt::color::yellow ), "\nGenericContainer data structure:\n" );
  gc.print( cout );

  ss.build( gc );  // nspl, npts, headers, stype, xx, Y, Yp );

  // Rigorous pass/fail checks (the tables below are informative only)
  consistency_checks( ss, xx, yy, npts );
  rigorous_checks( ss, "gc", xx, yy, npts );
  monotone_checks( ss, "gc", xx, yy, npts );
  inverse_checks( ss, "gc", xx, yy, npts );

  fmt::print( fg( fmt::color::green ), "\nSplineSet information:\n" );
  ss.info( cout );

  // Write spline values file
  file << "x";
  file_D << "x";
  for ( integer i = 0; i < nspl; ++i )
  {
    file << '\t' << ss.header( i );
    file_D << '\t' << ss.header( i );
  }
  file << '\n';
  file_D << '\n';
  for ( real_type x{ xmin }; x <= xmax; x += ( xmax - xmin ) / 1000 )
  {
    file << x;
    file_D << x;
    ss.eval( x, val );
    ss.eval_D( x, val_D );
    for ( integer i = 0; i < nspl; ++i )
    {
      file << '\t' << val[i];
      file_D << '\t' << val_D[i];
    }
    file << '\n';
    file_D << '\n';
  }
  file.close();
  file_D.close();

  // ========== DERIVATIVE CHECK WITH FINITE DIFFERENCES ==========

  // Generate test points: knots + interior points
  vector<real_type> test_points;

  // Add all knots
  for ( integer i = 0; i < npts; ++i ) { test_points.push_back( xx[i] ); }

  // Add interior points between knots
  for ( integer i = 0; i < npts - 1; ++i )
  {
    real_type x1 = xx[i];
    real_type x2 = xx[i + 1];
    // Add 3 interior points per interval
    test_points.push_back( x1 + 0.25 * ( x2 - x1 ) );
    test_points.push_back( x1 + 0.5 * ( x2 - x1 ) );
    test_points.push_back( x1 + 0.75 * ( x2 - x1 ) );
  }

  // Sort and remove duplicates
  sort( test_points.begin(), test_points.end() );
  test_points.erase(
    unique( test_points.begin(), test_points.end(), []( real_type a, real_type b ) { return abs( a - b ) < 1e-12; } ),
    test_points.end() );

  // Table for derivative check
  fmt::print(
    fg( fmt::color::green ),
    "\nDerivative check - Direct evaluation ({} test points)\n",
    test_points.size() );

  vector<string> table_headers = { "x", "Spline", "D(x)", "FinDiff", "Rel. Err%", "Note" };
  print_table_header( table_headers );
  real_type const h_fd                = 1e-6;  // Changed name from h to h_fd
  real_type const tol                 = 1e-4;
  integer         total_points_tested = 0;
  integer         points_with_error   = 0;

  for ( integer spline_idx = 0; spline_idx < nspl; ++spline_idx )
  {
    fmt::print(
      "├{}┼{}┼{}┼{}┼{}┼{}┤\n",
      fmt::format( "{:─^{}}", "", 12 ),
      fmt::format( "{:─^{}}", "", 16 ),
      fmt::format( "{:─^{}}", "", 16 ),
      fmt::format( "{:─^{}}", "", 16 ),
      fmt::format( "{:─^{}}", "", 16 ),
      fmt::format( "{:─^{}}", "", 25 ) );

    string spline_name        = string( ss.header( spline_idx ) );
    bool   is_constant_spline = ( spline_idx == 0 );  // constant spline is at index 0

    for ( size_t pt_idx = 0; pt_idx < test_points.size(); ++pt_idx )
    {
      real_type x = test_points[pt_idx];

      bool      should_print = false;
      real_type D_spline, D_fd, abs_err, rel_err;
      string    note;

      // Special handling for constant spline
      if ( is_constant_spline )
      {
        check_constant_spline_derivative( ss, x, spline_idx, xx, npts, D_spline, D_fd, note );

        // Calculate relative error for constant spline
        abs_err = abs( D_spline - D_fd );
        rel_err = 100.0 * abs_err / max( { abs( D_fd ), abs( D_spline ), 1e-5 } );

        ++total_points_tested;
        if ( rel_err > tol ) ++points_with_error;

        // Print only if error or for sampling
        should_print = ( rel_err > tol || pt_idx % 4 == 0 );
      }
      else
      {
        // For non-constant splines
        // Determine if it's a knot
        bool is_knot = ( find( xx, xx + npts, x ) != xx + npts );

        // Calculate spline derivative
        D_spline = ss.D( x, spline_idx );

        // Calculate appropriate finite difference
        note = is_knot ? "knot" : "interior";

        // For knots, use appropriate one-sided finite differences
        if ( is_knot )
        {
          if ( x <= xmin + h_fd )
          {
            D_fd = finite_diff_forward( ss, x, spline_idx, h_fd );
            note += " (left boundary)";
          }
          else if ( x >= xmax - h_fd )
          {
            D_fd = finite_diff_backward( ss, x, spline_idx, h_fd );
            note += " (right boundary)";
          }
          else
          {
            // For interior knots, check if it's start or end of interval
            bool is_start_of_interval = false;
            for ( integer i = 0; i < npts - 1; ++i )
            {
              if ( abs( xx[i] - x ) < 1e-12 && abs( xx[i + 1] - xx[i] ) > 1e-12 )
              {
                is_start_of_interval = true;
                break;
              }
            }
            if ( is_start_of_interval )
            {
              D_fd = finite_diff_forward( ss, x, spline_idx, h_fd );
              note += " (interval start)";
            }
            else
            {
              D_fd = finite_diff_backward( ss, x, spline_idx, h_fd );
              note += " (interval end)";
            }
          }
        }
        else
        {
          // For interior points, use central finite difference
          D_fd = finite_diff_central( ss, x, spline_idx, h_fd );
        }

        // Calculate relative error
        abs_err = abs( D_spline - D_fd );
        rel_err = 100.0 * abs_err / max( { abs( D_spline ), abs( D_fd ), 1e-5 } );

        ++total_points_tested;
        if ( rel_err > tol ) ++points_with_error;

        // Print only if: knot, significant error, or for reduced sampling
        should_print = ( is_knot || rel_err > tol || pt_idx % 4 == 0 );
      }

      if ( should_print )
      {
        vector<string> row_values = { fmt::format( "{:.6f}", x ),        spline_name,
                                      fmt::format( "{:.6f}", D_spline ), fmt::format( "{:.6f}", D_fd ),
                                      fmt::format( "{:.2e}", rel_err ),  note };
        print_table_row(
          row_values,
          rel_err < tol ? fmt::color::green : ( rel_err < 10.0 * tol ? fmt::color::yellow : fmt::color::red ) );
      }
    }
  }

  print_table_footer( table_headers.size() );

  // Statistics
  fmt::print(
    fg( fmt::color::blue ),
    "\n📊 Statistics for derivative check:\n"
    "   • Total test points: {}\n"
    "   • Points with error > {:.0e}: {} ({:.1f}%)\n\n",
    total_points_tested,
    tol,
    points_with_error,
    total_points_tested > 0 ? 100.0 * points_with_error / total_points_tested : 0.0 );

  // ========== INVERSE EVALUATION (eval2) ==========

  fmt::print(
    fg( fmt::color::yellow ) | fmt::emphasis::bold,
    "\n"
    "┌──────────────────────────────────────────────────────────┐\n"
    "│               Inverse Evaluation (eval2)                 │\n"
    "└──────────────────────────────────────────────────────────┘\n" );

  // Write inverse spline values file
  fileR << "x";
  fileR_D << "x";
  for ( integer i = 0; i < nspl; ++i )
  {
    fileR << '\t' << ss.header( i );
    fileR_D << '\t' << ss.header( i );
  }
  fileR << '\n';
  fileR_D << '\n';

  // Test inverse evaluation for quintic spline (index 5)
  integer quintic_spline_idx = 5;
  fmt::print( fg( fmt::color::green ), "\nInverse evaluation for {} spline:\n", ss.header( quintic_spline_idx ) );

  // Generate test points for inverse evaluation
  vector<real_type> test_points_inverse;

  // Use a range that makes sense for inverse evaluation
  real_type inv_ymin = yy[0];
  real_type inv_ymax = yy[npt - 1];

  for ( real_type y = inv_ymin; y <= inv_ymax; y += ( inv_ymax - inv_ymin ) / 20 )
  {
    test_points_inverse.push_back( y );
  }

  fmt::print( "  Sample inverse evaluations (y -> x):\n" );
  for ( real_type y : test_points_inverse )
  {
    real_type x;
    real_type tmp_val[7];
    ss.eval2( quintic_spline_idx, y, x, tmp_val );
    fmt::print( "    y = {:.3f} -> x = {:.3f}\n", y, x );
  }

  for ( real_type y = inv_ymin; y <= inv_ymax; y += ( inv_ymax - inv_ymin ) / 1000 )
  {
    real_type x;
    fileR << y;
    fileR_D << y;
    ss.eval2( quintic_spline_idx, y, x, val );
    ss.eval2_D( quintic_spline_idx, y, x, val_D );
    for ( integer i = 0; i < nspl; ++i )
    {
      fileR << '\t' << val[i];
      fileR_D << '\t' << val_D[i];
    }
    fileR << '\n';
    fileR_D << '\n';
  }
  fileR.close();
  fileR_D.close();

  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n"
    "╔══════════════════════════════════════════════════════════╗\n"
    "║                    ALL TESTS COMPLETED                   ║\n"
    "╚══════════════════════════════════════════════════════════╝\n\n" );

  fmt::print( "{} check(s), {} failure(s)\n", checks, fails );
  return fails ? 1 : 0;
}
