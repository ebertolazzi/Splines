/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2016                                                      |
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
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

#include "Splines.hh"
#include "Utils_fmt.hh"
#include "Utils_FD.hh"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <vector>

using namespace SplinesLoad;
using namespace std;
using Splines::integer;
using Splines::real_type;
using Splines::Spline_sub_type;
using Splines::SplineType2D;
using Utils::m_pi;

auto TABLE_COLOR = fg( fmt::color::cyan ) | fmt::emphasis::bold;
auto INFO_COLOR  = fg( fmt::color::light_blue );

// ============================================================================
// TEST DATASETS
// ============================================================================

static real_type xx0[] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 };
static real_type yy0[] = { 0, 11, 12, 13, 14, 15, 17, 20, 50, 60, 85 };

static real_type xx1[] = { 0, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15 };
static real_type yy1[] = { 10, 10, 10, 10, 10, 10, 10.5, 15, 50, 60, 85 };

static real_type xx2[] = { 0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15 };
static real_type yy2[] = { 10, 10, 10, 10, 10, 10, 10.5, 15, 50, 60, 85 };

// RPN 14
static real_type xx3[] = { 7.99, 8.09, 8.19, 8.7, 9.2, 10, 12, 15, 20 };
static real_type yy3[] = { 0, 2.76429e-5, 4.37498e-2, 0.169183, 0.469428, 0.943740, 0.998636, 0.999919, 0.999994 };

// Titanium
static real_type xx4[] = { 595, 635, 695, 795, 855, 875, 895, 915, 935, 985, 1035, 1075 };
static real_type yy4[] = { 0.644, 0.652, 0.644, 0.694, 0.907, 1.336, 2.169, 1.598, 0.916, 0.607, 0.603, 0.608 };

// toolpath
static real_type xx5[] = { 0.11, 0.12, 0.15, 0.16 };
static real_type yy5[] = { 0.0003, 0.0003, 0.0004, 0.0004 };

// monotone
static real_type xx6[] = { 0, 1, 2, 3, 4 };
static real_type yy6[] = { 0, 1, 1.1, 2.0, 2.1 };

static integer nn[] = { 11, 11, 11, 9, 12, 4, 5 };

// ============================================================================
// CONVERGENCE TEST FUNCTIONS AND STRUCTURES
// ============================================================================

// Definizione del tipo per le funzioni test
typedef real_type ( *TestFunctionPtr )( real_type );

// Test 1: Polinomio di grado 1: f(x) = 2x + 1
real_type test_poly1( real_type x )
{ return 2.0 * x + 1.0; }
real_type test_poly1_D( real_type )
{ return 2.0; }
real_type test_poly1_DD( real_type )
{ return 0.0; }

// Test 2: Polinomio di grado 2: f(x) = x^2 - 3x + 2
real_type test_poly2( real_type x )
{ return x * x - 3.0 * x + 2.0; }
real_type test_poly2_D( real_type x )
{ return 2.0 * x - 3.0; }
real_type test_poly2_DD( real_type )
{ return 2.0; }

// Test 3: Polinomio di grado 3: f(x) = x^3 - 2x^2 + x - 5
real_type test_poly3( real_type x )
{ return x * x * x - 2.0 * x * x + x - 5.0; }
real_type test_poly3_D( real_type x )
{ return 3.0 * x * x - 4.0 * x + 1.0; }
real_type test_poly3_DD( real_type x )
{ return 6.0 * x - 4.0; }

// Test 4: Polinomio di grado 4: f(x) = x^4 + x^3 - 2x^2 + 3x - 1
real_type test_poly4( real_type x )
{
  real_type x2 = x * x;
  return x2 * x2 + x * x2 - 2.0 * x2 + 3.0 * x - 1.0;
}
real_type test_poly4_D( real_type x )
{ return 4.0 * x * x * x + 3.0 * x * x - 4.0 * x + 3.0; }
real_type test_poly4_DD( real_type x )
{ return 12.0 * x * x + 6.0 * x - 4.0; }

// Test 5: Funzione esponenziale/trigonometrica: f(x) = exp(x) + sin(2x)
real_type test_exp_trig( real_type x )
{ return exp( x ) + sin( 2.0 * x ); }
real_type test_exp_trig_D( real_type x )
{ return exp( x ) + 2.0 * cos( 2.0 * x ); }
real_type test_exp_trig_DD( real_type x )
{ return exp( x ) - 4.0 * sin( 2.0 * x ); }

// Struttura per informazioni sulle funzioni test
struct TestFunctionInfo
{
  string          name;
  TestFunctionPtr func;
  TestFunctionPtr deriv;
  TestFunctionPtr deriv2;
  real_type       a;  // dominio minimo
  real_type       b;  // dominio massimo

  TestFunctionInfo(
    const string &  n,
    TestFunctionPtr f,
    TestFunctionPtr d,
    TestFunctionPtr d2,
    real_type       min_domain,
    real_type       max_domain )
    : name( n ), func( f ), deriv( d ), deriv2( d2 ), a( min_domain ), b( max_domain )
  {
  }
};

// Array di funzioni test
vector<TestFunctionInfo> test_functions = {
  { "Polynomial deg 1", test_poly1, test_poly1_D, test_poly1_DD, -2.0, 2.0 },
  { "Polynomial deg 2", test_poly2, test_poly2_D, test_poly2_DD, -2.0, 2.0 },
  { "Polynomial deg 3", test_poly3, test_poly3_D, test_poly3_DD, -2.0, 2.0 },
  { "Polynomial deg 4", test_poly4, test_poly4_D, test_poly4_DD, -2.0, 2.0 },
  { "Exp + sin(2x)", test_exp_trig, test_exp_trig_D, test_exp_trig_DD, 0.0, 2.0 }
};

// ============================================================================
// Funzione Helper per confronto robusto (Tolleranza Mista)
// ============================================================================
bool is_approx( real_type a, real_type b, real_type tol_abs, real_type tol_rel )
{
  real_type diff = std::abs( a - b );
  if ( diff <= tol_abs ) return true;  // Sotto la soglia di rumore assoluto

  real_type max_val = std::max( std::abs( a ), std::abs( b ) );
  return diff <= ( max_val * tol_rel );  // Controllo relativo alla grandezza
}

// ============================================================================
// Checks (pass/fail bookkeeping, same pattern as test03.cc / test07.cc)
// ============================================================================

static int fails  = 0;
static int checks = 0;

static void check( bool ok, string const & what )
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
  check( ok, msg );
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
static real_type deriv_k( Splines::Spline const & S, int k, real_type x )
{
  switch ( k )
  {
    case 0: return S.eval( x );
    case 1: return S.D( x );
    case 2: return S.DD( x );
    default: return S.DDD( x );
  }
}

// k-th derivative evaluated with the polynomial piece of interval ni (value at the knot from the left or right)
static real_type id_deriv_k( Splines::Spline const & S, int k, integer ni, real_type x )
{
  switch ( k )
  {
    case 0: return S.id_eval( ni, x );
    case 1: return S.id_D( ni, x );
    default: return S.id_DD( ni, x );
  }
}

// 5-point central difference of the (k-1)-th derivative: approximates the k-th derivative.
// Exact (up to roundoff) when the (k-1)-th derivative is a polynomial of degree <= 4; for the quintic pieces
// the truncation error of k = 1 is 4 h^4 a (a = leading coefficient).
static real_type fd_of_lower( Splines::Spline const & S, int k, real_type x, real_type h )
{
  return ( -deriv_k( S, k - 1, x + 2 * h ) + 8 * deriv_k( S, k - 1, x + h ) - 8 * deriv_k( S, k - 1, x - h ) +
           deriv_k( S, k - 1, x - 2 * h ) ) /
         ( 12 * h );
}

// Class of continuity at the knots (highest continuous derivative) guaranteed by construction:
//  - constant: discontinuous, linear: values only
//  - cubic spline: C2 (tridiagonal system for the second derivative)
//  - Akima, VanLeer, PCHIP: cubic Hermite pieces with one shared slope per node, hence C1
//  - quintic: Hermite pieces whose value, first AND second derivative are nodal data shared by the two
//    neighbouring pieces, hence C2 whatever the method that estimates the slopes (the old "theoretical" table
//    of this test claimed C3 for CUBIC and C1 for the other sub types, which is not what the construction gives)
static int continuity_class( Splines::SplineType1D t )
{
  using Splines::SplineType1D;
  switch ( t )
  {
    case SplineType1D::CONSTANT: return -1;
    case SplineType1D::LINEAR: return 0;
    case SplineType1D::CUBIC: return 2;
    case SplineType1D::AKIMA:
    case SplineType1D::VANLEER:
    case SplineType1D::PCHIP: return 1;
    default: return 2;
  }
}

// Rigorous checks of a 1D spline built from the data (x,y):
//  - interpolation at the nodes (constant spline: value of the interval starting at the node)
//  - D, DD, DDD against 5-point finite differences taken inside ONE interval (h = dx/200)
//  - value / D / DD of the two pieces meeting at an interior knot agree up to the class of the spline
//  - constant and linear splines: pieces are exactly the data (value jump = data jump, slope = data slope)
//  - monotone data: constant, linear, PCHIP and VANLEER must give a nondecreasing function
static void spline_checks(
  Splines::Spline const & S,
  string const &          nm,
  real_type const *       x,
  real_type const *       y,
  integer                 n )
{
  using Splines::SplineType1D;
  check( S.num_points() == n, nm + ": number of nodes" );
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

  // continuity at the interior knots: the two pieces are evaluated AT the knot, so the only error is roundoff
  // in the piece coefficients, relative to the scale yr/dm^j of the j-th derivative
  for ( int j = 0; j <= continuity_class( tp ) && j <= 2; ++j )
  {
    Worst w;
    for ( integer i = 1; i < n - 1; ++i )
    {
      real_type const dl = x[i] - x[i - 1], dr = x[i + 1] - x[i];
      if ( dl <= 0 || dr <= 0 ) continue;
      real_type const dm = std::min( dl, dr );
      w.update(
        std::abs( id_deriv_k( S, j, i - 1, x[i] ) - id_deriv_k( S, j, i, x[i] ) ),
        1e-9 * ( yr / ipow( dm, j ) ),
        x[i] );
    }
    check_ratio( w.ratio, w.where, nm + fmt::format( ": derivative {} is continuous at the knots", j ) );
  }

  if ( tp == SplineType1D::CONSTANT )
  {
    Worst w;
    for ( integer i = 1; i < n - 1; ++i )
    {
      w.update( std::abs( S.id_eval( i - 1, x[i] ) - y[i - 1] ), 1e-12 * ymax, x[i] );
      w.update( std::abs( S.id_eval( i, x[i] ) - y[i] ), 1e-12 * ymax, x[i] );
      w.update( std::abs( S.id_D( i, x[i] ) ), 1e-300, x[i] );
    }
    check_ratio( w.ratio, w.where, nm + ": pieces are the data values with zero slope" );
  }

  if ( tp == SplineType1D::LINEAR )
  {
    Worst w;
    for ( integer i = 0; i < n - 1; ++i )
    {
      real_type const dx = x[i + 1] - x[i];
      if ( dx <= 0 ) continue;
      real_type const slope = ( y[i + 1] - y[i] ) / dx;
      w.update( std::abs( S.id_D( i, x[i] + dx / 3 ) - slope ), 1e-12 * ( yr / dx ), x[i] );
      w.update( std::abs( S.id_DD( i, x[i] + dx / 3 ) ), 1e-300, x[i] );
    }
    check_ratio( w.ratio, w.where, nm + ": slope of each piece is the data secant" );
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

// Exact reproduction of polynomials. The nodes are NOT uniform.
//  - linear spline and all the Hermite-type splines (Akima, VanLeer, PCHIP, and the quintic with those slope
//    estimators): degree 1 (the slope estimators return the secant for collinear data)
//  - cubic spline (default end condition EXTRAPOLATE, i.e. third derivative extrapolated): degree <= 3
//  - quintic with CUBIC slopes: degree <= 3. The first derivatives are exact for degree <= 3, the second ones come
//    from WENO5_build, a nonuniform grid WENO derivative whose three candidates (quadratic interpolants) are exact
//    for quadratics on any grid at every node (3-point formulas at the ends), and whose interior Hyman clamp
//    (between the two adjacent secants) does not spoil a quadratic: the first derivative of a cubic is a quadratic,
//    so its derivative, the second derivative, is exact and the quintic reproduces cubic polynomials
static void polynomial_checks()
{
  fmt::print( "\npolynomial reproduction on a non uniform grid\n" );
  static real_type const xn[] = { -2.0, -1.7, -1.1, -0.5, 0.2, 0.6, 1.3, 1.8, 2.0 };
  integer const          n    = 9;

  struct Poly
  {
    char const *    name;
    TestFunctionPtr f, d1, d2;
    int             degree;
  };
  vector<Poly> const polys = { { "deg 1", test_poly1, test_poly1_D, test_poly1_DD, 1 },
                               { "deg 2", test_poly2, test_poly2_D, test_poly2_DD, 2 },
                               { "deg 3", test_poly3, test_poly3_D, test_poly3_DD, 3 } };

  struct Case
  {
    Splines::Spline * S;
    string            name;
    int               degree;
  };
  Splines::LinearSpline   li;
  Splines::CubicSpline    cs;
  Splines::AkimaSpline    ak;
  Splines::VanLeerSpline  vl;
  Splines::PchipSpline    pc;
  Splines::QuinticSpline  qc( Spline_sub_type::CUBIC, "q_cubic" );
  Splines::QuinticSpline  qa( Spline_sub_type::AKIMA, "q_akima" );
  Splines::QuinticSpline  qv( Spline_sub_type::VANLEER, "q_vanleer" );
  Splines::QuinticSpline  qp( Spline_sub_type::PCHIP, "q_pchip" );
  vector<Case> const      cases = { { &li, "Linear", 1 },        { &cs, "Cubic", 3 },
                                    { &ak, "Akima", 1 },         { &vl, "VanLeer", 1 },
                                    { &pc, "Pchip", 1 },         { &qc, "Quintic (CUBIC)", 3 },
                                    { &qa, "Quintic (AKIMA)", 1 }, { &qv, "Quintic (VANLEER)", 1 },
                                    { &qp, "Quintic (PCHIP)", 1 } };

  for ( auto const & c : cases )
  {
    for ( auto const & p : polys )
    {
      if ( p.degree > c.degree ) continue;
      c.S->clear();
      c.S->reserve( n );
      for ( integer i = 0; i < n; ++i ) c.S->push_back( xn[i], p.f( xn[i] ) );
      c.S->build();

      // scales: |f|, |f'|, |f''| over the domain [-2,2] (bounded by 15, 17, 20 for degree <= 3)
      Worst w0, w1, w2;
      for ( integer i = 0; i + 1 < n; ++i )
      {
        for ( real_type f : { 0.13, 0.5, 0.87 } )
        {
          real_type const xe = xn[i] + f * ( xn[i + 1] - xn[i] );
          w0.update( std::abs( c.S->eval( xe ) - p.f( xe ) ), 1e-11 * 15, xe );
          w1.update( std::abs( c.S->D( xe ) - p.d1( xe ) ), 1e-11 * 17, xe );
          if ( c.degree >= 2 ) w2.update( std::abs( c.S->DD( xe ) - p.d2( xe ) ), 1e-10 * 20, xe );
        }
      }
      check_ratio( w0.ratio, w0.where, fmt::format( "{} reproduces {}: value", c.name, p.name ) );
      check_ratio( w1.ratio, w1.where, fmt::format( "{} reproduces {}: first derivative", c.name, p.name ) );
      if ( c.degree >= 2 )
        check_ratio( w2.ratio, w2.where, fmt::format( "{} reproduces {}: second derivative", c.name, p.name ) );
    }
  }
}

// ============================================================================
// 2D checks (surfaces): common to every 2D test of this file
// ============================================================================

struct Worst2
{
  real_type ratio = 0;
  real_type wx    = 0;
  real_type wy    = 0;
  void update( real_type err, real_type tol, real_type x, real_type y )
  {
    // a NaN error must fail
    real_type const r = std::isnan( err ) ? std::numeric_limits<real_type>::infinity() : err / tol;
    if ( r > ratio )
    {
      ratio = r;
      wx    = x;
      wy    = y;
    }
  }
};

static void check_ratio2( Worst2 const & w, string const & what )
{
  bool const   ok  = w.ratio <= 1;
  string const msg = fmt::format( "{} (max error/tolerance = {:.2e})", what, w.ratio );
  check( ok, msg );
  if ( !ok ) fmt::print( "     worst error/tolerance = {:.3e} near (x,y) = ({:.12g},{:.12g})\n", w.ratio, w.wx, w.wy );
}

// d^(a+b)/dx^a dy^b of a surface, (a,b) in { (0,0), (1,0), (0,1), (2,0), (1,1), (0,2) }
template <typename Surf> static real_type dab( Surf const & sp, int a, int b, real_type x, real_type y )
{
  if ( a == 0 && b == 0 ) return sp.eval( x, y );
  if ( a == 1 && b == 0 ) return sp.Dx( x, y );
  if ( a == 0 && b == 1 ) return sp.Dy( x, y );
  if ( a == 2 && b == 0 ) return sp.Dxx( x, y );
  if ( a == 1 && b == 1 ) return sp.Dxy( x, y );
  return sp.Dyy( x, y );
}

// 5-point central difference, along x (dir = 0) or y (dir = 1), of the derivative (a,b)
template <typename Surf>
static real_type fd5( Surf const & sp, int a, int b, int dir, real_type x, real_type y, real_type h )
{
  auto f = [&]( real_type t ) { return dir == 0 ? dab( sp, a, b, x + t, y ) : dab( sp, a, b, x, y + t ); };
  return ( -f( 2 * h ) + 8 * f( h ) - 8 * f( -h ) + f( -2 * h ) ) / ( 12 * h );
}

// Checks of a bivariate spline.
//  zdata(i,j) : the data the surface was built from (independent copy of the input)
//  cont       : class of continuity across the grid lines guaranteed by the construction
//               (0 bilinear: value; 1 bicubic Hermite: value, Dx, Dy, Dxy; 2 biquintic Hermite: also Dxx, Dyy)
//  - interpolation of the data at the nodes
//  - Dx, Dy, Dxx, Dxy, Dyy against 5-point finite differences taken strictly inside ONE cell (h = cell/200)
//  - D(x,y,d) and DD(x,y,dd) agree with the single derivative methods
//  - the derivatives of eval( dual ) (autodiff) agree with Dx, Dy, Dxx, Dxy, Dyy
//  - continuity across the interior grid lines up to the guaranteed class
//  stride > 1 only visits every stride-th cell / grid line of the finite difference, D/DD, autodiff and continuity
//  checks (the interpolation check always visits every node)
template <typename Surf>
static void surface_checks(
  Surf const &                                           sp,
  string const &                                         nm,
  int const                                              cont,
  std::function<real_type( integer, integer )> const &   zdata,
  integer const                                          stride = 1 )
{
  integer const nx = sp.num_point_x();
  integer const ny = sp.num_point_y();

  real_type zmin = zdata( 0, 0 ), zmax = zdata( 0, 0 ), zabs = 0;
  for ( integer i = 0; i < nx; ++i )
    for ( integer j = 0; j < ny; ++j )
    {
      zmin = std::min( zmin, zdata( i, j ) );
      zmax = std::max( zmax, zdata( i, j ) );
      zabs = std::max( zabs, std::abs( zdata( i, j ) ) );
    }
  real_type const zr = zmax - zmin;  // scale of the variation of the data

  {
    Worst2 w;
    for ( integer i = 0; i < nx; ++i )
      for ( integer j = 0; j < ny; ++j )
        w.update( std::abs( sp.eval( sp.x_node( i ), sp.y_node( j ) ) - zdata( i, j ) ), 1e-12 * zabs, sp.x_node( i ), sp.y_node( j ) );
    check_ratio2( w, nm + ": interpolates the nodes" );
  }

  static int const orders[5][2] = { { 1, 0 }, { 0, 1 }, { 2, 0 }, { 1, 1 }, { 0, 2 } };
  static char const * const names[5] = { "Dx", "Dy", "Dxx", "Dxy", "Dyy" };

  // finite differences inside one cell
  for ( int q = 0; q < 5; ++q )
  {
    int const a = orders[q][0], b = orders[q][1];
    Worst2    w;
    for ( integer i = 0; i + 1 < nx; i += stride )
      for ( integer j = 0; j + 1 < ny; j += stride )
      {
        real_type const dx = sp.x_node( i + 1 ) - sp.x_node( i );
        real_type const dy = sp.y_node( j + 1 ) - sp.y_node( j );
        if ( dx <= 0 || dy <= 0 ) continue;
        real_type const tol = 1e-6 * zr / ( ipow( dx, a ) * ipow( dy, b ) );
        for ( real_type fx : { 0.3, 0.7 } )
          for ( real_type fy : { 0.3, 0.7 } )
          {
            real_type const x = sp.x_node( i ) + fx * dx;
            real_type const y = sp.y_node( j ) + fy * dy;
            real_type const v = dab( sp, a, b, x, y );
            if ( a + b == 1 )
              w.update( std::abs( v - fd5( sp, 0, 0, a == 1 ? 0 : 1, x, y, ( a == 1 ? dx : dy ) / 200 ) ), tol, x, y );
            else if ( a == 2 )
              w.update( std::abs( v - fd5( sp, 1, 0, 0, x, y, dx / 200 ) ), tol, x, y );
            else if ( b == 2 )
              w.update( std::abs( v - fd5( sp, 0, 1, 1, x, y, dy / 200 ) ), tol, x, y );
            else
            {
              w.update( std::abs( v - fd5( sp, 1, 0, 1, x, y, dy / 200 ) ), tol, x, y );
              w.update( std::abs( v - fd5( sp, 0, 1, 0, x, y, dx / 200 ) ), tol, x, y );
            }
          }
      }
    check_ratio2( w, nm + ": " + names[q] + " vs finite differences" );
  }

  // D(x,y,d), DD(x,y,dd) against single derivatives and autodiff
  {
    Worst2 wd, wa;
    for ( integer i = 0; i + 1 < nx; i += stride )
      for ( integer j = 0; j + 1 < ny; j += stride )
      {
        real_type const dx = sp.x_node( i + 1 ) - sp.x_node( i );
        real_type const dy = sp.y_node( j + 1 ) - sp.y_node( j );
        if ( dx <= 0 || dy <= 0 ) continue;
        real_type const x = sp.x_node( i ) + 0.37 * dx;
        real_type const y = sp.y_node( j ) + 0.61 * dy;
        real_type       d[3], dd[6];
        sp.D( x, y, d );
        sp.DD( x, y, dd );
        real_type const ex[6] = { sp.eval( x, y ), sp.Dx( x, y ), sp.Dy( x, y ), sp.Dxx( x, y ), sp.Dxy( x, y ), sp.Dyy( x, y ) };
        real_type const sc[6] = { zabs,
                                  zr / dx,
                                  zr / dy,
                                  zr / ( dx * dx ),
                                  zr / ( dx * dy ),
                                  zr / ( dy * dy ) };
        for ( int q = 0; q < 3; ++q ) wd.update( std::abs( d[q] - ex[q] ), 1e-12 * sc[q], x, y );
        for ( int q = 0; q < 6; ++q ) wd.update( std::abs( dd[q] - ex[q] ), 1e-12 * sc[q], x, y );

        // autodiff: first derivatives with one seed, second derivatives with the two nested seeds
        {
          autodiff::dual1st xd = x, yd = y;
          xd.grad = 1;
          yd.grad = 0;
          autodiff::dual1st const vx = sp.eval( xd, yd );
          xd.grad                    = 0;
          yd.grad                    = 1;
          autodiff::dual1st const vy = sp.eval( xd, yd );
          wa.update( std::abs( vx.val - ex[0] ), 1e-12 * sc[0], x, y );
          wa.update( std::abs( vx.grad - ex[1] ), 1e-10 * sc[1], x, y );
          wa.update( std::abs( vy.grad - ex[2] ), 1e-10 * sc[2], x, y );
        }
        {
          autodiff::dual2nd xx, yy;
          xx.val.val = x;  xx.val.grad = 1;  xx.grad.val = 1;  xx.grad.grad = 0;
          yy.val.val = y;  yy.val.grad = 0;  yy.grad.val = 0;  yy.grad.grad = 0;
          autodiff::dual2nd const vxx = sp.eval( xx, yy );
          wa.update( std::abs( vxx.grad.grad - ex[3] ), 1e-9 * sc[3], x, y );
          autodiff::dual2nd xy, yx;
          xy.val.val = x;  xy.val.grad = 1;  xy.grad.val = 0;  xy.grad.grad = 0;
          yx.val.val = y;  yx.val.grad = 0;  yx.grad.val = 1;  yx.grad.grad = 0;
          autodiff::dual2nd const vxy = sp.eval( xy, yx );
          wa.update( std::abs( vxy.grad.grad - ex[4] ), 1e-9 * sc[4], x, y );
          autodiff::dual2nd x0, y0;
          x0.val.val = x;  x0.val.grad = 0;  x0.grad.val = 0;  x0.grad.grad = 0;
          y0.val.val = y;  y0.val.grad = 1;  y0.grad.val = 1;  y0.grad.grad = 0;
          autodiff::dual2nd const vyy = sp.eval( x0, y0 );
          wa.update( std::abs( vyy.grad.grad - ex[5] ), 1e-9 * sc[5], x, y );
        }
      }
    check_ratio2( wd, nm + ": D() and DD() agree with the single derivatives" );
    check_ratio2( wa, nm + ": autodiff derivatives agree with the analytic ones" );
  }

  // continuity across the interior grid lines, one-sided values taken 1e-11 cells (at least 64 ulp) away from the line
  {
    // derivatives (a,b) that the construction makes continuous across a grid line
    vector<std::pair<int, int>> cd = { { 0, 0 } };
    if ( cont >= 1 )
    {
      cd.push_back( { 1, 0 } );
      cd.push_back( { 0, 1 } );
      cd.push_back( { 1, 1 } );
    }
    if ( cont >= 2 )
    {
      cd.push_back( { 2, 0 } );
      cd.push_back( { 0, 2 } );
    }
    for ( auto const & [a, b] : cd )
    {
      Worst2 w;
      for ( integer i = 1; i + 1 < nx; i += stride )  // crossing the line x = x_i
      {
        real_type const dl = sp.x_node( i ) - sp.x_node( i - 1 ), dr = sp.x_node( i + 1 ) - sp.x_node( i );
        real_type const dm = std::min( dl, dr );
        real_type const delta = std::max( 1e-11 * dm, 64 * std::numeric_limits<real_type>::epsilon() * std::abs( sp.x_node( i ) ) );
        for ( integer j = 0; j + 1 < ny; j += stride )
        {
          real_type const dy = sp.y_node( j + 1 ) - sp.y_node( j );
          for ( real_type fy : { 0.0, 0.43, 1.0 } )
          {
            real_type const y = sp.y_node( j ) + fy * dy;
            w.update(
              std::abs( dab( sp, a, b, sp.x_node( i ) + delta, y ) - dab( sp, a, b, sp.x_node( i ) - delta, y ) ),
              1e-7 * zr / ( ipow( dm, a ) * ipow( dy, b ) ),
              sp.x_node( i ),
              y );
          }
        }
      }
      for ( integer j = 1; j + 1 < ny; j += stride )  // crossing the line y = y_j
      {
        real_type const dl = sp.y_node( j ) - sp.y_node( j - 1 ), dr = sp.y_node( j + 1 ) - sp.y_node( j );
        real_type const dm = std::min( dl, dr );
        real_type const delta = std::max( 1e-11 * dm, 64 * std::numeric_limits<real_type>::epsilon() * std::abs( sp.y_node( j ) ) );
        for ( integer i = 0; i + 1 < nx; i += stride )
        {
          real_type const dx = sp.x_node( i + 1 ) - sp.x_node( i );
          for ( real_type fx : { 0.0, 0.43, 1.0 } )
          {
            real_type const x = sp.x_node( i ) + fx * dx;
            w.update(
              std::abs( dab( sp, a, b, x, sp.y_node( j ) + delta ) - dab( sp, a, b, x, sp.y_node( j ) - delta ) ),
              1e-7 * zr / ( ipow( dx, a ) * ipow( dm, b ) ),
              x,
              sp.y_node( j ) );
          }
        }
      }
      string const dn = a == 0 && b == 0 ? "value" : a == 1 && b == 0 ? "Dx" : a == 0 && b == 1 ? "Dy" : a == 2 ? "Dxx" : b == 2 ? "Dyy" : "Dxy";
      check_ratio2( w, nm + ": " + dn + " is continuous across the grid lines" );
    }
  }
}

// Reproduction of polynomials on a non uniform grid
//  - every type reproduces a bilinear polynomial (the slope estimators return the secant of collinear data, and
//    the mixed derivative is the x-slope of the exact y-slopes)
//  - BiCubic and BiQuintic with CUBIC slopes reproduce polynomials of degree <= 3 in each variable: the cubic
//    spline with extrapolated end conditions is exact for cubics, and so are all the derivatives built from it
//    (for the biquintic every derivative used is again a polynomial of degree <= 3 in the variable it is
//    differentiated by)
template <typename SurfaceMaker> static void surface_polynomial_checks( SurfaceMaker const & make )
{
  vector<real_type> const x = { 0.0, 0.4, 1.1, 1.5, 2.6, 3.0 };
  vector<real_type> const y = { -1.0, -0.7, 0.1, 0.9, 1.2, 2.0, 2.2 };
  integer const           nx = static_cast<integer>( x.size() ), ny = static_cast<integer>( y.size() );

  // f = sum c[p][q] x^p y^q,  derivatives by direct differentiation of the monomials
  struct Poly
  {
    string                     name;
    int                        deg;
    vector<vector<real_type>> c;
    real_type                  d( int a, int b, real_type X, real_type Y ) const
    {
      real_type s = 0;
      for ( int p = a; p <= deg; ++p )
        for ( int q = b; q <= deg; ++q )
        {
          real_type fp = 1, fq = 1;
          for ( int k = 0; k < a; ++k ) fp *= ( p - k );
          for ( int k = 0; k < b; ++k ) fq *= ( q - k );
          s += c[static_cast<size_t>( p )][static_cast<size_t>( q )] * fp * fq * std::pow( X, p - a ) * std::pow( Y, q - b );
        }
      return s;
    }
  };
  vector<Poly> const polys = {
    { "bilinear 1+2x-3y+0.5xy", 1, { { 1, -3 }, { 2, 0.5 } } },
    { "bicubic polynomial", 3, { { 1, -0.5, 0.25, 0.1 }, { 0.3, 0.8, -0.2, 0.05 }, { -0.4, 0.1, 0.6, -0.07 }, { 0.2, -0.15, 0.03, 0.04 } } }
  };

  for ( auto const & P : polys )
  {
    for ( int t = 0; t < 9; ++t )
    {
      bool const is_cubic_slopes = t == 1 || t == 5;  // BICUBIC_CUBIC, BIQUINTIC_CUBIC
      if ( P.deg == 3 && !is_cubic_slopes ) continue;
      auto sp = make( t );
      vector<real_type> z( static_cast<size_t>( nx * ny ) );
      for ( integer i = 0; i < nx; ++i )
        for ( integer j = 0; j < ny; ++j ) z[static_cast<size_t>( i * ny + j )] = P.d( 0, 0, x[static_cast<size_t>( i )], y[static_cast<size_t>( j )] );
      sp->build( x, y, z, false, false );
      string const nm = fmt::format( "{} reproduces {}", sp->type_name(), P.name );
      // bounds of f and its derivatives over the domain are below 25 for these coefficients
      static int const ord[6][2] = { { 0, 0 }, { 1, 0 }, { 0, 1 }, { 2, 0 }, { 1, 1 }, { 0, 2 } };
      for ( auto const & o : ord )
      {
        Worst2 w;
        for ( integer i = 0; i + 1 < nx; ++i )
          for ( integer j = 0; j + 1 < ny; ++j )
            for ( real_type fx : { 0.11, 0.5, 0.93 } )
              for ( real_type fy : { 0.07, 0.5, 0.89 } )
              {
                real_type const X = x[static_cast<size_t>( i )] + fx * ( x[static_cast<size_t>( i + 1 )] - x[static_cast<size_t>( i )] );
                real_type const Y = y[static_cast<size_t>( j )] + fy * ( y[static_cast<size_t>( j + 1 )] - y[static_cast<size_t>( j )] );
                w.update( std::abs( dab( *sp, o[0], o[1], X, Y ) - P.d( o[0], o[1], X, Y ) ), 1e-10 * 25, X, Y );
              }
        static char const * const dn[6] = { "value", "Dx", "Dy", "Dxx", "Dxy", "Dyy" };
        int const                 idx   = o[0] == 0 && o[1] == 0 ? 0 : o[0] == 1 && o[1] == 0 ? 1 : o[0] == 0 && o[1] == 1 ? 2 : o[0] == 2 ? 3 : o[1] == 2 ? 5 : 4;
        check_ratio2( w, nm + ": " + dn[idx] );
      }
    }
  }
}

// ============================================================================
// FUNCTIONS FOR DERIVATIVE CONTINUITY TESTING
// ============================================================================

// Structure to store derivative continuity results
struct DerivativeContinuityResult
{
  string            spline_name;
  vector<real_type> max_jumps;             // Max jump for each derivative (1st to 5th)
  vector<real_type> avg_jumps;             // Average jump for each derivative
  vector<size_t>    discontinuity_points;  // Number of points where discontinuity > tolerance
  size_t            total_internal_knots;

  DerivativeContinuityResult( const string & name, size_t n_knots )
    : spline_name( name ), total_internal_knots( n_knots )
  {
    max_jumps.resize( 5, 0.0 );
    avg_jumps.resize( 5, 0.0 );
    discontinuity_points.resize( 5, 0 );
  }
};

// ============================================================================
// TEST DERIVATIVE CONTINUITY (CORRETTO)
// ============================================================================
template <typename SplineType> DerivativeContinuityResult test_derivative_continuity(
  SplineType &      spline,
  const string &    spline_name,
  integer           npts,
  real_type const * xx,
  real_type         tolerance_abs = 1e-10 )  // Rinominato per chiarezza
{
  // Tolleranza relativa per gestire derivate di grande magnitudine
  // 1e-8 è ragionevole per float/double standard su derivate alte
  real_type tolerance_rel = 1e-8;

  size_t                     n_internal_knots = ( npts > 2 ) ? ( npts - 2 ) : 0;
  DerivativeContinuityResult result( spline_name, n_internal_knots );

  if ( n_internal_knots == 0 ) return result;

  vector<vector<real_type>> jumps( 5 );

  for ( integer i = 1; i < npts - 1; ++i )
  {
    real_type x_knot    = xx[i];
    integer   left_idx  = i - 1;
    integer   right_idx = i;

    for ( integer d = 0; d < 5; ++d )
    {
      real_type left_val = 0.0, right_val = 0.0;

      // Valutazione: Nota che per QuinticSpline, le derivate alte
      // possono diventare numericamente instabili se h è molto piccolo.
      switch ( d )
      {
        case 0:  // D1
          left_val  = spline.id_D( left_idx, x_knot );
          right_val = spline.id_D( right_idx, x_knot );
          break;
        case 1:  // D2
          left_val  = spline.id_DD( left_idx, x_knot );
          right_val = spline.id_DD( right_idx, x_knot );
          break;
        case 2:  // D3
          left_val  = spline.id_DDD( left_idx, x_knot );
          right_val = spline.id_DDD( right_idx, x_knot );
          break;
        case 3:  // D4
          left_val  = spline.id_DDDD( left_idx, x_knot );
          right_val = spline.id_DDDD( right_idx, x_knot );
          break;
        case 4:  // D5
          left_val  = spline.id_DDDDD( left_idx, x_knot );
          right_val = spline.id_DDDDD( right_idx, x_knot );
          break;
      }

      real_type jump = std::abs( left_val - right_val );
      jumps[d].push_back( jump );

      if ( jump > result.max_jumps[d] ) { result.max_jumps[d] = jump; }

      // USARE is_approx INVECE DI UN CONFRONTO DIRETTO
      if ( !is_approx( left_val, right_val, tolerance_abs, tolerance_rel ) ) { result.discontinuity_points[d]++; }
    }
  }

  // Calcolo medie (invariato)
  for ( integer d = 0; d < 5; ++d )
  {
    if ( !jumps[d].empty() )
    {
      real_type sum = 0.0;
      for ( real_type j : jumps[d] ) sum += j;
      result.avg_jumps[d] = sum / static_cast<real_type>( jumps[d].size() );
    }
  }

  return result;
}


// Function to get color based on jump magnitude
fmt::color get_jump_color( real_type jump, real_type tolerance )
{
  if ( jump <= tolerance )
  {
    return fmt::color::green;  // Continuous (within tolerance)
  }
  else if ( jump <= 10.0 * tolerance )
  {
    return fmt::color::light_green;  // Small jump
  }
  else if ( jump <= 100.0 * tolerance )
  {
    return fmt::color::yellow;  // Medium jump
  }
  else if ( jump <= 1000.0 * tolerance )
  {
    return fmt::color::orange;  // Large jump
  }
  else
  {
    return fmt::color::red;  // Very large jump
  }
}

// Function to get continuity class string
string get_continuity_class( const DerivativeContinuityResult & result, [[maybe_unused]] real_type tolerance )
{
  if ( result.total_internal_knots == 0 ) return "N/A";

  for ( integer d = 0; d < 5; ++d )
  {
    if ( result.discontinuity_points[d] > 0 )
    {
      if ( d == 0 )
        return "C⁰";
      else if ( d == 1 )
        return "C¹";
      else if ( d == 2 )
        return "C²";
      else if ( d == 3 )
        return "C³";
      else if ( d == 4 )
        return "C⁴";
    }
  }
  return "C⁴⁺";
}

// Print derivative continuity table
void print_derivative_continuity_table(
  const vector<DerivativeContinuityResult> & results,
  integer                                    dataset,
  const string &                             dataset_name,
  real_type                                  tolerance )
{
  fmt::print(
    fg( fmt::color::yellow ) | fmt::emphasis::bold,
    "\n"
    "┌────────────────────────────────────────────────────┐\n"
    "│ Dataset {:2}: {:38} │\n"
    "└────────────────────────────────────────────────────┘\n",
    dataset,
    dataset_name );

  fmt::print(
    TABLE_COLOR,
    "\n"
    "┌────────────────────────┬──────────┬──────────┬──────────┬──────────┬──────────┬──────────────┐\n"
    "│ {:^22} │ {:^8} │ {:^8} │ {:^8} │ {:^8} │ {:^8} │ {:^12} │\n"
    "├────────────────────────┼──────────┼──────────┼──────────┼──────────┼──────────┼──────────────┤\n",
    "Spline Type",
    "max|ΔD¹|",
    "max|ΔD²|",
    "max|ΔD³|",
    "max|ΔD⁴|",
    "max|ΔD⁵|",
    "Continuity" );

  for ( size_t i = 0; i < results.size(); ++i )
  {
    const auto & result = results[i];

    // Get continuity class
    string continuity_class = get_continuity_class( result, tolerance );

    // Color for the row based on worst jump
    real_type worst_jump = 0.0;
    for ( real_type jump : result.max_jumps )
    {
      if ( jump > worst_jump ) worst_jump = jump;
    }
    fmt::color row_color = get_jump_color( worst_jump, tolerance );

    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( row_color ), "{:<22} ", result.spline_name );

    // Print each derivative jump with color coding
    for ( integer d = 0; d < 5; ++d )
    {
      real_type  jump       = result.max_jumps[d];
      fmt::color jump_color = get_jump_color( jump, tolerance );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( jump_color ), "{:>8.1e} ", jump );
    }

    // Print continuity class with color
    fmt::color class_color = fmt::color::white;
    if ( continuity_class == "C⁴⁺" )
      class_color = fmt::color::green;
    else if ( continuity_class == "C³" )
      class_color = fmt::color::light_green;
    else if ( continuity_class == "C²" )
      class_color = fmt::color::yellow;
    else if ( continuity_class == "C¹" )
      class_color = fmt::color::orange;
    else if ( continuity_class == "C⁰" )
      class_color = fmt::color::red;
    else if ( continuity_class == "C⁻¹" )
      class_color = fmt::color::red;

    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( class_color ), "{:^12}", continuity_class );
    fmt::print( TABLE_COLOR, " │\n" );

    // Print separator between rows
    if ( i < results.size() - 1 )
    {
      fmt::print(
        TABLE_COLOR,
        "├────────────────────────┼──────────┼──────────┼──────────┼──────────┼──────────┼──────────────┤\n" );
    }
  }

  fmt::print(
    TABLE_COLOR,
    "└────────────────────────┴──────────┴──────────┴──────────┴──────────┴──────────┴──────────────┘\n" );

  // Print statistics
  fmt::print( INFO_COLOR, "\nTolerance: {:.1e}\n", tolerance );
  fmt::print( INFO_COLOR, "Internal knots tested: {}\n", ( results.empty() ? 0 : results[0].total_internal_knots ) );
}

// Print detailed discontinuity information
void print_discontinuity_details( const vector<DerivativeContinuityResult> & results )
{
  fmt::print( fg( fmt::color::magenta ) | fmt::emphasis::bold, "\n📊 DETAILED DISCONTINUITY ANALYSIS:\n" );

  fmt::print(
    TABLE_COLOR,
    "┌────────────────────────┬────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "│ {:^22} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │\n"
    "├────────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n",
    "Spline Type",
    "D¹ disc",
    "D² disc",
    "D³ disc",
    "D⁴ disc",
    "D⁵ disc" );

  for ( const auto & result : results )
  {
    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( fmt::color::white ), "{:<22} ", result.spline_name );

    for ( integer d = 0; d < 5; ++d )
    {
      size_t disc_points = result.discontinuity_points[d];
      size_t total_knots = result.total_internal_knots;

      fmt::print( TABLE_COLOR, "│ " );
      if ( total_knots == 0 ) { fmt::print( "{:^10} ", "N/A" ); }
      else
      {
        real_type  percentage = 100.0 * static_cast<real_type>( disc_points ) / static_cast<real_type>( total_knots );
        fmt::color color      = fmt::color::green;
        if ( percentage > 0 ) color = fmt::color::yellow;
        if ( percentage > 50 ) color = fmt::color::red;

        fmt::print( fg( color ), "{:>4} / {:<4}", disc_points, total_knots );
      }
    }
    fmt::print( TABLE_COLOR, "│\n" );
  }

  fmt::print(
    TABLE_COLOR,
    "└────────────────────────┴────────────┴────────────┴────────────┴────────────┴────────────┘\n" );
}

// ============================================================================
// HELPER FUNCTIONS
// ============================================================================

// Function to print colored header
void print_header( const string & title )
{
  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n"
    "╔═══════════════════════════════════════════════════════════╗\n"
    "║{:^59}║\n"
    "╚═══════════════════════════════════════════════════════════╝\n",
    title );
}
// ============================================================================
// SPLINESET EVALUATION TEST FUNCTIONS
// ============================================================================

void test_SplineSet_evaluation()
{
  print_header( "SPLINESET EVALUATION METHODS TEST" );

  // Usiamo il primo dataset per costruire diverse spline
  integer     npts = nn[0];
  real_type * xx   = xx0;

  // Creiamo diverse spline con lo stesso x ma y diverse
  LinearSpline  lin;
  CubicSpline   cub;
  AkimaSpline   aki;
  VanLeerSpline vls;
  PchipSpline   pch;

  // Costruiamo le spline usando il metodo standard (come nel test originale)
  lin.clear();
  lin.reserve( npts );
  for ( integer i = 0; i < npts; ++i ) lin.push_back( xx[i], yy0[i] );
  lin.build();

  cub.clear();
  cub.reserve( npts );
  for ( integer i = 0; i < npts; ++i ) cub.push_back( xx[i], yy0[i] );
  cub.build();

  aki.clear();
  aki.reserve( npts );
  for ( integer i = 0; i < npts; ++i ) aki.push_back( xx[i], yy1[i] );
  aki.build();

  vls.clear();
  vls.reserve( npts );
  for ( integer i = 0; i < npts; ++i ) vls.push_back( xx[i], yy2[i] );
  vls.build();

  pch.clear();
  pch.reserve( npts );
  for ( integer i = 0; i < npts; ++i ) pch.push_back( xx[i], yy0[i] );
  pch.build();

  // Creiamo SplineSet usando i dati delle spline
  // Prima raccogliamo i dati grezzi dalle spline costruite
  vector<const char *>      headers;
  vector<SplineType1D>      stypes;
  vector<const real_type *> Y_arrays;
  vector<const real_type *> Yp_arrays;

  // Raccogliamo dati dalla spline lineare
  headers.push_back( "linear" );
  stypes.push_back( lin.type() );
  Y_arrays.push_back( lin.y_nodes() );
  Yp_arrays.push_back( nullptr );

  // Raccogliamo dati dalla spline cubica
  headers.push_back( "cubic" );
  stypes.push_back( cub.type() );
  Y_arrays.push_back( cub.y_nodes() );
  Yp_arrays.push_back( nullptr );

  // Raccogliamo dati dalla spline Akima
  headers.push_back( "akima" );
  stypes.push_back( aki.type() );
  Y_arrays.push_back( aki.y_nodes() );
  Yp_arrays.push_back( nullptr );

  // Raccogliamo dati dalla spline VanLeer
  headers.push_back( "vanleer" );
  stypes.push_back( vls.type() );
  Y_arrays.push_back( vls.y_nodes() );
  Yp_arrays.push_back( nullptr );

  // Raccogliamo dati dalla spline Pchip
  headers.push_back( "pchip" );
  stypes.push_back( pch.type() );
  Y_arrays.push_back( pch.y_nodes() );
  Yp_arrays.push_back( nullptr );

  // Creiamo SplineSet con i dati grezzi
  SplineSet spline_set;

  // Usiamo il metodo build con i dati grezzi
  spline_set.build(
    static_cast<integer>( headers.size() ),  // nspl
    npts,                                    // npts
    headers.data(),                          // headers
    stypes.data(),                           // stype
    xx,                                      // X
    Y_arrays.data(),                         // Y
    Yp_arrays.data()                         // Yp (nullptr per tutte)
  );

  fmt::print( fg( fmt::color::green ), "\n✅ SplineSet created with {} splines\n", spline_set.num_splines() );

  // ---- oracle for the checks below: the standalone splines built from the same data
  Splines::Spline const * const refs[5]  = { &lin, &cub, &aki, &vls, &pch };
  real_type const * const       ydat[5]  = { yy0, yy0, yy1, yy2, yy0 };
  vector<string> const          cols5    = { "linear", "cubic", "akima", "vanleer", "pchip" };
  real_type const               xi       = 5.3;  // inside the interval [5,6], not a knot
  auto ref_k = [&]( integer i, int k, real_type x ) -> real_type
  {
    switch ( k )
    {
      case 0: return refs[i]->eval( x );
      case 1: return refs[i]->D( x );
      case 2: return refs[i]->DD( x );
      case 3: return refs[i]->DDD( x );
      case 4: return refs[i]->DDDD( x );
      default: return refs[i]->DDDDD( x );
    }
  };
  auto set_k = [&]( integer i, int k, real_type x ) -> real_type
  {
    switch ( k )
    {
      case 0: return spline_set.eval( x, i );
      case 1: return spline_set.eval_D( x, i );
      case 2: return spline_set.eval_DD( x, i );
      case 3: return spline_set.eval_DDD( x, i );
      case 4: return spline_set.eval_DDDD( x, i );
      default: return spline_set.eval_DDDDD( x, i );
    }
  };
  auto close = []( real_type a, real_type b ) { return std::abs( a - b ) <= 1e-11 * ( 1 + std::abs( b ) ); };
  // the inverse evaluation inverts the linear spline (column 0): lin(x) = zeta
  auto lin_inverse = [&]( real_type zeta ) -> real_type
  {
    for ( integer j = 0; j + 1 < npts; ++j )
      if ( yy0[j] <= zeta && zeta <= yy0[j + 1] )
        return xx[j] + ( zeta - yy0[j] ) / ( yy0[j + 1] - yy0[j] ) * ( xx[j + 1] - xx[j] );
    return std::numeric_limits<real_type>::quiet_NaN();
  };
  auto map_real_ok = [&]( GC_namespace::GenericContainer & gc, int k, real_type x, vector<string> const & names, integer first ) -> bool
  {
    auto & map = gc.get_map();
    if ( map.size() != names.size() ) return false;
    bool ok = true;
    for ( size_t m = 0; m < names.size(); ++m )
    {
      auto it = map.find( names[m] );
      if ( it == map.end() ) return false;
      ok = ok && close( it->second.get_real(), ref_k( first + static_cast<integer>( m ), k, x ) );
    }
    return ok;
  };

  // ========================================================================
  // TEST 1: Evaluation by index (SplineSet_eval.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n1. Testing evaluation by index:\n" );
  {
    real_type x = 5.0;
    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      real_type y   = spline_set.eval( x, i );
      real_type dy  = spline_set.eval_D( x, i );
      real_type ddy = spline_set.eval_DD( x, i );
      real_type d3  = spline_set.eval_DDD( x, i );
      real_type d4  = spline_set.eval_DDDD( x, i );
      real_type d5  = spline_set.eval_DDDDD( x, i );

      fmt::print(
        "  Spline {} at x={}: y={:.6f}, dy={:.6f}, ddy={:.6f}, d3={:.6f}, d4={:.6f}, d5={:.6f}\n",
        i,
        x,
        y,
        dy,
        ddy,
        d3,
        d4,
        d5 );
    }
  }

  {
    bool ok = true, ok_nodes = true;
    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      for ( int k = 0; k <= 5; ++k ) ok = ok && close( set_k( i, k, xi ), ref_k( i, k, xi ) );
      for ( integer j = 0; j < npts; ++j ) ok_nodes = ok_nodes && close( spline_set.eval( xx[j], i ), ydat[i][j] );
    }
    check( spline_set.num_splines() == 5 && spline_set.num_points() == npts, "SplineSet: number of splines and of points" );
    check( ok, "SplineSet eval, eval_D, ..., eval_DDDDD by index equal the standalone splines at x = 5.3" );
    check( ok_nodes, "SplineSet by index interpolates the data of every column at the nodes" );
  }

  // ========================================================================
  // TEST 2: Evaluation by name (SplineSet_eval_xs.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n2. Testing evaluation by name:\n" );
  {
    real_type      x     = 5.0;
    vector<string> names = { "linear", "cubic", "akima", "vanleer", "pchip" };
    for ( const auto & name : names )
    {
      real_type y   = spline_set.eval( x, name );
      real_type dy  = spline_set.eval_D( x, name );
      real_type ddy = spline_set.eval_DD( x, name );
      real_type d3  = spline_set.eval_DDD( x, name );
      real_type d4  = spline_set.eval_DDDD( x, name );
      real_type d5  = spline_set.eval_DDDDD( x, name );

      fmt::print(
        "  Spline '{}' at x={}: y={:.6f}, dy={:.6f}, ddy={:.6f}, d3={:.6f}, d4={:.6f}, d5={:.6f}\n",
        name,
        x,
        y,
        dy,
        ddy,
        d3,
        d4,
        d5 );
    }
  }

  {
    bool ok = true;
    for ( integer i = 0; i < 5; ++i )
    {
      ok = ok && spline_set.get_position( cols5[i] ) == i && spline_set.header( i ) == cols5[i];
      for ( int k = 0; k <= 5; ++k )
      {
        real_type v = 0;
        switch ( k )
        {
          case 0: v = spline_set.eval( xi, cols5[i] ); break;
          case 1: v = spline_set.eval_D( xi, cols5[i] ); break;
          case 2: v = spline_set.eval_DD( xi, cols5[i] ); break;
          case 3: v = spline_set.eval_DDD( xi, cols5[i] ); break;
          case 4: v = spline_set.eval_DDDD( xi, cols5[i] ); break;
          default: v = spline_set.eval_DDDDD( xi, cols5[i] ); break;
        }
        ok = ok && v == set_k( i, k, xi );  // same polynomial piece, same operations: bitwise equal
      }
    }
    check( ok, "SplineSet evaluation by name is bitwise the evaluation by index (values and derivatives to order 5)" );
  }

  // ========================================================================
  // TEST 3: Evaluation to C array (SplineSet_eval_xv.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n3. Testing evaluation to C array:\n" );
  {
    real_type         x    = 5.0;
    integer           nspl = spline_set.num_splines();
    vector<real_type> vals( nspl ), dvals( nspl ), ddvals( nspl );
    vector<real_type> d3vals( nspl ), d4vals( nspl ), d5vals( nspl );

    spline_set.eval( x, vals.data() );
    spline_set.eval_D( x, dvals.data() );
    spline_set.eval_DD( x, ddvals.data() );
    spline_set.eval_DDD( x, d3vals.data() );
    spline_set.eval_DDDD( x, d4vals.data() );
    spline_set.eval_DDDDD( x, d5vals.data() );

    for ( integer i = 0; i < nspl; ++i )
    {
      fmt::print(
        "  Spline {}: y={:.6f}, dy={:.6f}, ddy={:.6f}, d3={:.6f}, d4={:.6f}, d5={:.6f}\n",
        i,
        vals[i],
        dvals[i],
        ddvals[i],
        d3vals[i],
        d4vals[i],
        d5vals[i] );
    }
  }

  {
    integer           nspl = spline_set.num_splines();
    vector<real_type> v[6];
    for ( auto & a : v ) a.resize( static_cast<size_t>( nspl ) );
    spline_set.eval( xi, v[0].data() );
    spline_set.eval_D( xi, v[1].data() );
    spline_set.eval_DD( xi, v[2].data() );
    spline_set.eval_DDD( xi, v[3].data() );
    spline_set.eval_DDDD( xi, v[4].data() );
    spline_set.eval_DDDDD( xi, v[5].data() );
    bool ok = true;
    for ( integer i = 0; i < nspl; ++i )
      for ( int k = 0; k <= 5; ++k ) ok = ok && close( v[k][static_cast<size_t>( i )], ref_k( i, k, xi ) );
    check( ok, "SplineSet evaluation to C array equals the standalone splines (values and derivatives to order 5)" );
  }

  // ========================================================================
  // TEST 4: Evaluation to std::vector (SplineSet_eval_xsv.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n4. Testing evaluation to std::vector:\n" );
  {
    real_type         x = 5.0;
    vector<real_type> vals, dvals, ddvals;
    vector<real_type> d3vals, d4vals, d5vals;

    spline_set.eval( x, vals );
    spline_set.eval_D( x, dvals );
    spline_set.eval_DD( x, ddvals );
    spline_set.eval_DDD( x, d3vals );
    spline_set.eval_DDDD( x, d4vals );
    spline_set.eval_DDDDD( x, d5vals );

    for ( size_t i = 0; i < vals.size(); ++i )
    {
      fmt::print(
        "  Spline {}: y={:.6f}, dy={:.6f}, ddy={:.6f}, d3={:.6f}, d4={:.6f}, d5={:.6f}\n",
        i,
        vals[i],
        dvals[i],
        ddvals[i],
        d3vals[i],
        d4vals[i],
        d5vals[i] );
    }
  }

  {
    vector<real_type> v[6];
    spline_set.eval( xi, v[0] );
    spline_set.eval_D( xi, v[1] );
    spline_set.eval_DD( xi, v[2] );
    spline_set.eval_DDD( xi, v[3] );
    spline_set.eval_DDDD( xi, v[4] );
    spline_set.eval_DDDDD( xi, v[5] );
    bool ok = true;
    for ( int k = 0; k <= 5; ++k ) ok = ok && v[k].size() == 5;
    for ( integer i = 0; ok && i < 5; ++i )
      for ( int k = 0; k <= 5; ++k ) ok = ok && close( v[k][static_cast<size_t>( i )], ref_k( i, k, xi ) );
    check( ok, "SplineSet evaluation to std::vector equals the standalone splines (values and derivatives to order 5)" );
  }

  // ========================================================================
  // TEST 5: Evaluation with GenericContainer (SplineSet_eval_gc.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n5. Testing evaluation with GenericContainer (all):\n" );
  {
    real_type                      x = 5.0;
    GC_namespace::GenericContainer gc;

    spline_set.eval( x, gc );
    auto & map = gc.get_map();
    fmt::print( "  Values:\n" );
    for ( auto & [name, value] : map ) { fmt::print( "    {}: {:.6f}\n", name, value.get_real() ); }

    // Test derivatives
    spline_set.eval_D( x, gc );
    fmt::print( "  First derivatives:\n" );
    for ( auto & [name, value] : map ) { fmt::print( "    {} dy/dx: {:.6f}\n", name, value.get_real() ); }

    spline_set.eval_DD( x, gc );
    fmt::print( "  Second derivatives:\n" );
    for ( auto & [name, value] : map ) { fmt::print( "    {} d²y/dx²: {:.6f}\n", name, value.get_real() ); }

    spline_set.eval_DDD( x, gc );
    fmt::print( "  Third derivatives:\n" );
    for ( auto & [name, value] : map ) { fmt::print( "    {} d³y/dx³: {:.6f}\n", name, value.get_real() ); }
  }

  {
    GC_namespace::GenericContainer g;
    bool                           ok = true;
    spline_set.eval( xi, g );
    ok = ok && map_real_ok( g, 0, xi, cols5, 0 );
    spline_set.eval_D( xi, g );
    ok = ok && map_real_ok( g, 1, xi, cols5, 0 );
    spline_set.eval_DD( xi, g );
    ok = ok && map_real_ok( g, 2, xi, cols5, 0 );
    spline_set.eval_DDD( xi, g );
    ok = ok && map_real_ok( g, 3, xi, cols5, 0 );
    check( ok, "SplineSet evaluation to GenericContainer (value, D, DD, DDD) equals the standalone splines" );
  }

  // ========================================================================
  // TEST 6: Evaluation with GenericContainer (specific columns)
  // ========================================================================
  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n6. Testing evaluation with GenericContainer (specific):\n" );
  {
    real_type                      x       = 5.0;
    GC_namespace::vec_string_type  columns = { "linear", "cubic", "akima" };
    GC_namespace::GenericContainer gc;

    spline_set.eval( x, columns, gc );
    auto & map = gc.get_map();
    fmt::print( "  Values for selected columns:\n" );
    for ( auto & [name, value] : map ) { fmt::print( "    {}: {:.6f}\n", name, value.get_real() ); }
  }

  {
    GC_namespace::vec_string_type  columns = { "linear", "cubic", "akima" };
    GC_namespace::GenericContainer g;
    spline_set.eval( xi, columns, g );
    check(
      map_real_ok( g, 0, xi, { "linear", "cubic", "akima" }, 0 ),
      "SplineSet evaluation of selected columns returns exactly those columns, equal to the standalone splines" );
  }

  // ========================================================================
  // TEST 7: Evaluation at multiple points (vector version)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n7. Testing evaluation at multiple points:\n" );
  {
    GC_namespace::vec_real_type    x_vec = { 1.0, 2.0, 3.0, 4.0, 5.0 };
    GC_namespace::GenericContainer gc;

    spline_set.eval( x_vec, gc );
    auto & map = gc.get_map();

    fmt::print( "  Values at multiple points:\n" );
    for ( auto & [name, value] : map )
    {
      auto & vec = value.get_vec_real();
      fmt::print( "    {}: [", name );
      for ( size_t i = 0; i < vec.size(); ++i ) { fmt::print( "{:.3f}{}", vec[i], i < vec.size() - 1 ? ", " : "" ); }
      fmt::print( "]\n" );
    }
  }

  {
    GC_namespace::vec_real_type    xs = { 1.0, 2.0, 3.0, 4.0, 5.0 };
    GC_namespace::GenericContainer g;
    spline_set.eval( xs, g );
    auto & map = g.get_map();
    bool   ok  = map.size() == 5;
    for ( integer i = 0; ok && i < 5; ++i )
    {
      auto it = map.find( cols5[i] );
      ok      = it != map.end() && it->second.get_vec_real().size() == xs.size();
      for ( size_t m = 0; ok && m < xs.size(); ++m ) ok = close( it->second.get_vec_real()[m], refs[i]->eval( xs[m] ) );
    }
    check( ok, "SplineSet evaluation at several points equals the standalone splines point by point" );
  }

  // ========================================================================
  // TEST 8: Inverse evaluation (eval2) by index (SplineSet_eval2_ii.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n8. Testing inverse evaluation (eval2) by index:\n" );
  {
    // Usiamo la prima spline (linear) come indipendente
    integer   indep = 0;
    real_type zeta  = 10.0;  // Valore della spline lineare
    real_type x;

    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      real_type y = spline_set.eval2( zeta, indep, x, i );
      fmt::print( "  For spline {} when linear={}: x={:.6f}, y={:.6f}\n", i, zeta, x, y );
    }
  }

  {
    // linear spline: lin(x) = 10 on its first interval, x = 10/11
    real_type const zeta = 10.0, xe = lin_inverse( zeta );
    bool            ok = std::abs( xe - 10.0 / 11.0 ) < 1e-15;
    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      real_type x = -1;
      real_type y = spline_set.eval2( zeta, 0, x, i );
      ok          = ok && std::abs( x - xe ) < 1e-12 && close( y, refs[i]->eval( xe ) );
      ok          = ok && std::abs( refs[0]->eval( x ) - zeta ) < 1e-11;
    }
    check( ok, "SplineSet eval2 by index: x is the solution of linear(x) = zeta, the value is spline i at x" );
  }

  // ========================================================================
  // TEST 9: Inverse evaluation (eval2) by name (SplineSet_eval2_ss.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n9. Testing inverse evaluation (eval2) by name:\n" );
  {
    string    indep = "linear";
    real_type zeta  = 10.0;
    real_type x;

    vector<string> names = { "cubic", "akima", "vanleer", "pchip" };
    for ( const auto & name : names )
    {
      real_type y = spline_set.eval2( zeta, indep, x, name );
      fmt::print( "  For spline '{}' when {}={}: x={:.6f}, y={:.6f}\n", name, indep, zeta, x, y );
    }
  }

  {
    real_type const zeta = 10.0, xe = lin_inverse( zeta );
    bool            ok = true;
    for ( integer i = 1; i < 5; ++i )
    {
      real_type x = -1;
      real_type y = spline_set.eval2( zeta, "linear", x, cols5[i] );
      ok          = ok && std::abs( x - xe ) < 1e-12 && close( y, refs[i]->eval( xe ) );
    }
    check( ok, "SplineSet eval2 by name: same abscissa and values as by index" );
  }

  // ========================================================================
  // TEST 10: Inverse evaluation derivatives (eval2_D, eval2_DD, eval2_DDD)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n10. Testing inverse evaluation derivatives:\n" );
  {
    integer   indep = 0;
    real_type zeta  = 10.0;
    real_type x;

    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      real_type dy   = spline_set.eval2_D( zeta, indep, x, i );
      real_type ddy  = spline_set.eval2_DD( zeta, indep, x, i );
      real_type dddy = spline_set.eval2_DDD( zeta, indep, x, i );
      fmt::print( "  Spline {}: dy/dζ={:.6f}, d²y/dζ²={:.6f}, d³y/dζ³={:.6f}\n", i, dy, ddy, dddy );
    }
  }

  {
    // z = linear spline: z_1 = 11 and z_2 = z_3 = 0 on the interval of zeta = 10, hence
    //  dy/dz = y_1/z_1,  d2y/dz2 = y_2/z_1^2,  d3y/dz3 = y_3/z_1^3   (y_k = k-th derivative of y with respect to x)
    real_type const zeta = 10.0, xe = lin_inverse( zeta ), zp = refs[0]->D( xe );
    bool            ok = std::abs( zp - 11.0 ) < 1e-12;
    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      real_type x = -1;
      ok          = ok && close( spline_set.eval2_D( zeta, 0, x, i ), refs[i]->D( xe ) / zp );
      ok          = ok && close( spline_set.eval2_DD( zeta, 0, x, i ), refs[i]->DD( xe ) / ( zp * zp ) );
      ok          = ok && close( spline_set.eval2_DDD( zeta, 0, x, i ), refs[i]->DDD( xe ) / ( zp * zp * zp ) );
    }
    check( ok, "SplineSet eval2_D, eval2_DD, eval2_DDD: chain rule with the linear spline as independent variable" );
  }

  // ========================================================================
  // TEST 11: Inverse evaluation to vector (SplineSet_eval2_sv.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n11. Testing inverse evaluation to vector:\n" );
  {
    integer           indep = 0;
    real_type         zeta  = 10.0;
    real_type         x;
    vector<real_type> vals;

    spline_set.eval2( indep, zeta, x, vals );
    fmt::print( "  For all splines when linear={}: x={:.6f}\n", zeta, x );
    for ( size_t i = 0; i < vals.size(); ++i ) { fmt::print( "    Spline {}: y={:.6f}\n", i, vals[i] ); }
  }

  {
    real_type const   zeta = 10.0, xe = lin_inverse( zeta );
    real_type         x    = -1;
    vector<real_type> vals;
    spline_set.eval2( 0, zeta, x, vals );
    bool ok = std::abs( x - xe ) < 1e-12 && vals.size() == 5;
    for ( integer i = 0; ok && i < 5; ++i ) ok = close( vals[static_cast<size_t>( i )], refs[i]->eval( xe ) );
    check( ok, "SplineSet eval2 to std::vector: abscissa and all the values" );
  }

  // ========================================================================
  // TEST 12: Inverse evaluation to C array (SplineSet_eval2_v.hxx)
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n12. Testing inverse evaluation to C array:\n" );
  {
    integer           indep = 0;
    real_type         zeta  = 10.0;
    real_type         x;
    vector<real_type> vals( spline_set.num_splines() );

    spline_set.eval2( indep, zeta, x, vals.data() );
    fmt::print( "  For all splines when linear={}: x={:.6f}\n", zeta, x );
    for ( size_t i = 0; i < vals.size(); ++i ) { fmt::print( "    Spline {}: y={:.6f}\n", i, vals[i] ); }
  }

  {
    real_type const   zeta = 10.0, xe = lin_inverse( zeta );
    real_type         x    = -1;
    vector<real_type> vals( 5 );
    spline_set.eval2( 0, zeta, x, vals.data() );
    bool ok = std::abs( x - xe ) < 1e-12;
    for ( integer i = 0; i < 5; ++i ) ok = ok && close( vals[static_cast<size_t>( i )], refs[i]->eval( xe ) );
    check( ok, "SplineSet eval2 to C array: abscissa and all the values" );
  }

  // ========================================================================
  // TEST 13: Inverse evaluation with GenericContainer (SplineSet_eval2_gc.hxx)
  // ========================================================================
  fmt::print(
    fg( fmt::color::cyan ) | fmt::emphasis::bold,
    "\n13. Testing inverse evaluation with GenericContainer:\n" );
  {
    integer                        indep = 0;
    real_type                      zeta  = 10.0;
    real_type                      x;
    GC_namespace::GenericContainer gc;

    spline_set.eval2( zeta, indep, x, gc );
    auto & map = gc.get_map();
    fmt::print( "  For all splines when linear={}: x={:.6f}\n", zeta, x );
    for ( auto & [name, value] : map ) { fmt::print( "    {}: {:.6f}\n", name, value.get_real() ); }
  }

  {
    real_type const                zeta = 10.0, xe = lin_inverse( zeta );
    real_type                      x    = -1;
    GC_namespace::GenericContainer g;
    spline_set.eval2( zeta, 0, x, g );
    check(
      std::abs( x - xe ) < 1e-12 && map_real_ok( g, 0, xe, cols5, 0 ),
      "SplineSet eval2 to GenericContainer: abscissa and all the values" );
  }

  // ========================================================================
  // TEST 14: Multiple point inverse evaluation with GenericContainer
  // ========================================================================
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n14. Testing multiple point inverse evaluation:\n" );
  {
    integer                        indep = 0;
    GC_namespace::vec_real_type    zetas = { 5.0, 10.0, 15.0 };
    GC_namespace::GenericContainer gc;

    spline_set.eval2( zetas, indep, gc );
    auto & map = gc.get_map();

    fmt::print( "  Values at multiple zeta points:\n" );
    for ( auto & [name, value] : map )
    {
      auto & vec = value.get_vec_real();
      fmt::print( "    {}: [", name );
      for ( size_t i = 0; i < vec.size(); ++i ) { fmt::print( "{:.3f}{}", vec[i], i < vec.size() - 1 ? ", " : "" ); }
      fmt::print( "]\n" );
    }
  }

  {
    // zeta = 5, 10, 15 on the linear spline (0, 11, 12, 13, 14, 15, ...): x = 5/11, 10/11 and the node 5
    GC_namespace::vec_real_type    zetas = { 5.0, 10.0, 15.0 };
    GC_namespace::GenericContainer g;
    spline_set.eval2( zetas, 0, g );
    auto & map = g.get_map();
    bool   ok  = map.size() == 5;
    for ( integer i = 0; ok && i < 5; ++i )
    {
      auto it = map.find( cols5[i] );
      ok      = it != map.end() && it->second.get_vec_real().size() == zetas.size();
      for ( size_t m = 0; ok && m < zetas.size(); ++m )
        ok = close( it->second.get_vec_real()[m], refs[i]->eval( lin_inverse( zetas[m] ) ) );
    }
    check( ok, "SplineSet eval2 at several zeta: every column at the abscissae solving linear(x) = zeta" );
  }

  // ========================================================================
  // TEST 15: Autodiff support (if compiled)
  // ========================================================================
#ifdef AUTODIFF_SUPPORT
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n15. Testing autodiff support:\n" );
  {
    using namespace autodiff;

    // First order autodiff
    dual1st x = 5.0;
    x.grad    = 1.0;  // Derivative wrt x

    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      dual1st y = spline_set.eval( x, i );
      fmt::print( "  Spline {}: y={:.6f}, dy/dx={:.6f}\n", i, y.val, y.grad );
    }

    // Test with string names
    dual1st y_cubic = spline_set.eval( x, "cubic" );
    fmt::print( "  Spline 'cubic': y={:.6f}, dy/dx={:.6f}\n", y_cubic.val, y_cubic.grad );

    bool ok = true;
    for ( integer i = 0; i < spline_set.num_splines(); ++i )
    {
      dual1st const yi = spline_set.eval( x, i );
      ok = ok && close( yi.val, refs[i]->eval( 5.0 ) ) && close( yi.grad, spline_set.eval_D( 5.0, i ) );
    }
    ok = ok && close( y_cubic.val, cub.eval( 5.0 ) ) && close( y_cubic.grad, spline_set.eval_D( 5.0, "cubic" ) );
    check( ok, "SplineSet autodiff evaluation: value and gradient are those of the real evaluation" );
  }
#endif

  fmt::print(
    fg( fmt::color::green ) | fmt::emphasis::bold,
    "\n✅ All SplineSet evaluation methods tested successfully!\n" );
}

// ============================================================================
// TEST 2D SPLINES WITH AUTODIFF
// ============================================================================

void test_2D_splines_with_autodiff()
{
  print_header( "2D SPLINES AUTODIFF CONSISTENCY TEST" );

  // Create test grid
  integer           nx = 5;
  integer           ny = 5;
  vector<real_type> X( nx ), Y( ny );
  vector<real_type> Z( nx * ny );

  // Create a simple test function: f(x,y) = x^2 + y^2 + sin(2πx)cos(2πy)
  for ( integer i = 0; i < nx; ++i )
  {
    X[i] = static_cast<real_type>( i ) / ( nx - 1 );  // x in [0,1]
  }
  for ( integer j = 0; j < ny; ++j )
  {
    Y[j] = static_cast<real_type>( j ) / ( ny - 1 );  // y in [0,1]
  }

  // Fill Z matrix
  for ( integer i = 0; i < nx; ++i )
  {
    for ( integer j = 0; j < ny; ++j )
    {
      real_type x   = X[i];
      real_type y   = Y[j];
      Z[i * ny + j] = x * x + y * y + sin( 2.0 * m_pi * x ) * cos( 2.0 * m_pi * y );
    }
  }

  // Define test points (including points between grid nodes)
  vector<real_type> test_x = { 0.1, 0.25, 0.5, 0.75, 0.9 };
  vector<real_type> test_y = { 0.15, 0.35, 0.55, 0.75, 0.85 };

  // Test different 2D spline types
  vector<pair<SplineType2D, string>> spline_types = { { SplineType2D::BILINEAR, "Bilinear" },
                                                      { SplineType2D::BICUBIC_CUBIC, "Bicubic (CUBIC)" },
                                                      { SplineType2D::BICUBIC_AKIMA, "Bicubic (AKIMA)" },
                                                      { SplineType2D::BICUBIC_VANLEER, "Bicubic (VANLEER)" },
                                                      { SplineType2D::BICUBIC_PCHIP, "Bicubic (PCHIP)" },
                                                      { SplineType2D::BIQUINTIC_CUBIC, "Biquintic (CUBIC)" },
                                                      { SplineType2D::BIQUINTIC_AKIMA, "Biquintic (AKIMA)" },
                                                      { SplineType2D::BIQUINTIC_VANLEER, "Biquintic (VANLEER)" },
                                                      { SplineType2D::BIQUINTIC_PCHIP, "Biquintic (PCHIP)" } };

  fmt::print(
    TABLE_COLOR,
    "\n┌──────────────────────────┬────────────┬────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "│ {:^24} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │\n"
    "├──────────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n",
    "2D Spline Type",
    "max|ΔDx|",
    "max|ΔDy|",
    "max|ΔDxx|",
    "max|ΔDxy|",
    "max|ΔDyy|",
    "Status" );

  for ( const auto & [spline_type, type_name] : spline_types )
  {
    try
    {
      Spline2D spline2d( type_name );
      spline2d.build( spline_type, X, Y, Z );

      // data Z(i,j) = Z[i*ny+j] on the 5 x 5 grid of the unit square
      int const cont = spline_type == SplineType2D::BILINEAR ? 0 : static_cast<int>( spline_type ) <= 4 ? 1 : 2;
      surface_checks( spline2d, type_name + " 5x5", cont, [&]( integer i, integer j ) { return Z[i * ny + j]; } );

      real_type max_error_Dx  = 0.0;
      real_type max_error_Dy  = 0.0;
      real_type max_error_Dxx = 0.0;
      real_type max_error_Dxy = 0.0;
      real_type max_error_Dyy = 0.0;
      // Test at various points
      for ( real_type x : test_x )
      {
        for ( real_type y : test_y )
        {
          // Skip points exactly at boundaries for derivative testing
          if ( ( x == 0.0 || x == 1.0 ) && ( y == 0.0 || y == 1.0 ) ) continue;

          // Compute derivatives using spline methods
          real_type Dx_spline  = spline2d.Dx( x, y );
          real_type Dy_spline  = spline2d.Dy( x, y );
          real_type Dxx_spline = spline2d.Dxx( x, y );
          real_type Dxy_spline = spline2d.Dxy( x, y );
          real_type Dyy_spline = spline2d.Dyy( x, y );

#ifdef AUTODIFF_SUPPORT
          // Compute derivatives using autodiff
          using namespace autodiff;

          // First derivatives using dual1st
          dual1st x_dual = x;
          dual1st y_dual = y;
          x_dual.grad    = 1.0;  // Derivative wrt x
          y_dual.grad    = 0.0;

          dual1st   z_dual_x    = spline2d.eval( x_dual, y_dual );
          real_type Dx_autodiff = z_dual_x.grad;

          x_dual.grad           = 0.0;
          y_dual.grad           = 1.0;  // Derivative wrt y
          dual1st   z_dual_y    = spline2d.eval( x_dual, y_dual );
          real_type Dy_autodiff = z_dual_y.grad;

          // Second derivatives using DD method (more reliable)
          real_type dd[6];
          spline2d.DD( x, y, dd );
          real_type Dxx_autodiff = dd[3];
          real_type Dxy_autodiff = dd[4];
          real_type Dyy_autodiff = dd[5];

          // Compare results
          real_type error_Dx  = std::abs( Dx_spline - Dx_autodiff );
          real_type error_Dy  = std::abs( Dy_spline - Dy_autodiff );
          real_type error_Dxx = std::abs( Dxx_spline - Dxx_autodiff );
          real_type error_Dxy = std::abs( Dxy_spline - Dxy_autodiff );
          real_type error_Dyy = std::abs( Dyy_spline - Dyy_autodiff );

          max_error_Dx  = std::max( max_error_Dx, error_Dx );
          max_error_Dy  = std::max( max_error_Dy, error_Dy );
          max_error_Dxx = std::max( max_error_Dxx, error_Dxx );
          max_error_Dxy = std::max( max_error_Dxy, error_Dxy );
          max_error_Dyy = std::max( max_error_Dyy, error_Dyy );
#endif
        }
      }

      // Determine status color and symbol
      bool      all_ok    = true;
      real_type tolerance = 1e-8;

      if ( max_error_Dx > tolerance ) all_ok = false;
      if ( max_error_Dy > tolerance ) all_ok = false;
      if ( max_error_Dxx > tolerance ) all_ok = false;
      if ( max_error_Dxy > tolerance ) all_ok = false;
      if ( max_error_Dyy > tolerance ) all_ok = false;

      check( all_ok, type_name + ": Dx, Dy (autodiff) and Dxx, Dxy, Dyy (DD) agree with the single derivatives at the test points" );

      fmt::color status_color  = all_ok ? fmt::color::green : fmt::color::yellow;
      string     status_symbol = all_ok ? "✓ PASS" : "⚠ WARN";

      if (
        !all_ok && ( max_error_Dx > 1e-6 || max_error_Dy > 1e-6 || max_error_Dxx > 1e-5 || max_error_Dxy > 1e-5 ||
                     max_error_Dyy > 1e-5 ) )
      {
        status_color  = fmt::color::red;
        status_symbol = "✗ FAIL";
      }

      // Print row
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::white ), "{:<24} ", type_name );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( get_jump_color( max_error_Dx, 1e-10 ) ), "{:>10.2e} ", max_error_Dx );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( get_jump_color( max_error_Dy, 1e-10 ) ), "{:>10.2e} ", max_error_Dy );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( get_jump_color( max_error_Dxx, 1e-10 ) ), "{:>10.2e} ", max_error_Dxx );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( get_jump_color( max_error_Dxy, 1e-10 ) ), "{:>10.2e} ", max_error_Dxy );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( get_jump_color( max_error_Dyy, 1e-10 ) ), "{:>10.2e} ", max_error_Dyy );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( status_color ), "{:^10} ", status_symbol );
      fmt::print( TABLE_COLOR, "│\n" );
    }
    catch ( const std::exception & e )
    {
      check( false, type_name + ": 2D autodiff test threw: " + e.what() );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::white ), "{:<24} ", type_name );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERROR" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERROR" );
      fmt::print( TABLE_COLOR, "│\n" );

      fmt::print( fg( fmt::color::yellow ), "  Error: {}\n", e.what() );
    }
  }

  fmt::print(
    TABLE_COLOR,
    "└──────────────────────────┴────────────┴────────────┴────────────┴────────────┴────────────┴────────────┘\n" );

  // Additional detailed test for a specific spline type
  fmt::print( fg( fmt::color::cyan ) | fmt::emphasis::bold, "\n📊 DETAILED TEST FOR BICUBIC (CUBIC) SPLINE:\n" );

  try
  {
    Spline2D spline2d( "TestBicubic" );
    spline2d.build( SplineType2D::BICUBIC_CUBIC, X, Y, Z );

    // Test point in the middle
    real_type x_test = 0.5;
    real_type y_test = 0.5;

    fmt::print( "Test point: x = {}, y = {}\n", x_test, y_test );

    // Using direct methods
    real_type z_direct   = spline2d.eval( x_test, y_test );
    real_type Dx_direct  = spline2d.Dx( x_test, y_test );
    real_type Dy_direct  = spline2d.Dy( x_test, y_test );
    real_type Dxx_direct = spline2d.Dxx( x_test, y_test );
    real_type Dxy_direct = spline2d.Dxy( x_test, y_test );
    real_type Dyy_direct = spline2d.Dyy( x_test, y_test );

    fmt::print( "Direct methods:\n" );
    fmt::print( "  z   = {:.12f}\n", z_direct );
    fmt::print( "  Dx  = {:.12f}\n", Dx_direct );
    fmt::print( "  Dy  = {:.12f}\n", Dy_direct );
    fmt::print( "  Dxx = {:.12f}\n", Dxx_direct );
    fmt::print( "  Dxy = {:.12f}\n", Dxy_direct );
    fmt::print( "  Dyy = {:.12f}\n", Dyy_direct );

#ifdef AUTODIFF_SUPPORT
    using namespace autodiff;

    // Using autodiff for first derivatives
    dual1st x_ad1 = x_test;
    dual1st y_ad1 = y_test;
    x_ad1.grad    = 1.0;
    y_ad1.grad    = 0.0;

    dual1st z_ad_x = spline2d.eval( x_ad1, y_ad1 );

    x_ad1.grad     = 0.0;
    y_ad1.grad     = 1.0;
    dual1st z_ad_y = spline2d.eval( x_ad1, y_ad1 );

    fmt::print( "\nAutodiff (dual1st):\n" );
    fmt::print( "  Dx  = {:.12f}\n", z_ad_x.grad );
    fmt::print( "  Dy  = {:.12f}\n", z_ad_y.grad );

    // Using DD method for second derivatives (more reliable)
    real_type dd[6];
    spline2d.DD( x_test, y_test, dd );

    fmt::print( "\nDD method:\n" );
    fmt::print( "  Dxx = {:.12f}\n", dd[3] );
    fmt::print( "  Dxy = {:.12f}\n", dd[4] );
    fmt::print( "  Dyy = {:.12f}\n", dd[5] );

    // Check consistency
    fmt::print( "\nConsistency check:\n" );
    fmt::print( "  |Dx_direct - Dx_autodiff| = {:.2e}\n", std::abs( Dx_direct - z_ad_x.grad ) );
    fmt::print( "  |Dy_direct - Dy_autodiff| = {:.2e}\n", std::abs( Dy_direct - z_ad_y.grad ) );
    fmt::print( "  |Dxx_direct - Dxx_DD|     = {:.2e}\n", std::abs( Dxx_direct - dd[3] ) );
    fmt::print( "  |Dxy_direct - Dxy_DD|     = {:.2e}\n", std::abs( Dxy_direct - dd[4] ) );
    fmt::print( "  |Dyy_direct - Dyy_DD|     = {:.2e}\n", std::abs( Dyy_direct - dd[5] ) );

    check(
      std::abs( Dx_direct - z_ad_x.grad ) < 1e-10 && std::abs( Dy_direct - z_ad_y.grad ) < 1e-10 &&
        std::abs( Dxx_direct - dd[3] ) < 1e-10 && std::abs( Dxy_direct - dd[4] ) < 1e-10 &&
        std::abs( Dyy_direct - dd[5] ) < 1e-10,
      "Bicubic (CUBIC) at (0.5,0.5): direct, autodiff and DD derivatives agree" );
#endif
    // (0.5,0.5) is the node (2,2) of the 5 x 5 grid
    check( std::abs( z_direct - Z[2 * ny + 2] ) < 1e-12 * 3, "Bicubic (CUBIC) at (0.5,0.5): value is the datum of the node (2,2)" );
    // the data are x^2 + y^2 + sin(2 pi x) cos(2 pi y): at the node (2,2) the data value is 0.5
    check( std::abs( Z[2 * ny + 2] - 0.5 ) < 1e-14, "data at (0.5,0.5): 0.25 + 0.25 + sin(pi) cos(pi) = 0.5" );
  }
  catch ( const std::exception & e )
  {
    fmt::print( fg( fmt::color::red ), "Error in detailed test: {}\n", e.what() );
    check( false, string( "detailed Bicubic test threw: " ) + e.what() );
  }

  fmt::print( fg( fmt::color::green ) | fmt::emphasis::bold, "\n✅ 2D Splines autodiff consistency test completed!\n" );
}

// ============================================================================
// TEST 2D SPLINE CONTINUITY
// ============================================================================

void test_2D_spline_continuity()
{
  print_header( "2D SPLINE DERIVATIVE CONTINUITY TEST" );

  // Create a grid with potential discontinuities
  integer           nx = 6;
  integer           ny = 6;
  vector<real_type> X( nx ), Y( ny );
  vector<real_type> Z( nx * ny );

  // Non-uniform grid to test interpolation
  for ( integer i = 0; i < nx; ++i )
  {
    X[i] = static_cast<real_type>( i * i ) / ( ( nx - 1 ) * ( nx - 1 ) );  // Quadratic spacing
  }
  for ( integer j = 0; j < ny; ++j )
  {
    Y[j] = static_cast<real_type>( j ) / ( ny - 1 );  // Uniform in y
  }

  // Create Z with some variations
  for ( integer i = 0; i < nx; ++i )
  {
    for ( integer j = 0; j < ny; ++j )
    {
      real_type x = X[i];
      real_type y = Y[j];
      // Function with some sharp features
      Z[i * ny + j] = sin( 4.0 * m_pi * x ) * cos( 3.0 * m_pi * y ) +
                      0.5 * exp( -10.0 * ( ( x - 0.5 ) * ( x - 0.5 ) + ( y - 0.5 ) * ( y - 0.5 ) ) );
    }
  }

  vector<pair<SplineType2D, string>> spline_types = { { SplineType2D::BILINEAR, "Bilinear" },
                                                      { SplineType2D::BICUBIC_CUBIC, "Bicubic (CUBIC)" },
                                                      { SplineType2D::BICUBIC_AKIMA, "Bicubic (AKIMA)" },
                                                      { SplineType2D::BIQUINTIC_CUBIC, "Biquintic (CUBIC)" } };

  real_type tolerance = 1e-10;

  // distance of the probes from a grid line. The jump tolerance is 1e-10: with 1e-12 the smooth variation of Dx
  // across the 2e-12 gap (|Dxx| up to a few hundred for the Akima slopes) was already above the tolerance, so the
  // probe reported a spurious C1 failure for Bicubic (AKIMA). 1e-14 is still more than 50 ulp for x, y <= 1.
  real_type const eps_probe = 1e-14;

  fmt::print(
    TABLE_COLOR,
    "\n"
    "┌──────────────────────────┬────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "│ {:^24} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │\n"
    "├──────────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n",
    "2D Spline Type",
    "C⁰(x)",
    "C⁰(y)",
    "C¹(x)",
    "C¹(y)",
    "Status" );

  for ( const auto & [spline_type, type_name] : spline_types )
  {
    try
    {
      Spline2D spline2d( type_name );
      spline2d.build( spline_type, X, Y, Z );

      // non uniform x grid i^2/25, uniform y grid; data Z(i,j) = Z[i*ny+j]
      int const cont = spline_type == SplineType2D::BILINEAR ? 0 : static_cast<int>( spline_type ) <= 4 ? 1 : 2;
      surface_checks( spline2d, type_name + " 6x6 non uniform", cont, [&]( integer i, integer j ) { return Z[i * ny + j]; } );

      // Test continuity along x direction (vertical lines)
      size_t disc_x_c0 = 0, disc_x_c1 = 0;
      size_t disc_y_c0 = 0, disc_y_c1 = 0;

      // Test along internal x grid lines
      for ( integer j = 1; j < ny - 1; ++j )
      {
        real_type y = Y[j];
        for ( integer i = 1; i < nx; ++i )
        {
          real_type x_left  = X[i] - eps_probe;
          real_type x_right = X[i] + eps_probe;

          // C⁰ continuity
          real_type z_left  = spline2d.eval( x_left, y );
          real_type z_right = spline2d.eval( x_right, y );
          if ( !is_approx( z_left, z_right, tolerance, 1e-8 ) ) { disc_x_c0++; }

          // C¹ continuity (Dx)
          real_type Dx_left  = spline2d.Dx( x_left, y );
          real_type Dx_right = spline2d.Dx( x_right, y );
          if ( !is_approx( Dx_left, Dx_right, tolerance, 1e-8 ) ) { disc_x_c1++; }
        }
      }

      // Test along internal y grid lines
      for ( integer i = 1; i < nx - 1; ++i )
      {
        real_type x = X[i];
        for ( integer j = 1; j < ny; ++j )
        {
          real_type y_bottom = Y[j] - eps_probe;
          real_type y_top    = Y[j] + eps_probe;

          // C⁰ continuity
          real_type z_bottom = spline2d.eval( x, y_bottom );
          real_type z_top    = spline2d.eval( x, y_top );
          if ( !is_approx( z_bottom, z_top, tolerance, 1e-8 ) ) { disc_y_c0++; }

          // C¹ continuity (Dy)
          real_type Dy_bottom = spline2d.Dy( x, y_bottom );
          real_type Dy_top    = spline2d.Dy( x, y_top );
          if ( !is_approx( Dy_bottom, Dy_top, tolerance, 1e-8 ) ) { disc_y_c1++; }
        }
      }

      // Determine status
      bool has_c0_discontinuity = ( disc_x_c0 > 0 ) || ( disc_y_c0 > 0 );
      bool has_c1_discontinuity = ( disc_x_c1 > 0 ) || ( disc_y_c1 > 0 );

      // every type is continuous, the bicubic and biquintic ones have continuous first derivatives across the lines
      check( !has_c0_discontinuity, type_name + ": value is continuous across the grid lines (probe at 1e-12)" );
      if ( spline_type != SplineType2D::BILINEAR )
        check( !has_c1_discontinuity, type_name + ": Dx, Dy are continuous across the grid lines (probe at 1e-12)" );

      string continuity_class;
      if ( has_c0_discontinuity ) { continuity_class = "C⁻¹"; }
      else if ( has_c1_discontinuity ) { continuity_class = "C⁰"; }
      else
      {
        continuity_class = "C¹⁺";
      }

      fmt::color class_color = fmt::color::green;
      if ( continuity_class == "C⁻¹" )
        class_color = fmt::color::red;
      else if ( continuity_class == "C⁰" )
        class_color = fmt::color::yellow;

      // Print row
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::white ), "{:<24} ", type_name );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( disc_x_c0 > 0 ? fmt::color::red : fmt::color::green ), "{:>10} ", disc_x_c0 );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( disc_y_c0 > 0 ? fmt::color::red : fmt::color::green ), "{:>10} ", disc_y_c0 );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( disc_x_c1 > 0 ? fmt::color::yellow : fmt::color::green ), "{:>10} ", disc_x_c1 );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( disc_y_c1 > 0 ? fmt::color::yellow : fmt::color::green ), "{:>10} ", disc_y_c1 );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( class_color ), "{:^10} ", continuity_class );
      fmt::print( TABLE_COLOR, "│\n" );
    }
    catch ( const std::exception & e )
    {
      check( false, type_name + ": 2D continuity test threw: " + e.what() );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::white ), "{:<24} ", type_name );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERR" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERR" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERR" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERR" );
      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( fmt::color::red ), "{:^10} ", "ERROR" );
      fmt::print( TABLE_COLOR, "│\n" );
    }
  }

  fmt::print(
    TABLE_COLOR,
    "└──────────────────────────┴────────────┴────────────┴────────────┴────────────┴────────────┘\n" );

  fmt::print( fg( fmt::color::cyan ), "\nLegend:\n" );
  fmt::print( "  C⁰(x): Number of C⁰ discontinuities along x direction\n" );
  fmt::print( "  C⁰(y): Number of C⁰ discontinuities along y direction\n" );
  fmt::print( "  C¹(x): Number of C¹ discontinuities (Dx jumps) along x direction\n" );
  fmt::print( "  C¹(y): Number of C¹ discontinuities (Dy jumps) along y direction\n" );
  fmt::print( "  C⁻¹: Function discontinuity (worst case)\n" );
  fmt::print( "  C⁰: Function continuous, derivative discontinuous\n" );
  fmt::print( "  C¹⁺: At least C¹ continuous\n" );

  fmt::print( fg( fmt::color::green ) | fmt::emphasis::bold, "\n✅ 2D Spline continuity test completed!\n" );
}

// ============================================================================
// MAIN FUNCTION - MODIFIED FOR DERIVATIVE CONTINUITY TESTING
// ============================================================================

int main()
{
  print_header( "SPLINE DERIVATIVE CONTINUITY TEST SUITE" );

  // Tolerance for considering a derivative continuous
  real_type tolerance = 1e-10;

  // Store overall results for summary
  map<string, vector<DerivativeContinuityResult>> all_results;

  polynomial_checks();

  for ( integer k = 0; k < 7; ++k )
  {
    fmt::print( fg( fmt::color::magenta ) | fmt::emphasis::bold, "\n\n📊 DATASET {} ANALYSIS\n", k );

    real_type * xx{ nullptr };
    real_type * yy{ nullptr };
    string      dataset_name;

    switch ( k )
    {
      case 0:
        xx           = xx0;
        yy           = yy0;
        dataset_name = "Akima Test 0";
        break;
      case 1:
        xx           = xx1;
        yy           = yy1;
        dataset_name = "Akima Test 1";
        break;
      case 2:
        xx           = xx2;
        yy           = yy2;
        dataset_name = "Akima Test 2";
        break;
      case 3:
        xx           = xx3;
        yy           = yy3;
        dataset_name = "RPN 14";
        break;
      case 4:
        xx           = xx4;
        yy           = yy4;
        dataset_name = "Titanium";
        break;
      case 5:
        xx           = xx5;
        yy           = yy5;
        dataset_name = "Toolpath";
        break;
      case 6:
        xx           = xx6;
        yy           = yy6;
        dataset_name = "Monotone";
        break;
    }

    integer npts = nn[k];

    // Create spline objects
    LinearSpline   li;
    ConstantSpline co;
    AkimaSpline    ak;
    CubicSpline    cs;
    VanLeerSpline  vl;
    PchipSpline    pc;

    // Quintic spline subtypes
    QuinticSpline qs_cubic( Spline_sub_type::CUBIC, "Quintic (CUBIC)" );
    QuinticSpline qs_pchip( Spline_sub_type::PCHIP, "Quintic (PCHIP)" );
    QuinticSpline qs_akima( Spline_sub_type::AKIMA, "Quintic (AKIMA)" );
    QuinticSpline qs_vanleer( Spline_sub_type::VANLEER, "Quintic (VANLEER)" );

    vector<pair<Splines::Spline *, string>> splines = { { &li, "Linear" },
                                                        { &co, "Constant" },
                                                        { &ak, "Akima" },
                                                        { &cs, "Cubic" },
                                                        { &vl, "VanLeer" },
                                                        { &pc, "Pchip" },
                                                        { &qs_cubic, "Quintic (CUBIC)" },
                                                        { &qs_pchip, "Quintic (PCHIP)" },
                                                        { &qs_akima, "Quintic (AKIMA)" },
                                                        { &qs_vanleer, "Quintic (VANLEER)" } };

    // Build all splines
    for ( auto & [spline_ptr, name] : splines )
    {
      spline_ptr->clear();
      spline_ptr->reserve( npts );
      for ( integer i = 0; i < npts; ++i ) { spline_ptr->push_back( xx[i], yy[i] ); }
      spline_ptr->build();
    }

    // Rigorous checks on every spline built from this dataset
    for ( auto & [spline_ptr, name] : splines )
      spline_checks( *spline_ptr, fmt::format( "dataset {} ({}) {}", k, dataset_name, name ), xx, yy, npts );

    // Test derivative continuity for each spline
    vector<DerivativeContinuityResult> dataset_results;

    for ( auto & [spline_ptr, name] : splines )
    {
      fmt::print( fg( fmt::color::cyan ), "  Testing {}... ", name );

      // Use template specialization to call the right function
      auto test_spline = [&]( auto & spline, std::string const & Name )
      { return test_derivative_continuity( spline, Name, npts, xx, tolerance ); };

      DerivativeContinuityResult result = test_spline( *spline_ptr, name );
      dataset_results.push_back( result );

      // the derivatives up to the guaranteed class must be continuous at every interior knot
      // (counter d = 0 is D1: it must vanish for every class >= 1)
      for ( int d = 0; d < continuity_class( spline_ptr->type() ) && d < 5; ++d )
        check(
          result.discontinuity_points[static_cast<size_t>( d )] == 0,
          fmt::format( "dataset {} {}: no discontinuity of D{} (mixed abs/rel test)", k, name, d + 1 ) );

      // Check if all derivatives are continuous
      bool all_continuous = true;
      for ( size_t d = 0; d < 5; ++d )
      {
        if ( result.discontinuity_points[d] > 0 )
        {
          all_continuous = false;
          break;
        }
      }

      if ( all_continuous ) { fmt::print( fg( fmt::color::green ), "✓ All derivatives continuous\n" ); }
      else
      {
        fmt::print( fg( fmt::color::yellow ), "⚠ Some discontinuities found\n" );
      }

      // Store for overall summary
      all_results[name].push_back( result );
    }

    // Print table for this dataset
    print_derivative_continuity_table( dataset_results, k, dataset_name, tolerance );

    // Print detailed discontinuity information
    print_discontinuity_details( dataset_results );
  }

  // ==========================================================================
  // OVERALL SUMMARY
  // ==========================================================================

  print_header( "OVERALL DERIVATIVE CONTINUITY SUMMARY" );

  fmt::print(
    TABLE_COLOR,
    "\n"
    "┌────────────────────────┬──────────┬──────────┬──────────┬──────────┬──────────┬──────────────┐\n"
    "│ {:^22} │ {:^8} │ {:^8} │ {:^8} │ {:^8} │ {:^8} │ {:^12} │\n"
    "├────────────────────────┼──────────┼──────────┼──────────┼──────────┼──────────┼──────────────┤\n",
    "Spline Type",
    "C⁰",
    "C¹",
    "C²",
    "C³",
    "C⁴",
    "Theoretical" );

  // Theoretical continuity classes
  map<string, string> theoretical_continuity = { { "Constant", "C⁻¹" },       { "Linear", "C⁰" },
                                                 { "Akima", "C¹" },           { "Cubic", "C²" },
                                                 { "VanLeer", "C¹" },         { "Pchip", "C¹" },
                                                 { "Quintic (CUBIC)", "C²" }, { "Quintic (PCHIP)", "C²" },
                                                 { "Quintic (AKIMA)", "C²" }, { "Quintic (VANLEER)", "C²" } };

  integer sz = static_cast<integer>( all_results.size() );
  for ( const auto & [spline_name, results] : all_results )
  {
    // Calculate percentage of datasets where each derivative is continuous
    vector<real_type> continuity_percent( 5, 0.0 );
    size_t            num_datasets = results.size();

    for ( const auto & result : results )
    {
      for ( integer d = 0; d < 5; ++d )
      {
        if ( result.discontinuity_points[d] == 0 ) { continuity_percent[d] += 1.0; }
      }
    }

    // Convert to percentages
    for ( integer d = 0; d < 5; ++d ) { continuity_percent[d] = 100.0 * continuity_percent[d] / static_cast<real_type>( num_datasets ); }

    // Determine empirical continuity class
    string empirical_class = "C⁴⁺";
    for ( integer d = 0; d < 5; ++d )
    {
      if ( continuity_percent[d] < 100.0 )
      {
        if ( d == 0 )
          empirical_class = "C⁻¹";
        else if ( d == 1 )
          empirical_class = "C⁰";
        else if ( d == 2 )
          empirical_class = "C¹";
        else if ( d == 3 )
          empirical_class = "C²";
        else if ( d == 4 )
          empirical_class = "C³";
        break;
      }
    }

    // Get theoretical class
    string theoretical_class = theoretical_continuity[spline_name];

    // Color for theoretical vs empirical match
    fmt::color class_color = fmt::color::white;
    if ( empirical_class == theoretical_class ) { class_color = fmt::color::green; }
    else if ( empirical_class > theoretical_class )
    {
      // Better than expected
      class_color = fmt::color::light_green;
    }
    else
    {
      // Worse than expected
      class_color = fmt::color::yellow;
      if ( empirical_class < "C¹" ) class_color = fmt::color::red;
    }

    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( fmt::color::white ), "{:<22} ", spline_name );

    // Print continuity percentages
    for ( integer d = 0; d < 5; ++d )
    {
      fmt::color percent_color = fmt::color::green;
      if ( continuity_percent[d] < 100.0 ) percent_color = fmt::color::yellow;
      if ( continuity_percent[d] < 50.0 ) percent_color = fmt::color::red;

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( percent_color ), "{:>7.2f}% ", continuity_percent[d] );
    }

    // Print theoretical class
    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( class_color ), "{:^12}", theoretical_class );
    fmt::print( TABLE_COLOR, " │\n" );

    // Separator
    if ( --sz > 0 )
    {
      fmt::print(
        fg( fmt::color::cyan ),
        "├────────────────────────┼──────────┼──────────┼──────────┼──────────┼──────────┼──────────────┤\n" );
    }
  }

  fmt::print(
    TABLE_COLOR,
    "└────────────────────────┴──────────┴──────────┴──────────┴──────────┴──────────┴──────────────┘\n" );

  // ==========================================================================
  // SPECIAL ANALYSIS FOR QUINTIC SUBTYPES
  // ==========================================================================

  print_header( "QUINTIC SPLINE SUBTYPE COMPARISON" );

  // List of quintic subtypes
  vector<string> quintic_subtypes = { "Quintic (CUBIC)", "Quintic (PCHIP)", "Quintic (AKIMA)", "Quintic (VANLEER)" };

  fmt::print(
    TABLE_COLOR,
    "\n"
    "┌────────────────────────┬────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "│ {:^22} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │\n"
    "├────────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n",
    "Quintic Subtype",
    "Avg |ΔD¹|",
    "Avg |ΔD²|",
    "Avg |ΔD³|",
    "Avg |ΔD⁴|",
    "Avg |ΔD⁵|" );

  integer nv = static_cast<integer>( quintic_subtypes.size() );
  for ( const string & subtype : quintic_subtypes )
  {
    const auto & results = all_results[subtype];

    // Calculate average jumps across all datasets
    vector<real_type> avg_jumps( 5, 0.0 );
    size_t            num_datasets = results.size();

    for ( const auto & result : results )
    {
      for ( integer d = 0; d < 5; ++d ) { avg_jumps[d] += result.avg_jumps[d]; }
    }

    for ( integer d = 0; d < 5; ++d ) { avg_jumps[d] /= static_cast<real_type>( num_datasets ); }

    fmt::print( TABLE_COLOR, "│ " );
    fmt::print( fg( fmt::color::white ), "{:<22} ", subtype );

    for ( integer d = 0; d < 5; ++d )
    {
      real_type  jump       = avg_jumps[d];
      fmt::color jump_color = get_jump_color( jump, tolerance );

      fmt::print( TABLE_COLOR, "│ " );
      fmt::print( fg( jump_color ), "{:>10.1e} ", jump );
    }
    fmt::print( TABLE_COLOR, "│\n" );

    // Separator
    if ( --nv > 0 )
    {
      fmt::print(
        fg( fmt::color::cyan ),
        "├────────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n" );
    }
  }

  fmt::print(
    TABLE_COLOR,
    "└────────────────────────┴────────────┴────────────┴────────────┴────────────┴────────────┘\n" );

  // ==========================================================================
  // TEST 2D SPLINES
  // ==========================================================================

  test_2D_splines_with_autodiff();
  test_2D_spline_continuity();

  // ==========================================================================
  // TEST SPLINESET EVALUATION METHODS
  // ==========================================================================

  test_SplineSet_evaluation();

  // ==========================================================================
  // CONCLUSION
  // ==========================================================================

  print_header( "TEST CONCLUSIONS" );

  fmt::print( fg( fmt::color::green ) | fmt::emphasis::bold, "\n✅ KEY FINDINGS:\n\n" );

  fmt::print(
    fg( fmt::color::white ),
    "1. Linear splines: Should be C⁰ (continuous). Discontinuities in first derivative expected.\n"
    "2. Constant splines: Should be C⁻¹ (discontinuous). Discontinuities in function values expected.\n"
    "3. Cubic/VanLeer splines: Should be C¹ (once differentiable). Should have continuous D¹.\n"
    "4. Akima/Pchip splines: Should be C¹ (once differentiable). Should have continuous D¹.\n"
    "5. Quintic splines: value, first and second derivative are nodal data shared by neighbouring pieces,\n"
    "                  hence C² for every sub type (CUBIC, PCHIP, VANLEER, AKIMA).\n"
    "6. 2D Bilinear splines: C⁰ continuous, first derivatives piecewise constant (C⁻¹).\n"
    "7. 2D Bicubic splines: At least C¹ continuous, second derivatives may have jumps.\n"
    "8. 2D Biquintic splines: At least C² continuous, depending on subtype.\n\n" );

  fmt::print( fg( fmt::color::yellow ) | fmt::emphasis::bold, "⚠ NOTES:\n\n" );

  fmt::print(
    fg( fmt::color::white ),
    "• Green values indicate continuity within tolerance ({:.1e})\n"
    "• Yellow/Orange/Red values indicate increasing levels of discontinuity\n"
    "• The 'Theoretical' column shows expected continuity class for each spline type\n"
    "• Quintic splines with different subtypes differ in the slope estimator only: all of them are C²\n"
    "• 2D spline continuity is tested along both x and y directions\n"
    "• Autodiff consistency ensures that derivative calculations are mathematically correct\n\n",
    tolerance );

  fmt::print(
    fg( fmt::color::light_green ) | fmt::emphasis::bold,
    "🎉 All spline tests (1D & 2D) completed successfully! 🎉\n" );

  fmt::print( "{} check(s), {} failure(s)\n", checks, fails );
  return fails ? 1 : 0;
}
