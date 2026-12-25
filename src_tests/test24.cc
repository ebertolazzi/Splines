/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test24: regression checks for the 1D spline fixes                       |
 |    - Akima left-end slope extrapolation (mirrored data)                  |
 |    - second order autodiff (Hessian, mixed seeds) vs analytic chain rule |
 |      and finite differences: Linear/Cubic/Akima/Pchip/Quintic/Spline1D/  |
 |      Spline1Dblend                                                       |
 |    - extended_constant consistency of eval/D/DD/span/dual/batch paths    |
 |    - vector y_min_max (Hermite/Cubic/Quintic/Constant)                   |
 |    - parametrizations (exact values, degenerate input)                   |
 |    - HermiteSpline data-only build/push_back raise an error              |
 |    - Spline1D unbuilt accessors, unsupported types, size mismatch        |
 |    - non-monotone X rejected, duplicate knots with 1-point segments      |
 |                                                                          |
 |  One line per check, non-zero exit status on failure.                    |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>
using namespace Splines;

static int fails = 0;

static void check( bool ok, std::string const & what )
{
  std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what.c_str() );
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

static bool near( double a, double b, double tol )
{
  if ( std::isnan( a ) || std::isnan( b ) ) return false;
  return std::abs( a - b ) <= tol * std::max( 1.0, std::max( std::abs( a ), std::abs( b ) ) );
}

using vecd = std::vector<double>;

namespace
{
  std::unique_ptr<Spline> make_spline( SplineType1D tp )
  {
    switch ( tp )
    {
      case SplineType1D::CONSTANT: return std::make_unique<ConstantSpline>( "t" );
      case SplineType1D::LINEAR: return std::make_unique<LinearSpline>( "t" );
      case SplineType1D::CUBIC: return std::make_unique<CubicSpline>( "t" );
      case SplineType1D::AKIMA: return std::make_unique<AkimaSpline>( "t" );
      case SplineType1D::VANLEER: return std::make_unique<VanLeerSpline>( "t" );
      case SplineType1D::PCHIP: return std::make_unique<PchipSpline>( "t" );
      case SplineType1D::QUINTIC_CUBIC: return std::make_unique<QuinticSpline>( Spline_sub_type::CUBIC, "t" );
      case SplineType1D::QUINTIC_AKIMA: return std::make_unique<QuinticSpline>( Spline_sub_type::AKIMA, "t" );
      case SplineType1D::QUINTIC_VANLEER: return std::make_unique<QuinticSpline>( Spline_sub_type::VANLEER, "t" );
      case SplineType1D::QUINTIC_PCHIP: return std::make_unique<QuinticSpline>( Spline_sub_type::PCHIP, "t" );
      default: break;
    }
    return nullptr;
  }

  std::vector<SplineType1D> const all_types = {
    SplineType1D::CONSTANT,        SplineType1D::LINEAR,          SplineType1D::CUBIC,
    SplineType1D::AKIMA,           SplineType1D::VANLEER,         SplineType1D::PCHIP,
    SplineType1D::QUINTIC_CUBIC,   SplineType1D::QUINTIC_AKIMA,   SplineType1D::QUINTIC_VANLEER,
    SplineType1D::QUINTIC_PCHIP };

  std::string tname( SplineType1D tp ) { return to_string( tp ); }

  vecd const DX = { 0, 0.5, 1.3, 2, 3.1, 4 };
  vecd const DY = { 0.2, 0.9, 0.1, -0.7, 0.6, 0.3 };
  vecd const DY1 = { 1.0, 0.4, -0.5, 0.8, 0.0, -0.3 };
}  // namespace

// ----------------------------------------------------------------------------
// 1. Akima: mirrored data give mirrored slopes
// ----------------------------------------------------------------------------
static void test_akima_mirror()
{
  vecd X = { 0, 1, 2.5, 3, 4.5, 6, 7 };
  vecd Y = { 1, 3, 2, 2.5, 6, 5, 7.5 };
  int  n = int( X.size() );
  vecd Xm( n ), Ym( n ), Yp( n ), Ypm( n ), work( n );
  for ( int i = 0; i < n; ++i )
  {
    Xm[i] = -X[n - 1 - i];
    Ym[i] = Y[n - 1 - i];
  }
  Akima_build( X.data(), Y.data(), Yp.data(), work.data(), n );
  Akima_build( Xm.data(), Ym.data(), Ypm.data(), work.data(), n );
  double err = 0;
  for ( int i = 0; i < n; ++i ) err = std::max( err, std::abs( Yp[i] + Ypm[n - 1 - i] ) );
  check( err < 1e-13, "Akima mirrored data -> mirrored slopes, err=" + std::to_string( err ) );

  // linear data: every slope equals the line slope (needs correct extrapolation at both ends)
  vecd Xl = { 0, 1, 2, 4, 5, 7 }, Yl( 6 ), Ypl( 6 ), wl( 6 );
  for ( int i = 0; i < 6; ++i ) Yl[i] = 2 * Xl[i] + 1;
  Akima_build( Xl.data(), Yl.data(), Ypl.data(), wl.data(), 6 );
  double e2 = 0;
  for ( int i = 0; i < 6; ++i ) e2 = std::max( e2, std::abs( Ypl[i] - 2 ) );
  check( e2 < 1e-13, "Akima exact on linear data, err=" + std::to_string( e2 ) );

  // isolated node (N == 1): Yp = 0, no out-of-bounds read
  double x1 = 1, y1 = 3, yp1 = 7, w1 = 0;
  Akima_build( &x1, &y1, &yp1, &w1, 1 );
  check( yp1 == 0, "Akima_build N=1 gives Yp=0" );
}

// ----------------------------------------------------------------------------
// 2. Hessian through autodiff (mixed seeds) vs analytic chain rule and FD
// ----------------------------------------------------------------------------
namespace
{
  // g(u,v) = u v + 0.3 u^2
  template <typename T> T gfun( T const & u, T const & v ) { return u * v + 0.3 * u * u; }
  double                  g0( double u, double v ) { return u * v + 0.3 * u * u; }

  autodiff::dual2nd mk( double val, double a, double b )
  {
    autodiff::dual2nd r;
    r.val.val   = val;
    r.val.grad  = a;
    r.grad.val  = b;
    r.grad.grad = 0;
    return r;
  }

  // sc: scalar eval, scD/scDD: scalar derivatives, d1/d2: dual evaluators
  template <typename Sc, typename ScD, typename ScDD, typename D1, typename D2>
  void hess_check( std::string const & name, Sc sc, ScD scD, ScDD scDD, D1 d1, D2 d2, double u0, double v0 )
  {
    std::string tag = name + " (u,v)=(" + std::to_string( u0 ) + "," + std::to_string( v0 ) + ")";
    double      g   = g0( u0, v0 );
    double      S0 = sc( g ), S1 = scD( g ), S2 = scDD( g );
    double      gu = v0 + 0.6 * u0, gv = u0, guu = 0.6, guv = 1;

    // second order: mixed seeds, u=(u0; 1,0), v=(v0; 0,1)
    {
      auto F = d2( gfun( mk( u0, 1, 0 ), mk( v0, 0, 1 ) ) );
      check( near( F.val.val, S0, 1e-13 ), tag + " dual2nd value" );
      check( near( F.val.grad, S1 * gu, 1e-12 ), tag + " dual2nd F_u (seed 1)" );
      check( near( F.grad.val, S1 * gv, 1e-12 ), tag + " dual2nd F_v (seed 2)" );
      check( near( F.grad.grad, S2 * gu * gv + S1 * guv, 1e-11 ), tag + " dual2nd mixed F_uv" );
    }
    // F_uu: both seeds on u
    {
      auto F = d2( gfun( mk( u0, 1, 1 ), mk( v0, 0, 0 ) ) );
      check( near( F.grad.grad, S2 * gu * gu + S1 * guu, 1e-11 ), tag + " dual2nd F_uu" );
      check( near( F.val.grad, F.grad.val, 1e-14 ), tag + " dual2nd symmetric first slots" );
    }
    // F_vv
    {
      auto F = d2( gfun( mk( u0, 0, 0 ), mk( v0, 1, 1 ) ) );
      check( near( F.grad.grad, S2 * gv * gv, 1e-11 ), tag + " dual2nd F_vv" );
    }
    // distinct seeds with non-unit magnitudes: ( (a,b),(c,d) ) -> f' b, f' c, f'' b c + f' d
    {
      autodiff::dual2nd x = mk( g, 0.7, -1.3 );
      x.grad.grad         = 0.25;
      auto F              = d2( x );
      check( near( F.val.grad, S1 * 0.7, 1e-12 ), tag + " chain: val.grad = f' b" );
      check( near( F.grad.val, S1 * -1.3, 1e-12 ), tag + " chain: grad.val = f' c (not f' b)" );
      check( near( F.grad.grad, S2 * 0.7 * -1.3 + S1 * 0.25, 1e-11 ), tag + " chain: grad.grad = f'' b c + f' d" );
    }
    // first order
    {
      autodiff::dual1st u, v;
      u.val  = u0;
      u.grad = 1;
      v.val  = v0;
      v.grad = 0;
      auto F = d1( gfun( u, v ) );
      check( near( F.val, S0, 1e-13 ) && near( F.grad, S1 * gu, 1e-12 ), tag + " dual1st value and gradient" );
    }
    // finite differences of the scalar function (second differences)
    {
      double const h = 1e-3;
      auto         F = [&]( double u, double v ) { return sc( g0( u, v ) ); };
      double       Fuu = ( F( u0 + h, v0 ) - 2 * F( u0, v0 ) + F( u0 - h, v0 ) ) / ( h * h );
      double       Fvv = ( F( u0, v0 + h ) - 2 * F( u0, v0 ) + F( u0, v0 - h ) ) / ( h * h );
      double       Fuv = ( F( u0 + h, v0 + h ) - F( u0 + h, v0 - h ) - F( u0 - h, v0 + h ) + F( u0 - h, v0 - h ) ) /
                   ( 4 * h * h );
      auto A = d2( gfun( mk( u0, 1, 0 ), mk( v0, 0, 1 ) ) );
      auto B = d2( gfun( mk( u0, 1, 1 ), mk( v0, 0, 0 ) ) );
      auto C = d2( gfun( mk( u0, 0, 0 ), mk( v0, 1, 1 ) ) );
      check( near( A.grad.grad, Fuv, 2e-4 ), tag + " Hessian F_uv vs finite differences" );
      check( near( B.grad.grad, Fuu, 2e-4 ), tag + " Hessian F_uu vs finite differences" );
      check( near( C.grad.grad, Fvv, 2e-4 ), tag + " Hessian F_vv vs finite differences" );
    }
  }

  void hess_spline( std::string const & name, Spline const & S )
  {
    auto sc   = [&]( double x ) { return S.eval( x ); };
    auto scD  = [&]( double x ) { return S.D( x ); };
    auto scDD = [&]( double x ) { return S.DD( x ); };
    auto d1   = [&]( autodiff::dual1st const & x ) { return S.eval( x ); };
    auto d2   = [&]( autodiff::dual2nd const & x ) { return S.eval( x ); };
    for ( auto const & p : { std::pair{ 1.1, 1.2 }, std::pair{ 3.0, 2.0 }, std::pair{ -1.0, 1.0 } } )
      hess_check( name, sc, scD, scDD, d1, d2, p.first, p.second );
  }
}  // namespace

static void test_hessian()
{
  {
    LinearSpline S( "lin" );
    S.build( DX, DY );
    hess_spline( "Linear", S );
    S.make_extended_not_constant();
    hess_spline( "Linear(not const)", S );
  }
  {
    CubicSpline S( "cub" );
    S.build( DX, DY );
    hess_spline( "Cubic", S );
  }
  {
    AkimaSpline S( "aki" );
    S.build( DX, DY );
    hess_spline( "Akima", S );
  }
  {
    PchipSpline S( "pch" );
    S.build( DX, DY );
    hess_spline( "Pchip", S );
  }
  {
    QuinticSpline S( Spline_sub_type::CUBIC, "qui" );
    S.build( DX, DY );
    hess_spline( "Quintic(cubic)", S );
    QuinticSpline P( Spline_sub_type::PCHIP, "quip" );
    P.build( DX, DY );
    hess_spline( "Quintic(pchip)", P );
  }
  {
    Spline1D S1( "s1d" );
    S1.build( SplineType1D::CUBIC, DX, DY );
    auto sc   = [&]( double x ) { return S1.eval( x ); };
    auto scD  = [&]( double x ) { return S1.D( x ); };
    auto scDD = [&]( double x ) { return S1.DD( x ); };
    auto d1   = [&]( autodiff::dual1st const & x ) { return S1.eval( x ); };
    auto d2   = [&]( autodiff::dual2nd const & x ) { return S1.eval( x ); };
    for ( auto const & p : { std::pair{ 1.1, 1.2 }, std::pair{ 3.0, 2.0 } } ) hess_check( "Spline1D(cubic)", sc, scD, scDD, d1, d2, p.first, p.second );
    Spline1D S2( "s1dl" );
    S2.build( SplineType1D::LINEAR, DX, DY );
    auto sc2   = [&]( double x ) { return S2.eval( x ); };
    auto scD2  = [&]( double x ) { return S2.D( x ); };
    auto scDD2 = [&]( double x ) { return S2.DD( x ); };
    auto d12   = [&]( autodiff::dual1st const & x ) { return S2.eval( x ); };
    auto d22   = [&]( autodiff::dual2nd const & x ) { return S2.eval( x ); };
    for ( auto const & p : { std::pair{ 1.1, 1.2 }, std::pair{ 3.0, 2.0 } } ) hess_check( "Spline1D(linear)", sc2, scD2, scDD2, d12, d22, p.first, p.second );
  }
  {
    Spline1Dblend B( "blend" );
    B.build( SplineType1D::CUBIC, DX, DY, SplineType1D::PCHIP, DX, DY1 );
    double const s    = 0.35;
    auto         sc   = [&]( double x ) { return B.eval( x, s ); };
    auto         scD  = [&]( double x ) { return B.D( x, s ); };
    auto         scDD = [&]( double x ) { return B.DD( x, s ); };
    auto         d1   = [&]( autodiff::dual1st const & x ) { return B.eval( x, s ); };
    auto         d2   = [&]( autodiff::dual2nd const & x ) { return B.eval( x, s ); };
    for ( auto const & p : { std::pair{ 1.1, 1.2 }, std::pair{ 3.0, 2.0 } } ) hess_check( "Spline1Dblend", sc, scD, scDD, d1, d2, p.first, p.second );
  }
}

// ----------------------------------------------------------------------------
// 3. extended_constant consistency across every evaluation path
// ----------------------------------------------------------------------------
static void paths_consistent( SplineType1D tp, bool ext_const )
{
  auto S = make_spline( tp );
  S->build( DX, DY );
  if ( ext_const )
    S->make_extended_constant();
  else
    S->make_extended_not_constant();
  std::string const tag = tname( tp ) + ( ext_const ? " ext-const" : " ext-extrap" );

  bool all_ok = true, zero_ok = true, vals_ok = true;
  for ( double x : { -1.0, -0.25, 0.0, 1.7, 4.0, 4.5, 5.0 } )
  {
    double const v = S->eval( x ), d = S->D( x ), dd2 = S->DD( x );
    std::array<double, 2> a{};
    std::array<double, 3> b{};
    S->D( x, std::span<double, 2>( a ) );
    S->DD( x, std::span<double, 3>( b ) );
    all_ok = all_ok && a[0] == v && a[1] == d && b[0] == v && b[1] == d && b[2] == dd2;

    autodiff::dual1st x1;
    x1.val  = x;
    x1.grad = 1;
    auto f1 = S->eval( x1 );
    all_ok  = all_ok && f1.val == v && f1.grad == d;
    autodiff::dual2nd x2 = mk( x, 1, 1 );
    auto              f2 = S->eval( x2 );
    all_ok               = all_ok && f2.val.val == v && f2.val.grad == d && f2.grad.val == d && f2.grad.grad == dd2;

    double xs[1] = { x }, ys[1] = { 0 };
    S->eval( std::span<double const>( xs ), std::span<double>( ys ) );
    all_ok = all_ok && ys[0] == v;
    S->D( std::span<double const>( xs ), std::span<double>( ys ) );
    all_ok = all_ok && ys[0] == d;
    S->DD( std::span<double const>( xs ), std::span<double>( ys ) );
    all_ok = all_ok && ys[0] == dd2;

    if ( ext_const && tp != SplineType1D::CONSTANT && ( x < DX.front() || x > DX.back() ) )
    {
      zero_ok = zero_ok && d == 0 && dd2 == 0 && a[1] == 0 && b[1] == 0 && b[2] == 0 && f1.grad == 0 &&
                f2.grad.grad == 0 && f2.val.grad == 0 && f2.grad.val == 0;
      vals_ok = vals_ok && v == ( x < DX.front() ? DY.front() : DY.back() ) && a[0] == v && b[0] == v;
    }
  }
  check( all_ok, tag + ": eval/D/DD scalar == span == dual1st == dual2nd == batch (bit-exact)" );
  if ( ext_const && tp != SplineType1D::CONSTANT )
  {
    check( zero_ok, tag + ": derivatives are 0 outside the domain on every path" );
    check( vals_ok, tag + ": value is the border value outside the domain on every path" );
  }
}

static void test_extended_constant()
{
  {
    LinearSpline S( "l" );
    double       x[] = { 0, 1 }, y[] = { 0, 1 };
    S.build( x, y, 2 );
    std::array<double, 2> dd{};
    S.D( -1.0, std::span<double, 2>( dd ) );
    check( S.eval( -1.0 ) == 0 && S.D( -1.0 ) == 0 && dd[0] == 0 && dd[1] == 0, "Linear {0,1}->{0,1}: eval(-1)=D(-1)=D(-1,span)=0" );
    std::array<double, 3> d3{};
    S.DD( 2.0, std::span<double, 3>( d3 ) );
    check( d3[0] == 1 && d3[1] == 0 && d3[2] == 0, "Linear {0,1}->{0,1}: DD(2,span) = {1,0,0}" );
  }
  for ( auto tp : all_types )
  {
    paths_consistent( tp, true );
    paths_consistent( tp, false );
  }
  {
    // closed linear spline: D(x) must wrap like eval(x)
    LinearSpline S( "c" );
    S.build( DX, DY );
    S.make_closed();
    double const period = DX.back() - DX.front();
    bool         ok     = true;
    for ( double x : { 0.3, 1.7, 3.5 } )
      for ( double k : { -2.0, -1.0, 1.0, 3.0 } )
      {
        std::array<double, 2> a{}, b{};
        S.D( x, std::span<double, 2>( a ) );
        S.D( x + k * period, std::span<double, 2>( b ) );
        ok = ok && near( S.eval( x + k * period ), S.eval( x ), 1e-12 ) && near( S.D( x + k * period ), S.D( x ), 1e-12 ) &&
             near( b[0], a[0], 1e-12 ) && near( b[1], a[1], 1e-12 );
      }
    check( ok, "closed Linear: eval/D/D(span) are periodic" );
  }
}

// ----------------------------------------------------------------------------
// 4. vector y_min_max
// ----------------------------------------------------------------------------
static bool extrema_indices_consistent( Spline const & S, vector<integer> const & im, vector<real_type> const & xm )
{
  if ( im.size() != xm.size() ) return false;
  for ( size_t k = 0; k < im.size(); ++k )
  {
    integer const i = im[k];
    if ( i < 0 || i >= S.num_points() ) return false;
    if ( i == 0 ) { if ( xm[k] != S.x_node( 0 ) ) return false; }
    else if ( xm[k] < S.x_node( i - 1 ) || xm[k] > S.x_node( i ) ) return false;
  }
  return true;
}

static void test_y_min_max()
{
  {
    HermiteSpline H( "h" );
    vecd          x = { 0, 1, 2 }, y = { 0, 0.5, 1 }, yp = { 2, 0, 0 };
    H.build( x, y, yp );
    vector<integer>   imin, imax;
    vector<real_type> xmin, ymin, xmax, ymax;
    H.y_min_max( imin, xmin, ymin, imax, xmax, ymax );
    bool has_min_1 = false, has_max_23 = false, last_min_ok = false;
    for ( size_t k = 0; k < imin.size(); ++k )
    {
      if ( std::abs( xmin[k] - 1 ) < 1e-12 && imin[k] == 1 && std::abs( ymin[k] - 0.5 ) < 1e-12 ) has_min_1 = true;
      if ( xmin[k] == 2 && imin[k] == 2 ) last_min_ok = true;
    }
    for ( size_t k = 0; k < imax.size(); ++k )
      if ( std::abs( xmax[k] - 2.0 / 3 ) < 1e-12 && imax[k] == 1 ) has_max_23 = true;
    check( has_min_1, "Hermite {0,.5,1} yp={2,0,0}: local minimum at x=1 (index 1) found" );
    check( has_max_23, "Hermite example: local maximum at x=2/3 found" );
    check( last_min_ok, "Hermite example: minimum at the last node has index npts-1" );
    check( extrema_indices_consistent( H, imin, xmin ) && extrema_indices_consistent( H, imax, xmax ), "Hermite example: reported indices bracket reported positions" );
  }
  {
    // decreasing data: the last node is the minimum
    vecd x = { 0, 1, 2, 3, 4 }, y = { 5, 3, 2, 1, 0 };
    {
      CubicSpline S( "c" );
      S.build( x, y );
      vector<integer>   imin, imax;
      vector<real_type> xmin, ymin, xmax, ymax;
      S.y_min_max( imin, xmin, ymin, imax, xmax, ymax );
      bool last = false;
      for ( size_t k = 0; k < imin.size(); ++k ) last = last || ( xmin[k] == 4 && imin[k] == 4 );
      check( last, "Cubic decreasing data: minimum at last node has index npts-1" );
      check( extrema_indices_consistent( S, imin, xmin ) && extrema_indices_consistent( S, imax, xmax ), "Cubic: indices bracket positions" );
    }
    {
      QuinticSpline S( Spline_sub_type::PCHIP, "q" );
      S.build( x, y );
      vector<integer>   imin, imax;
      vector<real_type> xmin, ymin, xmax, ymax;
      S.y_min_max( imin, xmin, ymin, imax, xmax, ymax );
      bool last = false;
      for ( size_t k = 0; k < imin.size(); ++k ) last = last || ( xmin[k] == 4 && imin[k] == 4 );
      check( last, "Quintic decreasing data: minimum at last node has index npts-1" );
      check( extrema_indices_consistent( S, imin, xmin ) && extrema_indices_consistent( S, imax, xmax ), "Quintic: indices bracket positions" );
    }
  }
  {
    ConstantSpline C( "k" );
    vecd           x = { 0, 1, 2, 3, 4 }, y = { 1, 3, 2, 5, 100 };  // last y is not a segment value
    C.build( x, y );
    ConstantSpline D2( "k2" );
    D2.copy_spline( C );
    for ( ConstantSpline const * P : { &C, &D2 } )
    {
      vector<integer>   imin, imax;
      vector<real_type> xmin, ymin, xmax, ymax;
      P->y_min_max( imin, xmin, ymin, imax, xmax, ymax );
      bool ok_max = ymax.size() == 2 && ymax[0] == 3 && ymax[1] == 5 && imax[0] == 1 && imax[1] == 3;
      bool ok_min = ymin.size() == 2 && ymin[0] == 1 && ymin[1] == 2 && imin[0] == 0 && imin[1] == 2;
      check( ok_max, std::string( "Constant y_min_max (vector) maxima {3,5} on segments 1,3 [" ) + ( P == &C ? "built" : "copied" ) + "]" );
      check( ok_min, std::string( "Constant y_min_max (vector) minima {1,2} include first segment [" ) + ( P == &C ? "built" : "copied" ) + "]" );
    }
    integer i0, i1;
    real_type a, b, c, d;
    C.y_min_max( i0, a, b, i1, c, d );
    check( b == 1 && d == 5, "Constant y_min_max (scalar) = [1,5]" );
  }
}

// ----------------------------------------------------------------------------
// 5. parametrizations
// ----------------------------------------------------------------------------
static void test_parametrization()
{
  {
    double p[] = { 0, 0, 1, 0, 2, 0 }, t[3];
    chordal( 2, 3, p, 2, t );
    check( t[0] == 0 && near( t[1], 0.5, 1e-15 ) && t[2] == 1, "chordal (0,0),(1,0),(2,0) -> {0,1/2,1}" );
    centripetal( 2, 3, p, 2, 0.5, t );
    check( t[0] == 0 && near( t[1], 0.5, 1e-15 ) && t[2] == 1, "centripetal equal spacing -> {0,1/2,1}" );
  }
  {
    double p[] = { 0, 0, 3, 0, 3, 4, 0, 4 }, t[4];  // edge lengths 3,4,3
    chordal( 2, 4, p, 2, t );
    check( t[0] == 0 && near( t[1], 0.3, 1e-15 ) && near( t[2], 0.7, 1e-15 ) && t[3] == 1, "chordal lengths 3,4,3 -> {0,.3,.7,1}" );
    centripetal( 2, 4, p, 2, 0.5, t );
    double s = 2 * std::sqrt( 3.0 ) + 2.0;
    check(
      t[0] == 0 && near( t[1], std::sqrt( 3.0 ) / s, 1e-15 ) && near( t[2], ( std::sqrt( 3.0 ) + 2 ) / s, 1e-15 ) && t[3] == 1,
      "centripetal(alpha=1/2) lengths 3,4,3 exact" );
    universal( 2, 4, p, 2, t );
    check( near( t[1], ( 0.3 + 1.0 / 3 ) / 2, 1e-15 ) && near( t[2], ( 0.7 + 2.0 / 3 ) / 2, 1e-15 ), "universal = mean(chordal, uniform)" );
    uniform( 2, 4, p, 2, t );
    check( t[0] == 0 && near( t[1], 1.0 / 3, 1e-15 ) && near( t[2], 2.0 / 3, 1e-15 ) && t[3] == 1, "uniform npts=4 -> k/(npts-1)" );
    FoleyNielsen( 2, 4, p, 2, t );
    bool ok = t[0] == 0 && t[3] == 1;
    for ( int k = 1; k < 4; ++k ) ok = ok && t[k] >= t[k - 1] && std::isfinite( t[k] );
    check( ok, "FoleyNielsen monotone in [0,1]" );
    {
      // Foley-Nielson on the path (0,0)-(3,0)-(3,4)-(0,4): chords 3,4,3, turning angles pi/2
      // at both interior points:
      //   Delta_0 = Delta_2 = 3 (1 + 3/2 (pi/2) 4/7) = 3 (1 + 3pi/7),
      //   Delta_1 = 4 (1 + 2 * 3/2 (pi/2) 3/7) = 4 (1 + 9pi/14)
      double const pi = std::numbers::pi;
      double const D0 = 3 * ( 1 + 3 * pi / 7 ), D1 = 4 * ( 1 + 9 * pi / 14 ), L = 2 * D0 + D1;
      check( near( t[1], D0 / L, 1e-14 ) && near( t[2], ( D0 + D1 ) / L, 1e-14 ),
             "FoleyNielsen: published formula on a path with right angles" );
      // collinear, unequal chords: all turning angles 0 -> chord length
      double q[] = { 0, 0, 1, 0, 3, 0, 4, 0 }, tq[4];
      FoleyNielsen( 2, 4, q, 2, tq );
      check( near( tq[1], 0.25, 1e-15 ) && near( tq[2], 0.75, 1e-15 ), "FoleyNielsen: collinear points -> chord length" );
      // same knots as SplineVec::set_knots_foley on a generic curve
      double r[] = { 0, 0, 1, 0.2, 1.7, 1.4, 1.2, 2.5, 0.1, 2.9, -0.8, 2.1 }, tr[6];
      FoleyNielsen( 2, 6, r, 2, tr );
      double const   rx[] = { r[0], r[2], r[4], r[6], r[8], r[10] };
      double const   ry[] = { r[1], r[3], r[5], r[7], r[9], r[11] };
      double const * rv[] = { rx, ry };
      SplineVec      sv( "foley" );
      sv.setup( 2, 6, rv );
      sv.set_knots_foley();
      double e = 0;
      for ( integer k = 0; k < 6; ++k ) e = std::max( e, std::abs( sv.x_node( k ) - tr[k] ) );
      check( e < 1e-14, "FoleyNielsen equals SplineVec::set_knots_foley" );
    }
    FangHung( 2, 4, p, 2, t );
    ok = t[0] == 0 && t[3] == 1;
    for ( int k = 1; k < 4; ++k ) ok = ok && t[k] >= t[k - 1] && std::isfinite( t[k] );
    check( ok, "FangHung monotone in [0,1]" );
  }
  {
    double p[] = { 1, 1, 1, 1, 1, 1, 1, 1 }, t[4];  // coincident points: zero total length
    bool   ok = true;
    for ( int m = 0; m < 5; ++m )
    {
      std::fill( t, t + 4, -7.0 );
      switch ( m )
      {
        case 0: chordal( 2, 4, p, 2, t ); break;
        case 1: centripetal( 2, 4, p, 2, 0.5, t ); break;
        case 2: universal( 2, 4, p, 2, t ); break;
        case 3: FoleyNielsen( 2, 4, p, 2, t ); break;
        default: FangHung( 2, 4, p, 2, t ); break;
      }
      ok = ok && t[0] == 0 && near( t[1], 1.0 / 3, 1e-15 ) && near( t[2], 2.0 / 3, 1e-15 ) && t[3] == 1;
    }
    check( ok, "zero total length: uniform fallback, no NaN (all parametrizations)" );
  }
}

// ----------------------------------------------------------------------------
// 6. Hermite
// ----------------------------------------------------------------------------
static void test_hermite()
{
  vecd x = { 0, 1, 2 }, y = { 0, 0.5, 1 }, yp = { 2, 0, 0 };
  {
    HermiteSpline H( "h" );
    check( throws( [&] { H.build( x, y ); } ), "Hermite build(x,y) without derivatives throws" );
    HermiteSpline H2( "h2" );
    check( throws( [&] { H2.push_back( 0, 0 ); } ), "Hermite push_back(x,y) throws" );
    HermiteSpline H3( "h3" );
    double        xa[] = { 0, 1, 2 }, ya[] = { 0, 1, 4 };
    check( throws( [&] { H3.build( xa, ya, 3 ); } ), "Hermite build(x,y,n) without derivatives throws" );
    check( throws( [&] { H3.build( xa, 1, ya, 1, 3 ); } ), "Hermite build(x,incx,y,incy,n) without derivatives throws" );
  }
  {
    HermiteSpline H( "h" );
    H.build( x, y, yp );
    check( H.num_points() == 3 && H.eval( 1.0 ) == 0.5 && H.D( 0.0 ) == 2 && H.D( 1.0 ) == 0 && H.D( 2.0 ) == 0, "Hermite build(x,y,yp) works" );
    double xa[] = { 0, 1, 2 }, ya[] = { 0, 0.5, 1 }, ypa[] = { 2, 0, 0 };
    HermiteSpline H2( "h2" );
    H2.build( xa, ya, ypa, 3 );
    check( H2.eval( 0.5 ) == H.eval( 0.5 ), "Hermite build(x,y,yp,n) works" );
    vecd xb = { 0, 2, 1 };
    check( throws( [&] { HermiteSpline H3( "h3" ); H3.build( xb, y, yp ); } ), "Hermite with non-monotone X throws" );
  }
}

// ----------------------------------------------------------------------------
// 7. Spline1D
// ----------------------------------------------------------------------------
static void test_spline1d()
{
  Spline1D S( "u" );
  check( S.name() == "u", "Spline1D unbuilt: name() works" );
  check( throws( [&] { (void) S.eval( 0.0 ); } ), "Spline1D unbuilt: eval throws" );
  check( throws( [&] { (void) S.D( 0.0 ); } ), "Spline1D unbuilt: D throws" );
  check( throws( [&] { (void) S.num_points(); } ), "Spline1D unbuilt: num_points throws" );
  check( throws( [&] { (void) S.x_min(); } ), "Spline1D unbuilt: x_min throws" );
  check( throws( [&] { (void) S.is_closed(); } ), "Spline1D unbuilt: is_closed throws" );
  check( throws( [&] { S.push_back( 0, 0 ); } ), "Spline1D unbuilt: push_back throws" );
  check( throws( [&] { S.build(); } ), "Spline1D unbuilt: build() throws" );
  check( throws( [&] { autodiff::dual1st x; x.val = 0; x.grad = 1; (void) S.eval( x ); } ), "Spline1D unbuilt: dual eval throws" );
  vecd x = { 0, 1, 2 }, y = { 0, 1, 4 };
  check( throws( [&] { S.build( SplineType1D::HERMITE, x, y ); } ), "Spline1D build(HERMITE,x,y) throws (no derivatives)" );
  check( throws( [&] { S.build( SplineType1D::SPLINE_SET, x, y ); } ), "Spline1D build(SPLINE_SET,...) throws" );
  check( throws( [&] { S.build( SplineType1D::SPLINE_VEC, x, y ); } ), "Spline1D build(SPLINE_VEC,...) throws" );
  vecd y2 = { 0, 1 };
  check( throws( [&] { S.build( SplineType1D::CUBIC, x, y2 ); } ), "Spline1D build with x.size() != y.size() throws" );
  {
    Spline1D     T( "ok" );
    T.build( SplineType1D::CUBIC, x, y );
    check( T.num_points() == 3 && near( T.eval( 1.0 ), 1.0, 1e-14 ), "Spline1D built: accessors work" );
  }
  {
    GenericContainer gc;
    gc["spline_type"].set_string( "hermite" );
    gc["xdata"].set_vec_real( 3 );
    gc["ydata"].set_vec_real( 3 );
    gc["ypdata"].set_vec_real( 3 );
    for ( int i = 0; i < 3; ++i )
    {
      gc["xdata"].get_vec_real()[i]  = i;
      gc["ydata"].get_vec_real()[i]  = i * i;
      gc["ypdata"].get_vec_real()[i] = 2 * i;
    }
    Spline1D H( "hh" );
    H.setup( gc );
    check( H.type() == SplineType1D::HERMITE && near( H.eval( 1.5 ), 2.25, 1e-14 ), "Spline1D setup(\"hermite\") with ypdata works" );
  }
  {
    GenericContainer gc;
    gc["xdata"].set_vec_real( 3 );
    gc["ydata"].set_vec_real( 3 );
    for ( int i = 0; i < 3; ++i )
    {
      gc["xdata"].get_vec_real()[i] = i;
      gc["ydata"].get_vec_real()[i] = i * i;
    }
    gc["spline_sub_type"].set_string( "" );
    QuinticSpline Q( "q" );
    check( throws( [&] { Q.setup( gc ); } ), "QuinticSpline setup with empty spline_sub_type throws (no UB)" );
  }
  {
    std::ostringstream os;
    CubicSpline        C( "d" );
    C.build( x, y );
    check( throws( [&] { C.dump( os, 0 ); } ), "Spline::dump(n=0) throws instead of dividing by zero" );
    C.dump( os, 4 );
    check( !os.str().empty(), "Spline::dump(n=4) works" );
  }
}

// ----------------------------------------------------------------------------
// 8. non-monotone X, duplicate knots with isolated nodes
// ----------------------------------------------------------------------------
static void test_monotone_and_duplicates()
{
  vecd xbad = { 0, 2, 1, 3 }, ybad = { 0, 1, 2, 3 };
  for ( auto tp : all_types )
  {
    auto S = make_spline( tp );
    check( throws( [&] { S->build( xbad, ybad ); } ), tname( tp ) + ": non-monotone X throws" );
    auto S2 = make_spline( tp );
    check( throws( [&] { S2->build( xbad.data(), ybad.data(), 4 ); } ), tname( tp ) + ": non-monotone X throws (pointer build)" );
  }
  // duplicates: X = {0,1,1,1,2,3} -> segments [0,1], [1] (isolated node), [1,2,3]
  vecd xd = { 0, 1, 1, 1, 2, 3 }, yd = { 0, 1, 5, 2, 3, 7 };
  for ( auto tp : all_types )
  {
    auto S = make_spline( tp );
    bool built = !throws( [&] { S->build( xd, yd ); } );
    check( built, tname( tp ) + ": duplicate knots with a 1-point segment build" );
    if ( !built ) continue;
    bool fin = true;
    for ( double x : { 0.0, 0.5, 0.99, 1.0, 1.5, 2.0, 2.5, 3.0 } ) fin = fin && std::isfinite( S->eval( x ) ) && std::isfinite( S->D( x ) );
    check( fin, tname( tp ) + ": duplicate knots, finite eval/D" );
    auto const * cb = dynamic_cast<CubicSplineBase const *>( S.get() );
    if ( cb != nullptr ) check( cb->yp_node( 2 ) == 0, tname( tp ) + ": isolated node gets Yp = 0" );
    auto const * qb = dynamic_cast<QuinticSplineBase const *>( S.get() );
    if ( qb != nullptr ) check( qb->yp_node( 2 ) == 0 && qb->ypp_node( 2 ) == 0, tname( tp ) + ": isolated node gets Yp = Ypp = 0" );
  }
  {
    HermiteSpline H( "h" );
    vecd          ypd = { 0, 1, 0, 0, 1, 0 };
    check( !throws( [&] { H.build( xd, yd, ypd ); } ), "Hermite: duplicate knots build" );
    check( throws( [&] { HermiteSpline H2( "h2" ); H2.build( xbad, ybad, ybad ); } ), "Hermite: non-monotone X (with yp) throws" );
  }
  {
    // pure builders on a single point
    double x1 = 0, y1 = 1, yp = 9, ypp = 9;
    Pchip_build( &x1, &y1, &yp, 1 );
    check( yp == 0, "Pchip_build npts=1 gives Yp=0" );
    yp = 9;
    VanLeer_build( &x1, &y1, &yp, 1 );
    check( yp == 0, "VanLeer_build npts=1 gives Yp=0" );
    yp = 9;
    Quintic_build( Spline_sub_type::PCHIP, &x1, &y1, &yp, &ypp, 1 );
    check( yp == 0 && ypp == 0, "Quintic_build npts=1 gives Yp=Ypp=0" );
  }
  {
    LinearSpline L( "l" );
    double       c[3 * 2];
    double       nodes[3];
    vecd         x = { 0, 1, 3 }, y = { 0, 2, 3 };
    L.build( x, y );
    // default argument for `transpose` on the concrete type
    integer ord = L.coeffs( c, nodes );
    check( ord == 2, "LinearSpline::coeffs(cfs,nodes) default transpose compiles and runs" );
  }
  {
    // coeffs() layout is the same for every type: c[i + k*nseg] (or c[i*order + k] when
    // transposed) multiplies (x - x_i)^k, constant term first. Rebuild each spline from
    // its coefficients and compare with eval inside every segment.
    vecd           x = { 0, 0.7, 1.5, 2.6, 3.0, 4.2 };
    vecd           y = { 1, -0.3, 0.8, 2.5, 1.9, 0.4 };
    LinearSpline   lin( "lin" );
    CubicSpline    cub( "cub" );
    AkimaSpline    aki( "aki" );
    QuinticSpline  qui( "qui" );
    Spline *       S[] = { &lin, &cub, &aki, &qui };
    char const *   nm[] = { "linear", "cubic", "akima", "quintic" };
    lin.build( x, y );
    cub.build( x, y );
    aki.build( x, y );
    qui.build( x, y );
    for ( int s = 0; s < 4; ++s )
    {
      integer const nseg = integer( x.size() ) - 1;
      integer const ord  = S[s]->order();
      vecd          c( size_t( nseg * ord ) ), ct( size_t( nseg * ord ) ), nodes( x.size() );
      check( S[s]->coeffs( c.data(), nodes.data(), false ) == ord, ( std::string( nm[s] ) + " coeffs returns order" ).c_str() );
      S[s]->coeffs( ct.data(), nodes.data(), true );
      double err = 0, errt = 0;
      for ( integer i = 0; i < nseg; ++i )
        for ( double t : { 0.0, 0.3, 0.77 } )
        {
          double const xx = x[size_t( i )] + t * ( x[size_t( i + 1 )] - x[size_t( i )] );
          double const dx = xx - x[size_t( i )];
          double       p = 0, pt = 0;
          for ( integer k = ord - 1; k >= 0; --k )
          {
            p  = p * dx + c[size_t( i + k * nseg )];
            pt = pt * dx + ct[size_t( i * ord + k )];
          }
          err  = std::max( err, std::abs( p - S[s]->eval( xx ) ) );
          errt = std::max( errt, std::abs( pt - S[s]->eval( xx ) ) );
        }
      check( err < 1e-12, ( std::string( nm[s] ) + " coeffs (column layout, constant term first) reproduce eval" ).c_str() );
      check( errt < 1e-12, ( std::string( nm[s] ) + " coeffs (transposed layout, constant term first) reproduce eval" ).c_str() );
    }
  }
}

int main()
{
  test_akima_mirror();
  test_hessian();
  test_extended_constant();
  test_y_min_max();
  test_parametrization();
  test_hermite();
  test_spline1d();
  test_monotone_and_duplicates();
  std::printf( "\ntest24: %s (%d failure%s)\n", fails == 0 ? "ALL OK" : "FAILED", fails, fails == 1 ? "" : "s" );
  return fails == 0 ? 0 : 1;
}
