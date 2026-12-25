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

/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Merged Spline Tests                                                     |
 |                                                                          |
 |  Combined tests for 1D and 2D spline interpolation                       |
 |                                                                          |
 |  Features:                                                               |
 |  - Unified test framework                                                |
 |  - Colored terminal output using fmt                                     |
 |  - Unicode table formatting                                              |
 |  - File-based constructor testing                                        |
 |  - Autodiff derivative validation                                        |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#ifdef __clang__
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

#include "Splines.hh"
#include "Utils_fmt.hh"
#include <GenericContainer/GenericContainer.hh>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>
#include <map>

#ifdef __clang__
#pragma clang diagnostic ignored "-Wc++98-compat"
#endif

using namespace SplinesLoad;
using namespace std;
using namespace GenericContainerNamespace;
using Splines::integer;
using Splines::real_type;
using Splines::Spline_sub_type;

// ============================================================================
// Color definitions and formatting utilities
// ============================================================================

namespace Color
{
  constexpr fmt::color HEADER       = fmt::color::steel_blue;
  constexpr fmt::color SUCCESS      = fmt::color::lime_green;
  constexpr fmt::color WARNING      = fmt::color::gold;
  constexpr fmt::color ERROR        = fmt::color::crimson;
  constexpr fmt::color INFO         = fmt::color::deep_sky_blue;
  constexpr fmt::color TABLE_HEADER = fmt::color::dark_violet;
  constexpr fmt::color TABLE_ROW    = fmt::color::white;
  constexpr fmt::color VALUE        = fmt::color::light_green;
}  // namespace Color

template <typename... Args> string format_message( fmt::string_view format, Args &&... args )
{
  return fmt::vformat( format, fmt::make_format_args( args... ) );
}

template <typename... Args> void print_header( fmt::string_view format, Args &&... args )
{
  fmt::print(
    fg( Color::HEADER ) | fmt::emphasis::bold,
    "╔══════════════════════════════════════════════════════════╗\n" );
  fmt::print(
    fg( Color::HEADER ) | fmt::emphasis::bold,
    "║ {:^56} ║\n",
    format_message( format, std::forward<Args>( args )... ) );
  fmt::print(
    fg( Color::HEADER ) | fmt::emphasis::bold,
    "╚══════════════════════════════════════════════════════════╝\n" );
}

template <typename... Args> void print_success( fmt::string_view format, Args &&... args )
{
  fmt::print(
    fg( Color::SUCCESS ) | fmt::emphasis::bold,
    "✓ {}\n",
    format_message( format, std::forward<Args>( args )... ) );
}

template <typename... Args> void print_error( fmt::string_view format, Args &&... args )
{
  fmt::print(
    fg( Color::ERROR ) | fmt::emphasis::bold,
    "✗ {}\n",
    format_message( format, std::forward<Args>( args )... ) );
}

template <typename... Args> void print_warning( fmt::string_view format, Args &&... args )
{
  fmt::print(
    fg( Color::WARNING ) | fmt::emphasis::bold,
    "⚠ {}\n",
    format_message( format, std::forward<Args>( args )... ) );
}

template <typename... Args> void print_info( fmt::string_view format, Args &&... args )
{
  fmt::print(
    fg( Color::INFO ),
    "➤ {}\n",
    format_message( format, std::forward<Args>( args )... ) );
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

static real_type ipow( real_type dx, int k )
{
  real_type r = 1;
  for ( int i = 0; i < k; ++i ) r *= dx;
  return r;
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
// Test data definition
// ============================================================================

constexpr double x_grid[]{ 0, 5, 10, 15, 20, 25, 30, 40, 50, 70 };
constexpr double y_grid[]{ 0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6 };

constexpr int nx = std::size( x_grid );  // 10
constexpr int ny = std::size( y_grid );  // 9

// C-style ordering: element at (i,j) = i*ny + j
constexpr double z_data[] = { 24.2, 24.0, 20.3, 17.3, 14.5, 12.2, 10.2, 5.7,  3.4,  0.1,  28.0, 24.6, 21.1, 18.1, 15.2,
                              12.8, 10.7, 6.5,  3.9,  0.2,  28.3, 25.2, 21.9, 18.7, 15.9, 13.4, 11.2, 7.3,  4.4,  0.4,
                              30.8, 27.2, 23.8, 20.5, 17.3, 14.7, 12.3, 8.1,  4.9,  0.8,  34.5, 30.3, 26.6, 23.2, 19.8,
                              16.8, 14.1, 9.4,  5.6,  1.1,  37.9, 34.3, 30.4, 26.8, 23.3, 19.8, 16.8, 11.2, 6.8,  1.4,
                              36.1, 38.0, 34.9, 31.3, 27.3, 23.6, 20.1, 13.4, 8.3,  1.7,  36.1, 36.6, 38.5, 36.1, 31.6,
                              28.1, 24.2, 16.2, 10.0, 2.2,  36.1, 35.2, 42.1, 38.7, 35.7, 32.0, 28.1, 19.3, 11.9, 2.9 };

// Surface of the t-th SplineType2D (t = 0 .. 8), same order as SplineType2D
static unique_ptr<Splines::SplineSurf> make_surface( int t )
{
  switch ( t )
  {
    case 0: return make_unique<BilinearSpline>();
    case 1: return make_unique<BiCubicSpline>( Spline_sub_type::CUBIC );
    case 2: return make_unique<BiCubicSpline>( Spline_sub_type::AKIMA );
    case 3: return make_unique<BiCubicSpline>( Spline_sub_type::VANLEER );
    case 4: return make_unique<BiCubicSpline>( Spline_sub_type::PCHIP );
    case 5: return make_unique<BiQuinticSpline>( Spline_sub_type::CUBIC );
    case 6: return make_unique<BiQuinticSpline>( Spline_sub_type::AKIMA );
    case 7: return make_unique<BiQuinticSpline>( Spline_sub_type::VANLEER );
    default: return make_unique<BiQuinticSpline>( Spline_sub_type::PCHIP );
  }
}

// class of continuity across the grid lines guaranteed by the construction of the t-th surface
static int surface_continuity( int t ) { return t == 0 ? 0 : t <= 4 ? 1 : 2; }

// ============================================================================
// Test functions
// ============================================================================

void test_2d_spline_evaluation()
{
  print_header( "Test 1: 2D Spline Evaluation" );

  print_info( "Creating BiQuinticSpline from array data..." );

  auto          spline = make_unique<BiQuinticSpline>( Splines::Spline_sub_type::CUBIC );
  constexpr int ldZ    = ny;

  try
  {
    spline->build( x_grid, 1, y_grid, 1, z_data, ldZ, nx, ny, false, false );
    print_success( "Spline built successfully" );
  }
  catch ( const exception & e )
  {
    print_error( "Failed to build spline: {}", e.what() );
    check( false, string( "BiQuintic build from array data: " ) + e.what() );
    return;
  }

  // Print spline information
  fmt::print( fg( Color::INFO ), "\nSpline Information:\n" );
  spline->write_to_stream( cout );

  // Create evaluation table
  fmt::print(
    fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
    "\n┌──────────┬{}┐\n",
    fmt::format( "{:─^{}}", " Evaluation Results ", nx * 10 ) );
  fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "│   y\\x    │" );

  for ( int i = 0; i < nx; ++i )
  {
    fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, " {:8.1f} ", x_grid[i] );
  }
  fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "│\n" );
  fmt::print(
    fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
    "├──────────┼{}┤\n",
    fmt::format( "{:─^{}}", "", nx * 10 ) );

  for ( int j = 0; j < ny; ++j )
  {
    fmt::print( fg( Color::TABLE_ROW ), "│ {:8.1f} │", y_grid[j] );

    for ( int i = 0; i < nx; ++i )
    {
      double value = spline->eval( x_grid[i], y_grid[j] );
      fmt::print( fg( Color::VALUE ), " {:8.4f} ", value );
    }
    fmt::print( fg( Color::TABLE_ROW ), "│\n" );
  }

  fmt::print(
    fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
    "└──────────┴{}┘\n",
    fmt::format( "{:─^{}}", "", nx * 10 ) );

  // ---- checks (the data are z_data(i,j) = z_data[i*ny+j], C storage)
  check( spline->num_point_x() == nx && spline->num_point_y() == ny, "BiQuintic: grid size" );
  check(
    spline->x_min() == x_grid[0] && spline->x_max() == x_grid[nx - 1] && spline->y_min() == y_grid[0] &&
      spline->y_max() == y_grid[ny - 1],
    "BiQuintic: domain is the grid" );
  check(
    spline->z_min() == *std::min_element( z_data, z_data + nx * ny ) &&
      spline->z_max() == *std::max_element( z_data, z_data + nx * ny ),
    "BiQuintic: z_min and z_max of the data" );
  surface_checks( *spline, "BiQuintic[cubic] 10x9 data", 2, []( integer i, integer j ) { return z_data[i * ny + j]; } );
}


void test_json_string_constructors()
{
  print_header( "Test 2: JSON String Constructors" );

  // Create JSON data for an asymmetric grid (4x7)
  const string json_data_old = R"({
        "xdata": [0.0, 2.0, 4.0, 6.0],
        "ydata": [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        "zdata": [
            [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0],
            [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0],
            [3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0],
            [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0]
        ],
        "transposed": true,
        "fortran_storage": true
    })";

  const string json_data = R"({
  "fortran_storage": false,
  "transposed": false,
  "xdata": [-0.0523599, -0.01309, -0.0043633, 0.0261799, 0.0392699, 0.1047198, 0.1745329],
  "ydata": [0.0, 0.1745329, 0.3490659, 0.5235988, 0.6981317, 0.8726646, 1.0471976, 1.2217305],
  "zdata": [
    [0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035],
    [0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035],
    [0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035],
    [0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035],
    [0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025],
    [0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025],
    [0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025],
    [0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025]
  ]
    })";

  print_info( "Testing spline construction from JSON string (4x7 grid)" );

  // Write JSON to a temporary file
  string   temp_filename = "temp_spline_data.json";
  ofstream temp_file( temp_filename );
  if ( !temp_file )
  {
    print_error( "Failed to create temporary file: {}", temp_filename );
    check( false, "JSON test: temporary file can be created" );
    return;
  }
  temp_file << json_data;
  temp_file.close();

  vector<pair<string, unique_ptr<Splines::SplineSurf>>> splines;
  splines.emplace_back( "Bilinear", make_unique<BilinearSpline>() );
  splines.emplace_back( "BiCubic", make_unique<BiCubicSpline>( Spline_sub_type::CUBIC ) );
  splines.emplace_back( "BiCubic[Akima]", make_unique<BiCubicSpline>( Spline_sub_type::AKIMA ) );
  splines.emplace_back( "BiCubic[VanLeer]", make_unique<BiCubicSpline>( Spline_sub_type::VANLEER ) );
  splines.emplace_back( "BiCubic[Pchip]", make_unique<BiCubicSpline>( Spline_sub_type::PCHIP ) );
  splines.emplace_back( "BiQuintic", make_unique<BiQuinticSpline>( Spline_sub_type::CUBIC ) );
  splines.emplace_back( "BiQuintic[Akima]", make_unique<BiQuinticSpline>( Spline_sub_type::AKIMA ) );
  splines.emplace_back( "BiQuintic[VanLeer]", make_unique<BiQuinticSpline>( Spline_sub_type::VANLEER ) );
  splines.emplace_back( "BiQuintic[Pchip]", make_unique<BiQuinticSpline>( Spline_sub_type::PCHIP ) );

  // Original grid data from JSON for verification
  // vector<double>         x_nodes    = { 0.0, 2.0, 4.0, 6.0 };
  // vector<double>         y_nodes    = { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };
  // vector<vector<double>> z_original = { { 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0 },
  //                                      { 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0 },
  //                                      { 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0 },
  //                                      { 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0 } };

  Splines::EigenVector x_nodes( 7 );
  Splines::EigenVector y_nodes( 8 );
  Splines::EigenMatrix z_original_t( 8, 7 );
  Splines::EigenMatrix z_original( 7, 8 );

  x_nodes << -0.0523599, -0.01309, -0.0043633, 0.0261799, 0.0392699, 0.1047198, 0.1745329;
  y_nodes << 0.0, 0.1745329, 0.3490659, 0.5235988, 0.6981317, 0.8726646, 1.0471976, 1.2217305;
  z_original_t << 0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035, 0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035,
    0.035, 0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035, 0.0312, 0.0312, 0.0312, 0.0312, 0.035, 0.035, 0.035,
    0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025,
    0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025, 0.025;

  z_original = z_original_t.transpose();

  std::cout << "---------------\n\n\n\n";
  std::cout << z_original << '\n';
  std::cout << "---------------\n\n\n\n";

  for ( auto & [name, spline] : splines )
  {
    try
    {
      fmt::print( fg( Color::INFO ), "\nBuilding {} spline from JSON...\n", name );
      spline->build( temp_filename );
      print_success( "{} spline built successfully", name );

      // Get grid dimensions from spline
      integer spline_nx = spline->num_point_x();
      integer spline_ny = spline->num_point_y();

      fmt::print( fg( Color::TABLE_ROW ), "Grid dimensions from spline: " );
      fmt::print( fg( Color::VALUE ), "{} x {}\n", spline_nx, spline_ny );
      fmt::print( fg( Color::TABLE_ROW ), "Expected dimensions: " );
      fmt::print( fg( Color::VALUE ), "{} x {}\n", x_nodes.size(), y_nodes.size() );

      // VERIFICA DEI NODI: controlla che i nodi della spline corrispondano alla mesh letta
      print_info( "Verifying node coordinates..." );

      bool         nodes_match    = true;
      const double node_tolerance = 1e-12;

      // Controlla dimensione nodi x
      if ( spline_nx != static_cast<integer>( x_nodes.size() ) )
      {
        print_error( "X nodes count mismatch: spline={}, expected={}", spline_nx, x_nodes.size() );
        nodes_match = false;
      }
      else
      {
        // Verifica i valori dei nodi x uno per uno
        fmt::print( fg( Color::INFO ), "Verifying X nodes:\n" );
        for ( integer i = 0; i < spline_nx; ++i )
        {
          double spline_x   = spline->x_node( i );
          double expected_x = x_nodes[i];
          double diff       = abs( spline_x - expected_x );

          fmt::print( fg( Color::TABLE_ROW ), "  Node {}: spline={:.12f}, expected={:.12f}", i, spline_x, expected_x );

          if ( diff > node_tolerance )
          {
            fmt::print( fg( Color::ERROR ), "  ✗ diff={:.2e}\n", diff );
            nodes_match = false;
          }
          else
          {
            fmt::print( fg( Color::SUCCESS ), "  ✓\n" );
          }
        }
      }

      // Controlla dimensione nodi y
      if ( spline_ny != static_cast<integer>( y_nodes.size() ) )
      {
        print_error( "Y nodes count mismatch: spline={}, expected={}", spline_ny, y_nodes.size() );
        nodes_match = false;
      }
      else
      {
        // Verifica i valori dei nodi y uno per uno
        fmt::print( fg( Color::INFO ), "Verifying Y nodes:\n" );
        for ( integer j = 0; j < spline_ny; ++j )
        {
          double spline_y   = spline->y_node( j );
          double expected_y = y_nodes[j];
          double diff       = abs( spline_y - expected_y );

          fmt::print( fg( Color::TABLE_ROW ), "  Node {}: spline={:.12f}, expected={:.12f}", j, spline_y, expected_y );

          if ( diff > node_tolerance )
          {
            fmt::print( fg( Color::ERROR ), "  ✗ diff={:.2e}\n", diff );
            nodes_match = false;
          }
          else
          {
            fmt::print( fg( Color::SUCCESS ), "  ✓\n" );
          }
        }
      }

      if ( nodes_match ) { print_success( "All node coordinates match expected values!" ); }
      else
      {
        print_warning( "Some node coordinate mismatches found" );
      }
      check( nodes_match, name + " (JSON): node coordinates and grid size are those of the file" );

      // Verifica indiretta: valutazione sui nodi noti
      print_info( "Performing indirect verification via evaluation at grid points..." );

      // Verify node values
      fmt::print( fg( Color::INFO ), "\nVerifying data at all nodes:\n" );

      int          errors    = 0;
      const double tolerance = 1e-12;
      integer      NX        = static_cast<integer>( x_nodes.size() );
      integer      NY        = static_cast<integer>( y_nodes.size() );

      for ( integer i = 0; i < NX; ++i )
      {
        for ( integer j = 0; j < NY; ++j )
        {
          double computed = spline->eval( x_nodes[i], y_nodes[j] );
          double expected = z_original( i, j );
          double err      = abs( computed - expected );

          if ( err > tolerance )
          {
            if ( errors == 0 ) { fmt::print( fg( Color::ERROR ), "\nMismatches found (computed vs expected):\n" ); }
            fmt::print(
              fg( Color::ERROR ),
              "  At ({}, {}): {:.12f} != {:.12f} (diff = {:.2e})\n",
              x_nodes[i],
              y_nodes[j],
              computed,
              expected,
              err );
            errors++;
          }
        }
      }

      check( errors == 0, name + " (JSON): node values are the data of the file (zdata[j][i] = Z(x_i,y_j))" );

      if ( errors == 0 )
      {
        print_success( "All node values match expected values!" );

        // Stampiamo un riepilogo della mesh verificata
        fmt::print( fg( Color::INFO ), "\nMesh verification summary:\n" );
        fmt::print( fg( Color::TABLE_ROW ), "  - X nodes: {} points verified\n", x_nodes.size() );
        fmt::print( fg( Color::TABLE_ROW ), "  - Y nodes: {} points verified\n", y_nodes.size() );
        fmt::print(
          fg( Color::TABLE_ROW ),
          "  - Z values: {} data points verified\n",
          x_nodes.size() * y_nodes.size() );
        fmt::print( fg( Color::SUCCESS ), "  ✓ All evaluations match within tolerance {}\n", tolerance );

        // Print a sample table of values
        fmt::print( fg( Color::INFO ), "\nSample values from spline (first 3x3 grid):\n" );
        fmt::print(
          fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
          "┌──────────┬──────────┬──────────┬──────────┐\n" );
        fmt::print(
          fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
          "│   x\\y    │  {:6.1f}  │  {:6.1f}  │  {:6.1f}  │\n",
          y_nodes[0],
          y_nodes[1],
          y_nodes[2] );
        fmt::print(
          fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
          "├──────────┼──────────┼──────────┼──────────┤\n" );

        for ( integer i = 0; i < 3; ++i )
        {
          fmt::print( fg( Color::TABLE_ROW ), "│ {:8.1f} │", x_nodes[i] );
          for ( integer j = 0; j < 3; ++j )
          {
            fmt::print( fg( Color::VALUE ), " {:8.4f} │", spline->eval( x_nodes[i], y_nodes[j] ) );
          }
          fmt::print( "\n" );
        }
        fmt::print(
          fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
          "└──────────┴──────────┴──────────┴──────────┘\n" );
      }
      else
      {
        print_error( "Found {} mismatches in node values", errors );

        // Calcola statistiche sugli errori
        vector<double> differences;
        for ( integer i = 0; i < NX; ++i )
        {
          for ( integer j = 0; j < NY; ++j )
          {
            double computed = spline->eval( x_nodes[i], y_nodes[j] );
            double expected = z_original( i, j );
            differences.push_back( abs( computed - expected ) );
          }
        }

        auto max_diff = *max_element( differences.begin(), differences.end() );
        auto avg_diff = accumulate( differences.begin(), differences.end(), 0.0 ) / static_cast<double>( differences.size() );

        fmt::print(
          fg( Color::WARNING ),
          "Error statistics: max diff = {:.2e}, avg diff = {:.2e}\n",
          max_diff,
          avg_diff );
      }

      // Test interpolation at non-grid points
      fmt::print( fg( Color::INFO ), "\nTesting interpolation at non-grid points:\n" );
      vector<pair<double, double>> test_points = {
        { 1.0, 0.5 },  // Between grid points
        { 3.0, 2.5 },  // Between grid points
        { 5.0, 4.5 },  // Between grid points
      };

      fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "┌──────────┬──────────┬────────────┐\n" );
      fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "│     x    │     y    │     z      │\n" );
      fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "├──────────┼──────────┼────────────┤\n" );

      for ( const auto & [x, y] : test_points )
      {
        double z = spline->eval( x, y );
        fmt::print( fg( Color::TABLE_ROW ), "│ {:8.2f} │ {:8.2f} │", x, y );
        fmt::print( fg( Color::VALUE ), " {:10.4f} │\n", z );
      }
      fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "└──────────┴──────────┴────────────┘\n" );

      // ---- checks on the surface built from the file
      int const cont = name.rfind( "Bilinear", 0 ) == 0 ? 0 : name.rfind( "BiCubic", 0 ) == 0 ? 1 : 2;
      surface_checks(
        *spline,
        name + " (JSON 7x8)",
        cont,
        [&]( integer i, integer j ) { return z_original( i, j ); } );

      if ( cont == 0 )
      {
        // bilinear interpolation: the value at the centre of a cell is the mean of its four corners, the value
        // never leaves [min z, max z], Dxx = Dyy = 0
        bool ok = true;
        for ( integer i = 0; i + 1 < NX; ++i )
          for ( integer j = 0; j + 1 < NY; ++j )
          {
            double const mean =
              ( z_original( i, j ) + z_original( i + 1, j ) + z_original( i, j + 1 ) + z_original( i + 1, j + 1 ) ) / 4;
            double const xm = ( x_nodes[i] + x_nodes[i + 1] ) / 2, ym = ( y_nodes[j] + y_nodes[j + 1] ) / 2;
            ok = ok && std::abs( spline->eval( xm, ym ) - mean ) <= 1e-14 && std::abs( spline->Dxx( xm, ym ) ) <= 1e-14 &&
                 std::abs( spline->Dyy( xm, ym ) ) <= 1e-14 && spline->eval( xm, ym ) >= 0.025 - 1e-14 &&
                 spline->eval( xm, ym ) <= 0.035 + 1e-14;
          }
        check( ok, name + " (JSON): cell centre is the mean of the corners, value within the data range, Dxx = Dyy = 0" );
      }
    }
    catch ( const exception & e )
    {
      print_error( "Failed to build {} spline: {}", name, e.what() );
      check( false, name + " (JSON): build and checks threw: " + e.what() );
    }
  }

  // Clean up temporary file
  remove( temp_filename.c_str() );
  print_info( "Temporary file removed: {}", temp_filename );
}


void test_derivatives_with_autodiff()
{
  print_header( "Test 3: Derivative Validation with Autodiff" );

  print_info( "Testing derivatives for various spline types at (40, 0.7)" );

  // Test point
  double x0 = 40.0;
  double y0 = 0.7;

  vector<pair<string, unique_ptr<Splines::SplineSurf>>> tests;

  tests.emplace_back( "Bilinear", make_unique<BilinearSpline>() );
  tests.emplace_back( "BiCubic", make_unique<BiCubicSpline>( Spline_sub_type::CUBIC ) );
  tests.emplace_back( "BiCubic[Akima]", make_unique<BiCubicSpline>( Spline_sub_type::AKIMA ) );
  tests.emplace_back( "BiCubic[VanLeer]", make_unique<BiCubicSpline>( Spline_sub_type::VANLEER ) );
  tests.emplace_back( "BiCubic[Pchip]", make_unique<BiCubicSpline>( Spline_sub_type::PCHIP ) );
  tests.emplace_back( "BiQuintic", make_unique<BiQuinticSpline>( Spline_sub_type::CUBIC ) );
  tests.emplace_back( "BiQuintic[Akima]", make_unique<BiQuinticSpline>( Spline_sub_type::AKIMA ) );
  tests.emplace_back( "BiQuintic[VanLeer]", make_unique<BiQuinticSpline>( Spline_sub_type::VANLEER ) );
  tests.emplace_back( "BiQuintic[Pchip]", make_unique<BiQuinticSpline>( Spline_sub_type::PCHIP ) );

  // Build all splines
  for ( auto & [name, spline] : tests ) { spline->build( x_grid, y_grid, z_data, nx, ny, false, false ); }

  // Print derivatives table
  fmt::print(
    fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
    "\n"
    "┌──────────────────────┬────────────┬────────────┬────────────┬────────────┬────────────┬────────────┐\n"
    "│     Spline Type      │    f(x,y)  │    f_x     │    f_y     │   f_xx     │   f_xy     │   f_yy     │\n"
    "├──────────────────────┼────────────┼────────────┼────────────┼────────────┼────────────┼────────────┤\n" );

  for ( const auto & [name, spline] : tests )
  {
    fmt::print( fg( Color::TABLE_ROW ), "│ {:20} │", name );

    try
    {
      double f   = spline->eval( x0, y0 );
      double fx  = spline->Dx( x0, y0 );
      double fy  = spline->Dy( x0, y0 );
      double fxx = spline->Dxx( x0, y0 );
      double fxy = spline->Dxy( x0, y0 );
      double fyy = spline->Dyy( x0, y0 );

      fmt::print(
        fg( Color::VALUE ),
        " {:10.6f} │ {:10.6f} │ {:10.6f} │ {:10.6f} │ {:10.6f} │ {:10.6f} │\n",
        f,
        fx,
        fy,
        fxx,
        fxy,
        fyy );
    }
    catch ( const exception & e )
    {
      check( false, name + ": derivatives at (40,0.7) threw: " + e.what() );
      fmt::print(
        fg( Color::ERROR ),
        " {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:^10} │ {:10} │\n",
        "N/A",
        "N/A",
        "N/A",
        "N/A",
        "N/A",
        "N/A" );
    }
  }

  fmt::print(
    fg( Color::TABLE_HEADER ) | fmt::emphasis::bold,
    "└──────────────────────┴────────────┴────────────┴────────────┴────────────┴────────────┴────────────┘\n" );

  print_info( "\nNote: Higher order derivatives may not be available for all spline types" );

  // ---- checks on the splines built from the 10 x 9 data above
  int t = 0;
  for ( auto & [name, spline] : tests )
  {
    surface_checks( *spline, name + " 10x9 data", surface_continuity( t ), []( integer i, integer j ) { return z_data[i * ny + j]; } );
    ++t;
  }

  // (40, 0.7) is on the grid line x = 40 and in the middle of the cell y in [0.6,0.8]: the bilinear spline is the
  // mean of the two nodes, with slope (z(40,0.8)-z(40,0.6))/0.2 in y and no curvature
  {
    auto const & bl   = tests[0].second;
    int const    i40  = 7;
    int const    j06  = 3;
    double const zlo  = z_data[i40 * ny + j06], zhi = z_data[i40 * ny + j06 + 1];
    check( x_grid[i40] == 40.0 && y_grid[j06] == 0.6 && y_grid[j06 + 1] == 0.8, "Bilinear (40,0.7): grid indices" );
    check( std::abs( bl->eval( x0, y0 ) - ( zlo + zhi ) / 2 ) < 1e-12, "Bilinear (40,0.7): value is the mean of the two nodes" );
    check( std::abs( bl->Dy( x0, y0 ) - ( zhi - zlo ) / 0.2 ) < 1e-10, "Bilinear (40,0.7): Dy is the secant of the two nodes" );
    check( std::abs( bl->Dxx( x0, y0 ) ) < 1e-14 && std::abs( bl->Dyy( x0, y0 ) ) < 1e-14, "Bilinear (40,0.7): Dxx = Dyy = 0" );
  }

  // polynomial data are reproduced exactly by every type that the construction guarantees
  surface_polynomial_checks( make_surface );
}

void test_generic_container_construction()
{
  print_header( "Test 4: Generic Container Construction" );

  print_info( "Testing 1D blended spline construction via GenericContainer" );

  try
  {
    GC::GenericContainer gc;

    // Create two different spline configurations
    GC::GenericContainer & S0 = gc["spline0"];
    GC::GenericContainer & S1 = gc["spline1"];

    // Set data
    GC::vec_real_type & V0x = S0["xdata"].set_vec_real( nx );
    std::copy_n( x_grid, nx, V0x.data() );

    GC::vec_real_type & V0y = S0["ydata"].set_vec_real( nx );
    // Use first data column as sample data
    for ( integer i = 0; i < nx; ++i )
    {
      V0y[i] = z_data[i];  // Take first column data
    }

    GC::vec_real_type & V1x = S1["xdata"].set_vec_real( nx );
    std::copy_n( x_grid, nx, V1x.data() );

    GC::vec_real_type & V1y = S1["ydata"].set_vec_real( nx );
    // Use second column data
    for ( integer i = 0; i < nx; ++i )
    {
      V1y[i] = z_data[ny + i];  // Take second column data
    }

    // Configure spline types and boundary conditions
    S0["spline_type"] = "cubic";
    S0["bc_begin"]    = "natural";
    S0["bc_end"]      = "natural";

    S1["spline_type"]     = "quintic";
    S1["spline_sub_type"] = "pchip";
    S1["bc_begin"]        = "natural";
    S1["bc_end"]          = "natural";

    // Build spline
    Splines::Spline1Dblend S( "test_spline" );
    S.build( gc );

    print_success( "1D blended spline built successfully via GenericContainer" );

    // Test interpolation
    fmt::print( fg( Color::INFO ), "\nTesting interpolation at sample points:\n" );
    fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "┌────────────┬────────────┬────────────┐\n" );
    fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "│     x      │  spline0   │  spline1   │\n" );
    fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "├────────────┼────────────┼────────────┤\n" );

    // eval( x, s ) = (1-s) spline0(x) + s spline1(x): the first argument is the abscissa, the second the blending
    // weight (the original call had the two arguments swapped, so the table was not the one announced)
    for ( double x_val : { 5.0, 15.0, 35.0, 60.0 } )
    {
      fmt::print( fg( Color::TABLE_ROW ), "│ {:10.2f} │", x_val );
      fmt::print( fg( Color::VALUE ), " {:10.4f} │ {:10.4f} │\n", S.eval( x_val, 0.0 ), S.eval( x_val, 1.0 ) );
    }

    fmt::print( fg( Color::TABLE_HEADER ) | fmt::emphasis::bold, "└────────────┴────────────┴────────────┘\n" );

    // ---- checks against 1D splines built independently from the same data
    Splines::CubicSpline   c0;
    Splines::QuinticSpline q1( Spline_sub_type::PCHIP );
    c0.set_initial_BC( Splines::CubicSpline_BC::NATURAL );
    c0.set_final_BC( Splines::CubicSpline_BC::NATURAL );
    c0.reserve( nx );
    q1.reserve( nx );
    for ( integer i = 0; i < nx; ++i )
    {
      c0.push_back( x_grid[i], z_data[i] );
      q1.push_back( x_grid[i], z_data[ny + i] );
    }
    c0.build();
    q1.build();

    bool ok_nodes = true, ok_ends = true, ok_mix = true, ok_der = true;
    for ( integer i = 0; i < nx; ++i )
    {
      ok_nodes = ok_nodes && std::abs( S.eval( x_grid[i], 0.0 ) - z_data[i] ) < 1e-12 &&
                 std::abs( S.eval( x_grid[i], 1.0 ) - z_data[ny + i] ) < 1e-12;
    }
    for ( integer i = 0; i + 1 < nx; ++i )
      for ( double f : { 0.2, 0.5, 0.9 } )
      {
        double const xe = x_grid[i] + f * ( x_grid[i + 1] - x_grid[i] );
        ok_ends = ok_ends && std::abs( S.eval( xe, 0.0 ) - c0.eval( xe ) ) < 1e-12 * 40 &&
                  std::abs( S.eval( xe, 1.0 ) - q1.eval( xe ) ) < 1e-12 * 40;
        for ( double sw : { 0.25, 0.5, 0.8 } )
        {
          ok_mix = ok_mix && std::abs( S.eval( xe, sw ) - ( ( 1 - sw ) * c0.eval( xe ) + sw * q1.eval( xe ) ) ) < 1e-12 * 40;
          ok_der = ok_der && std::abs( S.D( xe, sw ) - ( ( 1 - sw ) * c0.D( xe ) + sw * q1.D( xe ) ) ) < 1e-10 &&
                   std::abs( S.DD( xe, sw ) - ( ( 1 - sw ) * c0.DD( xe ) + sw * q1.DD( xe ) ) ) < 1e-9;
        }
      }
    check( ok_nodes, "Spline1Dblend via GenericContainer: s=0 and s=1 interpolate the two data columns" );
    check( ok_ends, "Spline1Dblend via GenericContainer: s=0 is the natural cubic spline, s=1 the PCHIP quintic" );
    check( ok_mix, "Spline1Dblend via GenericContainer: eval(x,s) = (1-s) spline0(x) + s spline1(x)" );
    check( ok_der, "Spline1Dblend via GenericContainer: D and DD blend linearly in s" );
    // natural end conditions: second derivative of spline0 vanishes at the ends
    check(
      std::abs( S.DD( x_grid[0], 0.0 ) ) < 1e-9 && std::abs( S.DD( x_grid[nx - 1], 0.0 ) ) < 1e-9,
      "Spline1Dblend via GenericContainer: bc_begin/bc_end = natural give zero second derivative at the ends" );
  }
  catch ( const exception & e )
  {
    print_error( "GenericContainer construction failed: {}", e.what() );
    check( false, string( "GenericContainer construction failed: " ) + e.what() );
  }
}

void test_comprehensive_file_operations()
{
  print_header( "Test 5: Comprehensive File Operations" );

  print_info( "Testing save/load operations for splines" );

  try
  {
    // Create a spline
    auto          spline = make_unique<BiCubicSpline>( Spline_sub_type::CUBIC );
    constexpr int ldZ    = ny; // C-style ordering: leading dimension is ny (see z_data comment above)
    spline->build( x_grid, 1, y_grid, 1, z_data, ldZ, nx, ny, false, false );

    string save_filename = "test_spline_output.txt";

    // Save to file using write_to_stream
    print_info( "Saving spline to file: {}", save_filename );
    ofstream out_file( save_filename );
    if ( out_file )
    {
      spline->write_to_stream( out_file );
      out_file.close();
      print_success( "Spline saved successfully" );
    }
    else
    {
      print_error( "Failed to open file for writing: {}", save_filename );
      check( false, "write_to_stream: output file can be opened" );
      return;
    }

    // Verify file exists
    ifstream in_file( save_filename );
    if ( !in_file.good() )
    {
      print_error( "Saved file not found: {}", save_filename );
      check( false, "write_to_stream: saved file exists" );
      return;
    }

    // the first line of the dump is the size of the grid
    string first_line;
    getline( in_file, first_line );
    check( first_line == fmt::format( "Nx = {} Ny = {}", nx, ny ), "write_to_stream: the dump starts with the grid size" );
    in_file.seekg( 0, ios::end );
    check( in_file.tellg() > 100, "write_to_stream: the dump is not empty" );
    in_file.close();

    print_info( "File saved successfully. Size verification passed." );

    // Clean up temporary file
    remove( save_filename.c_str() );
    print_success( "Temporary file cleaned up" );
  }
  catch ( const exception & e )
  {
    print_error( "File operations test failed: {}", e.what() );
    check( false, string( "File operations test threw: " ) + e.what() );
  }
}

// ============================================================================
// Main program
// ============================================================================

int main()
{
  print_header( "SPLINE INTERPOLATION TEST SUITE" );

  fmt::print( fg( Color::INFO ) | fmt::emphasis::bold, "\nAvailable Tests:\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  1. 2D Spline Evaluation\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  2. JSON String Constructors (4x7 grid)\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  3. Derivative Validation\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  4. Generic Container Construction\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  5. Comprehensive File Operations\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  6. Run All Tests\n" );
  fmt::print( fg( Color::TABLE_ROW ), "  0. Exit\n" );

  test_2d_spline_evaluation();
  test_json_string_constructors();
  test_derivatives_with_autodiff();
  test_generic_container_construction();
  test_comprehensive_file_operations();

  fmt::print( fg( Color::SUCCESS ) | fmt::emphasis::bold, "\n✨ All tests completed! ✨\n" );

  fmt::print( "{} check(s), {} failure(s)\n", checks, fails );
  return fails ? 1 : 0;
}
