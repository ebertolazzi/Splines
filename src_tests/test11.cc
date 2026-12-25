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
#include "Utils_fmt.hh"
#include "Utils_eigen.hh"
#include "Utils_autodiff.hh"

using Utils::m_pi;

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <vector>

#ifdef __clang__
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

namespace SplinesTest
{

  using namespace Splines;
  using namespace std;
  using Eigen::Map;
  using Eigen::MatrixXd;
  using Eigen::VectorXd;

  // Alias per tipi autodiff
  using autodiff::dual1st;
  using autodiff::dual2nd;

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

  // ===========================================================================
  // TEST FUNCTIONS - Well-behaved smooth functions for spline testing
  // ===========================================================================

  // Function 1: Simple 2D polynomial (for basic testing)
  real_type poly_function( real_type x, real_type y )
  { return 1.0 + 0.5 * x - 0.3 * y + 0.2 * x * x - 0.1 * x * y + 0.05 * y * y; }

  // Function 2: Smooth exponential function (for more challenging tests)
  real_type exp_function( real_type x, real_type y )
  { return exp( -0.1 * ( x * x + y * y ) ) * cos( x ) * sin( y ); }

  // Function 3: Gentle sine-cosine product (for accuracy tests)
  real_type trig_function( real_type x, real_type y )
  { return sin( 0.5 * x ) * cos( 0.5 * y ); }

  // exact derivatives of trig_function: |d^(a+b) f / dx^a dy^b| <= 0.5^(a+b)
  real_type trig_Dx( real_type x, real_type y ) { return 0.5 * cos( 0.5 * x ) * cos( 0.5 * y ); }
  real_type trig_Dy( real_type x, real_type y ) { return -0.5 * sin( 0.5 * x ) * sin( 0.5 * y ); }
  real_type trig_Dxx( real_type x, real_type y ) { return -0.25 * sin( 0.5 * x ) * cos( 0.5 * y ); }
  real_type trig_Dxy( real_type x, real_type y ) { return -0.25 * cos( 0.5 * x ) * sin( 0.5 * y ); }
  real_type trig_Dyy( real_type x, real_type y ) { return -0.25 * sin( 0.5 * x ) * cos( 0.5 * y ); }

  // ===========================================================================
  // UTILITY FUNCTIONS - AUTODIFF
  // ===========================================================================

  // Funzioni per calcolare derivate usando autodiff
  struct AutoDiffDerivatives
  {
    real_type Dx;   // derivata prima rispetto a x
    real_type Dy;   // derivata prima rispetto a y
    real_type Dxx;  // derivata seconda rispetto a x
    real_type Dyy;  // derivata seconda rispetto a y
    real_type Dxy;  // derivata mista
  };

  // Calcola tutte le derivate usando autodiff
  template <typename Func> AutoDiffDerivatives compute_autodiff_derivatives( Func const & f, real_type x, real_type y )
  {
    AutoDiffDerivatives result;

    // Derivata prima rispetto a x
    {
      autodiff::dual1st xd;
      xd.val    = x;
      xd.grad   = 1;
      auto Dx   = f.eval( xd, y );
      result.Dx = Dx.grad;
    }

    // Derivata prima rispetto a y
    {
      autodiff::dual1st yd;
      yd.val    = y;
      yd.grad   = 1;
      auto Dy   = f.eval( x, yd );
      result.Dy = Dy.grad;
    }

    // Derivata seconda rispetto a x
    {
      autodiff::dual2nd xdd;
      xdd.val.val   = x;
      xdd.val.grad  = 1;
      xdd.grad.val  = 1;
      xdd.grad.grad = 0;
      auto Dxx      = f.eval( xdd, y );
      result.Dxx    = Dxx.grad.grad;
    }

    // Derivata seconda rispetto a y
    {
      autodiff::dual2nd ydd;
      ydd.val.val   = y;
      ydd.val.grad  = 1;
      ydd.grad.val  = 1;
      ydd.grad.grad = 0;
      auto Dyy      = f.eval( x, ydd );
      result.Dyy    = Dyy.grad.grad;
    }

    // Derivata mista: prima rispetto a x, poi rispetto a y
    // fxy = d/dy (df/dx)
    {
      autodiff::dual2nd xdd, ydd;

      xdd.val.val   = x;
      xdd.val.grad  = 1;
      xdd.grad.val  = 0;
      xdd.grad.grad = 0;

      ydd.val.val   = y;
      ydd.val.grad  = 0;
      ydd.grad.val  = 1;
      ydd.grad.grad = 0;

      auto Dxy   = f.eval( xdd, ydd );
      result.Dxy = Dxy.grad.grad;
    }

    if ( abs( result.Dxy - f.Dxy( x, y ) ) > 1E-10 )
    {
      autodiff::dual2nd xdd, ydd;

      xdd.val.val   = x;
      xdd.val.grad  = 1;
      xdd.grad.val  = 0;
      xdd.grad.grad = 0;

      ydd.val.val   = y;
      ydd.val.grad  = 0;
      ydd.grad.val  = 1;
      ydd.grad.grad = 0;

      auto Dxy1 = f.eval( xdd, ydd );
      auto Dxy2 = f.Dxy( x, y );
      fmt::print( "f_xy({:.3},{:.3}) = {:.3}, {:.3}, diff={:.3}\n", x, y, Dxy1.grad.grad, Dxy2, Dxy1.grad.grad - Dxy2 );
    }

    return result;
  }

  // Statistics structure con punto di errore massimo
  struct DerivativeStats
  {
    string    name;
    real_type max_abs_error = 0;
    real_type rms_error     = 0;
    real_type max_rel_error = 0;
    integer   count         = 0;
    bool      is_derivative = false;

    // Punti dove si verificano gli errori massimi
    real_type max_error_x   = 0;
    real_type max_error_y   = 0;
    real_type exact_at_max  = 0;
    real_type approx_at_max = 0;

    // Nuovi campi per memorizzare i valori a confronto
    real_type spline_value_at_max = 0;
    real_type ad_value_at_max     = 0;

    void update( real_type x, real_type y, real_type exact, real_type approx )
    {
      real_type abs_err = abs( exact - approx );

      // Aggiorna punto di errore massimo
      if ( abs_err > max_abs_error )
      {
        max_abs_error = abs_err;
        max_error_x   = x;
        max_error_y   = y;
        exact_at_max  = exact;
        approx_at_max = approx;

        // Memorizza i valori a confronto
        spline_value_at_max = exact;   // Valore dalla spline
        ad_value_at_max     = approx;  // Valore da autodiff
      }

      real_type rel_err = 0.0;
      if ( abs( exact ) > 1e-12 ) { rel_err = abs_err / abs( exact ); }
      max_rel_error = max( max_rel_error, rel_err );

      rms_error += abs_err * abs_err;
      ++count;
    }

    void finalize()
    {
      if ( count > 0 ) { rms_error = sqrt( rms_error / static_cast<real_type>( count ) ); }
    }

    void print_row() const
    {
      fmt::color color = max_abs_error < 1e-6   ? fmt::color::green
                         : max_abs_error < 1e-3 ? fmt::color::yellow
                                                : fmt::color::red;

      if ( is_derivative )
      {
        fmt::print(
          fg( color ),
          "│ {:<14} │ {:^12.2e} │ {:^12.2e} │ {:^12.2e} │ {:18} │\n",
          name,
          max_abs_error,
          rms_error,
          max_rel_error,
          fmt::format( "({:.3f},{:.3f})", max_error_x, max_error_y ) );
      }
      else
      {
        fmt::print(
          fg( color ),
          "│ {:<14} │ {:^12.2e} │ {:^12.2e} │ {:^12.2e} │ {:18} │\n",
          name,
          max_abs_error,
          rms_error,
          max_rel_error,
          fmt::format( "({:.3f},{:.3f})", max_error_x, max_error_y ) );
      }
    }

    void print_max_error_details() const
    {
      if ( count > 0 )
      {
        if ( is_derivative )
        {
          fmt::print(
            fg( fmt::color::light_gray ),
            "    Max error at ({:.4f}, {:.4f}):\n"
            "      Spline: {:.6e}\n"
            "      Autodiff: {:.6e}\n"
            "      Difference: {:.2e} (rel: {:.2e}%)\n",
            max_error_x,
            max_error_y,
            spline_value_at_max,
            ad_value_at_max,
            max_abs_error,
            max_rel_error * 100 );
        }
        else
        {
          fmt::print(
            fg( fmt::color::light_gray ),
            "    Max error at ({:.4f}, {:.4f}): exact={:.6e}, approx={:.6e}, diff={:.2e}\n",
            max_error_x,
            max_error_y,
            exact_at_max,
            approx_at_max,
            max_abs_error );
        }
      }
    }
  };

  struct SplineTestResults
  {
    string          spline_name;
    DerivativeStats value{ "f(x,y)", 0, 0, 0, 0, false };
    DerivativeStats dx_ad{ "∂f/∂x (AD)", 0, 0, 0, 0, true };  // Consistency with Autodiff
    DerivativeStats dy_ad{ "∂f/∂y (AD)", 0, 0, 0, 0, true };
    DerivativeStats dxx_ad{ "∂²f/∂x² (AD)", 0, 0, 0, 0, true };
    DerivativeStats dyy_ad{ "∂²f/∂y² (AD)", 0, 0, 0, 0, true };
    DerivativeStats dxy_ad{ "∂²f/∂x∂y (AD)", 0, 0, 0, 0, true };

    // Statistiche per interpolazione sui punti di griglia
    DerivativeStats grid_interp{ "Grid Interp", 0, 0, 0, 0, false };
    real_type       grid_max_interp_error{ 0 };
    real_type       grid_max_interp_x{ 0 };
    real_type       grid_max_interp_y{ 0 };

    SplineTestResults( const string & name ) : spline_name( name ) {}

    void finalize()
    {
      value.finalize();
      dx_ad.finalize();
      dy_ad.finalize();
      dxx_ad.finalize();
      dyy_ad.finalize();
      dxy_ad.finalize();
      grid_interp.finalize();
    }

    void print_table() const
    {
      fmt::print(
        fg( fmt::color::cyan ),
        "\n┌{0:─^{2}}┐\n"
        "│{1: ^{2}}│\n"
        "└{0:─^{2}}┘\n",
        "",
        spline_name,
        78 );

      fmt::print(
        "┌────────────────┬──────────────┬──────────────┬──────────────┬────────────────────┐\n"
        "│ Derivative     │ Max Abs Err  │ RMS Error    │ Max Rel Err  │    Max Err At      │\n"
        "├────────────────┼──────────────┼──────────────┼──────────────┼────────────────────┤\n" );

      value.print_row();

      fmt::print(
        "├────────────────┼──────────────┼──────────────┼──────────────┼────────────────────┤\n"
        "│ AD Consistency │              │              │              │                    │\n" );

      dx_ad.print_row();
      dy_ad.print_row();

      if ( dxx_ad.count > 0 )
      {
        dxx_ad.print_row();
        dyy_ad.print_row();
        dxy_ad.print_row();
      }

      // Aggiungi riga per interpolazione sui punti di griglia
      fmt::print( "├────────────────┼──────────────┼──────────────┼──────────────┼────────────────────┤\n" );
      grid_interp.print_row();

      fmt::print( "└────────────────┴──────────────┴──────────────┴──────────────┴────────────────────┘\n" );

      // Print summary con dettagli errori massimi
      fmt::print( "\n📋 Detailed comparison for {}:\n", spline_name );

      // Dettagli errori massimi per ogni tipo
      fmt::print( "  Max error details:\n" );
      value.print_max_error_details();

      // Dettagli per derivata AD
      if ( dx_ad.max_abs_error > 1e-10 )
      {
        fmt::print( "  ∂f/∂x comparison:\n" );
        dx_ad.print_max_error_details();
      }
      if ( dy_ad.max_abs_error > 1e-10 )
      {
        fmt::print( "  ∂f/∂y comparison:\n" );
        dy_ad.print_max_error_details();
      }
      if ( dxx_ad.max_abs_error > 1e-10 )
      {
        fmt::print( "  ∂²f/∂x² comparison:\n" );
        dxx_ad.print_max_error_details();
      }
      if ( dyy_ad.max_abs_error > 1e-10 )
      {
        fmt::print( "  ∂²f/∂y² comparison:\n" );
        dyy_ad.print_max_error_details();
      }
      if ( dxy_ad.max_abs_error > 1e-10 )
      {
        fmt::print( "  ∂²f/∂x∂y comparison:\n" );
        dxy_ad.print_max_error_details();
      }

      // Dettagli per interpolazione griglia
      if ( grid_interp.count > 0 )
      {
        fmt::print( "  Grid interpolation:\n" );
        grid_interp.print_max_error_details();
      }

      bool all_good = true;
      if ( value.max_abs_error > 1e-4 )
      {
        fmt::print( fg( fmt::color::yellow ), "  ⚠️  Function error: {:.2e}\n", value.max_abs_error );
        all_good = false;
      }

      if ( grid_interp.max_abs_error > 1e-10 )
      {
        fmt::print( fg( fmt::color::yellow ), "  ⚠️  Grid interpolation error: {:.2e}\n", grid_interp.max_abs_error );
        all_good = false;
      }

      if ( dx_ad.max_abs_error > 1e-6 )
      {
        fmt::print( fg( fmt::color::red ), "  ❌ ∂f/∂x AD consistency: {:.2e}\n", dx_ad.max_abs_error );
        all_good = false;
      }

      if ( dy_ad.max_abs_error > 1e-6 )
      {
        fmt::print( fg( fmt::color::red ), "  ❌ ∂f/∂y AD consistency: {:.2e}\n", dy_ad.max_abs_error );
        all_good = false;
      }

      if ( dxx_ad.count > 0 )
      {
        if ( dxx_ad.max_abs_error > 1e-4 )
        {
          fmt::print( fg( fmt::color::yellow ), "  ⚠️  ∂²f/∂x² AD consistency: {:.2e}\n", dxx_ad.max_abs_error );
          all_good = false;
        }

        if ( dyy_ad.max_abs_error > 1e-4 )
        {
          fmt::print( fg( fmt::color::yellow ), "  ⚠️  ∂²f/∂y² AD consistency: {:.2e}\n", dyy_ad.max_abs_error );
          all_good = false;
        }

        if ( dxy_ad.max_abs_error > 1e-4 )
        {
          fmt::print( fg( fmt::color::yellow ), "  ⚠️  ∂²f/∂x∂y AD consistency: {:.2e}\n", dxy_ad.max_abs_error );
          all_good = false;
        }
      }

      if ( all_good ) { fmt::print( fg( fmt::color::green ), "  ✅ All tests passed!\n" ); }
    }
  };

  // ===========================================================================
  // TEST FUNCTION - MODIFICATA PER USARE AUTODIFF
  // ===========================================================================

  void test_spline_type(
    SplineType2D     spline_type,
    const VectorXd & x_grid,
    const VectorXd & y_grid,
    const MatrixXd & z_data,
    integer          n_test_points = 500 )
  {
    string type_name;
    switch ( spline_type )
    {
      case SplineType2D::BILINEAR: type_name = "Bilinear"; break;
      case SplineType2D::BICUBIC_CUBIC: type_name = "Bicubic"; break;
      case SplineType2D::BICUBIC_AKIMA: type_name = "Bicubic[Akima]"; break;
      case SplineType2D::BICUBIC_VANLEER: type_name = "Bicubic[VanLeer]"; break;
      case SplineType2D::BICUBIC_PCHIP: type_name = "Bicubic[Pchip]"; break;
      case SplineType2D::BIQUINTIC_CUBIC: type_name = "Biquintic"; break;
      case SplineType2D::BIQUINTIC_AKIMA: type_name = "Biquintic[Akima]"; break;
      case SplineType2D::BIQUINTIC_VANLEER: type_name = "Biquintic[VanLeer]"; break;
      case SplineType2D::BIQUINTIC_PCHIP: type_name = "Biquintic[Pchip]"; break;
      default: type_name = "Unknown"; break;
    }

    // Create and build spline
    Spline2D spline( type_name );
    integer  nx = static_cast<integer>( x_grid.size() );
    integer  ny = static_cast<integer>( y_grid.size() );
    spline.build( spline_type, x_grid.data(), 1, y_grid.data(), 1, z_data.data(), nx, nx, ny, true, false );

    // Get bounds
    real_type x_min = spline.x_min();
    real_type x_max = spline.x_max();
    real_type y_min = spline.y_min();
    real_type y_max = spline.y_max();

    // Test interpolation at grid points
    SplineTestResults results( type_name );

    // Prima testiamo l'interpolazione sui punti di griglia
    fmt::print( fg( fmt::color::light_blue ), "\n  Testing interpolation at grid points for {}...\n", type_name );

    for ( integer i = 0; i < nx; ++i )
    {
      for ( integer j = 0; j < ny; ++j )
      {
        real_type x          = x_grid[i];
        real_type y          = y_grid[j];
        real_type exact_val  = z_data( i, j );
        real_type spline_val = spline.eval( x, y );
        results.grid_interp.update( x, y, exact_val, spline_val );
      }
    }

    fmt::print( fg( fmt::color::light_green ), "    Grid points tested: {} × {} = {}\n", nx, ny, nx * ny );

    // Generate test points using Eigen (avoid boundaries)
    std::mt19937                              rng( 1000 + static_cast<unsigned>( spline_type ) );
    std::uniform_real_distribution<real_type> dist_x( x_min * 0.9, x_max * 0.9 );
    std::uniform_real_distribution<real_type> dist_y( y_min * 0.9, y_max * 0.9 );

    // Use trigonometric function for testing (smooth and well-behaved)
    auto & func = trig_function;

    // Test points - use Eigen for generating test points
    VectorXd x_test = VectorXd::NullaryExpr( n_test_points, [&]() { return dist_x( rng ); } );
    VectorXd y_test = VectorXd::NullaryExpr( n_test_points, [&]() { return dist_y( rng ); } );

    // largest distance of the spline derivatives from the exact ones (value, Dx, Dy, Dxx, Dxy, Dyy)
    real_type err_true[6] = { 0, 0, 0, 0, 0, 0 };
    integer   n_used      = 0;

    for ( integer i_test = 0; i_test < n_test_points; ++i_test )
    {
      real_type x = x_test( i_test );
      real_type y = y_test( i_test );

      // Avoid points too close to boundaries
      real_type margin = 0.05 * ( x_max - x_min );
      if ( x < x_min + margin || x > x_max - margin || y < y_min + margin || y > y_max - margin ) continue;

      // Exact values
      real_type exact_val = func( x, y );

      // Spline values
      real_type spline_val = spline.eval( x, y );
      real_type spline_dx  = spline.Dx( x, y );
      real_type spline_dy  = spline.Dy( x, y );
      real_type spline_dxx = spline.Dxx( x, y );
      real_type spline_dyy = spline.Dyy( x, y );
      real_type spline_dxy = spline.Dxy( x, y );

      // Update accuracy stats for function value
      results.value.update( x, y, exact_val, spline_val );

      ++n_used;
      err_true[0] = max( err_true[0], abs( spline_val - exact_val ) );
      err_true[1] = max( err_true[1], abs( spline_dx - trig_Dx( x, y ) ) );
      err_true[2] = max( err_true[2], abs( spline_dy - trig_Dy( x, y ) ) );
      err_true[3] = max( err_true[3], abs( spline_dxx - trig_Dxx( x, y ) ) );
      err_true[4] = max( err_true[4], abs( spline_dxy - trig_Dxy( x, y ) ) );
      err_true[5] = max( err_true[5], abs( spline_dyy - trig_Dyy( x, y ) ) );

      // Autodiff consistency check
      // Calcoliamo le derivate con autodiff
      auto ad_derivs = compute_autodiff_derivatives( spline, x, y );

      // Confronto derivate spline con autodiff
      results.dx_ad.update( x, y, spline_dx, ad_derivs.Dx );
      results.dy_ad.update( x, y, spline_dy, ad_derivs.Dy );

      if ( spline_type != SplineType2D::BILINEAR )
      {
        results.dxx_ad.update( x, y, spline_dxx, ad_derivs.Dxx );
        results.dyy_ad.update( x, y, spline_dyy, ad_derivs.Dyy );
        results.dxy_ad.update( x, y, spline_dxy, ad_derivs.Dxy );
      }
    }

    results.finalize();
    results.print_table();

    // ---- checks
    int const t = static_cast<int>( spline_type );  // 0 bilinear, 1..4 bicubic, 5..8 biquintic
    fmt::print( "  worst errors vs the exact function: value {:.2e}, Dx {:.2e}, Dy {:.2e}, Dxx {:.2e}, Dxy {:.2e}, Dyy {:.2e}\n",
                err_true[0], err_true[1], err_true[2], err_true[3], err_true[4], err_true[5] );
    check( n_used > 300, type_name + ": enough random test points are inside the domain" );
    check( results.grid_interp.max_abs_error < 1e-12, type_name + ": interpolates the grid data" );

    // The accuracy bounds follow from the interpolation error of the construction on the grid
    // hx = 2 pi/50, hy = 2 pi/62 for f = sin(x/2) cos(y/2), |d^k f/dx^i dy^j| <= 2^-k:
    //  - bilinear: |error| <= (hx^2 + hy^2)/8 * 1/4 = 8.1e-4, |Dx error| <= hx/2 * 1/4 + hy^2/8 * 1/8 = 1.7e-2
    //  - Hermite pieces with the slopes of a cubic spline: O(h^4) value, O(h^3) first and O(h^2) second derivatives
    //  - Hermite pieces with Akima, VanLeer, PCHIP slopes: the slope is O(h^2) accurate (O(h) at the extrema
    //    for PCHIP and VanLeer), hence the value is within the O(h^2) bound of the linear interpolation
    // The bounds below are those orders with a safety factor of at least 10 on the constants.
    static real_type const bound_value[9] = { 1e-3, 1e-6, 1e-3, 1e-3, 1e-3, 1e-7, 1e-3, 1e-3, 1e-3 };
    static real_type const bound_d1[9]    = { 2e-2, 1e-5, 2e-2, 2e-2, 2e-2, 1e-6, 2e-2, 2e-2, 2e-2 };
    // second derivatives only where the slopes come from the cubic spline (the other estimators do not control them)
    static real_type const bound_d2[9] = { 0, 1e-3, 0, 0, 0, 1e-4, 0, 0, 0 };
    check( err_true[0] < bound_value[t], type_name + fmt::format( ": value is within {:.0e} of the exact function", bound_value[t] ) );
    check(
      err_true[1] < bound_d1[t] && err_true[2] < bound_d1[t],
      type_name + fmt::format( ": Dx and Dy are within {:.0e} of the exact derivatives", bound_d1[t] ) );
    if ( bound_d2[t] > 0 )
      check(
        err_true[3] < bound_d2[t] && err_true[4] < bound_d2[t] && err_true[5] < bound_d2[t],
        type_name + fmt::format( ": Dxx, Dxy and Dyy are within {:.0e} of the exact derivatives", bound_d2[t] ) );

    // the analytic derivatives are those of the autodiff evaluation (first derivatives at any point, second
    // derivatives for every type but the bilinear, whose second derivatives are not smooth)
    check( results.dx_ad.max_abs_error < 1e-9 && results.dy_ad.max_abs_error < 1e-9, type_name + ": Dx and Dy agree with autodiff" );
    if ( spline_type != SplineType2D::BILINEAR )
      check(
        results.dxx_ad.max_abs_error < 1e-8 && results.dyy_ad.max_abs_error < 1e-8 && results.dxy_ad.max_abs_error < 1e-8,
        type_name + ": Dxx, Dyy and Dxy agree with autodiff" );

    // finite differences inside the cells, D()/DD() consistency, autodiff, continuity across the grid lines
    surface_checks(
      spline,
      type_name + " 51x63",
      t == 0 ? 0 : t <= 4 ? 1 : 2,
      [&]( integer i, integer j ) { return z_data( i, j ); },
      7 );  // every 7th cell and grid line: the grid is 51 x 63
  }

  // Test interpolation at grid points
  void test_interpolation_accuracy( const VectorXd & x_grid, const VectorXd & y_grid, const MatrixXd & z_data )
  {
    fmt::print(
      fg( fmt::color::light_blue ) | fmt::emphasis::bold,
      "\n"
      "╔══════════════════════════════════════════════════════════╗\n"
      "║          Interpolation Accuracy at Grid Points           ║\n"
      "╚══════════════════════════════════════════════════════════╝\n" );

    // Test with Bicubic spline (should interpolate exactly for all types)
    Spline2D spline( "TestSpline" );
    integer  nx = static_cast<integer>( x_grid.size() );
    integer  ny = static_cast<integer>( y_grid.size() );
    spline.build(
      SplineType2D::BIQUINTIC_CUBIC,
      x_grid.data(),
      1,
      y_grid.data(),
      1,
      z_data.data(),
      nx,
      nx,
      ny,
      true,
      false );

    real_type max_error         = 0.0;
    real_type max_error_x       = 0.0;
    real_type max_error_y       = 0.0;
    real_type spline_val_at_max = 0.0;
    real_type exact_val_at_max  = 0.0;
    real_type avg_error         = 0.0;
    integer   count             = 0;

    for ( integer i = 0; i < nx; ++i )
    {
      for ( integer j = 0; j < ny; ++j )
      {
        real_type exact  = z_data( i, j );
        real_type interp = spline.eval( x_grid[i], y_grid[j] );
        real_type error  = abs( interp - exact );

        if ( error > max_error )
        {
          max_error         = error;
          max_error_x       = x_grid[i];
          max_error_y       = y_grid[j];
          spline_val_at_max = interp;
          exact_val_at_max  = exact;
        }

        avg_error += error;
        ++count;
      }
    }

    avg_error /= static_cast<real_type>( count );

    fmt::print( "\nGrid interpolation test ({}×{} points):\n", nx, ny );
    fmt::print( "  Maximum error: {:12.2e} at ({:.4f}, {:.4f})\n", max_error, max_error_x, max_error_y );
    fmt::print( "  Spline value at max error: {:.6e}\n", spline_val_at_max );
    fmt::print( "  Exact value at max error: {:.6e}\n", exact_val_at_max );
    fmt::print( "  Difference: {:.2e}\n", max_error );
    fmt::print( "  Average error: {:12.2e}\n", avg_error );

    check( count == nx * ny, "Biquintic: all grid nodes tested" );
    check( max_error < 1e-12, "Biquintic: interpolation is exact at grid points (max error < 1e-12)" );

    if ( max_error < 1e-10 ) { fmt::print( fg( fmt::color::green ), "  ✅ Interpolation is exact at grid points\n" ); }
    else if ( max_error < 1e-6 )
    {
      fmt::print( fg( fmt::color::yellow ), "  ⚠️  Small interpolation errors (numerical precision)\n" );
    }
    else
    {
      fmt::print( fg( fmt::color::red ), "  ❌ Large interpolation errors - check implementation!\n" );
    }
  }

  // ===========================================================================
  // NUOVA FUNZIONE: TEST CONSISTENZA DERIVATE CON AUTODIFF
  // ===========================================================================

  void test_autodiff_consistency( Spline2D & spline, const VectorXd & x_grid, const VectorXd & y_grid )
  {
    fmt::print(
      fg( fmt::color::light_blue ) | fmt::emphasis::bold,
      "\n"
      "╔══════════════════════════════════════════════════════════╗\n"
      "║          Autodiff Derivative Consistency Test            ║\n"
      "╚══════════════════════════════════════════════════════════╝\n" );

    std::mt19937                              rng( 1234 );
    std::uniform_real_distribution<real_type> dist_x( x_grid( 0 ) * 0.8, x_grid.tail( 1 )( 0 ) * 0.8 );
    std::uniform_real_distribution<real_type> dist_y( y_grid( 0 ) * 0.8, y_grid.tail( 1 )( 0 ) * 0.8 );

    // Statistiche
    struct ADConsistencyStats
    {
      real_type max_Dx_error = 0, max_Dy_error = 0;
      real_type max_Dxx_error = 0, max_Dyy_error = 0, max_Dxy_error = 0;
      real_type avg_Dx_error = 0, avg_Dy_error = 0;
      real_type avg_Dxx_error = 0, avg_Dyy_error = 0, avg_Dxy_error = 0;
      integer   count = 0;

      real_type max_Dx_x = 0, max_Dx_y = 0;
      real_type max_Dy_x = 0, max_Dy_y = 0;
      real_type max_Dxx_x = 0, max_Dxx_y = 0;
      real_type max_Dyy_x = 0, max_Dyy_y = 0;
      real_type max_Dxy_x = 0, max_Dxy_y = 0;

      // Valori a confronto nel punto di errore massimo
      real_type spline_Dx_at_max = 0, ad_Dx_at_max = 0;
      real_type spline_Dy_at_max = 0, ad_Dy_at_max = 0;
      real_type spline_Dxx_at_max = 0, ad_Dxx_at_max = 0;
      real_type spline_Dyy_at_max = 0, ad_Dyy_at_max = 0;
      real_type spline_Dxy_at_max = 0, ad_Dxy_at_max = 0;
    } stats;

    // Generiamo punti di test
    VectorXd x_test = VectorXd::NullaryExpr( 100, [&]() { return dist_x( rng ); } );
    VectorXd y_test = VectorXd::NullaryExpr( 100, [&]() { return dist_y( rng ); } );

    for ( integer i = 0; i < 100; ++i )
    {
      real_type x = x_test( i );
      real_type y = y_test( i );

      // Skip boundary regions
      real_type margin = 0.1 * ( x_grid.tail( 1 )( 0 ) - x_grid( 0 ) );
      if (
        x < x_grid( 0 ) + margin || x > x_grid.tail( 1 )( 0 ) - margin || y < y_grid( 0 ) + margin ||
        y > y_grid.tail( 1 )( 0 ) - margin )
        continue;

      // Valori dalla spline
      real_type spline_Dx  = spline.Dx( x, y );
      real_type spline_Dy  = spline.Dy( x, y );
      real_type spline_Dxx = spline.Dxx( x, y );
      real_type spline_Dyy = spline.Dyy( x, y );
      real_type spline_Dxy = spline.Dxy( x, y );

      // Valori da autodiff
      auto ad_derivs = compute_autodiff_derivatives( spline, x, y );

      // Calcola differenze
      real_type Dx_diff  = abs( spline_Dx - ad_derivs.Dx );
      real_type Dy_diff  = abs( spline_Dy - ad_derivs.Dy );
      real_type Dxx_diff = abs( spline_Dxx - ad_derivs.Dxx );
      real_type Dyy_diff = abs( spline_Dyy - ad_derivs.Dyy );
      real_type Dxy_diff = abs( spline_Dxy - ad_derivs.Dxy );

      // Aggiorna statistiche
      stats.avg_Dx_error += Dx_diff;
      stats.avg_Dy_error += Dy_diff;
      stats.avg_Dxx_error += Dxx_diff;
      stats.avg_Dyy_error += Dyy_diff;
      stats.avg_Dxy_error += Dxy_diff;

      if ( Dx_diff > stats.max_Dx_error )
      {
        stats.max_Dx_error     = Dx_diff;
        stats.max_Dx_x         = x;
        stats.max_Dx_y         = y;
        stats.spline_Dx_at_max = spline_Dx;
        stats.ad_Dx_at_max     = ad_derivs.Dx;
      }
      if ( Dy_diff > stats.max_Dy_error )
      {
        stats.max_Dy_error     = Dy_diff;
        stats.max_Dy_x         = x;
        stats.max_Dy_y         = y;
        stats.spline_Dy_at_max = spline_Dy;
        stats.ad_Dy_at_max     = ad_derivs.Dy;
      }
      if ( Dxx_diff > stats.max_Dxx_error )
      {
        stats.max_Dxx_error     = Dxx_diff;
        stats.max_Dxx_x         = x;
        stats.max_Dxx_y         = y;
        stats.spline_Dxx_at_max = spline_Dxx;
        stats.ad_Dxx_at_max     = ad_derivs.Dxx;
      }
      if ( Dyy_diff > stats.max_Dyy_error )
      {
        stats.max_Dyy_error     = Dyy_diff;
        stats.max_Dyy_x         = x;
        stats.max_Dyy_y         = y;
        stats.spline_Dyy_at_max = spline_Dyy;
        stats.ad_Dyy_at_max     = ad_derivs.Dyy;
      }
      if ( Dxy_diff > stats.max_Dxy_error )
      {
        stats.max_Dxy_error     = Dxy_diff;
        stats.max_Dxy_x         = x;
        stats.max_Dxy_y         = y;
        stats.spline_Dxy_at_max = spline_Dxy;
        stats.ad_Dxy_at_max     = ad_derivs.Dxy;
      }

      ++stats.count;
    }

    // Calcola medie
    if ( stats.count > 0 )
    {
      stats.avg_Dx_error /= stats.count;
      stats.avg_Dy_error /= stats.count;
      stats.avg_Dxx_error /= stats.count;
      stats.avg_Dyy_error /= stats.count;
      stats.avg_Dxy_error /= stats.count;
    }

    fmt::print( "\nAutodiff consistency test ({} points):\n", stats.count );

    // Stampa con confronto dettagliato dei valori
    fmt::print( "  ∂f/∂x comparison:\n" );
    fmt::print( "    Max diff: {:12.2e} at ({:.4f}, {:.4f})\n", stats.max_Dx_error, stats.max_Dx_x, stats.max_Dx_y );
    fmt::print( "    Spline value:  {:.6e}\n", stats.spline_Dx_at_max );
    fmt::print( "    Autodiff value: {:.6e}\n", stats.ad_Dx_at_max );
    fmt::print( "    Difference:    {:.2e} (avg: {:.2e})\n", stats.max_Dx_error, stats.avg_Dx_error );

    fmt::print( "\n  ∂f/∂y comparison:\n" );
    fmt::print( "    Max diff: {:12.2e} at ({:.4f}, {:.4f})\n", stats.max_Dy_error, stats.max_Dy_x, stats.max_Dy_y );
    fmt::print( "    Spline value:  {:.6e}\n", stats.spline_Dy_at_max );
    fmt::print( "    Autodiff value: {:.6e}\n", stats.ad_Dy_at_max );
    fmt::print( "    Difference:    {:.2e} (avg: {:.2e})\n", stats.max_Dy_error, stats.avg_Dy_error );

    fmt::print( "\n  ∂²f/∂x² comparison:\n" );
    fmt::print( "    Max diff: {:12.2e} at ({:.4f}, {:.4f})\n", stats.max_Dxx_error, stats.max_Dxx_x, stats.max_Dxx_y );
    fmt::print( "    Spline value:  {:.6e}\n", stats.spline_Dxx_at_max );
    fmt::print( "    Autodiff value: {:.6e}\n", stats.ad_Dxx_at_max );
    fmt::print( "    Difference:    {:.2e} (avg: {:.2e})\n", stats.max_Dxx_error, stats.avg_Dxx_error );

    fmt::print( "\n  ∂²f/∂y² comparison:\n" );
    fmt::print( "    Max diff: {:12.2e} at ({:.4f}, {:.4f})\n", stats.max_Dyy_error, stats.max_Dyy_x, stats.max_Dyy_y );
    fmt::print( "    Spline value:  {:.6e}\n", stats.spline_Dyy_at_max );
    fmt::print( "    Autodiff value: {:.6e}\n", stats.ad_Dyy_at_max );
    fmt::print( "    Difference:    {:.2e} (avg: {:.2e})\n", stats.max_Dyy_error, stats.avg_Dyy_error );

    fmt::print( "\n  ∂²f/∂x∂y comparison:\n" );
    fmt::print( "    Max diff: {:12.2e} at ({:.4f}, {:.4f})\n", stats.max_Dxy_error, stats.max_Dxy_x, stats.max_Dxy_y );
    fmt::print( "    Spline value:  {:.6e}\n", stats.spline_Dxy_at_max );
    fmt::print( "    Autodiff value: {:.6e}\n", stats.ad_Dxy_at_max );
    fmt::print( "    Difference:    {:.2e} (avg: {:.2e})\n", stats.max_Dxy_error, stats.avg_Dxy_error );

    // Valutazione complessiva
    fmt::print( "\n  Overall assessment:\n" );

    bool all_good = true;

    if ( stats.max_Dx_error < 1e-12 ) { fmt::print( fg( fmt::color::green ), "    ✓ ∂f/∂x: PERFECT match\n" ); }
    else if ( stats.max_Dx_error < 1e-9 )
    {
      fmt::print( fg( fmt::color::green ), "    ✓ ∂f/∂x: EXCELLENT consistency\n" );
    }
    else if ( stats.max_Dx_error < 1e-6 ) { fmt::print( fg( fmt::color::yellow ), "    ~ ∂f/∂x: GOOD consistency\n" ); }
    else if ( stats.max_Dx_error < 1e-3 ) { fmt::print( fg( fmt::color::orange ), "    ~ ∂f/∂x: FAIR consistency\n" ); }
    else
    {
      fmt::print( fg( fmt::color::red ), "    ✗ ∂f/∂x: POOR consistency\n" );
      all_good = false;
    }

    if ( stats.max_Dy_error < 1e-12 ) { fmt::print( fg( fmt::color::green ), "    ✓ ∂f/∂y: PERFECT match\n" ); }
    else if ( stats.max_Dy_error < 1e-9 )
    {
      fmt::print( fg( fmt::color::green ), "    ✓ ∂f/∂y: EXCELLENT consistency\n" );
    }
    else if ( stats.max_Dy_error < 1e-6 ) { fmt::print( fg( fmt::color::yellow ), "    ~ ∂f/∂y: GOOD consistency\n" ); }
    else if ( stats.max_Dy_error < 1e-3 ) { fmt::print( fg( fmt::color::orange ), "    ~ ∂f/∂y: FAIR consistency\n" ); }
    else
    {
      fmt::print( fg( fmt::color::red ), "    ✗ ∂f/∂y: POOR consistency\n" );
      all_good = false;
    }

    if ( stats.max_Dxx_error < 1e-10 ) { fmt::print( fg( fmt::color::green ), "    ✓ ∂²f/∂x²: PERFECT match\n" ); }
    else if ( stats.max_Dxx_error < 1e-7 )
    {
      fmt::print( fg( fmt::color::green ), "    ✓ ∂²f/∂x²: EXCELLENT consistency\n" );
    }
    else if ( stats.max_Dxx_error < 1e-4 )
    {
      fmt::print( fg( fmt::color::yellow ), "    ~ ∂²f/∂x²: GOOD consistency\n" );
    }
    else if ( stats.max_Dxx_error < 1e-1 )
    {
      fmt::print( fg( fmt::color::orange ), "    ~ ∂²f/∂x²: FAIR consistency\n" );
    }
    else
    {
      fmt::print( fg( fmt::color::red ), "    ✗ ∂²f/∂x²: POOR consistency\n" );
      all_good = false;
    }

    if ( stats.max_Dyy_error < 1e-10 ) { fmt::print( fg( fmt::color::green ), "    ✓ ∂²f/∂y²: PERFECT match\n" ); }
    else if ( stats.max_Dyy_error < 1e-7 )
    {
      fmt::print( fg( fmt::color::green ), "    ✓ ∂²f/∂y²: EXCELLENT consistency\n" );
    }
    else if ( stats.max_Dyy_error < 1e-4 )
    {
      fmt::print( fg( fmt::color::yellow ), "    ~ ∂²f/∂y²: GOOD consistency\n" );
    }
    else if ( stats.max_Dyy_error < 1e-1 )
    {
      fmt::print( fg( fmt::color::orange ), "    ~ ∂²f/∂y²: FAIR consistency\n" );
    }
    else
    {
      fmt::print( fg( fmt::color::red ), "    ✗ ∂²f/∂y²: POOR consistency\n" );
      all_good = false;
    }

    if ( stats.max_Dxy_error < 1e-9 )
    {
      fmt::print( fg( fmt::color::green ), "    ✓ ∂²f/∂x∂y: EXCELLENT consistency\n" );
    }
    else if ( stats.max_Dxy_error < 1e-6 )
    {
      fmt::print( fg( fmt::color::yellow ), "    ~ ∂²f/∂x∂y: GOOD consistency\n" );
    }
    else if ( stats.max_Dxy_error < 1e-3 )
    {
      fmt::print( fg( fmt::color::orange ), "    ~ ∂²f/∂x∂y: FAIR consistency\n" );
    }
    else
    {
      fmt::print( fg( fmt::color::red ), "    ✗ ∂²f/∂x∂y: POOR consistency\n" );
      all_good = false;
    }

    // checks: spline derivatives and autodiff derivatives are the same piecewise polynomials, the only
    // difference is the order of the floating point operations
    check( stats.count > 30, "Autodiff consistency: enough random points inside the domain" );
    check( stats.max_Dx_error < 1e-9 && stats.max_Dy_error < 1e-9, "Autodiff consistency: Dx and Dy" );
    check( stats.max_Dxx_error < 1e-8 && stats.max_Dyy_error < 1e-8, "Autodiff consistency: Dxx and Dyy" );
    check( stats.max_Dxy_error < 1e-8, "Autodiff consistency: Dxy" );

    if ( all_good ) { fmt::print( fg( fmt::color::green ), "\n  ✅ All autodiff consistency tests passed!\n" ); }
    else
    {
      fmt::print( fg( fmt::color::yellow ), "\n  ⚠️  Some autodiff consistency issues detected\n" );
    }
  }

}  // namespace SplinesTest

int main()
{
  using namespace SplinesTest;

  fmt::print(
    fg( fmt::color::light_blue ) | fmt::emphasis::bold,
    "\n"
    "╔══════════════════════════════════════════════════════════╗\n"
    "║            2D Spline Library - Autodiff Test             ║\n"
    "║          (Comparing spline derivatives with AD)          ║\n"
    "╚══════════════════════════════════════════════════════════╝\n\n" );

  // Create a moderately sized uniform grid using Eigen
  integer nx = 51;  // Reduced for faster testing
  integer ny = 63;

  // Domain for trigonometric function (gentle oscillations)
  real_type XMIN = -m_pi;
  real_type XMAX = m_pi;
  real_type YMIN = -m_pi;
  real_type YMAX = m_pi;

  // Create uniform grid using Eigen
  VectorXd x_grid = VectorXd::LinSpaced( nx, XMIN, XMAX );
  VectorXd y_grid = VectorXd::LinSpaced( ny, YMIN, YMAX );

  // Generate data using trigonometric function (well-behaved)
  MatrixXd z_data = MatrixXd::NullaryExpr(
    nx,
    ny,
    [&]( Eigen::Index i, Eigen::Index j ) { return trig_function( x_grid( i ), y_grid( j ) ); } );

  fmt::print(
    "Test configuration:\n"
    "  Grid: {} × {} points\n"
    "  Domain: x ∈ [{:.2f}, {:.2f}], y ∈ [{:.2f}, {:.2f}]\n"
    "  Test function: sin(0.5x) * cos(0.5y) (smooth, well-behaved)\n"
    "  Test points: 500 per spline type\n\n",
    nx,
    ny,
    x_grid.minCoeff(),
    x_grid.maxCoeff(),
    y_grid.minCoeff(),
    y_grid.maxCoeff() );

  // Test all spline types
  vector<SplineType2D> spline_types = { SplineType2D::BILINEAR,        SplineType2D::BICUBIC_CUBIC,
                                        SplineType2D::BICUBIC_AKIMA,   SplineType2D::BICUBIC_VANLEER,
                                        SplineType2D::BICUBIC_PCHIP,   SplineType2D::BIQUINTIC_CUBIC,
                                        SplineType2D::BIQUINTIC_AKIMA, SplineType2D::BIQUINTIC_VANLEER,
                                        SplineType2D::BIQUINTIC_PCHIP };

  for ( auto type : spline_types ) { test_spline_type( type, x_grid, y_grid, z_data, 500 ); }

  // Test interpolation accuracy
  test_interpolation_accuracy( x_grid, y_grid, z_data );

  // Test autodiff consistency
  Spline2D test_spline( "AutodiffConsistencyTest" );

  test_spline
    .build( SplineType2D::BIQUINTIC_CUBIC, x_grid.data(), 1, y_grid.data(), 1, z_data.data(), nx, nx, ny, true, false );
  test_autodiff_consistency( test_spline, x_grid, y_grid );

  // Final summary
  fmt::print(
    fg( fmt::color::light_green ) | fmt::emphasis::bold,
    "\n\n"
    "════════════════════════════════════════════════════════════\n"
    "                    TEST COMPLETED                          \n"
    "════════════════════════════════════════════════════════════\n" );

  fmt::print(
    "\nInterpretation guide:\n"
    "  ✅ Excellent (error < 1e-6)\n"
    "  ⚠️  Acceptable (error < 1e-3)\n"
    "  ❌ Problematic (error ≥ 1e-3)\n"
    "\n"
    "Note: Autodiff (AD) consistency errors measure how well\n"
    "the spline's analytical derivatives match autodiff derivatives\n"
    "of the spline itself. This is a key consistency check.\n"
    "\n"
    "Grid interpolation test: Checks if the spline exactly matches\n"
    "the input data at the grid points (as expected for interpolating splines).\n" );

  fmt::print( "{} check(s), {} failure(s)\n", SplinesTest::checks, SplinesTest::fails );
  return SplinesTest::fails ? 1 : 0;
}
