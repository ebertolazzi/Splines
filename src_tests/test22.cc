/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test22: regression checks                                               |
 |    - set_range: s_new(xmin+S(x-X0)) = s_old(x), s'/S, s''/S^2            |
 |      (Linear, Cubic, Akima, Pchip, Quintic, Spline1D, via base class)    |
 |    - set_origin / set_range invalidate the interval search cache         |
 |    - copy_spline: fresh object, self copy, quintic sub type              |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include "Splines/Splines1D.hxx"
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>
using namespace Splines;
static int fails = 0;
static void check( bool ok, std::string const & what )
{
  std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what.c_str() );
  if ( !ok ) ++fails;
}
static bool rel_near( double a, double b, double tol = 1e-10 )
{
  return std::isfinite( a ) && std::isfinite( b ) && std::abs( a - b ) <= tol * ( 1 + std::abs( a ) + std::abs( b ) );
}

static std::vector<real_type> const X0{ 0, 0.7, 1.9, 2.0, 3.5, 4.1, 6.0 };
static std::vector<real_type> const Y0{ 1, 2.5, 2.0, -1.0, 0.5, 3.0, 2.0 };

struct Case
{
  std::string name;
  Spline *    s;
  bool        has_d;   // derivatives are meaningful (not for Linear 2nd derivative)
  bool        has_dd;
};

static void test_set_range( Case const & c, double a, double b )
{
  Spline & s = *c.s;
  s.build( X0, Y0 );
  double const x0 = s.x_min(), x1 = s.x_max();
  double const S  = ( b - a ) / ( x1 - x0 );

  // sample points: nodes, mid-intervals, endpoints (avoid exact nodes for D of linear: use off-node points only for derivs)
  std::vector<real_type> xs{ 0.0, 0.3, 0.7, 1.2, 1.95, 2.0, 2.7, 3.5, 4.0, 5.0, 5.9, 6.0 };
  std::vector<double>    v, d1, d2;
  for ( double x : xs )
  {
    v.push_back( s.eval( x ) );
    d1.push_back( s.D( x ) );
    d2.push_back( s.DD( x ) );
  }
  s.set_range( a, b );

  bool ends = ( s.x_min() == a ) && ( s.x_max() == b ) && ( s.num_points() == integer( X0.size() ) );
  check( ends, c.name + ": set_range x_min/x_max exact" );
  bool nodes_ok = true;
  for ( size_t i = 0; i < X0.size(); ++i ) nodes_ok = nodes_ok && rel_near( s.x_node( integer( i ) ), a + S * ( X0[i] - x0 ), 1e-14 );
  check( nodes_ok, c.name + ": set_range nodes affine" );

  bool okv = true, ok1 = true, ok2 = true;
  for ( size_t i = 0; i < xs.size(); ++i )
  {
    double xn = a + S * ( xs[i] - x0 );
    if ( i == 0 ) xn = a;
    if ( i + 1 == xs.size() ) xn = b;
    okv = okv && rel_near( s.eval( xn ), v[i] );
    if ( c.has_d ) ok1 = ok1 && rel_near( s.D( xn ), d1[i] / S );
    if ( c.has_dd ) ok2 = ok2 && rel_near( s.DD( xn ), d2[i] / ( S * S ) );
  }
  check( okv, c.name + ": s_new(map(x)) == s_old(x)" );
  if ( c.has_d ) check( ok1, c.name + ": s_new' == s_old'/S" );
  if ( c.has_dd ) check( ok2, c.name + ": s_new'' == s_old''/S^2" );
  check( std::isfinite( s.eval( a ) ) && std::isfinite( s.eval( b ) ), c.name + ": finite at new endpoints" );
}

static void test_set_origin( Case const & c )
{
  Spline & s = *c.s;
  s.build( X0, Y0 );
  std::vector<real_type> xs{ 0.0, 0.3, 1.2, 2.7, 4.0, 5.9, 6.0 };
  std::vector<double>    v;
  for ( double x : xs ) v.push_back( s.eval( x ) );  // warm the cache (ends on last interval)
  double const x10 = 10.0;
  s.set_origin( x10 );
  bool ok = ( s.x_min() == x10 ) && rel_near( s.x_max(), x10 + 6.0, 1e-14 );
  for ( size_t i = 0; i < xs.size(); ++i ) ok = ok && rel_near( s.eval( x10 + xs[i] ), v[i] );
  check( ok, c.name + ": set_origin + eval matches (cache invalidated)" );
  // reverse order: warm in the last interval of the new origin, then go back to the first
  s.set_origin( -3.0 );
  bool ok2 = rel_near( s.eval( 5.9 - 3.0 ), v[5] ) && rel_near( s.eval( 0.3 - 3.0 ), v[1] );
  check( ok2, c.name + ": set_origin again" );
}

int main()
{
  LinearSpline    lin;
  CubicSpline     cub;
  AkimaSpline     aki;
  PchipSpline     pch;
  QuinticSpline   qu_pchip( Spline_sub_type::PCHIP );
  QuinticSpline   qu_cubic( Spline_sub_type::CUBIC );
  QuinticSpline   qu_akima( Spline_sub_type::AKIMA );
  std::vector<Case> cases{
    { "Linear", &lin, false, false },
    { "Cubic", &cub, true, true },
    { "Akima", &aki, true, true },
    { "Pchip", &pch, true, true },
    { "Quintic(pchip)", &qu_pchip, true, true },
    { "Quintic(cubic)", &qu_cubic, true, true },
    { "Quintic(akima)", &qu_akima, true, true } };

  // Linear: first derivative is checked only away from nodes -> sample points include nodes, so skip D for Linear
  for ( auto & c : cases )
  {
    // linear D at a node is one sided but still scales with 1/S (same side), keep it
    if ( c.name == "Linear" ) c.has_d = true;
    test_set_range( c, 0.0, 4.0 );    // shrink, origin kept
    test_set_range( c, -5.0, 20.0 );  // expand + shift
    test_set_range( c, 10.0, 10.5 );  // strong shrink
    test_set_origin( c );
  }

  // set_range on a 3 point spline: the case from the bug report
  {
    CubicSpline s;
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 1, 0 };
    s.build( X, Y );
    s.set_range( 0, 4 );
    check( s.x_node( 0 ) == 0 && s.x_node( 1 ) == 2 && s.x_node( 2 ) == 4, "Cubic {0,1,2} set_range(0,4) -> {0,2,4}" );
    check( std::isfinite( s.eval( 4.0 ) ) && s.eval( 4.0 ) == 0.0, "Cubic eval(4) finite and == y_last" );
  }

  // error handling
  {
    LinearSpline s;
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 1, 0 };
    s.build( X, Y );
    bool t1 = false, t2 = false;
    try { s.set_range( 3, 3 ); } catch ( ... ) { t1 = true; }
    try { s.set_range( 4, 3 ); } catch ( ... ) { t2 = true; }
    check( t1 && t2 && s.x_min() == 0 && s.x_max() == 2, "set_range rejects xmax<=xmin and leaves the spline unchanged" );
    CubicSpline c1;
    c1.build( X, Y );
    bool t3 = false;
    try { c1.set_range( 5, 5 ); } catch ( ... ) { t3 = true; }
    check( t3 && c1.x_max() == 2 && c1.D( 0.0 ) == c1.D( 0.0 ), "Cubic set_range bad range throws, no change" );
    QuinticSpline q1;
    q1.build( X, Y );
    bool t4 = false;
    try { q1.set_range( 5, 1 ); } catch ( ... ) { t4 = true; }
    check( t4 && q1.x_max() == 2, "Quintic set_range bad range throws, no change" );
  }

  // set_range through the base class pointer (virtual) and through Spline1D
  {
    std::unique_ptr<Spline> p( new CubicSpline );
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 1, 0 };
    p->build( X, Y );
    double const d0 = p->D( 0.5 ), v0 = p->eval( 0.5 );
    p->set_range( 0, 4 );
    check( rel_near( p->eval( 1.0 ), v0 ) && rel_near( p->D( 1.0 ), d0 / 2 ), "set_range via Spline* reaches CubicSplineBase override" );
    Spline1D s1( "s1" );
    s1.build( SplineType1D::CUBIC, X, Y );
    double const e0 = s1.eval( 0.5 );
    s1.set_range( 0, 4 );
    check( s1.x_max() == 4 && rel_near( s1.eval( 1.0 ), e0 ), "Spline1D::set_range forwards to the derived override" );
    Spline1D s2( "s2" );
    s2.build( SplineType1D::QUINTIC_PCHIP, X, Y );
    double const f0 = s2.eval( 0.5 );
    s2.set_range( 0, 4 );
    check( s2.x_max() == 4 && rel_near( s2.eval( 1.0 ), f0 ), "Spline1D(quintic)::set_range forwards" );
  }

  // Repro of the stale search cache
  {
    LinearSpline s;
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 1, 0 };
    s.build( X, Y );
    (void) s.eval( 0.5 );
    s.set_origin( 10 );
    check( rel_near( s.eval( 10.5 ), 0.5, 1e-14 ), "LinearSpline set_origin(10): eval(10.5) == 0.5" );
    (void) s.eval( 11.5 );
    s.set_range( 0, 20 );
    check( rel_near( s.eval( 5.0 ), 0.5, 1e-14 ) && rel_near( s.eval( 15.0 ), 0.5, 1e-14 ), "LinearSpline set_range after warm cache" );
  }

  // copy_spline: fresh object, self copy, quintic sub type
  {
    LinearSpline a, b;
    a.build( X0, Y0 );
    (void) a.eval( 5.0 );
    b.build( std::vector<real_type>{ 0, 1 }, std::vector<real_type>{ 5, 5 } );
    (void) b.eval( 0.5 );
    b.copy_spline( a );
    bool ok = b.num_points() == a.num_points();
    for ( double x : { 0.0, 0.3, 2.7, 5.0, 6.0 } ) ok = ok && b.eval( x ) == a.eval( x );
    check( ok, "LinearSpline copy_spline into object with warm cache" );
    a.copy_spline( a );
    bool oks = a.num_points() == integer( X0.size() );
    for ( size_t i = 0; i < X0.size(); ++i ) oks = oks && a.x_node( integer( i ) ) == X0[i] && a.y_node( integer( i ) ) == Y0[i];
    check( oks, "LinearSpline self copy_spline keeps the data" );
  }
  {
    ConstantSpline a, b;
    a.build( X0, Y0 );
    b.build( std::vector<real_type>{ 0, 1, 2 }, std::vector<real_type>{ 5, 6, 7 } );
    (void) b.eval( 1.5 );
    b.copy_spline( a );
    bool ok = b.num_points() == a.num_points();
    for ( double x : { 0.3, 2.7, 5.0 } ) ok = ok && b.eval( x ) == a.eval( x );
    check( ok, "ConstantSpline copy_spline into object with warm cache" );
    a.copy_spline( a );
    check( a.num_points() == integer( X0.size() ), "ConstantSpline self copy_spline" );
  }
  {
    CubicSpline a, b;
    a.build( X0, Y0 );
    b.build( std::vector<real_type>{ 0, 1, 2 }, std::vector<real_type>{ 5, 6, 7 } );
    (void) b.eval( 1.5 );
    b.copy_spline( a );
    bool ok = b.num_points() == a.num_points();
    for ( double x : { 0.0, 0.3, 2.7, 5.0, 6.0 } ) ok = ok && b.eval( x ) == a.eval( x ) && b.D( x ) == a.D( x );
    check( ok, "CubicSpline copy_spline" );
    a.copy_spline( a );
    check( a.num_points() == integer( X0.size() ) && a.eval( 2.7 ) == b.eval( 2.7 ), "CubicSpline self copy_spline" );
  }
  for ( auto tp : { Spline_sub_type::CUBIC, Spline_sub_type::PCHIP, Spline_sub_type::AKIMA } )
  {
    QuinticSpline a( tp ), b( Spline_sub_type::VANLEER );
    a.build( X0, Y0 );
    b.build( std::vector<real_type>{ 0, 1, 2 }, std::vector<real_type>{ 5, 6, 7 } );
    (void) b.eval( 1.5 );
    std::string const nm = "Quintic(" + to_string( tp ) + ")";
    b.copy_spline( a );
    bool ok = b.num_points() == a.num_points() && b.type() == a.type();
    for ( double x : { 0.0, 0.3, 2.7, 5.0, 6.0 } ) ok = ok && b.eval( x ) == a.eval( x ) && b.D( x ) == a.D( x ) && b.DD( x ) == a.DD( x );
    check( ok, nm + " copy_spline: data and type() preserved" );
    double const v = a.eval( 2.7 );
    a.copy_spline( a );
    check( a.num_points() == integer( X0.size() ) && a.eval( 2.7 ) == v, nm + " self copy_spline keeps the data" );
  }

  // reserve_external must invalidate the cache
  {
    LinearSpline s;
    std::vector<real_type> X{ 0, 1, 2 }, Y{ 0, 1, 0 };
    s.build( X, Y );
    (void) s.eval( 1.5 );
    std::vector<real_type> ex( 4 ), ey( 4 );
    real_type * px = ex.data();
    real_type * py = ey.data();
    s.reserve_external( 4, px, py );
    s.push_back( 10, 0 );
    s.push_back( 11, 1 );
    s.push_back( 12, 0 );
    s.build();
    check( rel_near( s.eval( 10.5 ), 0.5, 1e-14 ), "LinearSpline reserve_external + new data: cache reset" );
  }

  std::printf( "%s (%d failures)\n", fails ? "TEST22 FAILED" : "TEST22 OK", fails );
  return fails ? 1 : 0;
}
