/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  test26: derivative estimators aligned with their published definitions  |
 |    - Pchip_build  == MATLAB pchip / SciPy PchipInterpolator              |
 |    - Akima_build  == MATLAB makima / SciPy Akima1DInterpolator(makima),  |
 |      independent of the scale of Y                                       |
 |    - WENO5_build: nonuniform grid WENO derivative                        |
 |        exact for quadratics at every node on nonuniform grids,           |
 |        invariant under scaling of X and Y, symmetric under reversal,     |
 |        fourth order on smooth data, QuinticSpline(CUBIC) exact for       |
 |        cubic polynomials                                                 |
 |                                                                          |
 |  One line per check, non-zero exit status on failure.                    |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>
using namespace Splines;

static int fails = 0;

static void check( bool ok, std::string const & what )
{
  std::printf( "%s %s\n", ok ? "ok  " : "FAIL", what.c_str() );
  if ( !ok ) ++fails;
}

using vecd = std::vector<double>;

// max |a_i - b_i| / max(max |b_i|, tiny): error relative to the largest derivative of the data set
static double rel_err( vecd const & a, vecd const & b )
{
  double e = 0, s = 0;
  for ( size_t i = 0; i < a.size(); ++i )
  {
    e = std::max( e, std::abs( a[i] - b[i] ) );
    s = std::max( s, std::abs( b[i] ) );
  }
  return s > 0 ? e / s : e;
}

// ---------------------------------------------------------------------------
// reference values generated with SciPy 1.18.1 on the grids/data below:
//   PchipInterpolator(x, y).derivative()(x)
//   Akima1DInterpolator(x, y, method="makima") node derivatives (coefficient c[2] of each interval)
// "small" and "large" are the same data scaled by 1e-14 and 1e+14.
// ---------------------------------------------------------------------------
struct RefCase
{
  char const * name;
  vecd         x, y, pchip, makima;
};

static std::vector<RefCase> const ref_cases = {
    { "rand3",
      { -1.3, -0.69079515955909465, 0.079369851918460688 },
      { -0.87066173795908575, -0.25917323493439759, -0.075343307010520971 },
      { 1.3416405678792951, 0.39513135899662438, 2.7755575615628914e-17 },
      { 1.250243004449801, 0.46591410394874877, -0.10788058155229435 } },
    { "rand4",
      { -1.3, -0.50093492984050791, 0.77602082661643368, 1.3121423607031175 },
      { 0.36105811305489499, -1.9528630630121899, 2.3474096543788519, 0.9684969057519236 },
      { -5.3065757981162474, 0, 0, -4.3283408823226246 },
      { -4.5206078494979334, 1.2367714482876271, 1.220672630578072, -4.1563661048591927 } },
    { "rand8",
      { -1.3, -0.81218791806491453, -7.5851464449439021e-06, 1.0373400915172468, 1.7168979424406345, 3.3852954686052872, 3.9332253693263777, 4.3662697064453377 },
      { 1.7247399323163304, 2.61815942636784, 0.77736134381076805, 0.82863319556734061, -0.95898831301801091, -1.2093882869743162, -1.4122920134741184, 0.54154682990505287 },
      { 3.3692152625413088, 0, 0, 0, -0.3246184154749836, -0.23000069876219911, 0, 6.6670716300556006 },
      { 2.9103517897807958, -1.0358109172085466, -1.0603306414326696, -1.2085823400261029, -0.41781793892654173, -0.2288414202504106, -0.17985885442199803, 5.9459694602549771 } },
    { "flat2",
      { -1.3, 0.20168334406771438, 1.7201793971036168, 2.8514913304298162, 3.3708586852894777, 5.150621857759103, 6.9353244981083639, 8.4124866931296101, 10.292658546012365, 12.256655234731328, 13.362911642569133, 14.926536755094421, 16.236450097284713, 16.643250420063659, 17.412029684286193, 17.733950699840008 },
      { -0.050325221414750251, 0.28931753889400547, 0.17930567677828915, 0.17930567677828915, 0.2920467917406912, 0.63840567435309203, -0.0278877131482307, 1.3710518498340016, -2.0528076291125594, 0.3805090783924121, 0.3805090783924121, 0.3805090783924121, 0.3805090783924121, -0.15027021861875137, -0.1611642797660652, -1.0794424752754797 },
      { 0.37465479955447401, 0, 0, 0, 0.20729584203505846, 0, 0, 0, 0, 0, 0, 0, 0, -0.031166879067493141, -0.032610567541069661, -3.6902290376834106 },
      { 0.30934274214333735, -0.030990723114934671, -0.033647030882686293, 0.070004062180331755, 0.20963217069821907, 0.12396805581760244, -0.14863063063810472, 0.049764859938735473, 0.11586340132723594, 0, 0, 0, 0, -0.8992489987010337, -0.62508521138401119, -3.7051241463626781 } },
    { "sign",
      { -1.3, -0.31285153106078212, 0.1447550608231738, 1.1056911259607893, 2.6816321758432853, 3.6268021004279118, 4.9426778439800039, 5.2214809101438195, 5.8169865829066474, 6.3838782686691351, 8.3499905739805804, 8.630180361398974, 9.2177536552782975, 9.4742722763921421, 10.825435729436526 },
      { 0.6877661591839741, -0.80670477349420322, 0.42074390364996894, -0.17458149942632439, 0.98183103837190533, -0.99337549442842121, 0.77069410821413575, 0.043506800565752853, -0.9852101545438342, 0.29750560083681771, -0.082675033041243531, 0.68732503501091224, 0.58190804954393338, -0.14793794282646144, 0.87254150947691589 },
      { -4.3810720122163733, 0, 0, 0, 0, 0, 0, -2.1306564796524845, 0, 0, 0, 0, -0.3814949092043044, 0, 2.265779428841292 },
      { -2.7090392346693823, 1.1847060105977536, 0.13272230081883807, 0.12895997121575586, -0.029811053642607832, -0.60396266734413473, -0.85171429960700862, -2.1516744676459867, 0.13273832718962075, 1.0290368829171777, 1.1396882667137469, 1.2772511154917645, -1.4470667189927786, -1.3895184422256532, 1.9166161332343687 } },
    { "small",
      { -1.3, 0.14670708920013653, 1.1938684368211214, 2.1133020004051177, 2.5095737962725826, 3.7950431894092977, 4.9025166976643701, 6.732202616331258, 8.6762404700957951, 10.333511994005642, 12.093565266081178, 13.185986773479542 },
      { 1.1785308940300599e-14, -1.0306658539867678e-14, 2.9921832800463123e-15, -8.4623997113598712e-15, 1.9662030046938397e-15, -8.9963782473785552e-15, -2.5660542872430735e-15, 1.672547765752319e-14, -3.7526964620246094e-15, 2.0367947804284855e-14, -4.5879339774744725e-15, -1.1757696594945186e-14 },
      { -3.149631408432119e-14, 0, 0, 0, 0, 0, 7.3149359757629859e-15, 0, 0, 0, -8.7230904182335103e-15, -3.6465105274288807e-15 },
      { -2.2420177878564204e-14, 4.1299576027247841e-15, 2.8810500760871992e-15, 1.7436780216684277e-15, 3.7913790418199588e-16, 2.5391383836540147e-15, 7.8280090854458856e-15, 3.7415156056873322e-15, 4.3815959286484706e-17, -2.7157613121940884e-15, -8.5733749968506115e-15, -2.0664378203382905e-15 } },
    { "large",
      { -1.3, 0.14670708920013653, 1.1938684368211214, 2.1133020004051177, 2.5095737962725826, 3.7950431894092977, 4.9025166976643701, 6.732202616331258, 8.6762404700957951, 10.333511994005642, 12.093565266081178, 13.185986773479542 },
      { 117853089403005.98, -103066585398676.77, 29921832800463.121, -84623997113598.719, 19662030046938.398, -89963782473785.547, -25660542872430.734, 167254776575231.91, -37526964620246.094, 203679478042848.53, -45879339774744.727, -117576965949451.86 },
      { -314963140843211.81, 0, 0, 0, 0, 0, 73149359757629.875, 0, 0, 0, -87230904182335.094, -36465105274288.797 },
      { -224201778785642.03, 41299576027247.844, 28810500760872, 17436780216684.266, 3791379041819.9375, 25391383836540.156, 78280090854458.844, 37415156056873.32, 438159592864.84375, -27157613121940.844, -85733749968506.094, -20664378203382.891 } },
    { "mono_small",
      { -1.3, 0.055750723632491228, 1.9645499302355887, 3.6528770236659192, 5.0672793965464633, 5.6092573440279931, 6.1936170799281109, 7.9470705613734678, 8.7481336394285414, 10.18371804797664, 11.167394341933576, 12.194222109255376 },
      { 1.0575040030257776e-16, 8.3289748487341268e-15, 1.1443469490864992e-14, 1.481480399887987e-14, 1.5530823011322531e-14, 2.1777093776328363e-14, 2.956321528071564e-14, 3.4673627903558077e-14, 3.9450726734378713e-14, 4.7171797990685163e-14, 4.8139028057599729e-14, 5.354821143649996e-14 },
      { 7.9067693289198339e-15, 2.6579997101394586e-15, 1.7995725459360577e-15, 7.9379149940136921e-16, 1.1227093266856348e-15, 1.2348220505582017e-14, 5.3550232307778573e-15, 4.0899713503701835e-15, 5.6835324400346308e-15, 1.5940304659354292e-15, 1.6491421096307285e-15, 7.4561272893075115e-15 },
      { 7.5093594681962091e-15, 2.280381827343861e-15, 1.9060123152703248e-15, 1.8277662882383497e-15, 2.2871555884015496e-15, 1.2386761899354163e-14, 6.504577424467123e-15, 5.193859042791459e-15, 5.6726061025309044e-15, 3.366402280217698e-15, 2.6676829144525592e-15, 6.6252803957423909e-15 } }
};

static void test_scipy_reference()
{
  std::printf( "\n-- PCHIP and makima against SciPy 1.18.1 --\n" );
  for ( auto const & c : ref_cases )
  {
    integer const n = integer( c.x.size() );
    vecd          p( n ), a( n ), w( n );
    Pchip_build( c.x.data(), c.y.data(), p.data(), n );
    Akima_build( c.x.data(), c.y.data(), a.data(), w.data(), n );
    double const ep = rel_err( p, c.pchip ), ea = rel_err( a, c.makima );
    std::printf( "     %-10s n=%2d  pchip %.2e  makima %.2e\n", c.name, int( n ), ep, ea );
    check( ep < 2e-15, std::string( "Pchip_build matches SciPy: " ) + c.name );
    check( ea < 2e-15, std::string( "Akima_build matches SciPy makima: " ) + c.name );
  }
}

// the makima weights are homogeneous: the node derivatives scale exactly with Y (powers of 2 are exact)
static void test_makima_scale()
{
  std::printf( "\n-- makima: independent of the scale of Y --\n" );
  vecd const x = { 0, 0.4, 1.1, 1.5, 2.6, 3.0, 3.9, 4.1, 5.5, 6.0 };
  vecd const y = { 0, 0.3, 0.31, 0.9, 0.2, 0.25, 1.0, 1.2, 1.3, 0.4 };
  integer    n = integer( x.size() );
  vecd       a( n ), as( n ), w( n );
  Akima_build( x.data(), y.data(), a.data(), w.data(), n );
  for ( int e : { -80, -45, -20, 20, 45, 80 } )
  {
    double const s = std::ldexp( 1.0, e );
    vecd         ys( n );
    for ( integer i = 0; i < n; ++i ) ys[i] = s * y[i];
    Akima_build( x.data(), ys.data(), as.data(), w.data(), n );
    bool same = true;
    for ( integer i = 0; i < n; ++i ) same = same && as[i] == s * a[i];
    check( same, "Akima_build exactly homogeneous in Y, scale 2^" + std::to_string( e ) );
  }
  // tiny but nonconstant data must not fall back to the plain average of the secants
  vecd const yt = { 0, 1e-14, 1e-14, 5e-14, 5e-14, 9e-14 };
  vecd const xt = { 0, 1, 2, 3, 4, 5 };
  vecd       at( 6 ), wt( 6 );
  Akima_build( xt.data(), yt.data(), at.data(), wt.data(), 6 );
  // secants (units 1e-14): 1 0 4 0 4. Node 2: w1 = |0-4| + |0+4|/2 = 6, w2 = |0-1| + |0+1|/2 = 1.5,
  // Yp = (6*0 + 1.5*4)/7.5 = 0.8e-14 (the plain average of the two secants would be 2e-14)
  check( std::abs( at[2] - 0.8e-14 ) <= 1e-29, "Akima_build tiny data: node 2 follows the makima weights, not the average" );
}

// ---------------------------------------------------------------------------
// WENO5
// ---------------------------------------------------------------------------
static vecd make_grid( int n, unsigned seed )
{
  vecd     x( n );
  unsigned s = seed;
  double   t = -1.7;
  for ( int i = 0; i < n; ++i )
  {
    x[i] = t;
    s    = s * 1664525u + 1013904223u;
    t += 0.15 + 0.85 * double( s >> 8 ) / double( 1u << 24 );  // spacing in [0.15, 1.0]
  }
  return x;
}

static void test_weno_quadratic()
{
  std::printf( "\n-- WENO5_build: exact for quadratics at every node, nonuniform grids --\n" );
  double worst = 0;
  int    cnt   = 0;
  for ( int n : { 2, 3, 4, 5, 6, 7, 9, 12, 20 } )
  {
    for ( unsigned seed : { 1u, 2u, 3u, 4u, 5u } )
    {
      vecd x = make_grid( n, seed * 7919u + unsigned( n ) );
      vecd y( n ), yp( n ), ex( n );
      for ( int i = 0; i < n; ++i )
      {
        y[i]  = 0.7 - 1.3 * x[i] + 0.9 * x[i] * x[i];
        ex[i] = -1.3 + 1.8 * x[i];
      }
      WENO5_build( x.data(), y.data(), yp.data(), n );
      double e = 0;
      for ( int i = 0; i < n; ++i ) e = std::max( e, std::abs( yp[i] - ex[i] ) );
      // n == 2: only the secant, exact for linear data only
      if ( n == 2 )
      {
        double const sec = ( y[1] - y[0] ) / ( x[1] - x[0] );
        e                = std::max( std::abs( yp[0] - sec ), std::abs( yp[1] - sec ) );
      }
      worst = std::max( worst, e );
      ++cnt;
    }
  }
  std::printf( "     %d grids, worst nodal error %.2e\n", cnt, worst );
  check( worst < 1e-13, "WENO5_build exact for quadratics (every node, n = 2..20)" );
}

static void test_weno_scale()
{
  std::printf( "\n-- WENO5_build: invariance under scaling of X and Y --\n" );
  // nonsmooth data, so that the nonlinear weights are far from the linear ones
  int  const n = 14;
  vecd const x0 = make_grid( n, 42 );
  vecd const y0 = { 0, 0.1, 0.15, 0.9, 1.0, 1.02, 1.01, 0.2, 0.0, -0.3, -0.31, 0.5, 0.52, 0.51 };
  vecd       base( n );
  WENO5_build( x0.data(), y0.data(), base.data(), n );

  struct Sc
  {
    double sx, sy, tol;
    char const * name;
  };
  for ( Sc const & sc : { Sc{ 1, 0x1p-50, 0, "Y * 2^-50" }, Sc{ 1, 0x1p+50, 0, "Y * 2^50" },
                          Sc{ 0x1p-30, 1, 0, "X * 2^-30" }, Sc{ 0x1p+30, 1, 0, "X * 2^30" },
                          Sc{ 0x1p+20, 0x1p-35, 0, "X * 2^20, Y * 2^-35" },
                          Sc{ 1, 1e-14, 1e-13, "Y * 1e-14" }, Sc{ 1, 1e+14, 1e-13, "Y * 1e14" },
                          Sc{ 1e-6, 1, 1e-13, "X * 1e-6" }, Sc{ 1e+6, 1, 1e-13, "X * 1e6" },
                          Sc{ 1e+3, 1e-9, 1e-13, "X * 1e3, Y * 1e-9" } } )
  {
    vecd x( n ), y( n ), yp( n ), ex( n );
    for ( int i = 0; i < n; ++i )
    {
      x[i]  = sc.sx * x0[i];
      y[i]  = sc.sy * y0[i];
      ex[i] = base[i] * sc.sy / sc.sx;
    }
    WENO5_build( x.data(), y.data(), yp.data(), n );
    double const e = rel_err( yp, ex );
    std::printf( "     %-22s relative deviation %.2e\n", sc.name, e );
    check( e <= sc.tol, std::string( "WENO5_build scale invariance: " ) + sc.name );
  }
}

static void test_weno_symmetry()
{
  std::printf( "\n-- WENO5_build: reversed data gives mirrored derivatives --\n" );
  for ( int n : { 3, 4, 5, 6, 9, 14 } )
  {
    vecd x = make_grid( n, 100u + unsigned( n ) ), y( n ), xr( n ), yr( n ), yp( n ), ypr( n );
    for ( int i = 0; i < n; ++i ) y[i] = std::sin( 2.3 * x[i] ) + ( i % 3 == 0 ? 0.4 : 0.0 ) * ( i > n / 2 );
    for ( int i = 0; i < n; ++i )
    {
      xr[i] = -x[n - 1 - i];
      yr[i] = y[n - 1 - i];
    }
    WENO5_build( x.data(), y.data(), yp.data(), n );
    WENO5_build( xr.data(), yr.data(), ypr.data(), n );
    vecd mirrored( n );
    for ( int i = 0; i < n; ++i ) mirrored[i] = -ypr[n - 1 - i];
    double const e = rel_err( yp, mirrored );
    std::printf( "     n=%2d  deviation %.2e\n", n, e );
    check( e < 1e-13, "WENO5_build symmetric under reversal, n = " + std::to_string( n ) );
  }
}

// smooth data (exp(1.3 x), no inflection of the derivative, so the Hyman clamp is inactive) on a jittered grid:
// with the linear weights alone the scheme is fourth order, the nonlinear ones keep an observed order of 3 or more.
// The old code, built on uniform grid stencils, is only first/second order on such a grid.
static void test_weno_order()
{
  std::printf( "\n-- WENO5_build: convergence on smooth data, nonuniform grid --\n" );
  double prev = 0;
  for ( int n : { 41, 81, 161, 321 } )
  {
    vecd     x( n ), y( n ), yp( n );
    unsigned s = 12345;
    for ( int i = 0; i < n; ++i )
    {
      s    = s * 1664525u + 1013904223u;
      x[i] = 3.0 * ( i + 0.4 * ( double( s >> 8 ) / double( 1u << 24 ) - 0.5 ) ) / ( n - 1 );
    }
    x[0]     = 0;
    x[n - 1] = 3;
    for ( int i = 0; i < n; ++i ) y[i] = std::exp( 1.3 * x[i] );
    WENO5_build( x.data(), y.data(), yp.data(), n );
    double e = 0;
    for ( int i = 2; i < n - 2; ++i ) e = std::max( e, std::abs( yp[i] - 1.3 * std::exp( 1.3 * x[i] ) ) );
    if ( prev > 0 )
    {
      double const rate = std::log2( prev / e );
      std::printf( "     n=%3d  error %.3e  observed order %.2f\n", n, e, rate );
      if ( n >= 81 ) check( rate > 2.8, "WENO5_build observed order > 2.8 at n = " + std::to_string( n ) );
    }
    else
      std::printf( "     n=%3d  error %.3e\n", n, e );
    prev = e;
  }
}

static void test_quintic_cubic()
{
  std::printf( "\n-- QuinticSpline(CUBIC) reproduces cubic polynomials on a nonuniform grid --\n" );
  // n >= 5: for 3 and 4 points CubicSpline_build(EXTRAPOLATE) uses a 3-point end second derivative, which is
  // not exact for cubics, so the first derivatives (not the WENO second ones) are not exact there
  for ( int n : { 5, 6, 9, 15 } )
  {
    vecd x = make_grid( n, 5u * unsigned( n ) );
    auto f = []( double t ) { return 0.5 - 1.1 * t + 0.6 * t * t - 0.35 * t * t * t; };
    auto d = []( double t ) { return -1.1 + 1.2 * t - 1.05 * t * t; };
    auto dd = []( double t ) { return 1.2 - 2.1 * t; };
    QuinticSpline S( Spline_sub_type::CUBIC, "q" );
    S.reserve( n );
    for ( int i = 0; i < n; ++i ) S.push_back( x[i], f( x[i] ) );
    S.build();
    double e0 = 0, e1 = 0, e2 = 0;
    for ( int i = 0; i + 1 < n; ++i )
      for ( double t : { 0.0, 0.2, 0.5, 0.9 } )
      {
        double const xe = x[i] + t * ( x[i + 1] - x[i] );
        e0              = std::max( e0, std::abs( S.eval( xe ) - f( xe ) ) );
        e1              = std::max( e1, std::abs( S.D( xe ) - d( xe ) ) );
        e2              = std::max( e2, std::abs( S.DD( xe ) - dd( xe ) ) );
      }
    std::printf( "     n=%2d  errors  value %.2e  D %.2e  DD %.2e\n", n, e0, e1, e2 );
    check( e0 < 1e-12 && e1 < 1e-11 && e2 < 1e-10, "QuinticSpline(CUBIC) exact for a cubic, n = " + std::to_string( n ) );
  }
}

int main()
{
  try
  {
    test_scipy_reference();
    test_makima_scale();
    test_weno_quadratic();
    test_weno_scale();
    test_weno_symmetry();
    test_weno_order();
    test_quintic_cubic();
  }
  catch ( std::exception const & e )
  {
    std::printf( "FAIL unexpected exception: %s\n", e.what() );
    ++fails;
  }
  std::printf( "\ntest26: %s (%d failed)\n", fails == 0 ? "ALL PASSED" : "FAILURES", fails );
  return fails == 0 ? 0 : 1;
}
