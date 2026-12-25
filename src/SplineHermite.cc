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

#include "Splines.hh"

namespace Splines
{

  /*\
   |    _   _                     _ _       ____        _ _
   |   | | | | ___ _ __ _ __ ___ (_) |_ ___/ ___| _ __ | (_)_ __   ___
   |   | |_| |/ _ \ '__| '_ ` _ \| | __/ _ \___ \| '_ \| | | '_ \ / _ \
   |   |  _  |  __/ |  | | | | | | | ||  __/___) | |_) | | | | | |  __/
   |   |_| |_|\___|_|  |_| |_| |_|_|\__\___|____/| .__/|_|_|_| |_|\___|
   |                                             |_|
  \*/

  void HermiteSpline::reserve( integer const npts )
  {
    CubicSplineBase::reserve( npts );
    // Yp unknown until provided by the user: NaN makes `build()` detect data-only builds
    if ( npts > 0 && m_Yp != nullptr ) std::fill_n( m_Yp, npts, std::numeric_limits<real_type>::quiet_NaN() );
  }

  void HermiteSpline::push_back( real_type const, real_type const )
  {
    SPLINE_error(
      "HermiteSpline[{}]::push_back(x,y): a Hermite spline needs the derivative yp at each node, "
      "use build(x,y,yp,n) or build(x,y,yp)\n",
      m_name );
  }

  void HermiteSpline::build()
  {
    string const msg = std::format( "HermiteSpline[{}]::build():", m_name );
    check_X_nondecreasing( m_X, m_npts, msg );
    for ( integer i = 0; i < m_npts; ++i )
    {
      SPLINE_assert(
        !std::isnan( m_Yp[i] ),
        "{} derivative Yp[{}] is not set: a Hermite spline needs the derivative at each node, "
        "use build(x,y,yp,n) or build(x,y,yp) (data-only build(x,y) is not supported)\n",
        msg,
        i );
    }
    m_search.must_reset();
  }

  void HermiteSpline::setup( GenericContainer const & gc )
  {
    /*
    // gc["xdata"]
    // gc["ydata"]
    //
    */
    string const where = std::format( "HermiteSpline[{}]::setup( gc ):", m_name );

    std::set<std::string> keywords;
    for ( auto const & pair : gc.get_map( where ) ) { keywords.insert( pair.first ); }
    keywords.erase( "spline_type" );

    GenericContainer const & gc_x = gc( "xdata", where );
    keywords.erase( "xdata" );
    GenericContainer const & gc_y = gc( "ydata", where );
    keywords.erase( "ydata" );
    GenericContainer const & gc_yp = gc( "ypdata", where );
    keywords.erase( "ypdata" );

    vec_real_type x, y, yp;
    {
      string const ff = std::format( "{}, field `xdata'", where );
      gc_x.copyto_vec_real( x, ff );
    }
    {
      string const ff = std::format( "{}, field `ydata'", where );
      gc_y.copyto_vec_real( y, ff );
    }
    {
      string const ff = std::format( "{}, field `ypdata'", where );
      gc_yp.copyto_vec_real( yp, ff );
    }

    SPLINE_warning(
      keywords.empty(),
      "{}: unused keys\n{}\n",
      where,
      [&keywords]() -> string
      {
        string res;
        for ( auto const & it : keywords )
        {
          res += it;
          res += ' ';
        };
        return res;
      }() );

    this->build( x, y, yp );
  }

}  // namespace Splines
