/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2025                                                      |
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

#pragma once

#ifndef SPLINES1DBLEND_HXX
#define SPLINES1DBLEND_HXX

namespace Splines
{

  /*\
   |   ____        _ _            _ ____
   |  / ___| _ __ | (_)_ __   ___/ |  _ \
   |  \___ \| '_ \| | | '_ \ / _ \ | | | |
   |   ___) | |_) | | | | | |  __/ | |_| |
   |  |____/| .__/|_|_|_| |_|\___|_|____/
   |        |_|
  \*/

  //!
  //! \brief Linear blend of two one-dimensional splines.
  //!
  //! Linear blend of two `Spline1D` splines defined on the same interval:
  //! \f$ f(x,s) = (1-s)\, f_0(x) + s\, f_1(x) \f$.
  //! The two splines may have different type and different nodes, but the
  //! same first and last abscissa.
  //!
  class Spline1Dblend
  {
  protected:
    Spline1D m_spline0;  //!< spline at blending parameter `s = 0`
    Spline1D m_spline1;  //!< spline at blending parameter `s = 1`

    //!
    //! Check that the two splines have the same initial and final abscissa
    //! (exact comparison), throws otherwise.
    //!
    void check_compatibility() const
    {
      // check compatibility
      SPLINE_assert(
        m_spline0.x_min() == m_spline1.x_min(),
        "Spline1Dblend must have the same initial-x, x_min0={}, x_min1={}, difference={}\n",
        m_spline0.x_min(),
        m_spline1.x_min(),
        m_spline0.x_min() - m_spline1.x_min() );
      SPLINE_assert(
        m_spline0.x_max() == m_spline1.x_max(),
        "Spline1Dblend must have the same final-x, x_max0={}, x_max1={}, difference={}\n",
        m_spline0.x_max(),
        m_spline1.x_max(),
        m_spline0.x_max() - m_spline1.x_max() );
    }

  public:
    //! Copy construction is disabled.
    Spline1Dblend( Spline1Dblend const & )                   = delete;
    //! Copy assignment is disabled.
    Spline1Dblend const & operator=( Spline1Dblend const & ) = delete;

    //! \name Constructors
    ///@{

    //!
    //! Build an empty blended spline.
    //! The two component splines are named `n_0` and `n_1`.
    //!
    //! \param[in] n the name of the spline
    //!
    Spline1Dblend( string_view n ) : m_spline0( std::format( "{}_0", n ) ), m_spline1( std::format( "{}_1", n ) ) {}

    //!
    //! Spline destructor.
    //!
    ~Spline1Dblend() {}

    ///@}

    //!
    //! \return the spline at blending parameter `s = 0`
    //!
    Spline1D const & get_spline0() const { return m_spline0; }

    //!
    //! \return the spline at blending parameter `s = 1`
    //!
    Spline1D const & get_spline1() const { return m_spline1; }

    //!
    //! Return the number of support points of the first spline.
    //!
    //! \return the number of support points of the spline at `s = 0`
    //!
    integer num_points0() const { return m_spline0.num_points(); }

    //!
    //! Return the number of support points of the second spline.
    //!
    //! \return the number of support points of the spline at `s = 1`
    //!
    integer num_points1() const { return m_spline1.num_points(); }

    //!
    //! Build a spline using data in `GenericContainer`.
    //! The container must be a map with the two keys `spline0` and `spline1`,
    //! each one a container accepted by `Spline1D::setup()`.
    //! Throws if the two splines have different initial or final abscissa.
    //!
    //! \param[in] gc the data
    //!
    void setup( GenericContainer const & gc )
    {
      /*
      // gc["xdata"]
      // gc["ydata"]
      //
      */
      string const             where      = "Spline1Dblend[{}]::setup( gc )";
      GenericContainer const & gc_spline0 = gc( "spline0", where );
      GenericContainer const & gc_spline1 = gc( "spline1", where );
      m_spline0.setup( gc_spline0 );
      m_spline1.setup( gc_spline1 );
      check_compatibility();
    }

    //!
    //! Build a spline using data in `GenericContainer`, same as `setup()`.
    //!
    //! \param[in] gc the data
    //!
    void build( GenericContainer const & gc ) { setup( gc ); }

    //!
    //! Build the two splines. Throws if they have different initial or final abscissa.
    //!
    //! \param[in] tp0   type of the first spline
    //! \param[in] x0    vector of `x`-coordinates of the first spline
    //! \param[in] incx0 access elements as `x0[0]`, `x0[incx0]`, `x0[2*incx0]`,...
    //! \param[in] y0    vector of `y`-coordinates of the first spline
    //! \param[in] incy0 access elements as `y0[0]`, `y0[incy0]`, `y0[2*incy0]`,...
    //! \param[in] n0    total number of points of the first spline
    //!
    //! \param[in] tp1   type of the second spline
    //! \param[in] x1    vector of `x`-coordinates of the second spline
    //! \param[in] incx1 access elements as `x1[0]`, `x1[incx1]`, `x1[2*incx1]`,...
    //! \param[in] y1    vector of `y`-coordinates of the second spline
    //! \param[in] incy1 access elements as `y1[0]`, `y1[incy1]`, `y1[2*incy1]`,...
    //! \param[in] n1    total number of points of the second spline
    //!
    // must be defined in derived classes
    void build(
      SplineType1D    tp0,
      real_type const x0[],
      integer const   incx0,
      real_type const y0[],
      integer const   incy0,
      integer const   n0,
      SplineType1D    tp1,
      real_type const x1[],
      integer const   incx1,
      real_type const y1[],
      integer const   incy1,
      integer const   n1 )
    {
      m_spline0.build( tp0, x0, incx0, y0, incy0, n0 );
      m_spline1.build( tp1, x1, incx1, y1, incy1, n1 );
      check_compatibility();
    }

    //!
    //! Build the two splines. Throws if they have different initial or final abscissa.
    //!
    //! \param[in] tp0   type of the first spline
    //! \param[in] x0    vector of `x`-coordinates of the first spline
    //! \param[in] y0    vector of `y`-coordinates of the first spline
    //! \param[in] n0    total number of points of the first spline
    //!
    //! \param[in] tp1   type of the second spline
    //! \param[in] x1    vector of `x`-coordinates of the second spline
    //! \param[in] y1    vector of `y`-coordinates of the second spline
    //! \param[in] n1    total number of points of the second spline
    //!
    void build(
      SplineType1D    tp0,
      real_type const x0[],
      real_type const y0[],
      integer const   n0,
      SplineType1D    tp1,
      real_type const x1[],
      real_type const y1[],
      integer const   n1 )
    {
      m_spline0.build( tp0, x0, y0, n0 );
      m_spline1.build( tp1, x1, y1, n1 );
      check_compatibility();
    }

    //!
    //! Build the two splines. Throws if they have different initial or final abscissa
    //! or if a pair of vectors has different sizes.
    //!
    //! \param[in] tp0   type of the first spline
    //! \param[in] x0    vector of `x`-coordinates of the first spline
    //! \param[in] y0    vector of `y`-coordinates of the first spline
    //!
    //! \param[in] tp1   type of the second spline
    //! \param[in] x1    vector of `x`-coordinates of the second spline
    //! \param[in] y1    vector of `y`-coordinates of the second spline
    //!
    void build(
      SplineType1D              tp0,
      vector<real_type> const & x0,
      vector<real_type> const & y0,
      SplineType1D              tp1,
      vector<real_type> const & x1,
      vector<real_type> const & y1 )
    {
      m_spline0.build( tp0, x0, y0 );
      m_spline1.build( tp1, x1, y1 );
      check_compatibility();
    }

    //!
    //! Return x-initial spline value.
    //!
    //! \param[in] s blending parameter
    //! \return the blend `(1-s)*first + s*second` of the `x` coordinate of the first node of the two splines
    //!
    real_type x_begin( real_type const s ) const { return ( 1 - s ) * m_spline0.x_begin() + s * m_spline1.x_begin(); }

    //!
    //! Return x-final spline value.
    //!
    //! \param[in] s blending parameter
    //! \return the blend `(1-s)*first + s*second` of the `x` coordinate of the last node of the two splines
    //!
    real_type x_end( real_type const s ) const { return ( 1 - s ) * m_spline0.x_end() + s * m_spline1.x_end(); }

    //!
    //! Return y-initial spline value
    //!
    //! \param[in] s blending parameter
    //! \return the blend `(1-s)*first + s*second` of the `y` value of the first node of the two splines
    //!
    real_type y_begin( real_type const s ) const { return ( 1 - s ) * m_spline0.y_begin() + s * m_spline1.y_begin(); }

    //!
    //! Return y-final spline value
    //!
    //! \param[in] s blending parameter
    //! \return the blend `(1-s)*first + s*second` of the `y` value of the last node of the two splines
    //!
    real_type y_end( real_type const s ) const { return ( 1 - s ) * m_spline0.y_end() + s * m_spline1.y_end(); }

    ///////////////////////////////////////////////////////////////////////////
    //!
    //! Change X-origin of both splines: the first node becomes `x0`.
    //!
    //! \param[in] x0 the new first abscissa
    //!
    void set_origin( real_type const x0 ) const
    {
      m_spline0.set_origin( x0 );
      m_spline1.set_origin( x0 );
    }

    //!
    //! Change X-range of both splines: the nodes are linearly mapped onto `[xmin,xmax]`.
    //!
    //! \param[in] xmin new first abscissa
    //! \param[in] xmax new last abscissa
    //!
    void set_range( real_type const xmin, real_type const xmax )
    {
      m_spline0.set_range( xmin, xmax );
      m_spline1.set_range( xmin, xmax );
    }

    ///////////////////////////////////////////////////////////////////////////
    //! \name Evaluation
    ///@{

    //!
    //! Evaluate spline value at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the value of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type eval( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.eval( x ) + s * m_spline1.eval( x ); }

    //!
    //! First derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the first derivative of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type D( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.D( x ) + s * m_spline1.D( x ); }

    //!
    //! Second derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the second derivative of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type DD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DD( x ) + s * m_spline1.DD( x ); }

    //!
    //! Third derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the third derivative of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type DDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDD( x ) + s * m_spline1.DDD( x ); }

    //!
    //! 4th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the 4th derivative of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type DDDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDDD( x ) + s * m_spline1.DDDD( x ); }

    //!
    //! 5th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the 5th derivative of `(1-s)*spline0 + s*spline1` at `x`
    //!
    real_type DDDDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDDDD( x ) + s * m_spline1.DDDDD( x ); }

    //!
    //! Value and first derivative at `x`.
    //!
    //! \param[in]  x  abscissa
    //! \param[in]  s  blending parameter
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first derivative
    //!
    void D( real_type const x, real_type const s, std::span<real_type,2> dd ) const
    {
      real_type d0[2], d1[2];
      m_spline0.D( x, std::span<real_type,2>( d0 ) );
      m_spline1.D( x, std::span<real_type,2>( d1 ) );
      dd[0] = ( 1 - s ) * d0[0] + s * d1[0];
      dd[1] = ( 1 - s ) * d0[1] + s * d1[1];
    }

    //!
    //! Value, first and second derivative at `x`.
    //!
    //! \param[in]  x  abscissa
    //! \param[in]  s  blending parameter
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first and `dd[2]` the second derivative
    //!
    void DD( real_type const x, real_type const s, std::span<real_type,3> dd ) const
    {
      real_type d0[3], d1[3];
      m_spline0.DD( x, std::span<real_type,3>( d0 ) );
      m_spline1.DD( x, std::span<real_type,3>( d1 ) );
      dd[0] = ( 1 - s ) * d0[0] + s * d1[0];
      dd[1] = ( 1 - s ) * d0[1] + s * d1[1];
      dd[2] = ( 1 - s ) * d0[2] + s * d1[2];
    }

    ///@}

#ifdef AUTODIFF_SUPPORT
    //!
    //! \name Autodiff
    //!
    ///@{

    //!
    //! Evaluate the blended spline at a first order dual number (forward mode autodiff).
    //!
    //! \param[in] x dual argument
    //! \param[in] s blending parameter (a plain scalar, not differentiated)
    //! \return `(1-s)*spline0 + s*spline1` at `x` as a dual number
    //!
    autodiff::dual1st eval( autodiff::dual1st const & x, real_type const s ) const
    {
      real_type dd[2];
      D( x.val, s, dd );
      return chain_dual( x, dd[0], dd[1] );
    }

    //!
    //! Evaluate the blended spline at a second order dual number.
    //!
    //! \param[in] x dual argument
    //! \param[in] s blending parameter (a plain scalar, not differentiated)
    //! \return `(1-s)*spline0 + s*spline1` at `x` as a second order dual number
    //!
    autodiff::dual2nd eval( autodiff::dual2nd const & x, real_type const s ) const
    {
      real_type dd[3];
      DD( x.val.val, s, dd );
      // f(x,s) with s a plain scalar: exact chain rule on the x seeds, mixed seeds included
      return chain_dual( x, dd[0], dd[1], dd[2] );
    }

    //!
    //! Evaluate the blended spline at an arithmetic value (promoted to `real_type`)
    //! or at an autodiff expression (converted to the matching dual type).
    //!
    //! \param[in] x argument
    //! \param[in] s blending parameter
    //! \return `(1-s)*spline0 + s*spline1` at `x`, of type `real_type` or a dual number
    //!
    // Template unificato per tutti i tipi
    template <typename T> auto eval( T const & x, real_type const s ) const
    {
      if constexpr ( std::is_arithmetic<T>::value )
      {
        // Se T è un tipo numerico (int, float, double, etc.), promuovi a real_type
        return eval( static_cast<real_type>( x ), s );
      }
      else
      {
        // Altrimenti deduce automaticamente il tipo duale appropriato
        return eval( autodiff::detail::to_dual( x ), s );
      }
    }
///@}
#endif

    //!
    //! \name Evaluation Aliases
    //!
    ///@{
    //!
    //! The value of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the value at `x`
    //!
    real_type operator()( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.eval( x ) + s * m_spline1.eval( x ); }

    //!
    //! The value of the first derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the first derivative at `x`
    //!
    real_type eval_D( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.D( x ) + s * m_spline1.D( x ); }

    //!
    //! The value of the second derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the second derivative at `x`
    //!
    real_type eval_DD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DD( x ) + s * m_spline1.DD( x ); }

    //!
    //! The value of the third derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the third derivative at `x`
    //!
    real_type eval_DDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDD( x ) + s * m_spline1.DDD( x ); }

    //!
    //! The value of the 4-th derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the 4-th derivative at `x`
    //!
    real_type eval_DDDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDDD( x ) + s * m_spline1.DDDD( x ); }

    //!
    //! The value of the 5-th derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \param[in] s blending parameter
    //! \return the 5-th derivative at `x`
    //!
    real_type eval_DDDDD( real_type const x, real_type const s ) const
    { return ( 1 - s ) * m_spline0.DDDDD( x ) + s * m_spline1.DDDDD( x ); }
    ///@}

    //!
    //! \return the order of the first spline (`degree+1`)
    //!
    integer order0() const { return m_spline0.order(); }

    //!
    //! \return the order of the second spline (`degree+1`)
    //!
    integer order1() const { return m_spline1.order(); }

    //!
    //! Return the typename of the first spline.
    //!
    //! \return the name of the type of the spline at `s = 0` as a C string
    //!
    char const * type_name0() const { return m_spline0.type_name(); }

    //!
    //! Return the typename of the second spline.
    //!
    //! \return the name of the type of the spline at `s = 1` as a C string
    //!
    char const * type_name1() const { return m_spline1.type_name(); }

    //!
    //! Return the type of the first spline (as number).
    //!
    //! \return the type of the spline at `s = 0`
    //!
    SplineType1D type0() const { return m_spline0.type(); }

    //!
    //! Return the type of the second spline (as number).
    //!
    //! \return the type of the spline at `s = 1`
    //!
    SplineType1D type1() const { return m_spline1.type(); }
  };

}  // namespace Splines

// EOF: Spline1Dblend.hxx
#endif
