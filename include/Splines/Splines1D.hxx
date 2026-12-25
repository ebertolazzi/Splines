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

#pragma once

#ifndef SPLINES1D_HXX
#define SPLINES1D_HXX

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
  //! \brief One-dimensional spline whose type is chosen at run time.
  //!
  //! Owning wrapper around a one-dimensional spline of run-time chosen type.
  //! The concrete spline is created by `build()` or `setup()`; before that
  //! every accessor (and every evaluation) throws `std::runtime_error`.
  //!
  class Spline1D final
  {
  protected:
    std::string             m_name;    //!< name of the spline
    std::unique_ptr<Spline> m_spline;  //!< underlying spline, `nullptr` until built

    //!
    //! Helper function to create a spline of the specified type
    //! (throws for types that cannot be built as a `Spline1D`).
    //!
    //! \param[in] _name name of the spline
    //! \param[in] tp    type of the spline to create
    //! \return the newly created (empty) spline
    //!
    static std::unique_ptr<Spline> new_Spline1D( string_view const _name, SplineType1D const tp );

    //! throws: the spline has not been built yet
    [[noreturn]] void error_not_built() const;

    //!
    //! \return the underlying spline, throws if not yet built
    //!
    Spline & spl() const
    {
      if ( !m_spline ) [[unlikely]]
        error_not_built();
      return *m_spline;
    }

  public:
    //! Copy construction is disabled.
    Spline1D( Spline1D const & )                   = delete;
    //! Copy assignment is disabled.
    Spline1D const & operator=( Spline1D const & ) = delete;

    //! \name Constructors
    ///@{

    //!
    //! Build an empty spline of `Spline1D` type
    //!
    //! \param n the name of the spline
    //!
    Spline1D( string_view n ) : m_name( n ) {}

    //!
    //! Spline destructor.
    //!
    ~Spline1D() {}

    ///@}

    //!
    //! \name Open/Close
    //!
    ///@{

    //!
    //! \return string with the name of the spline
    //!
    [[nodiscard]] string_view name() const { return m_name; }

    //! \return `true` if spline is a closed spline
    [[nodiscard]] bool is_closed() const { return spl().is_closed(); }

    //!
    //! Set spline as a closed spline.
    //! When evaluated if parameter is outside the domain
    //! is wrapped cyclically before evalation.
    //!
    void make_closed() { spl().make_closed(); }

    //!
    //! Set spline as an opened spline.
    //! When evaluated if parameter is outside the domain
    //! an error is produced.
    //!
    void make_opened() { spl().make_opened(); }

    //!
    //! \return `true` if spline cannot extend outside interval of definition
    //!
    [[nodiscard]] bool is_bounded() const { return spl().is_bounded(); }

    //!
    //! Set spline as unbounded.
    //! When evaluated if parameter is outside the domain
    //! an extrapolated value is used.
    //!
    void make_unbounded() { spl().make_unbounded(); }
    //!
    //! Set spline as bounded.
    //! When evaluated if parameter is outside the domain
    //! an error is issued.
    //!
    void make_bounded() { spl().make_bounded(); }

    //!
    //! \return `true` if the spline extend with a constant value
    //!
    [[nodiscard]] bool is_extended_constant() const { return spl().is_extended_constant(); }
    //!
    //! Set spline to extend constant.
    //! When evaluated if parameter is outside the domain
    //! the value returned is the value of the closed border.
    //!
    void make_extended_constant() { spl().make_extended_constant(); }
    //!
    //! Set spline to extend NOT constant.
    //! When evaluated if parameter is outside the domain
    //! teh value returned is extrapolated using the last spline polynomial.
    //!
    void make_extended_not_constant() { spl().make_extended_not_constant(); }

    ///@}

    //!
    //! Return the number of support points of the spline.
    //!
    //! \return the number of support points
    //!
    [[nodiscard]] integer num_points() const { return spl().num_points(); }

    //!
    //! Return the i-th node of the spline (x component).
    //!
    //! \param[in] i index of the node, `0 <= i < num_points()` (not checked)
    //! \return the `x` coordinate of the i-th node
    //!
    [[nodiscard]] real_type x_node( integer const i ) const { return spl().x_node( i ); }

    //!
    //! Return the i-th node of the spline (y component).
    //!
    //! \param[in] i index of the node, `0 <= i < num_points()` (not checked)
    //! \return the `y` value of the i-th node
    //!
    [[nodiscard]] real_type y_node( integer const i ) const { return spl().y_node( i ); }

    //!
    //! Return first node of the spline (x component).
    //!
    //! \return `x` coordinate of the first node
    //!
    [[nodiscard]] real_type x_begin() const { return spl().x_begin(); }

    //!
    //! Return first node of the spline (y component).
    //!
    //! \return `y` value of the first node
    //!
    [[nodiscard]] real_type y_begin() const { return spl().y_begin(); }

    //!
    //! Return last node of the spline (x component).
    //!
    //! \return `x` coordinate of the last node
    //!
    [[nodiscard]] real_type x_end() const { return spl().x_end(); }

    //!
    //! Return last node of the spline (y component).
    //!
    //! \return `y` value of the last node
    //!
    [[nodiscard]] real_type y_end() const { return spl().y_end(); }

    //!
    //! Allocate memory for `npts` points.
    //!
    //! \param[in] npts number of points to reserve
    //!
    void reserve( integer const npts ) { spl().reserve( npts ); }

    //!
    //! Add a support point (x,y) to the spline.
    //! The abscissae must be non-decreasing (an error is raised otherwise).
    //!
    //! \param[in] x abscissa of the point
    //! \param[in] y ordinate of the point
    //!
    void push_back( real_type const x, real_type const y ) { spl().push_back( x, y ); }
    //!
    //! Drop last inserted point of the spline.
    //!
    void drop_back() { spl().drop_back(); }

    //!
    //! Build the spline from the points stored in the underlying spline
    //! (e.g. inserted with `push_back()`). The spline must already exist,
    //! i.e. one of the other `build()` overloads or `setup()` must have been
    //! called first.
    //!
    // must be defined in derived classes
    void build() { spl().build(); }

    //!
    //! Build a spline using data in `GenericContainer`.
    //! The container must be a map with the keys
    //!
    //! - `spline_type` string with the type of the spline: `constant`, `linear`,
    //!   `cubic`, `akima`, `vanleer`, `pchip`, `quintic_cubic`, `quintic_akima`,
    //!   `quintic_vanleer`, `quintic_pchip` (or `quintic`), `hermite`;
    //! - `xdata` vector with the `x` coordinates of the data;
    //! - `ydata` vector with the `y` coordinates of the data.
    //!
    //! An unknown `spline_type` raises an error.
    //!
    //! \param[in] gc the data
    //!
    void setup( GenericContainer const & gc );

    //!
    //! Build a spline using data in `GenericContainer`, same as `setup()`.
    //!
    //! \param[in] gc the data
    //!
    void build( GenericContainer const & gc ) { setup( gc ); }

    //!
    //! Build a spline of type `tp`, replacing any previously built spline.
    //!
    //! \param[in] tp   spline type
    //! \param[in] x    vector of `x`-coordinates
    //! \param[in] incx access elements as `x[0]`, `x[incx]`, `x[2*incx]`,...
    //! \param[in] y    vector of `y`-coordinates
    //! \param[in] incy access elements as `y[0]`, `y[incy]`, `y[2*incy]`,...
    //! \param[in] n    total number of points
    //!
    void build(
      SplineType1D const tp,
      real_type const    x[],
      integer const      incx,
      real_type const    y[],
      integer const      incy,
      integer const      n )
    {
      m_spline = new_Spline1D( m_name, tp );
      m_spline->build( x, incx, y, incy, n );
    }

    //!
    //! Build a spline of type `tp`, replacing any previously built spline.
    //!
    //! \param[in] tp spline type
    //! \param[in] x  vector of x-coordinates
    //! \param[in] y  vector of y-coordinates
    //! \param[in] n  total number of points
    //!
    void build( SplineType1D tp, real_type const x[], real_type const y[], integer const n )
    { this->build( tp, x, 1, y, 1, n ); }

    //!
    //! Build a spline of type `tp`, replacing any previously built spline.
    //! The vectors must have the same size (an error is raised otherwise).
    //!
    //! \param[in] tp spline type
    //! \param[in] x  vector of x-coordinates
    //! \param[in] y  vector of y-coordinates
    //!
    void build( SplineType1D tp, vector<real_type> const & x, vector<real_type> const & y )
    {
      SPLINE_assert(
        x.size() == y.size(),
        "Spline1D[{}]::build: x and y must have the same size, x.size()={} y.size()={}\n",
        m_name,
        x.size(),
        y.size() );
      integer n = integer( x.size() );
      this->build( tp, x.data(), y.data(), n );
    }

    //!
    //! Cancel the support points, empty the spline.
    //!
    void clear() { spl().clear(); }

    //!
    //! Return x-minumum spline value.
    //!
    //! \return the minimum of the `x` nodes (the first node)
    //!
    [[nodiscard]] real_type x_min() const { return spl().x_min(); }

    //!
    //! Return x-maximum spline value.
    //!
    //! \return the maximum of the `x` nodes (the last node)
    //!
    [[nodiscard]] real_type x_max() const { return spl().x_max(); }

    //!
    //! Return y-minumum spline value (on the support point of the spline).
    //!
    //! \return the minimum of the `y` values at the nodes
    //!
    [[nodiscard]] real_type y_min() const { return spl().y_min(); }

    //!
    //! Return y-maximum spline value (on the support point of the spline).
    //!
    //! \return the maximum of the `y` values at the nodes
    //!
    [[nodiscard]] real_type y_max() const { return spl().y_max(); }

    ///////////////////////////////////////////////////////////////////////////
    //!
    //! Change X-origin of the spline: all the nodes are translated so that
    //! the first node becomes `x0`.
    //!
    //! \param[in] x0 the new first abscissa
    //!
    void set_origin( real_type const x0 ) const { spl().set_origin( x0 ); }

    //!
    //! Change X-range of the spline: the nodes are linearly mapped onto `[xmin,xmax]`.
    //! Requires `xmax > xmin` and at least two points (an error is raised otherwise).
    //!
    //! \param[in] xmin new first abscissa
    //! \param[in] xmax new last abscissa
    //!
    void set_range( real_type const xmin, real_type const xmax ) { spl().set_range( xmin, xmax ); }

    ///////////////////////////////////////////////////////////////////////////
    //!
    //! Dump a sample of the spline to a stream as two tab separated columns
    //! `x` and `y`, the first line being `header`. The spline is sampled at
    //! `nintervals+1` equispaced points of `[x_min(),x_max()]`.
    //!
    //! \param[in,out] s          output stream
    //! \param[in]     nintervals number of sampling intervals, must be positive
    //! \param[in]     header     first line written to the stream
    //!
    void dump( ostream_type & s, integer nintervals, string_view header = "x\ty" ) const
    { spl().dump( s, nintervals, header ); }

    //!
    //! Dump a sample of the spline to the file `fname`, see the stream overload.
    //!
    //! \param[in] fname      name of the output file
    //! \param[in] nintervals number of sampling intervals, must be positive
    //! \param[in] header     first line written to the file
    //!
    void dump( string_view fname, integer nintervals, string_view header = "x\ty" ) const
    { spl().dump( fname, nintervals, header ); }

    ///////////////////////////////////////////////////////////////////////////
    //! \name Evaluation
    ///@{

    //!
    //! Evaluate spline value at `x`.
    //! Outside the domain the behaviour depends on the open/closed and
    //! bounded/unbounded flags (wrapping, extrapolation, constant extension or error).
    //!
    //! \param[in] x abscissa
    //! \return the value of the spline at `x`
    //!
    [[nodiscard]] real_type eval( real_type const x ) const { return spl().eval( x ); }

    //!
    //! First derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the first derivative of the spline at `x`
    //!
    [[nodiscard]] real_type D( real_type const x ) const { return spl().D( x ); }

    //!
    //! Second derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the second derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DD( real_type const x ) const { return spl().DD( x ); }

    //!
    //! Third derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the third derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDD( real_type const x ) const { return spl().DDD( x ); }

    //!
    //! 4th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the 4th derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDDD( real_type const x ) const { return spl().DDDD( x ); }

    //!
    //! 5th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the 5th derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDDDD( real_type const x ) const { return spl().DDDDD( x ); }

    //!
    //! Value and first derivative at `x` with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first derivative
    //!
    void D( real_type const x, std::span<real_type,2> dd ) const { spl().D( x, dd ); }

    //!
    //! Value, first and second derivative at `x` with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first and `dd[2]` the second derivative
    //!
    void DD( real_type const x, std::span<real_type,3> dd ) const { spl().DD( x, dd ); }

    ///@}

#ifdef AUTODIFF_SUPPORT
    //!
    //! \name Autodiff
    //!
    ///@{

    //!
    //! Evaluate spline value at a first order dual number (forward mode autodiff).
    //!
    //! \param[in] x dual argument
    //! \return \f$ s(x) \f$ as a dual number (chain rule applied)
    //!
    [[nodiscard]] autodiff::dual1st eval( autodiff::dual1st const & x ) const;

    //!
    //! Evaluate spline value at a second order dual number.
    //!
    //! \param[in] x dual argument
    //! \return \f$ s(x) \f$ as a second order dual number
    //!
    [[nodiscard]] autodiff::dual2nd eval( autodiff::dual2nd const & x ) const;

    //!
    //! Evaluate the spline at an arithmetic value (promoted to `real_type`)
    //! or at an autodiff expression (converted to the matching dual type).
    //!
    //! \param[in] x argument
    //! \return \f$ s(x) \f$, of type `real_type` or a dual number
    //!
    // Template unificato per tutti i tipi
    template <typename T> [[nodiscard]] auto eval( T const & x ) const
    {
      if constexpr ( std::is_arithmetic<T>::value )
      {
        // Se T è un tipo numerico (int, float, double, etc.), promuovi a real_type
        return eval( static_cast<real_type>( x ) );
      }
      else
      {
        // Altrimenti deduce automaticamente il tipo duale appropriato
        return eval( autodiff::detail::to_dual( x ) );
      }
    }

    //!
    //! Alias for eval( T const & ) const.
    //!
    //! \param[in] x argument
    //! \return \f$ s(x) \f$
    //!
    template <typename T> [[nodiscard]] auto operator()( T const & x ) const -> decltype( eval( x ) ) { return eval( x ); }
    ///@}
#endif

    //!
    //! \name Evaluation Aliases
    //!
    ///@{
    //!
    //! The value of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the value of the spline at `x`
    //!
    [[nodiscard]] real_type operator()( real_type const x ) const { return spl().eval( x ); }

    //!
    //! The value of the first derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the first derivative at `x`
    //!
    [[nodiscard]] real_type eval_D( real_type const x ) const { return spl().D( x ); }

    //!
    //! The value of the second derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the second derivative at `x`
    //!
    [[nodiscard]] real_type eval_DD( real_type const x ) const { return spl().DD( x ); }

    //!
    //! The value of the third derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the third derivative at `x`
    //!
    [[nodiscard]] real_type eval_DDD( real_type const x ) const { return spl().DDD( x ); }

    //!
    //! The value of the 4-th derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the 4-th derivative at `x`
    //!
    [[nodiscard]] real_type eval_DDDD( real_type const x ) const { return spl().DDDD( x ); }

    //!
    //! The value of the 5-th derivative of the spline at `x`.
    //! \param[in] x abscissa
    //! \return the 5-th derivative at `x`
    //!
    [[nodiscard]] real_type eval_DDDDD( real_type const x ) const { return spl().DDDDD( x ); }
    ///@}

    ///////////////////////////////////////////////////////////////////////////
    //!
    //! \name Evaluation when segment is known
    ///@{
    //!
    //! Evaluate spline at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the value of the spline on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_eval( integer const ni, real_type const x ) const { return spl().id_eval( ni, x ); }

    //!
    //! First derivative at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the first derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_D( integer const ni, real_type const x ) const { return spl().id_D( ni, x ); }

    //!
    //! Second derivative at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the second derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DD( integer const ni, real_type const x ) const { return spl().id_DD( ni, x ); }

    //!
    //! Third derivative at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the third derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDD( integer const ni, real_type const x ) const { return spl().id_DDD( ni, x ); }

    //!
    //! 4th derivative at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the 4th derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDDD( integer const ni, real_type const x ) const { return spl().id_DDDD( ni, x ); }

    //!
    //! 5th derivative at `x`.
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  value at which spline is evaluated
    //! \return the 5th derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDDDD( integer const ni, real_type const x ) const { return spl().id_DDDDD( ni, x ); }

    ///@}

    //!
    //!
    //! Get the piecewise polynomials of the spline.
    //!
    //! On segment \f$ [x_i, x_{i+1}] \f$ the spline is
    //! \f$ \sum_{k=0}^{\mathrm{order}-1} c_{i,k} (x - x_i)^k \f$.
    //! With `transpose == false` the coefficient \f$ c_{i,k} \f$ is stored in
    //! `cfs[i + k*nseg]` (column-major `nseg x order` matrix); with
    //! `transpose == true` in `cfs[i*order + k]`. The constant term comes first.
    //!
    //! \param[out] cfs       coefficients, `nseg*order` entries
    //! \param[out] nodes     the `nseg+1` breakpoints
    //! \param[in]  transpose layout of the coefficients (see above)
    //! \return the order of the polynomials (`degree+1`)
    //!
    integer  // order
    coeffs( real_type cfs[], real_type nodes[], bool transpose = false ) const
    { return spl().coeffs( cfs, nodes, transpose ); }

    //!
    //! \return the order of the spline (`degree+1`)
    //!
    [[nodiscard]] integer order() const { return spl().order(); }

    //!
    //! Print spline coefficients.
    //!
    //! \param[in,out] s output stream
    //!
    void write_to_stream( ostream_type & s ) const { return spl().write_to_stream( s ); }

    //!
    //! Return spline typename.
    //!
    //! \return the name of the spline type as a C string
    //!
    [[nodiscard]] char const * type_name() const { return spl().type_name(); }

    //!
    //! Return spline type (as number).
    //!
    //! \return the type of the spline
    //!
    [[nodiscard]] SplineType1D type() const { return spl().type(); }

    //!
    //! String information of the kind and order of the spline
    //!
    //! \return the information string
    //!
    [[nodiscard]] string info() const { return spl().info(); }

    //!
    //! Print information of the kind and order of the spline
    //!
    //! \param[in,out] stream output stream
    //!
    void info( ostream_type & stream ) const { spl().info( stream ); }

#ifdef SPLINES_BACK_COMPATIBILITY
    [[nodiscard]] integer   numPoints() const { return spl().num_points(); }
    [[nodiscard]] real_type xNode( integer i ) const { return this->x_node( i ); }
    [[nodiscard]] real_type yNode( integer i ) const { return this->y_node( i ); }
    [[nodiscard]] real_type xBegin() const { return this->x_begin(); }
    [[nodiscard]] real_type yBegin() const { return this->y_begin(); }
    [[nodiscard]] real_type xEnd() const { return this->x_end(); }
    [[nodiscard]] real_type yEnd() const { return this->y_end(); }
    void                    pushBack( real_type x, real_type y ) { return this->push_back( x, y ); }
    void                    dropBack() { this->drop_back(); }
    [[nodiscard]] real_type xMin() const { return this->x_min(); }
    [[nodiscard]] real_type xMax() const { return this->x_max(); }
    [[nodiscard]] real_type yMin() const { return this->y_min(); }
    [[nodiscard]] real_type yMax() const { return this->y_max(); }
    void                    setOrigin( real_type x0 ) { return this->set_origin( x0 ); }
    void                    setRange( real_type xmin, real_type xmax ) { return this->set_range( xmin, xmax ); }
#endif
  };

}  // namespace Splines

#endif

// EOF: Spline1D.hxx
