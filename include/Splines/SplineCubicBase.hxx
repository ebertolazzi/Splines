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

/*\
 |    ____      _     _        ____        _ _              ____
 |   / ___|   _| |__ (_) ___  / ___| _ __ | (_)_ __   ___  | __ )  __ _ ___  ___
 |  | |  | | | | '_ \| |/ __| \___ \| '_ \| | | '_ \ / _ \ |  _ \ / _` / __|/ _ \
 |  | |__| |_| | |_) | | (__   ___) | |_) | | | | | |  __/ | |_) | (_| \__ \  __/
 |   \____\__,_|_.__/|_|\___| |____/| .__/|_|_|_| |_|\___| |____/ \__,_|___/\___|
 |                                  |_|
\*/

namespace Splines
{

  //!
  //! \brief Base class of the piecewise cubic splines.
  //!
  //! On each interval the spline is the cubic Hermite polynomial defined by
  //! the nodal values `Y` and the nodal derivatives `Yp`; the derived classes
  //! differ only in the way `Yp` is computed.
  //!
  class CubicSplineBase : public Spline
  {
  protected:
    Malloc_real m_mem_cubic;  //!< memory block holding `X`, `Y` and `Yp`
    real_type * m_Yp             = nullptr;  //!< first derivatives at the nodes
    bool        m_external_alloc = false;    //!< `true` if the arrays are externally allocated

  public:
    using Spline::build;

    //!
    //! \name Contructors/Destructors
    ///@{
    //!
    //! Spline constructor.
    //!
    //! \param[in] name the name of the spline
    //!
    explicit CubicSplineBase( string_view name = "CubicSplineBase" )
      : Spline( name ), m_mem_cubic( std::format( "CubicSplineBase[{}]::m_mem_cubic", name ) )
    {
    }

    //! Spline destructor.
    ~CubicSplineBase() override {}
    ///@}

    //!
    //! Build a copy of spline `S` (nodes, values, derivatives and open/closed,
    //! bounded and extension flags).
    //!
    //! \param[in] S the spline to be copied
    //!
    void copy_spline( CubicSplineBase const & S );

    //!
    //! Return the pointer of values of yp-nodes.
    //!
    //! \return pointer to the first derivatives at the nodes
    //!
    [[nodiscard]] real_type const * yp_nodes() const noexcept { return m_Yp; }

    //!
    //! Return the i-th node of the spline (y' component).
    //!
    //! \param[in] i index of the node, `0 <= i < num_points()` (not checked)
    //! \return the first derivative at the i-th node
    //!
    [[nodiscard]] real_type yp_node( integer i ) const noexcept { return m_Yp[i]; }

    //!
    //! Change X-range of the spline: the nodes are linearly mapped onto `[xmin,xmax]`
    //! and the nodal derivatives are divided by the scale factor, so that
    //! the shape of the spline is preserved. Requires `xmax > xmin` and
    //! at least two points (an error is raised otherwise).
    //!
    //! \param[in] xmin new first abscissa
    //! \param[in] xmax new last abscissa
    //!
    void set_range( real_type xmin, real_type xmax ) override;

    //!
    //! Use externally allocated memory for `n` points. The spline does not
    //! take ownership of the arrays, which must stay valid while the spline
    //! is in use; the spline is left empty.
    //!
    //! \param[in] n    number of points that the arrays can hold
    //! \param[in] p_x  array for the `x` coordinates
    //! \param[in] p_y  array for the `y` values
    //! \param[in] p_dy array for the first derivatives
    //!
    void reserve_external( integer n, real_type *& p_x, real_type *& p_y, real_type *& p_dy )
    {
      m_npts_reserved  = n;
      m_X              = p_x;
      m_Y              = p_y;
      m_Yp             = p_dy;
      m_external_alloc = true;
      m_npts           = 0;
      m_search.must_reset();
    }

    //!
    //! Search the global max and min values of `y` along the spline
    //! with the corresponding `x` position (the stationary points inside each
    //! interval are taken into account). Raises an error for an empty spline.
    //!
    //! \param[out] i_min_pos interval where is the minimum
    //! \param[out] x_min_pos where is the minimum
    //! \param[out] y_min     the minimum value
    //! \param[out] i_max_pos interval where is the maximum
    //! \param[out] x_max_pos where is the maximum
    //! \param[out] y_max     the maximum value
    //!
    void y_min_max(
      integer &   i_min_pos,
      real_type & x_min_pos,
      real_type & y_min,
      integer &   i_max_pos,
      real_type & x_max_pos,
      real_type & y_max ) const override;

    //!
    //! Search all the local max and min values of `y` along the spline
    //! with the corresponding `x` positions. The output vectors are cleared
    //! and then filled. Raises an error for an empty spline.
    //!
    //! \param[out] i_min_pos intervals where are the local minima
    //! \param[out] x_min_pos positions of the local minima
    //! \param[out] y_min     the local minimum values
    //! \param[out] i_max_pos intervals where are the local maxima
    //! \param[out] x_max_pos positions of the local maxima
    //! \param[out] y_max     the local maximum values
    //!
    void y_min_max(
      vector<integer> &   i_min_pos,
      vector<real_type> & x_min_pos,
      vector<real_type> & y_min,
      vector<integer> &   i_max_pos,
      vector<real_type> & x_max_pos,
      vector<real_type> & y_max ) const override;

    // --------------------------- VIRTUALS -----------------------------------

    //!
    //! \name Evaluation
    //!
    ///@{

    //!
    //! Evaluate spline value at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the value of the spline at `x`
    //!
    [[nodiscard]] real_type eval( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_eval( res.first, res.second );
    }

    //!
    //! First derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the first derivative of the spline at `x`
    //!
    [[nodiscard]] real_type D( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_D( res.first, res.second );
    }

    //!
    //! Second derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the second derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DD( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_DD( res.first, res.second );
    }

    //!
    //! Third derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the third derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDD( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_DDD( res.first, res.second );
    }

    //!
    //! 4th derivative: a cubic spline has null 4th derivative.
    //!
    //! \return 0
    //!
    [[nodiscard]] real_type DDDD( real_type const ) const override { return 0; }

    //!
    //! 5th derivative: a cubic spline has null 5th derivative.
    //!
    //! \return 0
    //!
    [[nodiscard]] real_type DDDDD( real_type const ) const override { return 0; }

    //!
    //! Value and first derivative at `x` with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first derivative
    //!
    void D( real_type const x, std::span<real_type,2> dd ) const override;

    //!
    //! Value, first and second derivative at `x` with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` is the value, `dd[1]` the first and `dd[2]` the second derivative
    //!
    void DD( real_type const x, std::span<real_type,3> dd ) const override;

    ///@}

    //!
    //! \name Evaluation when segment is known
    ///@{
    [[nodiscard]] real_type id_eval( integer const ni, real_type const x ) const override;

    [[nodiscard]] real_type id_D( integer const ni, real_type const x ) const override;

    [[nodiscard]] real_type id_DD( integer const ni, real_type const x ) const override;

    [[nodiscard]] real_type id_DDD( integer const ni, real_type const x ) const override;


    //!
    //! 4th derivative on a known segment: a cubic spline has null 4th derivative.
    //!
    //! \return 0
    //!
    [[nodiscard]] real_type id_DDDD( integer const, real_type const ) const override { return 0; }

    //!
    //! 5th derivative on a known segment: a cubic spline has null 5th derivative.
    //!
    //! \return 0
    //!
    [[nodiscard]] real_type id_DDDDD( integer const, real_type const ) const override { return 0; }
    ///@}

#ifdef AUTODIFF_SUPPORT
    //!
    //! \name Autodiff
    //!
    ///@{
    [[nodiscard]] autodiff::dual1st eval( autodiff::dual1st const & x ) const override;
    [[nodiscard]] autodiff::dual2nd eval( autodiff::dual2nd const & x ) const override;
    ///@}
#endif

    void write_to_stream( ostream_type & s ) const override;

    //!
    //! Export the piecewise polynomials as CSV: header `x,a,b,c,d`, then one
    //! row per segment with the left node and the coefficients of
    //! \f$ (x-x_i)^k \f$, \f$ k=0,\ldots,3 \f$ (constant term first), and
    //! a last row with the last node, its `y` value and zeros.
    //!
    //! \param[in,out] s output stream
    //!
    void export_csv( ostream_type & s ) const;

    //!
    //! Export the piecewise polynomials as CSV in the file `fname`, see the stream overload.
    //!
    //! \param[in] fname name of the output file
    //!
    void export_csv( string_view fname ) const
    {
      std::ofstream file{ std::string{ fname } };
      this->export_csv( file );
    }

    //!
    //! Export the spline as JSON: a map with the spline data (name, type,
    //! flags, range) and the list of segments with their polynomial coefficients.
    //!
    //! \param[in,out] s output stream
    //!
    void export_json( ostream_type & s ) const;

    //!
    //! Export the spline as JSON in the file `fname`, see the stream overload.
    //!
    //! \param[in] fname name of the output file
    //!
    void export_json( string_view fname ) const
    {
      std::ofstream file{ std::string{ fname } };
      this->export_json( file );
    }

    //!
    //! Export the spline as YAML: same content as the JSON export.
    //!
    //! \param[in,out] s output stream
    //!
    void export_yaml( ostream_type & s ) const;

    //!
    //! Export the spline as YAML in the file `fname`, see the stream overload.
    //!
    //! \param[in] fname name of the output file
    //!
    void export_yaml( string_view fname ) const
    {
      std::ofstream file{ std::string{ fname } };
      this->export_yaml( file );
    }

    // --------------------------- VIRTUALS -----------------------------------

    //!
    //! \name Build
    //!
    ///@{

    //!
    //! Build a spline.
    //!
    //! \param[in] x     vector of x-coordinates
    //! \param[in] incx  access elements as x[0], x[incx], x[2*incx],...
    //! \param[in] y     vector of y-coordinates
    //! \param[in] incy  access elements as y[0], y[incy], y[2*incy],...
    //! \param[in] yp    vector of y-derivatives
    //! \param[in] incyp access elements as yp[0], yp[incyp], yp[2*incyp],...
    //! \param[in] n     total number of points
    //!
    void build(
      real_type const x[],
      integer const   incx,
      real_type const y[],
      integer const   incy,
      real_type const yp[],
      integer const   incyp,
      integer         n );

    //!
    //! Build a spline.
    //!
    //! \param[in] x  vector of x-coordinates
    //! \param[in] y  vector of y-coordinates
    //! \param[in] yp vector of y'-coordinates
    //! \param[in] n  total number of points
    //!
    inline void build( real_type const x[], real_type const y[], real_type const yp[], integer const n )
    { this->build( x, 1, y, 1, yp, 1, n ); }

    //!
    //! Build a spline.
    //!
    //! \param[in] x  vector of x-coordinates
    //! \param[in] y  vector of y-coordinates
    //! \param[in] yp vector of y'-coordinates
    //!
    void build( vector<real_type> const & x, vector<real_type> const & y, vector<real_type> const & yp )
    {
      integer N = static_cast<integer>( x.size() );
      if ( N > static_cast<integer>( y.size() ) ) N = static_cast<integer>( y.size() );
      if ( N > static_cast<integer>( yp.size() ) ) N = static_cast<integer>( yp.size() );
      this->build( x.data(), 1, y.data(), 1, yp.data(), 1, N );
    }

    void reserve( integer npts ) override;

    ///@}

    void clear() override;

    integer  // order
    coeffs( real_type cfs[], real_type nodes[], bool transpose = false ) const override;

    [[nodiscard]] integer order() const override { return 4; }

    //!
    //! Monotonicity classification: -2 non-monotone data, -1 non-monotone spline,
    //! 0 monotone but not strictly, 1 strictly monotone (see check_cubic_spline_monotonicity).
    //!
    //! \return the monotonicity class (-2, -1, 0 or 1)
    //!
    [[nodiscard]] integer monotonicity() const { return check_cubic_spline_monotonicity( m_X, m_Y, m_Yp, m_npts ); }

    //!
    //! true only if the spline is strictly monotone (monotonicity() == 1).
    //!
    //! \return `true` if the spline is strictly monotone
    //!
    [[nodiscard]] bool is_monotone() const { return monotonicity() > 0; }

#ifdef SPLINES_BACK_COMPATIBILITY
    void                       copySpline( CubicSplineBase const & S ) { this->copy_spline( S ); }
    [[nodiscard]] integer      numPoints() const noexcept { return m_npts; }
    [[nodiscard]] real_type    xNode( integer i ) const noexcept { return m_X[i]; }
    [[nodiscard]] real_type    yNode( integer i ) const noexcept { return m_Y[i]; }
    [[nodiscard]] real_type    ypNode( integer i ) const noexcept { return this->yp_node( i ); }
    [[nodiscard]] real_type    xBegin() const noexcept { return m_X[0]; }
    [[nodiscard]] real_type    yBegin() const noexcept { return m_Y[0]; }
    [[nodiscard]] real_type    xEnd() const noexcept { return m_X[m_npts - 1]; }
    [[nodiscard]] real_type    yEnd() const noexcept { return m_Y[m_npts - 1]; }
    [[nodiscard]] real_type    xMin() const noexcept { return m_X[0]; }
    [[nodiscard]] real_type    xMax() const noexcept { return m_X[m_npts - 1]; }
    [[nodiscard]] real_type    yMin() const { return y_min(); }
    [[nodiscard]] real_type    yMax() const { return y_max(); }
#endif
  };

}  // namespace Splines
