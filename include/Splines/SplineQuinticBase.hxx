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
 |    ___        _       _   _      ____        _ _            ____
 |   / _ \ _   _(_)_ __ | |_(_) ___/ ___| _ __ | (_)_ __   ___| __ )  __ _ ___  ___
 |  | | | | | | | | '_ \| __| |/ __\___ \| '_ \| | | '_ \ / _ \  _ \ / _` / __|/ _ \
 |  | |_| | |_| | | | | | |_| | (__ ___) | |_) | | | | | |  __/ |_) | (_| \__ \  __/
 |   \__\_\\__,_|_|_| |_|\__|_|\___|____/| .__/|_|_|_| |_|\___|____/ \__,_|___/\___|
 |                                       |_|
\*/

#ifndef SPLINE_QUINTIC_BASE_HH
#define SPLINE_QUINTIC_BASE_HH

namespace Splines
{

  //!
  //! \brief Base class of the piecewise quintic splines.
  //!
  //! On each interval the spline is the quintic Hermite polynomial defined by
  //! the nodal values `Y`, first derivatives `Yp` and second derivatives `Ypp`.
  //!
  class QuinticSplineBase : public Spline
  {
  protected:
    Malloc_real     m_base_quintic;  //!< memory block holding `X`, `Y`, `Yp` and `Ypp`
    real_type *     m_Yp             = nullptr;  //!< first derivatives at the nodes
    real_type *     m_Ypp            = nullptr;  //!< second derivatives at the nodes
    bool            m_external_alloc = false;    //!< `true` if the arrays are externally allocated
    Spline_sub_type m_sub_type;                  //!< method used to estimate the nodal derivatives

  public:
    //!
    //! \name Constructors
    //!
    ///@{

    using Spline::build;

    //!
    //! Build an empty spline of `QuinticSplineBase` type
    //!
    //! \param[in] type the method used to estimate the nodal derivatives
    //! \param[in] name the name of the spline
    //!
    explicit QuinticSplineBase( Spline_sub_type type = Spline_sub_type::PCHIP, string_view name = "QuinticSplineBase" )
      : Spline( name ), m_base_quintic( std::format( "QuinticSplineBase[{}]", name ) ), m_sub_type( type )
    {
    }

    //!
    //! Spline destructor.
    //!
    ~QuinticSplineBase() override {}

    ///@}

    //!
    //! Build a copy of spline `S` (nodes, values, derivatives, sub-type and
    //! open/closed, bounded and extension flags).
    //!
    //! \param[in] S the spline to be copied
    //!
    void copy_spline( QuinticSplineBase const & S );

    //!
    //! \name Info
    //!
    ///@{

    //!
    //! Return the pointer of values of yp-nodes.
    //!
    //! \return pointer to the first derivatives at the nodes
    //!
    [[nodiscard]] real_type const * yp_nodes() const noexcept { return m_Yp; }

    //!
    //! Return the pointer of values of ypp-nodes.
    //!
    //! \return pointer to the second derivatives at the nodes
    //!
    [[nodiscard]] real_type const * ypp_nodes() const noexcept { return m_Ypp; }

    //!
    //! Return the i-th node of the spline (y' component).
    //!
    //! \param[in] i index of the node, `0 <= i < num_points()` (not checked)
    //! \return the first derivative at the i-th node
    //!
    [[nodiscard]] real_type yp_node( integer const i ) const noexcept { return m_Yp[i]; }

    //!
    //! Return the i-th node of the spline (y'' component).
    //!
    //! \param[in] i index of the node, `0 <= i < num_points()` (not checked)
    //! \return the second derivative at the i-th node
    //!
    [[nodiscard]] real_type ypp_node( integer const i ) const noexcept { return m_Ypp[i]; }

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
      std::vector<integer> &   i_min_pos,
      std::vector<real_type> & x_min_pos,
      std::vector<real_type> & y_min,
      std::vector<integer> &   i_max_pos,
      std::vector<real_type> & x_max_pos,
      std::vector<real_type> & y_max ) const override;

    //!
    //! Print spline coefficients.
    //!
    //! \param[in,out] s output stream
    //!
    void write_to_stream( std::ostream & s ) const override;

    //!
    //! Export the piecewise polynomials as CSV: header `x,a,b,c,d,e,f`, then one
    //! row per segment with the left node and the coefficients of
    //! \f$ (x-x_i)^k \f$, \f$ k=0,\ldots,5 \f$ (constant term first), and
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

    [[nodiscard]] SplineType1D type() const override
    {
      switch ( m_sub_type )
      {
        case Spline_sub_type::CUBIC: return SplineType1D::QUINTIC_CUBIC;
        case Spline_sub_type::AKIMA: return SplineType1D::QUINTIC_AKIMA;
        case Spline_sub_type::VANLEER: return SplineType1D::QUINTIC_VANLEER;
        case Spline_sub_type::PCHIP: return SplineType1D::QUINTIC_PCHIP;
        // The four cases above cover every enumerator, but the underlying
        // type can hold other values, so without this branch control can
        // reach the end of a function that must return (MSVC C4715).
        default: SPLINE_error( "Unknown Spline_sub_type value\n" );
      }
    }

    ///@}

    //!
    //! Change X-range of the spline: the nodes are linearly mapped onto `[xmin,xmax]`,
    //! the first and second nodal derivatives are divided by the scale factor
    //! and by its square, so that the shape of the spline is preserved.
    //! Requires `xmax > xmin` and at least two points (an error is raised otherwise).
    //!
    //! \param[in] xmin new first abscissa
    //! \param[in] xmax new last abscissa
    //!
    void set_range( real_type const xmin, real_type const xmax ) override;

    //!
    //! Use externally allocated memory for `n` points. The spline does not
    //! take ownership of the arrays, which must stay valid while the spline
    //! is in use; the spline is left empty.
    //!
    //! \param[in] n     number of points that the arrays can hold
    //! \param[in] p_x   array for the `x` coordinates
    //! \param[in] p_y   array for the `y` values
    //! \param[in] p_Yp  array for the first derivatives
    //! \param[in] p_Ypp array for the second derivatives
    //!
    void reserve_external( integer const n, real_type *& p_x, real_type *& p_y, real_type *& p_Yp, real_type *& p_Ypp )
    {
      if ( !m_external_alloc ) m_base_quintic.free();
      m_npts           = 0;
      m_npts_reserved  = n;
      m_external_alloc = true;
      m_X              = p_x;
      m_Y              = p_y;
      m_Yp             = p_Yp;
      m_Ypp            = p_Ypp;
      m_search.must_reset();
    }

    // --------------------------- VIRTUALS -----------------------------------

    //!
    //! \name Evaluation Aliases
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
    //! 4th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the 4th derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDDD( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_DDDD( res.first, res.second );
    }

    //!
    //! 5th derivative at `x`.
    //!
    //! \param[in] x abscissa
    //! \return the 5th derivative of the spline at `x`
    //!
    [[nodiscard]] real_type DDDDD( real_type const x ) const override
    {
      std::pair<integer, real_type> res( 0, x );
      m_search.find( res );
      return this->id_DDDDD( res.first, res.second );
    }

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

#ifdef AUTODIFF_SUPPORT
    //!
    //! \name Autodiff
    //!
    ///@{
    [[nodiscard]] autodiff::dual1st eval( autodiff::dual1st const & x ) const override;
    [[nodiscard]] autodiff::dual2nd eval( autodiff::dual2nd const & x ) const override;
    ///@}
#endif

    //!
    //! \name Evaluation when segment is known
    ///@{
    //!
    //! Evaluate spline on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the value of the spline on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_eval( integer const ni, real_type const x ) const override;
    //!
    //! First derivative on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the first derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_D( integer const ni, real_type const x ) const override;
    //!
    //! Second derivative on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the second derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DD( integer const ni, real_type const x ) const override;
    //!
    //! Third derivative on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the third derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDD( integer const ni, real_type const x ) const override;
    //!
    //! 4th derivative on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the 4th derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDDD( integer const ni, real_type const x ) const override;
    //!
    //! 5th derivative on a known segment.
    //!
    //! \param[in] ni index of the segment `[x_ni,x_{ni+1}]` used for the evaluation
    //! \param[in] x  abscissa
    //! \return the 5th derivative on segment `ni` at `x`
    //!
    [[nodiscard]] real_type id_DDDDD( integer const ni, real_type const x ) const override;
    ///@}

    //!
    //! Allocate memory for `npts` points (x, y, y', y''); the spline is
    //! emptied. External memory large enough is reused.
    //!
    //! \param[in] npts number of points
    //!
    void reserve( integer npts ) override
    {
      if ( m_external_alloc && npts <= m_npts_reserved )
      {
        // nothing to do!, already allocated
      }
      else
      {
        m_base_quintic.reallocate( 4 * npts );
        m_npts_reserved  = npts;
        m_external_alloc = false;
        m_X              = m_base_quintic( npts );
        m_Y              = m_base_quintic( npts );
        m_Yp             = m_base_quintic( npts );
        m_Ypp            = m_base_quintic( npts );
      }
      m_npts = 0;
    }

    void clear() override;

    //!
    //! Get the piecewise polynomials of the spline.
    //!
    //! On segment \f$ [x_i, x_{i+1}] \f$ the spline is
    //! \f$ \sum_{k=0}^{5} c_{i,k} (x - x_i)^k \f$.
    //! With `transpose == false` the coefficient \f$ c_{i,k} \f$ is stored in
    //! `cfs[i + k*nseg]` (column-major `nseg x 6` matrix); with
    //! `transpose == true` in `cfs[i*6 + k]`. The constant term comes first.
    //! Raises an error if the spline has less than two points.
    //!
    //! \param[out] cfs       coefficients, `6*nseg` entries
    //! \param[out] nodes     the `nseg+1` breakpoints
    //! \param[in]  transpose layout of the coefficients (see above)
    //! \return the order of the polynomials (6)
    //!
    integer  // order
    coeffs( real_type cfs[], real_type nodes[], bool transpose = false ) const override;

    [[nodiscard]] integer order() const override { return 6; }

    //!
    //! Monotonicity classification: -2 non-monotone data, -1 non-monotone spline,
    //! 0 monotone but not strictly, 1 strictly monotone (see check_quintic_spline_monotonicity).
    //!
    //! \return the monotonicity class (-2, -1, 0 or 1)
    //!
    [[nodiscard]] integer monotonicity() const { return check_quintic_spline_monotonicity( m_X, m_Y, m_Yp, m_Ypp, m_npts ); }

    //!
    //! true only if the spline is strictly monotone (monotonicity() == 1).
    //!
    //! \return `true` if the spline is strictly monotone
    //!
    [[nodiscard]] bool is_monotone() const { return monotonicity() > 0; }

#ifdef SPLINES_BACK_COMPATIBILITY
    void                    copySpline( QuinticSplineBase const & S ) { this->copy_spline( S ); }
    [[nodiscard]] real_type ypNode( integer i ) const noexcept { return this->yp_node( i ); }
    [[nodiscard]] real_type yppNode( integer i ) const noexcept { return this->ypp_node( i ); }
    void                    setRange( real_type xmin, real_type xmax ) { this->set_range( xmin, xmax ); }
#endif
  };

}  // namespace Splines

#endif

//
// EOF: SplineQuinticBase.hxx
//
