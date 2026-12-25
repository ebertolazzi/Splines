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

#ifndef SPLINE_SURF_HH
#define SPLINE_SURF_HH

namespace Splines
{

  /*\
   |   ____        _ _            ____              __
   |  / ___| _ __ | (_)_ __   ___/ ___| _   _ _ __ / _|
   |  \___ \| '_ \| | | '_ \ / _ \___ \| | | | '__| |_
   |   ___) | |_) | | | | | |  __/___) | |_| | |  |  _|
   |  |____/| .__/|_|_|_| |_|\___|____/ \__,_|_|  |_|
   |        |_|
  \*/

  //!
  //! \brief Abstract base class of the spline surfaces on rectangular grids.
  //!
  //! Spline Management Class: it stores the grid nodes `X`, `Y` and the values
  //! `Z`, handles the search of the patch containing `(x,y)` and defines the
  //! common evaluation interface.
  //!
  class SplineSurf
  {
  protected:
    //! Name of the spline, used in error messages.
    string const m_name;
    //! `true` if the surface is closed (periodic) along `x`.
    bool         m_x_closed     = false;
    //! `true` if the surface is closed (periodic) along `y`.
    bool         m_y_closed     = false;
    //! Extension flag along `x` (`false` when bounded); stored, not enforced by the interval search.
    bool         m_x_can_extend = true;
    //! Extension flag along `y` (`false` when bounded); stored, not enforced by the interval search.
    bool         m_y_can_extend = true;

    //! Number of nodes along `x`.
    integer m_nx = 0;
    //! Number of nodes along `y`.
    integer m_ny = 0;

    //! Pointer to the data of `mX` (read by the interval search), `nullptr` when empty.
    real_type * m_X_ptr = nullptr;
    //! Pointer to the data of `mY` (read by the interval search), `nullptr` when empty.
    real_type * m_Y_ptr = nullptr;
    //! Nodes along `x`, `m_nx` values.
    EigenVector mX;
    //! Nodes along `y`, `m_ny` values.
    EigenVector mY;
    //! Node values: `mZ(i,j)` is the value at `(mX(i),mY(j))`, size `m_nx` x `m_ny`.
    EigenMatrix mZ;

    //! Minimum of the node values.
    real_type m_Z_min = 0;
    //! Maximum of the node values.
    real_type m_Z_max = 0;

    //! Interval search over the `x` nodes.
    Utils::SearchInterval<real_type, integer> m_search_x;
    //! Interval search over the `y` nodes.
    Utils::SearchInterval<real_type, integer> m_search_y;

    //! Find the patch containing a point and the local offsets.
    //! Out of the grid the first/last patch is used along an open direction (extrapolation),
    //! the coordinate is wrapped along a closed one.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return the tuple `{ i, j, dx, dy, DX, DY }`: patch indices (`[x_i,x_{i+1}] x [y_j,y_{j+1}]`),
    //!         offsets `dx = x - x_i`, `dy = y - y_j` (after wrapping) and patch sizes
    //!         `DX = x_{i+1} - x_i`, `DY = y_{j+1} - y_j`
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    std::tuple<integer, integer, real_type, real_type, real_type, real_type> find_patch(
      real_type const x,
      real_type const y ) const
    {
      std::pair<integer, real_type> X( 0, x ), Y( 0, y );
      m_search_x.find( X );
      m_search_y.find( Y );

      integer const i = X.first;
      integer const j = Y.first;

      real_type const dx = X.second - mX.coeff( i );
      real_type const dy = Y.second - mY.coeff( j );

      // Assumo mX e mY siano i vettori Eigen corretti (ho uniformato m_X -> mX)
      real_type const DX = mX.coeff( i + 1 ) - mX.coeff( i );
      real_type const DY = mY.coeff( j + 1 ) - mY.coeff( j );

      return { i, j, dx, dy, DX, DY };
    }

    //! Writable reference to the node value `mZ(i,j)`.
    //!
    //! \param[in] i  node index along `x`
    //! \param[in] j  node index along `y`
    //! \return reference to the value at node `(i,j)`
    real_type & z_node_ref( integer const i, integer const j ) { return mZ.coeffRef( i, j ); }

    //! Copy the node values from a matrix and update the minimum and maximum.
    //! Only the leading `m_nx` x `m_ny` block (`m_ny` x `m_nx` if transposed) of `Z` is used.
    //!
    //! \param[in] Z          matrix of node values
    //! \param[in] transposed if `true` `Z` is stored transposed, i.e. `Z(j,i)` is the value at node `(i,j)`
    //! \throw Utils::Runtime_Error if `Z` is smaller than the grid
    void load_Z( RefMatrixC Z, bool transposed )
    {
      if ( transposed )
      {
        SPLINE_assert(
          Z.rows() >= m_ny && Z.cols() >= m_nx,
          "SplineSurf::load_Z( Z, transposed={} ) bad dimension found {} x {} expected {} x {}",
          transposed,
          Z.rows(),
          Z.cols(),
          m_ny,
          m_nx );
        for ( integer ix = 0; ix < m_nx; ++ix )
          for ( integer iy = 0; iy < m_ny; ++iy ) z_node_ref( ix, iy ) = Z( iy, ix );
        // only the used ny x nx block: Z may be larger than the grid
        m_Z_max = Z.topLeftCorner( m_ny, m_nx ).maxCoeff();
        m_Z_min = Z.topLeftCorner( m_ny, m_nx ).minCoeff();
      }
      else
      {
        SPLINE_assert(
          Z.rows() >= m_nx && Z.cols() >= m_ny,
          "SplineSurf::load_Z( Z, transposed={} ) bad dimension found {} x {} expected {} x {}",
          transposed,
          Z.rows(),
          Z.cols(),
          m_nx,
          m_ny );
        for ( integer ix = 0; ix < m_nx; ++ix )
          for ( integer iy = 0; iy < m_ny; ++iy ) z_node_ref( ix, iy ) = Z( ix, iy );
        // only the used nx x ny block: Z may be larger than the grid
        m_Z_max = Z.topLeftCorner( m_nx, m_ny ).maxCoeff();
        m_Z_min = Z.topLeftCorner( m_nx, m_ny ).minCoeff();
      }
    }

    //! Copy the node values from a raw array and update the minimum and maximum.
    //!
    //! \param[in] z               array of node values
    //! \param[in] ldZ             leading dimension of the stored matrix
    //! \param[in] fortran_storage if `true` stored by column, `Z(i,j) = z[i+j*ldZ]`,
    //!                            otherwise stored by row, `Z(i,j) = z[i*ldZ+j]`
    //! \param[in] transposed      if `true` the stored matrix is the transpose of `Z`
    //! \throw Utils::Runtime_Error if `ldZ` is too small
    void load_Z( real_type const z[], integer const ldZ, bool fortran_storage, bool transposed );

    //! Compute the spline data (nodal derivatives, coefficients) from the loaded nodes and values.
    virtual void make_spline() = 0;

    //! Compute the nodal derivatives with respect to `x`: each column of `Z`
    //! is interpolated by the 1D spline `S` built on `mX`.
    //!
    //! \param[in,out] S  1D spline used to estimate the derivatives
    //! \param[in]     Z  node values, `m_nx` x `m_ny`
    //! \param[out]    DX nodal derivatives \f$ \partial S/\partial x \f$, `m_nx` x `m_ny`
    void make_derivative_x( CubicSplineBase * S, RefMatrixC Z, RefMatrix DX )
    {
      for ( integer j = 0; j < m_ny; ++j )
      {
        S->build( mX, Z.col( j ) );
        for ( integer i = 0; i < m_nx; ++i ) DX( i, j ) = S->yp_node( i );
      }
    }

    //! Compute the nodal derivatives with respect to `y`: each row of `Z`
    //! is interpolated by the 1D spline `S` built on `mY`.
    //!
    //! \param[in,out] S  1D spline used to estimate the derivatives
    //! \param[in]     Z  node values, `m_nx` x `m_ny`
    //! \param[out]    DY nodal derivatives \f$ \partial S/\partial y \f$, `m_nx` x `m_ny`
    void make_derivative_y( CubicSplineBase * S, RefMatrixC Z, RefMatrix DY )
    {
      for ( integer i = 0; i < m_nx; ++i )
      {
        // `mY` and not `mX`: a row of Z runs along y, so the 1D spline that
        // produces the y-derivatives must be built on the y abscissas.  Built on
        // mX the derivatives came out scaled by the ratio of the two grid steps
        // -- 7620x on a Mach (step 0.2) by altitude (step 1524 m) table -- and
        // the surface oscillated by orders of magnitude between the nodes while
        // still interpolating them exactly.  Invisible whenever the two axes
        // happen to be similarly spaced, and `build(x,y)` takes min(|x|,|y|)
        // points, so with nx != ny it silently truncated or read past the end
        // instead of failing.  \see test19.
        S->build( mY, Z.row( i ) );
        for ( integer j = 0; j < m_ny; ++j ) DY( i, j ) = S->yp_node( j );
      }
    }

    //! Compute the nodal mixed derivatives: `DY` is differentiated along `x` and `DX`
    //! along `y` by the 1D spline `S`; the result is the `minmod` of the two estimates
    //! (zero if they have different signs).
    //!
    //! \param[in,out] S   1D spline used to estimate the derivatives
    //! \param[in]     DX  nodal derivatives with respect to `x`, `m_nx` x `m_ny`
    //! \param[in]     DY  nodal derivatives with respect to `y`, `m_nx` x `m_ny`
    //! \param[out]    DXY nodal mixed derivatives \f$ \partial^2 S/\partial x\partial y \f$, `m_nx` x `m_ny`
    void make_derivative_xy( CubicSplineBase * S, RefMatrixC DX, RefMatrixC DY, RefMatrix DXY )
    {
      auto minmod = []( real_type a, real_type b ) -> real_type
      {
        if ( a * b <= 0 ) return 0;
        if ( a > 0 ) return std::min( a, b );
        return std::max( a, b );
      };

      for ( integer j = 0; j < m_ny; ++j )
      {
        S->build( mX, DY.col( j ) );
        for ( integer i = 0; i < m_nx; ++i ) DXY( i, j ) = S->yp_node( i );
      }

      for ( integer i = 0; i < m_nx; ++i )
      {
        S->build( mY, DX.row( i ) );
        for ( integer j = 0; j < m_ny; ++j ) DXY( i, j ) = minmod( DXY( i, j ), S->yp_node( j ) );
      }
    }

    //! Resize nodes and values to `nx` x `ny` (the contents are not initialized).
    //!
    //! \param[in] nx  number of nodes along `x`
    //! \param[in] ny  number of nodes along `y`
    void resize( integer const nx, integer const ny );

  public:
    //! Copy construction is disabled.
    SplineSurf( SplineSurf const & )                   = delete;  // block copy constructor
    //! Copy assignment is disabled.
    SplineSurf const & operator=( SplineSurf const & ) = delete;  // block copy method

    //! Spline constructor
    //!
    //! \param[in] name name of the spline, used in error messages
    explicit SplineSurf( string_view name = "Spline" ) : m_name( name )
    {
      m_search_x.setup( &m_name, &m_nx, &m_X_ptr, &m_x_closed, &m_x_can_extend );
      m_search_y.setup( &m_name, &m_ny, &m_Y_ptr, &m_y_closed, &m_y_can_extend );
    }

    //!
    //! Spline destructor
    //!
    virtual ~SplineSurf() = default;

    //!
    //! \name Open/Close
    //!
    ///@{

    //! Return `true` if the surface is assumed closed in the `x` direction.
    //!
    //! \return `true` if closed in `x`
    [[nodiscard]] bool is_x_closed() const noexcept { return m_x_closed; }

    //!
    //! Setup the surface as closed in the `x` direction.
    //!
    void make_x_closed() { m_x_closed = true; }

    //!
    //! Setup the surface as open in the `x` direction.
    //!
    void make_x_opened() { m_x_closed = false; }

    //! Return `true` if the surface is assumed closed in the `y` direction.
    //!
    //! \return `true` if closed in `y`
    [[nodiscard]] bool is_y_closed() const noexcept { return m_y_closed; }

    //!
    //! Setup the surface as closed in the `y` direction.
    //!
    void make_y_closed() { m_y_closed = true; }

    //!
    //! Setup the surface as open in the `y` direction.
    //!
    void make_y_opened() { m_y_closed = false; }

    //! Return `true` if the parameter `x` is assumed bounded.
    //! If `false` the spline may be extrapolated for `x` values outside the range.
    //!
    //! \return `true` if bounded in `x`
    [[nodiscard]] bool is_x_bounded() const noexcept { return !m_x_can_extend; }

    //!
    //! Make the spline surface unbounded in the `x` direction.
    //!
    void make_x_unbounded() { m_x_can_extend = true; }

    //!
    //! Make the spline surface bounded in the `x` direction.
    //!
    void make_x_bounded() { m_x_can_extend = false; }

    //! Return `true` if the parameter `y` is assumed bounded.
    //! If `false` the spline may be extrapolated for `y` values outside the range.
    //!
    //! \return `true` if bounded in `y`
    [[nodiscard]] bool is_y_bounded() const noexcept { return !m_y_can_extend; }

    //!
    //! Make the spline surface unbounded in the `y` direction
    //!
    void make_y_unbounded() { m_y_can_extend = true; }

    //! Make the spline surface bounded in the `y` direction.
    void make_y_bounded() { m_y_can_extend = false; }

    ///@}

    //!
    //! Cancel the support points, empty the spline.
    //!
    void clear();

    //!
    //! \name Info
    //!
    ///@{

    //!
    //! \return string with the name of the spline
    //!
    [[nodiscard]] string_view name() const noexcept { return m_name; }

    //! Return the number of support points of the spline along x direction.
    //!
    //! \return number of nodes along `x`
    [[nodiscard]] integer num_point_x() const noexcept { return m_nx; }

    //! Return the number of support points of the spline along y direction.
    //!
    //! \return number of nodes along `y`
    [[nodiscard]] integer num_point_y() const noexcept { return m_ny; }

    //! Return the i-th node of the spline (x component).
    //!
    //! \param[in] i  node index, `0 <= i < num_point_x()`
    //! \return `x` coordinate of the i-th node
    [[nodiscard]] real_type x_node( integer const i ) const { return mX.coeff( i ); }

    //! Return the i-th node of the spline (y component).
    //!
    //! \param[in] i  node index, `0 <= i < num_point_y()`
    //! \return `y` coordinate of the i-th node
    [[nodiscard]] real_type y_node( integer const i ) const { return mY.coeff( i ); }

    //! Return the value of the spline at the node `(x_node(i),y_node(j))`.
    //!
    //! \param[in] i  node index along `x`, `0 <= i < num_point_x()`
    //! \param[in] j  node index along `y`, `0 <= j < num_point_y()`
    //! \return value at node `(i,j)`
    [[nodiscard]] real_type z_node( integer const i, integer const j ) const { return mZ.coeff( i, j ); }

    //! Return x-minimum spline value.
    //!
    //! \return first `x` node
    [[nodiscard]] real_type x_min() const { return mX.coeff( 0 ); }

    //! Return x-maximum spline value.
    //!
    //! \return last `x` node
    [[nodiscard]] real_type x_max() const { return mX.coeff( mX.size() - 1 ); }

    //! Return y-minimum spline value.
    //!
    //! \return first `y` node
    [[nodiscard]] real_type y_min() const { return mY.coeff( 0 ); }

    //! Return y-maximum spline value.
    //!
    //! \return last `y` node
    [[nodiscard]] real_type y_max() const { return mY.coeff( mY.size() - 1 ); }

    //! Return z-minimum spline value.
    //!
    //! \return minimum of the node values
    [[nodiscard]] real_type z_min() const noexcept { return m_Z_min; }

    //! Return z-maximum spline value.
    //!
    //! \return maximum of the node values
    [[nodiscard]] real_type z_max() const noexcept { return m_Z_max; }

    ///@}

    //!
    //! \name Build Spline
    //!
    ///@{


    ///
    /// Build the surface spline from generic coordinate/value accessors.
    ///
    /// The arguments `X`, `Y`, and `Z` must be callable objects.
    ///
    /// Required interface:
    /// - `X(ix)` returns the x-coordinate of node `ix`, for `0 <= ix < nx`
    /// - `Y(iy)` returns the y-coordinate of node `iy`, for `0 <= iy < ny`
    /// - `Z(ix, iy)` returns the scalar value associated with `X(ix), Y(iy)`
    ///
    /// The callable objects may be:
    /// - lambdas
    /// - functors
    /// - wrappers around vectors/matrices
    /// - any object accepted by `std::invoke`
    ///
    /// \tparam XFunc  callable type for x-coordinates
    /// \tparam YFunc  callable type for y-coordinates
    /// \tparam ZFunc  callable type for surface values
    ///
    /// \param X   accessor for x-coordinates
    /// \param Y   accessor for y-coordinates
    /// \param Z   accessor for surface values
    /// \param nx  number of grid points along the x-direction
    /// \param ny  number of grid points along the y-direction
    ///
    /// The template is constrained on the callable signatures, so that calls such as
    /// `build( x, y, z, fortran_storage, transposed )` with (non const) `std::vector`
    /// arguments select the vector overload instead of this one.
    template <typename XFunc, typename YFunc, typename ZFunc>
      requires(
        std::is_invocable_r_v<real_type, XFunc, integer> && std::is_invocable_r_v<real_type, YFunc, integer> &&
        std::is_invocable_r_v<real_type, ZFunc, integer, integer> )
    void build( XFunc && X, YFunc && Y, ZFunc && Z, integer const nx, integer const ny )
    {
      resize( nx, ny );

      for ( integer i = 0; i < nx; ++i ) { mX.coeffRef( i ) = std::invoke( std::forward<XFunc>( X ), i ); }

      for ( integer j = 0; j < ny; ++j ) { mY.coeffRef( j ) = std::invoke( std::forward<YFunc>( Y ), j ); }

      for ( integer ix = 0; ix < m_nx; ++ix )
      {
        for ( integer iy = 0; iy < m_ny; ++iy )
        {
          z_node_ref( ix, iy ) = std::invoke( std::forward<ZFunc>( Z ), ix, iy );
        }
      }

      make_spline();
    }

    //!
    //! Build surface spline
    //!
    //! \param x               vector of `x`-coordinates
    //! \param incx            access elements as `x[0]`, `x[incx]`, `x[2*incx]`,...
    //! \param y               vector of `y`-coordinates
    //! \param incy            access elements as `y[0]`, `y[incy]`, `y[2*incy]`,...
    //! \param z               matrix of `z`-values. Elements are stored
    //!                        by row Z(i,j) = z[i*ny+j] as C-matrix
    //! \param ldZ             leading dimension of `z`
    //! \param nx              number of points in `x` direction
    //! \param ny              number of points in `y` direction
    //! \param fortran_storage if true elements are stored by column
    //!                        i.e. Z(i,j) = z[i+j*nx] as Fortran-matrix
    //! \param transposed      if true matrix Z is stored transposed
    //!
    void build(
      real_type const x[],
      integer const   incx,
      real_type const y[],
      integer const   incy,
      real_type const z[],
      integer const   ldZ,
      integer const   nx,
      integer const   ny,
      bool            fortran_storage = false,
      bool            transposed      = false );

    //!
    //! Build surface spline
    //!
    //! \param x               vector of `x`-coordinates
    //! \param y               vector of `y`-coordinates
    //! \param z               matrix of `z`-values. Elements are stored
    //!                        by row Z(i,j) = z[i*ny+j] as C-matrix
    //! \param nx              number of points in `x` direction
    //! \param ny              number of points in `y` direction
    //! \param fortran_storage if true elements are stored by column
    //!                        i.e. Z(i,j) = z[i+j*nx] as Fortran-matrix
    //! \param transposed      if true matrix Z is stored transposed
    //!
    void build(
      real_type const x[],
      real_type const y[],
      real_type const z[],
      integer const   nx,
      integer const   ny,
      bool            fortran_storage = false,
      bool            transposed      = false )
    {
      // Stored map is nx x ny, or ny x nx when transposed: the leading dimension is
      // its row count for Fortran storage and its column count for C storage.
      integer ldZ = ( fortran_storage != transposed ) ? nx : ny;
      build( x, 1, y, 1, z, ldZ, nx, ny, fortran_storage, transposed );
    }

    //!
    //! Build surface spline
    //!
    //! \param x               vector of x-coordinates, nx = x.size()
    //! \param y               vector of y-coordinates, ny = y.size()
    //! \param Z               matrix of z-values. Elements are stored
    //!                        by row Z(i,j) = z[i*ny+j] as C-matrix
    //! \param transposed      if true matrix Z is stored transposed
    //!
    void build( RefVectorC x, RefVectorC y, RefMatrixC Z, bool const transposed )
    {
      // Eigen's Index is 64 bit also where `integer` is 32 bit: the sizes here
      // are spline dimensions, so the cast is explicit rather than implicit.
      resize( static_cast<integer>(x.size()), static_cast<integer>(y.size()) );
      mX = x;
      mY = y;
      load_Z( Z, transposed );
      make_spline();
    }

    //!
    //! Build surface spline
    //!
    //! \param x               vector of x-coordinates, nx = x.size()
    //! \param y               vector of y-coordinates, ny = y.size()
    //! \param z               matrix of z-values. Elements are stored
    //!                        by row Z(i,j) = z[i*ny+j] as C-matrix
    //! \param fortran_storage if true elements are stored by column
    //!                        i.e. Z(i,j) = z[i+j*nx] as Fortran-matrix
    //! \param transposed      if true matrix Z is stored transposed
    //!
    void build(
      vector<real_type> const & x,
      vector<real_type> const & y,
      vector<real_type> const & z,
      bool                      fortran_storage = false,
      bool                      transposed      = false )
    {
      integer nx  = static_cast<integer>( x.size() );
      integer ny  = static_cast<integer>( y.size() );
      size_t  nz  = static_cast<size_t>( nx ) * static_cast<size_t>( ny );
      SPLINE_assert(
        z.size() == nz,
        "SplineSurf::build( x, y, z, ... ) bad z size found {} expected {} = {} x {}",
        z.size(),
        nz,
        nx,
        ny );
      // Stored map is nx x ny, or ny x nx when transposed: the leading dimension is
      // its row count for Fortran storage and its column count for C storage.
      integer ldZ = ( fortran_storage != transposed ) ? nx : ny;
      build( x.data(), 1, y.data(), 1, z.data(), ldZ, nx, ny, fortran_storage, transposed );
    }

    //! Build surface spline with nodes `x_i = i`, `y_j = j`.
    //!
    //! \param[in] z               matrix of `z`-values. Elements are stored
    //!                            by row Z(i,j) = z[i*ldZ+j] as C-matrix
    //! \param[in] ldZ             leading dimension of `z`: at least `ny` for C-storage
    //!                            and at least `nx` for Fortran storage (swapped if `transposed`)
    //! \param[in] nx              number of points in `x` direction
    //! \param[in] ny              number of points in `y` direction
    //! \param[in] fortran_storage if true elements are stored by column
    //!                            i.e. Z(i,j) = z[i+j*ldZ] as Fortran-matrix
    //! \param[in] transposed      if true matrix Z is stored transposed
    //! \throw Utils::Runtime_Error if `ldZ` is too small
    void build(
      real_type const z[],
      integer         ldZ,
      integer         nx,
      integer         ny,
      bool            fortran_storage = false,
      bool            transposed      = false );

    //!
    //! Build surface spline
    //!
    //! \param z               matrix of z-values. Elements are stored
    //!                        by row Z(i,j) = z[i*ny+j] as C-matrix.
    //!                        ldZ leading dimension of the matrix is ny for C-storage
    //!                        and nx for Fortran storage.
    //! \param nx              x-dimension
    //! \param ny              y-dimension
    //! \param fortran_storage if true elements are stored by column
    //!                        i.e. Z(i,j) = z[i+j*nx] as Fortran-matrix
    //! \param transposed      if true matrix Z is stored transposed
    //!
    void build(
      vector<real_type> const & z,
      integer const             nx,
      integer const             ny,
      bool                      fortran_storage = false,
      bool                      transposed      = false )
    {
      size_t nz = static_cast<size_t>( nx ) * static_cast<size_t>( ny );
      SPLINE_assert(
        z.size() == nz,
        "SplineSurf::build( z, nx, ny, ... ) bad z size found {} expected {} = {} x {}",
        z.size(),
        nz,
        nx,
        ny );
      // Stored map is nx x ny, or ny x nx when transposed: the leading dimension is
      // its row count for Fortran storage and its column count for C storage.
      integer ldZ = ( fortran_storage != transposed ) ? nx : ny;
      this->build( z.data(), ldZ, nx, ny, fortran_storage, transposed );
    }

    //! Build spline using data in `gc`.
    //! The container must contain the fields `xdata`, `ydata` and `zdata`
    //! (vectors for `xdata`, `ydata`; matrix, nested vector or flat vector of `nx*ny` values for `zdata`)
    //! and may contain the booleans `fortran_storage` and `transposed`.
    //!
    //! \param[in] gc  container with the spline data
    //! \throw Utils::Runtime_Error if a field is missing or has the wrong size or type
    void setup( GenericContainer const & gc );

    //! Setup a spline using a `GenericContainer` read from file.
    //! The format is deduced from the extension of the file:
    //! `.json`, `.yaml` or `.yml`, `.toml`.
    //!
    //! \param[in] file_name name of the file with the data
    //! \throw Utils::Runtime_Error if the file cannot be read or the data are not valid
    void setup( string const & file_name )
    {
      GenericContainer gc;
      SPLINE_assert( gc.from_file( file_name ), "Spline::setup( '{}' ) failed to read\n", file_name );
      setup( gc );
    }

    //! Build a spline using data in `GenericContainer`, same as `setup(gc)`.
    //!
    //! \param[in] gc  container with the spline data
    void build( GenericContainer const & gc ) { setup( gc ); }

    //! Build a spline using data in a file, same as `setup(file_name)`.
    //!
    //! \param[in] file_name name of the file with the data
    void build( string const & file_name ) { setup( file_name ); }

    ///@}

    //!
    //! \name Evaluate
    //!
    ///@{

    //! Evaluate spline value at point \f$ (x,y) \f$.
    //!
    //! Out of the grid the first/last patch is extrapolated along an open direction,
    //! the point is wrapped along a closed one.
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return value of the spline \f$ S(x,y) \f$
    [[nodiscard]] virtual real_type eval( real_type const x, real_type const y ) const = 0;

#ifdef AUTODIFF_SUPPORT
    // Metodi base per dual1st e dual2nd
    //! Evaluate the spline at a point with first order dual coordinates (forward mode autodiff).
    //!
    //! \param[in] x  first coordinate, dual number
    //! \param[in] y  second coordinate, dual number
    //! \return \f$ S(x,y) \f$ as a first order dual number (chain rule applied)
    [[nodiscard]] virtual autodiff::dual1st eval( autodiff::dual1st const & x, autodiff::dual1st const & y ) const = 0;
    //! Evaluate the spline at a point with second order dual coordinates.
    //!
    //! \param[in] x  first coordinate, second order dual number
    //! \param[in] y  second coordinate, second order dual number
    //! \return \f$ S(x,y) \f$ as a second order dual number
    [[nodiscard]] virtual autodiff::dual2nd eval( autodiff::dual2nd const & x, autodiff::dual2nd const & y ) const = 0;

    //! Evaluate the spline at coordinates of mixed type.
    //!
    //! If both coordinates are arithmetic they are promoted to `real_type`;
    //! otherwise both are promoted to the dual type of highest order
    //! among `T1` and `T2` (`dual1st` or `dual2nd`).
    //!
    //! \param[in] x  first coordinate
    //! \param[in] y  second coordinate
    //! \return \f$ S(x,y) \f$, of type `real_type` or a dual number
    // Template per due parametri (x, y) - per SplineSurf
    // Promuove automaticamente a double, dual1st o dual2nd in base ai tipi di input
    template <typename T1, typename T2> [[nodiscard]] auto eval( T1 const & x, T2 const & y ) const
    {
      if constexpr ( std::is_arithmetic<T1>::value && std::is_arithmetic<T2>::value )
      {
        // Entrambi numerici: ritorna real_type
        return eval( static_cast<real_type>( x ), static_cast<real_type>( y ) );
      }
      else
      {
        // Almeno uno è duale: determina il tipo duale appropriato
        constexpr int order1    = std::is_arithmetic<T1>::value ? 0 : autodiff::detail::DualOrder<T1>::value;
        constexpr int order2    = std::is_arithmetic<T2>::value ? 0 : autodiff::detail::DualOrder<T2>::value;
        constexpr int max_order = ( order1 > order2 ) ? order1 : order2;

        if constexpr ( max_order == 1 )
        {
          // Promuovi a dual1st
          autodiff::dual1st X = std::is_arithmetic<T1>::value ? autodiff::dual1st{ static_cast<real_type>( x ) }
                                                              : autodiff::dual1st{ x };
          autodiff::dual1st Y = std::is_arithmetic<T2>::value ? autodiff::dual1st{ static_cast<real_type>( y ) }
                                                              : autodiff::dual1st{ y };
          return eval( X, Y );
        }
        else
        {
          // Promuovi a dual2nd
          autodiff::dual2nd X = std::is_arithmetic<T1>::value ? autodiff::dual2nd{ static_cast<real_type>( x ) }
                                                              : autodiff::dual2nd{ x };
          autodiff::dual2nd Y = std::is_arithmetic<T2>::value ? autodiff::dual2nd{ static_cast<real_type>( y ) }
                                                              : autodiff::dual2nd{ y };
          return eval( X, Y );
        }
      }
    }

    // Operator() per due parametri
    //! Alias for eval( T1 const &, T2 const & ) const.
    //!
    //! \param[in] x  first coordinate
    //! \param[in] y  second coordinate
    //! \return \f$ S(x,y) \f$
    template <typename T1, typename T2>
    [[nodiscard]] auto operator()( T1 const & x, T2 const & y ) const -> decltype( eval( x, y ) )
    { return this->eval( x, y ); }
#endif

    //! Value and first derivatives at point \f$ (x,y) \f$:
    //!
    //! - d[0] value of the spline \f$ S(x,y) \f$
    //! - d[1] derivative respect to \f$ x \f$ of the spline: \f$ S_x(x,y) \f$
    //! - d[2] derivative respect to \f$ y \f$ of the spline: \f$ S_y(x,y) \f$
    //!
    //! \param[in]  x  first coordinate of the point
    //! \param[in]  y  second coordinate of the point
    //! \param[out] d  array receiving the three values
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    virtual void D( real_type const x, real_type const y, std::span<real_type,3> d ) const = 0;

    //! First derivatives respect to \f$ x \f$ at point \f$ (x,y) \f$
    //! of the spline: \f$ S_x(x,y) \f$.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_x(x,y) \f$
    [[nodiscard]] virtual real_type Dx( real_type const x, real_type const y ) const = 0;

    //! First derivatives respect to \f$ y \f$ at point \f$ (x,y) \f$
    //! of the spline: \f$ S_y(x,y) \f$.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_y(x,y) \f$
    [[nodiscard]] virtual real_type Dy( real_type const x, real_type const y ) const = 0;

    //! Value, first and second derivatives at point \f$ (x,y) \f$:
    //!
    //! - dd[0] value of the spline \f$ S(x,y) \f$
    //! - dd[1] derivative respect to \f$ x \f$ of the spline: \f$ S_x(x,y) \f$
    //! - dd[2] derivative respect to \f$ y \f$ of the spline: \f$ S_y(x,y) \f$
    //! - dd[3] second derivative respect to \f$ x \f$ of the spline: \f$ S_{xx}(x,y) \f$
    //! - dd[4] mixed second derivative: \f$ S_{xy}(x,y) \f$
    //! - dd[5] second derivative respect to \f$ y \f$ of the spline: \f$ S_{yy}(x,y) \f$
    //!
    //! \param[in]  x  first coordinate of the point
    //! \param[in]  y  second coordinate of the point
    //! \param[out] dd array receiving the six values
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    virtual void DD( real_type const x, real_type const y, std::span<real_type,6> dd ) const = 0;

    //! Second derivatives respect to \f$ x \f$ at point \f$ (x,y) \f$
    //! of the spline: \f$ S_{xx}(x,y) \f$.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{xx}(x,y) \f$
    [[nodiscard]] virtual real_type Dxx( real_type const x, real_type const y ) const = 0;

    //! Mixed second derivatives: \f$ S_{xy}(x,y) \f$.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{xy}(x,y) \f$
    [[nodiscard]] virtual real_type Dxy( real_type const x, real_type const y ) const = 0;

    //! Second derivatives respect to \f$ y \f$ at point \f$ (x,y) \f$
    //! of the spline: \f$ S_{yy}(x,y) \f$.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{yy}(x,y) \f$
    [[nodiscard]] virtual real_type Dyy( real_type const x, real_type const y ) const = 0;

    //! Evaluate spline value at point \f$ (x,y) \f$, same as `eval(x,y)`.
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return value of the spline \f$ S(x,y) \f$
    [[nodiscard]] real_type operator()( real_type const x, real_type const y ) const { return this->eval( x, y ); }

    //! Alias for `Dx(x,y)`
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_x(x,y) \f$
    [[nodiscard]] real_type eval_D_1( real_type const x, real_type const y ) const { return this->Dx( x, y ); }

    //! Alias for `Dy(x,y)`
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_y(x,y) \f$
    [[nodiscard]] real_type eval_D_2( real_type const x, real_type const y ) const { return this->Dy( x, y ); }

    //! Alias for `Dxx(x,y)`
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{xx}(x,y) \f$
    [[nodiscard]] real_type eval_D_1_1( real_type const x, real_type const y ) const { return this->Dxx( x, y ); }

    //! Alias for `Dxy(x,y)`
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{xy}(x,y) \f$
    [[nodiscard]] real_type eval_D_1_2( real_type const x, real_type const y ) const { return this->Dxy( x, y ); }

    //! Alias for `Dyy(x,y)`
    //!
    //! \param[in] x  first coordinate of the point
    //! \param[in] y  second coordinate of the point
    //! \return \f$ S_{yy}(x,y) \f$
    [[nodiscard]] real_type eval_D_2_2( real_type const x, real_type const y ) const { return this->Dyy( x, y ); }

    ///@}

    //! Print spline coefficients.
    //!
    //! \param[in,out] s  output stream
    virtual void write_to_stream( ostream_type & s ) const = 0;

    //! Return spline type as a string pointer.
    //!
    //! \return null terminated name of the spline type
    [[nodiscard]] virtual char const * type_name() const = 0;

    //! String information of the kind and order of the spline
    //!
    //! \return string with the name and the type of the spline
    [[nodiscard]] virtual string info() const { return std::format( "Bivariate spline [{}] of type = {}", name(), type_name() ); }

    //! Print information of the kind and order of the spline
    //!
    //! \param[in,out] stream  output stream
    void info( ostream_type & stream ) const { stream << this->info() << '\n'; }

    //! Print stored data x, y, and matrix z.
    //!
    //! \param[in,out] s  output stream
    void dump_data( ostream_type & s ) const
    {
      s << "X = [ " << x_node( 0 );
      for ( integer i = 1; i < m_nx; ++i ) s << ", " << x_node( i );
      s << " ]\nY = [ " << y_node( 0 );
      for ( integer j = 1; j < m_ny; ++j ) s << ", " << y_node( j );
      s << " ]\nZ = [\n";
      for ( integer j = 0; j < m_ny; ++j )
      {
        s << "  [ " << z_node( 0, j );
        for ( integer i = 1; i < m_nx; ++i ) s << ", " << z_node( i, j );
        s << " ]\n";
      }
      s << "\n];\n";
    }

#ifdef SPLINES_BACK_COMPATIBILITY
    [[nodiscard]] integer   numPointX() const noexcept { return m_nx; }
    [[nodiscard]] integer   numPointY() const noexcept { return m_ny; }
    [[nodiscard]] real_type xNode( integer i ) const { return m_X[i]; }
    [[nodiscard]] real_type yNode( integer i ) const { return m_Y[i]; }
    [[nodiscard]] real_type zNode( integer i, integer j ) const { return z_node( i, j ); }
    [[nodiscard]] real_type xMin() const { return this->x_min(); }
    [[nodiscard]] real_type xMax() const { return this->x_max(); }
    [[nodiscard]] real_type yMin() const { return this->y_min(); }
    [[nodiscard]] real_type yMax() const { return this->y_max(); }
    [[nodiscard]] real_type zMin() const noexcept { return m_Z_min; }
    [[nodiscard]] real_type zMax() const noexcept { return m_Z_max; }
    void                    writeToStream( ostream_type & s ) const { write_to_stream( s ); }
#endif
  };

}  // namespace Splines

#endif

// EOF: SplineSurf.hxx
