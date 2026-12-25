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

#ifndef SPLINES2D_HXX
#define SPLINES2D_HXX

namespace Splines
{

  /*\
   |   ____        _ _            ____  ____
   |  / ___| _ __ | (_)_ __   ___|___ \|  _ \
   |  \___ \| '_ \| | | '_ \ / _ \ __) | | | |
   |   ___) | |_) | | | | | |  __// __/| |_| |
   |  |____/| .__/|_|_|_| |_|\___|_____|____/
   |        |_|
  \*/

  //!
  //! \class Spline2D
  //! \brief A wrapper class for 2D spline surfaces (bilinear, bicubic, biquintic, etc.)
  //!
  //! This class provides a unified interface for various types of 2D spline surfaces.
  //! It manages the construction, evaluation, and querying of spline surfaces defined
  //! over a rectangular grid in the x-y plane.
  //!
  //! The surface is defined by:
  //!   - A set of nodal points (x_i, y_j) forming a rectangular grid.
  //!   - A matrix of z-values Z(i,j) defined at each grid point.
  //!
  //! The Z matrix can be stored in different memory layouts (row-major or column-major)
  //! and can optionally be transposed. See the build() methods for detailed storage descriptions.
  //!
  class Spline2D final
  {
  protected:
    std::string                  m_name;        ///< Name identifier for the spline surface
    std::unique_ptr<SplineSurf>  m_spline_2D;   ///< Owns the actual spline implementation

    //! \brief Internal method to create a new spline of the specified type
    //! \param[in] tp The type of spline surface to create (e.g., bilinear, bicubic, biquintic)
    void new_spline( SplineType2D tp )
    {
      // keep the closed/bounded flags of the surface being replaced
      bool const had = m_spline_2D != nullptr;
      bool const xc  = had && m_spline_2D->is_x_closed();
      bool const yc  = had && m_spline_2D->is_y_closed();
      bool const xb  = !had || m_spline_2D->is_x_bounded();
      bool const yb  = !had || m_spline_2D->is_y_bounded();
      new_spline_impl( tp );
      if ( had )
      {
        if ( xc ) m_spline_2D->make_x_closed();
        if ( yc ) m_spline_2D->make_y_closed();
        if ( xb ) m_spline_2D->make_x_bounded(); else m_spline_2D->make_x_unbounded();
        if ( yb ) m_spline_2D->make_y_bounded(); else m_spline_2D->make_y_unbounded();
      }
    }

    //! \brief Replace the owned implementation with a new, empty spline of the given type.
    //! \param[in] tp The type of spline surface to create (e.g., bilinear, bicubic, biquintic)
    void new_spline_impl( SplineType2D tp )
    {
      switch ( tp )
      {
        case SplineType2D::BILINEAR: m_spline_2D = std::make_unique<BilinearSpline>( m_name ); break;
        case SplineType2D::BICUBIC_CUBIC: m_spline_2D = std::make_unique<BiCubicSpline>( Spline_sub_type::CUBIC, m_name ); break;
        case SplineType2D::BICUBIC_AKIMA: m_spline_2D = std::make_unique<BiCubicSpline>( Spline_sub_type::AKIMA, m_name ); break;
        case SplineType2D::BICUBIC_VANLEER: m_spline_2D = std::make_unique<BiCubicSpline>( Spline_sub_type::VANLEER, m_name ); break;
        case SplineType2D::BICUBIC_PCHIP: m_spline_2D = std::make_unique<BiCubicSpline>( Spline_sub_type::PCHIP, m_name ); break;
        case SplineType2D::BIQUINTIC_CUBIC: m_spline_2D = std::make_unique<BiQuinticSpline>( Spline_sub_type::CUBIC, m_name ); break;
        case SplineType2D::BIQUINTIC_AKIMA: m_spline_2D = std::make_unique<BiQuinticSpline>( Spline_sub_type::AKIMA, m_name ); break;
        case SplineType2D::BIQUINTIC_VANLEER:
          m_spline_2D = std::make_unique<BiQuinticSpline>( Spline_sub_type::VANLEER, m_name );
          break;
        case SplineType2D::BIQUINTIC_PCHIP: m_spline_2D = std::make_unique<BiQuinticSpline>( Spline_sub_type::PCHIP, m_name ); break;
      }
    }

    //! \brief Access to the implementation, with a clear error if the surface was never built
    //! \return reference to the owned spline surface
    //! \throw Utils::Runtime_Error if the surface was never built
    [[nodiscard]] SplineSurf & impl()
    {
      SPLINE_assert( m_spline_2D != nullptr, "Spline2D[{}]: surface not built yet (call build() or setup() first)\n", m_name );
      return *m_spline_2D;
    }

    //! \brief Access to the implementation (const), with a clear error if the surface was never built
    //! \return const reference to the owned spline surface
    //! \throw Utils::Runtime_Error if the surface was never built
    [[nodiscard]] SplineSurf const & impl() const
    {
      SPLINE_assert( m_spline_2D != nullptr, "Spline2D[{}]: surface not built yet (call build() or setup() first)\n", m_name );
      return *m_spline_2D;
    }

  public:
    //! \name Constructors and Destructor
    ///@{

    //! Copy construction is disabled.
    Spline2D( Spline2D const & )                   = delete;
    //! Copy assignment is disabled.
    Spline2D const & operator=( Spline2D const & ) = delete;

    //! \brief Move constructor.
    Spline2D( Spline2D && )             = default;
    //! \brief Move assignment.
    //! \return reference to this object
    Spline2D & operator=( Spline2D && ) = default;

    //! \brief Constructs an empty spline surface with the given name.
    //! \param[in] name Optional name identifier for the spline (default: "Spline2D")
    explicit Spline2D( string_view name = "Spline2D" ) : m_name( name ) {}

    //! \brief Destructor. The owned spline implementation is freed automatically.
    ~Spline2D() = default;

    ///@}

    //! \name Open/Close/Boundary Conditions
    //! Methods to control periodicity and extrapolation behavior.
    ///@{

    //! \brief Returns true if the surface is closed (periodic) in the x-direction.
    //! \return `true` if closed in `x`
    [[nodiscard]] bool is_x_closed() const { return impl().is_x_closed(); }

    //! \brief Makes the surface closed (periodic) in the x-direction.
    void make_x_closed() { impl().make_x_closed(); }

    //! \brief Makes the surface open (non‑periodic) in the x‑direction.
    void make_x_opened() { impl().make_x_opened(); }

    //! \brief Returns true if the surface is closed (periodic) in the y-direction.
    //! \return `true` if closed in `y`
    [[nodiscard]] bool is_y_closed() const { return impl().is_y_closed(); }

    //! \brief Makes the surface closed (periodic) in the y-direction.
    void make_y_closed() { impl().make_y_closed(); }

    //! \brief Makes the surface open (non‑periodic) in the y‑direction.
    void make_y_opened() { impl().make_y_opened(); }

    //! \brief Returns true if x-values are bounded.
    //! If false, the spline may be extrapolated for x outside the defined range.
    //! \return `true` if bounded in `x`
    [[nodiscard]] bool is_x_bounded() const { return impl().is_x_bounded(); }

    //! \brief Marks the surface as unbounded (extrapolation allowed) in the x-direction.
    void make_x_unbounded() { impl().make_x_unbounded(); }

    //! \brief Marks the surface as bounded in the x-direction.
    void make_x_bounded() { impl().make_x_bounded(); }

    //! \brief Returns true if y-values are bounded.
    //! If false, the spline may be extrapolated for y outside the defined range.
    //! \return `true` if bounded in `y`
    [[nodiscard]] bool is_y_bounded() const { return impl().is_y_bounded(); }

    //! \brief Marks the surface as unbounded (extrapolation allowed) in the y-direction.
    void make_y_unbounded() { impl().make_y_unbounded(); }

    //! \brief Marks the surface as bounded in the y-direction.
    void make_y_bounded() { impl().make_y_bounded(); }

    ///@}

    //! \name Information and Accessors
    //! Methods to query spline properties and nodal data.
    ///@{

    //! \brief Returns the name of the spline surface.
    //! \return name of the surface
    [[nodiscard]] string_view name() const { return m_name; }

    //! \brief Returns the number of grid points in the x-direction.
    //! \return number of nodes along `x`
    [[nodiscard]] integer num_point_x() const { return impl().num_point_x(); }

    //! \brief Returns the number of grid points in the y-direction.
    //! \return number of nodes along `y`
    [[nodiscard]] integer num_point_y() const { return impl().num_point_y(); }

    //! \brief Returns the x-coordinate of the i-th grid node.
    //! \param[in] i Index of the node in the x-direction (0-based).
    //! \return `x` coordinate of the node
    [[nodiscard]] real_type x_node( integer const i ) const { return impl().x_node( i ); }

    //! \brief Returns the y-coordinate of the i-th grid node.
    //! \param[in] i Index of the node in the y-direction (0-based).
    //! \return `y` coordinate of the node
    [[nodiscard]] real_type y_node( integer const i ) const { return impl().y_node( i ); }

    //! \brief Returns the z-value at grid node (i, j).
    //! \param[in] i Index in the x-direction (0-based).
    //! \param[in] j Index in the y-direction (0-based).
    //! \return value at node `(i,j)`
    [[nodiscard]] real_type z_node( integer const i, integer const j ) const { return impl().z_node( i, j ); }

    ///@}

    //! \brief Clears all support points, leaving the spline empty.
    void clear() { impl().clear(); }

    //! \name Bounding Box Queries
    //! Methods to get the min/max ranges of the spline domain and values.
    ///@{

    //! \brief Minimum x-coordinate of the spline domain.
    //! \return first `x` node
    [[nodiscard]] real_type x_min() const { return impl().x_min(); }

    //! \brief Maximum x-coordinate of the spline domain.
    //! \return last `x` node
    [[nodiscard]] real_type x_max() const { return impl().x_max(); }

    //! \brief Minimum y-coordinate of the spline domain.
    //! \return first `y` node
    [[nodiscard]] real_type y_min() const { return impl().y_min(); }

    //! \brief Maximum y-coordinate of the spline domain.
    //! \return last `y` node
    [[nodiscard]] real_type y_max() const { return impl().y_max(); }

    //! \brief Minimum z-value over all grid points.
    //! \return minimum of the node values
    [[nodiscard]] real_type z_min() const { return impl().z_min(); }

    //! \brief Maximum z-value over all grid points.
    //! \return maximum of the node values
    [[nodiscard]] real_type z_max() const { return impl().z_max(); }

    ///@}

    //! \name Construction Methods
    //! Methods to build the spline surface from data.
    //! The Z matrix can be stored in several layouts:
    //!   - Row‑major (C style): Z(i,j) = z[i * ny + j] with ldZ = ny.
    //!   - Column‑major (Fortran style): Z(i,j) = z[i + j * nx] with ldZ = nx.
    //!   - Transposed: swaps the roles of rows and columns.
    //! See each overload for specific parameter descriptions.
    ///@{

    //! \brief Builds a spline surface from raw arrays.
    //!
    //! \param[in] tp              Type of spline surface (e.g., bilinear, bicubic).
    //! \param[in] x               Array of x-coordinates (length nx).
    //! \param[in] incx            Stride between consecutive x elements (typically 1).
    //! \param[in] y               Array of y-coordinates (length ny).
    //! \param[in] incy            Stride between consecutive y elements (typically 1).
    //! \param[in] z               Flat array containing the matrix of z‑values.
    //! \param[in] ldZ             Leading dimension of the Z matrix in memory.
    //!                            For C storage (row‑major), ldZ is the number of columns (ny).
    //!                            For Fortran storage (column‑major), ldZ is the number of rows (nx).
    //! \param[in] nx              Number of grid points in the x‑direction.
    //! \param[in] ny              Number of grid points in the y‑direction.
    //! \param[in] fortran_storage If true, z is stored column‑major (Fortran style).
    //!                            If false, z is stored row‑major (C style).
    //! \param[in] transposed      If true, the Z matrix is stored transposed.
    //!                            When transposed, the indexing changes:
    //!                            - C storage: Z(i,j) = z[j * ldZ + i] (with ldZ = nx).
    //!                            - Fortran storage: Z(i,j) = z[j + i * ldZ] (with ldZ = ny).
    //!
    //! Example (C storage, not transposed):
    //!   Given nx=3, ny=2, ldZ=ny=2, the flat array z[6] contains:
    //!     [ Z(0,0), Z(0,1), Z(1,0), Z(1,1), Z(2,0), Z(2,1) ]
    //!   Access: Z(i,j) = z[i*2 + j].
    //!
    void build(
      SplineType2D    tp,
      real_type const x[],
      integer         incx,
      real_type const y[],
      integer         incy,
      real_type const z[],
      integer         ldZ,
      integer const   nx,
      integer const   ny,
      bool            fortran_storage = false,
      bool            transposed      = false )
    {
      new_spline( tp );
      m_spline_2D->build( x, incx, y, incy, z, ldZ, nx, ny, fortran_storage, transposed );
    }

    //! \brief Builds a spline surface from std::vector containers.
    //!
    //! \param[in] tp              Type of spline surface.
    //! \param[in] x               Vector of x-coordinates (length nx).
    //! \param[in] y               Vector of y-coordinates (length ny).
    //! \param[in] z               Vector containing the matrix of z‑values, stored as a flat array.
    //! \param[in] fortran_storage If true, z is stored column‑major (Fortran style).
    //!                            If false, z is stored row‑major (C style).
    //! \param[in] transposed      If true, the Z matrix is stored transposed.
    //!
    //! The vector z must have size nx * ny. Storage and transposition behave as in the raw‑array version.
    void build(
      SplineType2D              tp,
      vector<real_type> const & x,
      vector<real_type> const & y,
      vector<real_type> const & z,
      bool                      fortran_storage = false,
      bool                      transposed      = false )
    {
      new_spline( tp );
      m_spline_2D->build( x, y, z, fortran_storage, transposed );
    }

    //! \brief Builds a spline surface with uniformly spaced x and y grids.
    //!
    //! The x-grid is assumed to be 0, 1, ..., nx-1.
    //! The y-grid is assumed to be 0, 1, ..., ny-1.
    //!
    //! \param[in] tp              Type of spline surface.
    //! \param[in] z               Flat array containing the matrix of z‑values.
    //! \param[in] ldZ             Leading dimension of Z in memory.
    //!                            For C storage (row‑major): ldZ = ny.
    //!                            For Fortran storage (column‑major): ldZ = nx.
    //! \param[in] nx              Number of grid points in the x‑direction.
    //! \param[in] ny              Number of grid points in the y‑direction.
    //! \param[in] fortran_storage If true, z is stored column‑major.
    //! \param[in] transposed      If true, the Z matrix is stored transposed.
    void build(
      SplineType2D    tp,
      real_type const z[],
      integer const   ldZ,
      integer const   nx,
      integer const   ny,
      bool            fortran_storage = false,
      bool            transposed      = false )
    {
      new_spline( tp );
      m_spline_2D->build( z, ldZ, nx, ny, fortran_storage, transposed );
    }

    //! \brief Builds a spline surface with uniformly spaced grids using a vector for Z.
    //!
    //! The x-grid is 0, 1, ..., nx-1; the y-grid is 0, 1, ..., ny-1.
    //!
    //! \param[in] tp              Type of spline surface.
    //! \param[in] z               Vector containing the matrix of z‑values (size must be nx * ny).
    //! \param[in] nx              Number of grid points in the x‑direction.
    //! \param[in] ny              Number of grid points in the y‑direction.
    //! \param[in] fortran_storage If true, z is stored column‑major.
    //! \param[in] transposed      If true, the Z matrix is stored transposed.
    void build(
      SplineType2D              tp,
      vector<real_type> const & z,
      integer const             nx,
      integer const             ny,
      bool                      fortran_storage = false,
      bool                      transposed      = false )
    {
      new_spline( tp );
      m_spline_2D->build( z, nx, ny, fortran_storage, transposed );
    }

    //! \brief Configures the spline from a GenericContainer.
    //!
    //! The GenericContainer must contain a key "spline_type" with a string value
    //! (case insensitive):
    //!   - "bilinear"  : bilinear spline surface.
    //!   - "bicubic"   : bicubic spline surface (same as "bicubic_cubic").
    //!   - "bicubic_akima", "bicubic_vanleer", "bicubic_pchip": bicubic with the given derivative estimator.
    //!   - "biquintic" : biquintic spline surface (same as "biquintic_cubic").
    //!   - "biquintic_akima", "biquintic_vanleer", "biquintic_pchip": biquintic with the given derivative estimator.
    //!
    //! Other parameters (grid and Z data) are read by SplineSurf::setup().
    //! \param[in] gc The GenericContainer holding the spline configuration.
    //! \throw Utils::Runtime_Error if `spline_type` is missing or the data are not valid
    //! \throw std::runtime_error if `spline_type` is unknown
    void setup( GenericContainer const & gc )
    {
      string const   where = std::format( "Spline2D[{}]::setup( gc ):", m_name );
      string const & type  = gc.get_map_string( "spline_type", where );
      new_spline( string_to_splineType2D( type ) );
      m_spline_2D->setup( gc );
    }

    //! \brief Alias for setup().
    //! \param[in] gc The GenericContainer holding the spline configuration.
    void build( GenericContainer const & gc ) { setup( gc ); }

    ///@}

    //! \name Evaluation
    //! Methods to evaluate the spline surface and its derivatives.
    ///@{

    //! \brief Evaluates the spline at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return The interpolated value S(x, y).
    real_type operator()( real_type const x, real_type const y ) const { return impl().eval( x, y ); }

    //! \brief Evaluates the spline at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return The interpolated value S(x, y).
    real_type eval( real_type const x, real_type const y ) const { return impl().eval( x, y ); }

#ifdef AUTODIFF_SUPPORT

    //! \brief Evaluates the spline using first‑order automatic differentiation.
    //! \param[in] x x-coordinate, dual number.
    //! \param[in] y y-coordinate, dual number.
    //! \return S(x, y) as a first order dual number.
    autodiff::dual1st eval( autodiff::dual1st const & x, autodiff::dual1st const & y ) const
    { return impl().eval( x, y ); }
    //! \brief Evaluates the spline using second‑order automatic differentiation.
    //! \param[in] x x-coordinate, second order dual number.
    //! \param[in] y y-coordinate, second order dual number.
    //! \return S(x, y) as a second order dual number.
    autodiff::dual2nd eval( autodiff::dual2nd const & x, autodiff::dual2nd const & y ) const
    { return impl().eval( x, y ); }

    //! \brief Evaluates the spline at coordinates of mixed (arithmetic or dual) type.
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return S(x, y), of type `real_type` or a dual number.
    template <typename T1, typename T2> auto eval( T1 const & x, T2 const & y ) const
      -> decltype( m_spline_2D->eval( x, y ) )
    { return impl().eval( x, y ); }

    // Operator() per due parametri
    //! \brief Alias for eval( T1 const &, T2 const & ) const.
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return S(x, y).
    template <typename T1, typename T2> auto operator()( T1 const & x, T2 const & y ) const
      -> decltype( m_spline_2D->eval( x, y ) )
    { return impl().eval( x, y ); }

#endif

    ///@}

    //! \name First Derivatives
    //! Methods to compute first derivatives of the spline surface.
    ///@{

    //! \brief Computes value and first derivatives at (x, y).
    //! \param[in]  x  x-coordinate.
    //! \param[in]  y  y-coordinate.
    //! \param[out] d  Array of size 3 where:
    //!                - d[0] = S(x, y)
    //!                - d[1] = ∂S/∂x (x, y)
    //!                - d[2] = ∂S/∂y (x, y)
    void D( real_type const x, real_type const y, std::span<real_type,3> d ) const { return impl().D( x, y, d ); }

    //! \brief Returns ∂S/∂x at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_x(x,y) \f$
    real_type Dx( real_type const x, real_type const y ) const { return impl().Dx( x, y ); }

    //! \brief Returns ∂S/∂y at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_y(x,y) \f$
    real_type Dy( real_type const x, real_type const y ) const { return impl().Dy( x, y ); }

    //! \brief Alias for Dx().
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_x(x,y) \f$
    real_type eval_D_1( real_type const x, real_type const y ) const { return this->Dx( x, y ); }

    //! \brief Alias for Dy().
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_y(x,y) \f$
    real_type eval_D_2( real_type const x, real_type const y ) const { return this->Dy( x, y ); }

    ///@}

    //! \name Second Derivatives
    //! Methods to compute second derivatives of the spline surface.
    ///@{

    //! \brief Computes value, first and second derivatives at (x, y).
    //! \param[in]  x   x-coordinate.
    //! \param[in]  y   y-coordinate.
    //! \param[out] dd  Array of size 6 where:
    //!                 - dd[0] = S(x, y)
    //!                 - dd[1] = ∂S/∂x
    //!                 - dd[2] = ∂S/∂y
    //!                 - dd[3] = ∂²S/∂x²
    //!                 - dd[4] = ∂²S/∂x∂y
    //!                 - dd[5] = ∂²S/∂y²
    void DD( real_type const x, real_type const y, std::span<real_type,6> dd ) const { return impl().DD( x, y, dd ); }

    //! \brief Returns ∂²S/∂x² at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{xx}(x,y) \f$
    real_type Dxx( real_type const x, real_type const y ) const { return impl().Dxx( x, y ); }

    //! \brief Returns ∂²S/∂x∂y at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{xy}(x,y) \f$
    real_type Dxy( real_type const x, real_type const y ) const { return impl().Dxy( x, y ); }

    //! \brief Returns ∂²S/∂y² at (x, y).
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{yy}(x,y) \f$
    real_type Dyy( real_type const x, real_type const y ) const { return impl().Dyy( x, y ); }

    //! \brief Alias for Dxx().
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{xx}(x,y) \f$
    real_type eval_D_1_1( real_type const x, real_type const y ) const { return this->Dxx( x, y ); }

    //! \brief Alias for Dxy().
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{xy}(x,y) \f$
    real_type eval_D_1_2( real_type const x, real_type const y ) const { return this->Dxy( x, y ); }

    //! \brief Alias for Dyy().
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \return \f$ S_{yy}(x,y) \f$
    real_type eval_D_2_2( real_type const x, real_type const y ) const { return this->Dyy( x, y ); }
    ///@}

    //! \name Output and Debugging
    //! Methods for printing spline information and data.
    ///@{

    //! \brief Writes a human-readable representation of the spline to a stream.
    //! \param[in,out] s output stream
    void write_to_stream( ostream_type & s ) const { return impl().write_to_stream( s ); }

    //! \brief Returns the spline type name as a C-string.
    //! \return null terminated name of the spline type
    char const * type_name() const { return impl().type_name(); }

    //! \brief Returns a string describing the spline kind and order.
    //! \return string with the name and the type of the spline
    string info() const { return impl().info(); }

    //! \brief Prints the spline information to a stream.
    //! \param[in,out] stream output stream
    void info( ostream_type & stream ) const { impl().info( stream ); }

    //! \brief Dumps the nodes `x`, `y` and the matrix of values `z` to a stream.
    //! \param[in,out] stream output stream
    void dump_data( ostream_type & stream ) const { impl().dump_data( stream ); }

#ifdef SPLINES_BACK_COMPATIBILITY
    // Legacy method names (camelCase) for backward compatibility.
    integer   numPointX() const { return impl().num_point_x(); }
    integer   numPointY() const { return impl().num_point_y(); }
    real_type xNode( integer i ) const { return this->x_node( i ); }
    real_type yNode( integer i ) const { return this->y_node( i ); }
    real_type zNode( integer i, integer j ) const { return this->z_node( i, j ); }
    real_type xMin() const { return this->x_min(); }
    real_type xMax() const { return this->x_max(); }
    real_type yMin() const { return this->y_min(); }
    real_type yMax() const { return this->y_max(); }
    real_type zMin() const { return this->z_min(); }
    real_type zMax() const { return this->z_max(); }
#endif
  };

}  // namespace Splines

// EOF Splines2D.hxx
#endif
