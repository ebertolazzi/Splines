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

#ifndef SPLINES2DBLEND_HXX
#define SPLINES2DBLEND_HXX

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

  //! \brief Linear blend of two spline surfaces.
  //!
  //! Blend of two bivariate spline surfaces `S0` and `S1` defined on the same domain.
  //! The blended value is \f$ S(x,y,s) = (1-s)\,S_0(x,y) + s\,S_1(x,y) \f$,
  //! and all the derivatives with respect to `x` and `y` are blended with the same weights.
  class Spline2Dblend
  {
  protected:
    //! First surface, blended with weight `1-s`.
    Spline2D m_surf0;
    //! Second surface, blended with weight `s`.
    Spline2D m_surf1;

    //! Check compatibility between the two surfaces: they must have the same
    //! `x_min`, `x_max`, `y_min`, `y_max`.
    //!
    //! \throw Utils::Runtime_Error if the domains differ
    void check_compatibility() const
    {
      // check compatibility
      SPLINE_assert(
        m_surf0.x_min() == m_surf1.x_min(),
        "Spline2Dblend must have the same initial-x, x_min0={}, x_min1={}, difference={}\n",
        m_surf0.x_min(),
        m_surf1.x_min(),
        m_surf0.x_min() - m_surf1.x_min() );
      SPLINE_assert(
        m_surf0.x_max() == m_surf1.x_max(),
        "Spline2Dblend must have the same final-x, x_max0={}, x_max1={}, difference={}\n",
        m_surf0.x_max(),
        m_surf1.x_max(),
        m_surf0.x_max() - m_surf1.x_max() );
      // check compatibility
      SPLINE_assert(
        m_surf0.y_min() == m_surf1.y_min(),
        "Spline2Dblend must have the same initial-y, y_min0={}, y_min1={}, difference={}\n",
        m_surf0.y_min(),
        m_surf1.y_min(),
        m_surf0.y_min() - m_surf1.y_min() );
      SPLINE_assert(
        m_surf0.y_max() == m_surf1.y_max(),
        "Spline2Dblend must have the same final-y, y_max0={}, y_max1={}, difference={}\n",
        m_surf0.y_max(),
        m_surf1.y_max(),
        m_surf0.y_max() - m_surf1.y_max() );
    }

  public:
    //! \name Constructors
    ///@{

    //! Build an empty blend of two `Spline2D` surfaces.
    //! The two surfaces are named `<n>_0` and `<n>_1`.
    //!
    //! \param[in] n the name of the spline
    explicit Spline2Dblend( string_view n ) : m_surf0( std::format( "{}_0", n ) ), m_surf1( std::format( "{}_1", n ) )
    {
    }

    //!
    //! Spline destructor.
    //!
    virtual ~Spline2Dblend() {}

    ///@}

    //! Access to the first surface.
    //!
    //! \return const reference to the first surface
    Spline2D const & get_surf0() const { return m_surf0; }
    //! Access to the second surface.
    //!
    //! \return const reference to the second surface
    Spline2D const & get_surf1() const { return m_surf1; }


    //!
    //! \name Info
    //!
    ///@{

    //! Return the number of support points of the first surface along x direction.
    //!
    //! \return number of nodes along `x` of the first surface
    integer num_point_x0() const { return m_surf0.num_point_x(); }
    //! Return the number of support points of the second surface along x direction.
    //!
    //! \return number of nodes along `x` of the second surface
    integer num_point_x1() const { return m_surf1.num_point_x(); }

    //! Return the number of support points of the first surface along y direction.
    //!
    //! \return number of nodes along `y` of the first surface
    integer num_point_y0() const { return m_surf0.num_point_y(); }
    //! Return the number of support points of the second surface along y direction.
    //!
    //! \return number of nodes along `y` of the second surface
    integer num_point_y1() const { return m_surf1.num_point_y(); }

    //!
    //! \name Get bounds
    //!
    ///@{

    //! Return x-minimum spline value (common to both surfaces).
    //!
    //! \return first `x` node
    real_type x_min() const { return m_surf0.x_min(); }

    //! Return x-maximum spline value (common to both surfaces).
    //!
    //! \return last `x` node
    real_type x_max() const { return m_surf0.x_max(); }

    //! Return y-minimum spline value (common to both surfaces).
    //!
    //! \return first `y` node
    real_type y_min() const { return m_surf0.y_min(); }

    //! Return y-maximum spline value (common to both surfaces).
    //!
    //! \return last `y` node
    real_type y_max() const { return m_surf0.y_max(); }

    ///@}

    //!
    //! \name Constructors
    //!
    ///@{

    //! Build the two surface splines from raw arrays.
    //! Both surfaces must have the same domain `[x_min,x_max] x [y_min,y_max]`.
    //!
    //! The parameters with suffix `0` refer to the first surface, those with suffix `1`
    //! to the second one; the first group is documented, the second is identical.
    //!
    //! \param[in] tp0              spline type
    //! \param[in] x0               array of x-coordinates
    //! \param[in] incx0            access elements as `x0[0]`, `x0[incx0]`, `x0[2*incx0]`,...
    //! \param[in] y0               array of y-coordinates
    //! \param[in] incy0            access elements as `y0[0]`, `y0[incy0]`, `y0[2*incy0]`,...
    //! \param[in] z0               matrix of z-values. Elements are stored
    //!                             by row Z(i,j) = z0[i*ldZ0+j] as C-matrix
    //! \param[in] ldZ0             leading dimension of `z0`
    //! \param[in] nx0              number of points in `x` direction
    //! \param[in] ny0              number of points in `y` direction
    //! \param[in] fortran_storage0 if true elements are stored by column
    //!                             i.e. Z(i,j) = z0[i+j*ldZ0] as Fortran-matrix
    //! \param[in] transposed0      if true matrix Z is stored transposed
    //! \param[in] tp1              spline type (second surface)
    //! \param[in] x1               array of x-coordinates (second surface)
    //! \param[in] incx1            stride of `x1`
    //! \param[in] y1               array of y-coordinates (second surface)
    //! \param[in] incy1            stride of `y1`
    //! \param[in] z1               matrix of z-values (second surface)
    //! \param[in] ldZ1             leading dimension of `z1`
    //! \param[in] nx1              number of points in `x` direction (second surface)
    //! \param[in] ny1              number of points in `y` direction (second surface)
    //! \param[in] fortran_storage1 storage flag of `z1`
    //! \param[in] transposed1      transposition flag of `z1`
    //! \throw Utils::Runtime_Error if the two surfaces have different domains
    void build(
      SplineType2D    tp0,
      real_type const x0[],
      integer         incx0,
      real_type const y0[],
      integer         incy0,
      real_type const z0[],
      integer         ldZ0,
      integer const   nx0,
      integer const   ny0,
      bool            fortran_storage0,
      bool            transposed0,

      SplineType2D    tp1,
      real_type const x1[],
      integer         incx1,
      real_type const y1[],
      integer         incy1,
      real_type const z1[],
      integer         ldZ1,
      integer const   nx1,
      integer const   ny1,
      bool            fortran_storage1,
      bool            transposed1 )
    {
      m_surf0.build( tp0, x0, incx0, y0, incy0, z0, ldZ0, nx0, ny0, fortran_storage0, transposed0 );
      m_surf1.build( tp1, x1, incx1, y1, incy1, z1, ldZ1, nx1, ny1, fortran_storage1, transposed1 );
      check_compatibility();
    }

    //! Build the two surface splines from vectors.
    //! Both surfaces must have the same domain `[x_min,x_max] x [y_min,y_max]`.
    //!
    //! \param[in] tp0              spline type of the first surface
    //! \param[in] x0               vector of x-coordinates, nx = x0.size()
    //! \param[in] y0               vector of y-coordinates, ny = y0.size()
    //! \param[in] z0               matrix of z-values. Elements are stored
    //!                             by row Z(i,j) = z0[i*ny+j] as C-matrix
    //! \param[in] fortran_storage0 if true elements are stored by column
    //!                             i.e. Z(i,j) = z0[i+j*nx] as Fortran-matrix
    //! \param[in] transposed0      if true matrix Z is stored transposed
    //! \param[in] tp1              spline type of the second surface
    //! \param[in] x1               vector of x-coordinates of the second surface
    //! \param[in] y1               vector of y-coordinates of the second surface
    //! \param[in] z1               matrix of z-values of the second surface
    //! \param[in] fortran_storage1 storage flag of `z1`
    //! \param[in] transposed1      transposition flag of `z1`
    //! \throw Utils::Runtime_Error if the two surfaces have different domains
    void build(
      SplineType2D              tp0,
      vector<real_type> const & x0,
      vector<real_type> const & y0,
      vector<real_type> const & z0,
      bool                      fortran_storage0,
      bool                      transposed0,
      SplineType2D              tp1,
      vector<real_type> const & x1,
      vector<real_type> const & y1,
      vector<real_type> const & z1,
      bool                      fortran_storage1,
      bool                      transposed1 )
    {
      m_surf0.build( tp0, x0, y0, z0, fortran_storage0, transposed0 );
      m_surf1.build( tp1, x1, y1, z1, fortran_storage1, transposed1 );
      check_compatibility();
    }

    //! Build the two surface splines with nodes `x_i = i`, `y_j = j` from raw arrays.
    //! Both surfaces must have the same domain `[x_min,x_max] x [y_min,y_max]`.
    //!
    //! \param[in] tp0              spline type of the first surface
    //! \param[in] z0               matrix of z-values. Elements are stored
    //!                             by row Z(i,j) = z0[i*ldZ0+j] as C-matrix
    //! \param[in] ldZ0             leading dimension of the matrix `z0`
    //! \param[in] nx0              x-dimension
    //! \param[in] ny0              y-dimension
    //! \param[in] fortran_storage0 if true elements are stored by column
    //!                             i.e. Z(i,j) = z0[i+j*ldZ0] as Fortran-matrix
    //! \param[in] transposed0      if true matrix Z is stored transposed
    //! \param[in] tp1              spline type of the second surface
    //! \param[in] z1               matrix of z-values of the second surface
    //! \param[in] ldZ1             leading dimension of the matrix `z1`
    //! \param[in] nx1              x-dimension of the second surface
    //! \param[in] ny1              y-dimension of the second surface
    //! \param[in] fortran_storage1 storage flag of `z1`
    //! \param[in] transposed1      transposition flag of `z1`
    //! \throw Utils::Runtime_Error if the two surfaces have different domains
    void build(
      SplineType2D    tp0,
      real_type const z0[],
      integer const   ldZ0,
      integer const   nx0,
      integer const   ny0,
      bool            fortran_storage0,
      bool            transposed0,
      SplineType2D    tp1,
      real_type const z1[],
      integer const   ldZ1,
      integer const   nx1,
      integer const   ny1,
      bool            fortran_storage1,
      bool            transposed1 )
    {
      m_surf0.build( tp0, z0, ldZ0, nx0, ny0, fortran_storage0, transposed0 );
      m_surf1.build( tp1, z1, ldZ1, nx1, ny1, fortran_storage1, transposed1 );
      check_compatibility();
    }

    //! Build the two surface splines with nodes `x_i = i`, `y_j = j` from vectors.
    //! Both surfaces must have the same domain `[x_min,x_max] x [y_min,y_max]`.
    //!
    //! \param[in] tp0              spline type of the first surface
    //! \param[in] z0               matrix of z-values. Elements are stored
    //!                             by row Z(i,j) = z0[i*ny0+j] as C-matrix, size `nx0*ny0`
    //! \param[in] nx0              x-dimension
    //! \param[in] ny0              y-dimension
    //! \param[in] fortran_storage0 if true elements are stored by column
    //!                             i.e. Z(i,j) = z0[i+j*nx0] as Fortran-matrix
    //! \param[in] transposed0      if true matrix Z is stored transposed
    //! \param[in] tp1              spline type of the second surface
    //! \param[in] z1               matrix of z-values of the second surface
    //! \param[in] nx1              x-dimension of the second surface
    //! \param[in] ny1              y-dimension of the second surface
    //! \param[in] fortran_storage1 storage flag of `z1`
    //! \param[in] transposed1      transposition flag of `z1`
    //! \throw Utils::Runtime_Error if the two surfaces have different domains
    void build(
      SplineType2D              tp0,
      vector<real_type> const & z0,
      integer const             nx0,
      integer const             ny0,
      bool                      fortran_storage0,
      bool                      transposed0,
      SplineType2D              tp1,
      vector<real_type> const & z1,
      integer const             nx1,
      integer const             ny1,
      bool                      fortran_storage1,
      bool                      transposed1 )
    {
      m_surf0.build( tp0, z0, nx0, ny0, fortran_storage0, transposed0 );
      m_surf1.build( tp1, z1, nx1, ny1, fortran_storage1, transposed1 );
      check_compatibility();
    }

    //! Build the blended spline using `gc`.
    //! The container must contain the fields `surf0` and `surf1`, each one a container
    //! accepted by Spline2D::setup() (with its own `spline_type`, `xdata`, `ydata`, `zdata`).
    //! Both surfaces must have the same domain.
    //!
    //! \param[in] gc container with the data of the two surfaces
    //! \throw Utils::Runtime_Error if a field is missing or the two surfaces have different domains
    void setup( GenericContainer const & gc )
    {
      /*
      // gc["xdata"]
      // gc["ydata"]
      //
      */
      string const             where    = "Spline2Dblend[{}]::setup( gc )";
      GenericContainer const & gc_surf0 = gc( "surf0", where );
      GenericContainer const & gc_surf1 = gc( "surf1", where );
      m_surf0.setup( gc_surf0 );
      m_surf1.setup( gc_surf1 );
      check_compatibility();
    }

    //! Build a spline using data in `GenericContainer`, same as `setup(gc)`.
    //!
    //! \param[in] gc container with the data of the two surfaces
    void build( GenericContainer const & gc ) { setup( gc ); }

    ///@}

    //!
    //! \name Evaluate
    //!
    ///@{

    //! Evaluate the blended spline at `(x,y)`: \f$ (1-s)S_0(x,y) + sS_1(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return blended value
    real_type operator()( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.eval( x, y ) + s * m_surf1.eval( x, y ); }

    //! Evaluate the blended spline at `(x,y)`: \f$ (1-s)S_0(x,y) + sS_1(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return blended value
    real_type eval( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.eval( x, y ) + s * m_surf1.eval( x, y ); }

#ifdef AUTODIFF_SUPPORT
    //! Evaluate the blended spline at first order dual coordinates (forward mode autodiff).
    //!
    //! \param[in] x x-coordinate, dual number
    //! \param[in] y y-coordinate, dual number
    //! \param[in] s blending parameter (a plain scalar, not differentiated)
    //! \return blended value \f$ (1-s)S_0(x,y) + sS_1(x,y) \f$ as a dual number
    autodiff::dual1st eval( autodiff::dual1st const & x, autodiff::dual1st const & y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.eval( x, y ) + s * m_surf1.eval( x, y ); }
    //! Evaluate the blended spline at second order dual coordinates.
    //!
    //! \param[in] x x-coordinate, second order dual number
    //! \param[in] y y-coordinate, second order dual number
    //! \param[in] s blending parameter (a plain scalar, not differentiated)
    //! \return blended value as a second order dual number
    autodiff::dual2nd eval( autodiff::dual2nd const & x, autodiff::dual2nd const & y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.eval( x, y ) + s * m_surf1.eval( x, y ); }

    //! Evaluate the blended spline at coordinates of mixed type: both
    //! coordinates are converted to the dual type of order
    //! `DualOrder<T1,T2>`.
    //!
    //! \param[in] x x-coordinate
    //! \param[in] y y-coordinate
    //! \param[in] s blending parameter
    //! \return blended value as a dual number of the common order
    template <typename T1, typename T2>
    autodiff::HigherOrderDual<autodiff::detail::DualOrder<T1, T2>::value, real_type> eval(
      T1 const &      x,
      T2 const &      y,
      real_type const s ) const
    {
      autodiff::HigherOrderDual<autodiff::detail::DualOrder<T1, T2>::value, real_type> X{ x }, Y{ y };
      return ( 1 - s ) * m_surf0.eval( X, Y ) + s * m_surf1.eval( X, Y );
    }
#endif

    ///@}

    //! \name First derivatives:
    ///@{
    //! Value and first derivatives of the blended spline at point \f$ (x,y) \f$:
    //!
    //! - d[0] value of the spline \f$ S(x,y) \f$
    //! - d[1] derivative respect to \f$ x \f$ of the spline: \f$ S_x(x,y) \f$
    //! - d[2] derivative respect to \f$ y \f$ of the spline: \f$ S_y(x,y) \f$
    //!
    //! \param[in]  x x-coordinate.
    //! \param[in]  y y-coordinate.
    //! \param[in]  s blending parameter.
    //! \param[out] d array receiving the three values
    void D( real_type const x, real_type const y, real_type const s, std::span<real_type,3> d ) const
    {
      real_type d0[3], d1[3];
      m_surf0.D( x, y, d0 );
      m_surf1.D( x, y, d1 );
      d[0] = ( 1 - s ) * d0[0] + s * d1[0];
      d[1] = ( 1 - s ) * d0[1] + s * d1[1];
      d[2] = ( 1 - s ) * d0[2] + s * d1[2];
    }

    //! First derivative respect to \f$ x \f$ of the blended spline: \f$ S_x(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_x(x,y) \f$
    real_type Dx( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.Dx( x, y ) + s * m_surf1.Dx( x, y ); }

    //! First derivative respect to \f$ y \f$ of the blended spline: \f$ S_y(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_y(x,y) \f$
    real_type Dy( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.Dy( x, y ) + s * m_surf1.Dy( x, y ); }

    //! First derivative respect to \f$ x \f$ of the blended spline: \f$ S_x(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_x(x,y) \f$
    real_type eval_D_1( real_type const x, real_type const y, real_type const s ) const { return this->Dx( x, y, s ); }

    //! First derivative respect to \f$ y \f$ of the blended spline: \f$ S_y(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_y(x,y) \f$
    real_type eval_D_2( real_type const x, real_type const y, real_type const s ) const { return this->Dy( x, y, s ); }

    ///@}

    //!
    //! \name Second derivatives:
    //!
    ///@{
    //! Value, first and second derivatives of the blended spline at point \f$ (x,y) \f$:
    //!
    //! - dd[0] value of the spline \f$ S(x,y) \f$
    //! - dd[1] derivative respect to \f$ x \f$ of the spline: \f$ S_x(x,y) \f$
    //! - dd[2] derivative respect to \f$ y \f$ of the spline: \f$ S_y(x,y) \f$
    //! - dd[3] second derivative respect to \f$ x \f$ of the spline: \f$ S_{xx}(x,y) \f$
    //! - dd[4] mixed second derivative: \f$ S_{xy}(x,y) \f$
    //! - dd[5] second derivative respect to \f$ y \f$ of the spline: \f$ S_{yy}(x,y) \f$
    //!
    //! \param[in]  x  x-coordinate.
    //! \param[in]  y  y-coordinate.
    //! \param[in]  s  blending parameter.
    //! \param[out] dd array receiving the six values
    void DD( real_type const x, real_type const y, real_type const s, std::span<real_type,6> dd ) const
    {
      real_type dd0[6], dd1[6];
      m_surf0.DD( x, y, dd0 );
      m_surf1.DD( x, y, dd1 );
      dd[0] = ( 1 - s ) * dd0[0] + s * dd1[0];
      dd[1] = ( 1 - s ) * dd0[1] + s * dd1[1];
      dd[2] = ( 1 - s ) * dd0[2] + s * dd1[2];
      dd[3] = ( 1 - s ) * dd0[3] + s * dd1[3];
      dd[4] = ( 1 - s ) * dd0[4] + s * dd1[4];
      dd[5] = ( 1 - s ) * dd0[5] + s * dd1[5];
    }

    //! Second derivative respect to \f$ x \f$ of the blended spline: \f$ S_{xx}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{xx}(x,y) \f$
    real_type Dxx( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.Dxx( x, y ) + s * m_surf1.Dxx( x, y ); }

    //! Mixed second derivative of the blended spline: \f$ S_{xy}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{xy}(x,y) \f$
    real_type Dxy( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.Dxy( x, y ) + s * m_surf1.Dxy( x, y ); }

    //! Second derivative respect to \f$ y \f$ of the blended spline: \f$ S_{yy}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{yy}(x,y) \f$
    real_type Dyy( real_type const x, real_type const y, real_type const s ) const
    { return ( 1 - s ) * m_surf0.Dyy( x, y ) + s * m_surf1.Dyy( x, y ); }

    //! Second derivative respect to \f$ x \f$ of the blended spline: \f$ S_{xx}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{xx}(x,y) \f$
    real_type eval_D_1_1( real_type const x, real_type const y, real_type const s ) const
    { return this->Dxx( x, y, s ); }

    //! Mixed second derivative of the blended spline: \f$ S_{xy}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{xy}(x,y) \f$
    real_type eval_D_1_2( real_type const x, real_type const y, real_type const s ) const
    { return this->Dxy( x, y, s ); }

    //! Second derivative respect to \f$ y \f$ of the blended spline: \f$ S_{yy}(x,y) \f$.
    //!
    //! \param[in] x x-coordinate.
    //! \param[in] y y-coordinate.
    //! \param[in] s blending parameter.
    //! \return \f$ S_{yy}(x,y) \f$
    real_type eval_D_2_2( real_type const x, real_type const y, real_type const s ) const
    { return this->Dyy( x, y, s ); }
    ///@}
  };

}  // namespace Splines

// EOF Splines2D.hxx
#endif
