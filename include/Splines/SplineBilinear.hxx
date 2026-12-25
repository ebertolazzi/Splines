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

namespace Splines
{

  /*\
   |   ____  _ _ _                       ____        _ _
   |  | __ )(_) (_)_ __   ___  __ _ _ __/ ___| _ __ | (_)_ __   ___
   |  |  _ \| | | | '_ \ / _ \/ _` | '__\___ \| '_ \| | | '_ \ / _ \
   |  | |_) | | | | | | |  __/ (_| | |   ___) | |_) | | | | | |  __/
   |  |____/|_|_|_|_| |_|\___|\__,_|_|  |____/| .__/|_|_|_| |_|\___|
   |                                          |_|
  \*/

  //! \brief Bilinear spline surface on a rectangular grid.
  //!
  //! Bilinear spline: on each patch the surface is the bilinear interpolant of the four corner values.
  //! The second derivatives `Dxx` and `Dyy` are identically zero.
  class BilinearSpline final : public SplineSurf
  {
    using SplineSurf::m_nx;
    using SplineSurf::m_ny;
    using SplineSurf::mX;
    using SplineSurf::mY;
    using SplineSurf::mZ;

    //! Nothing to compute: the bilinear spline uses only the node values, the interval search tables are reset.
    void make_spline() override
    {
      m_search_x.must_reset();
      m_search_y.must_reset();
    }

  public:
    using SplineSurf::eval;

    //! Build an empty spline of `BilinearSpline` type
    //!
    //! \param[in] name the name of the spline
    explicit BilinearSpline( string_view name = "BilinearSpline" ) : SplineSurf( name ) {}

    //!
    //! Spline destructor.
    //!
    ~BilinearSpline() override = default;

    //! Evaluate the spline at (x,y)
    //! Out of the grid the first/last patch is extrapolated along an open direction,
    //! the point is wrapped along a closed one.
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return value of the spline
    [[nodiscard]] real_type eval( real_type const x, real_type const y ) const override;

    //! Compute x-derivative at (x,y)
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_x(x,y) \f$
    [[nodiscard]] real_type Dx( real_type const x, real_type const y ) const override;

    //! Compute y-derivative at (x,y)
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_y(x,y) \f$
    [[nodiscard]] real_type Dy( real_type const x, real_type const y ) const override;

    //! Compute value and first derivatives at (x,y)
    //!
    //! - `d[0]` the value of the spline
    //! - `d[1]` the value of the spline `x` derivative
    //! - `d[2]` the value of the spline `y` derivative
    //!
    //! \param[in]  x first coordinate of the point
    //! \param[in]  y second coordinate of the point
    //! \param[out] d array receiving the three values
    void D( real_type const x, real_type const y, std::span<real_type,3> d ) const override;

    //! Compute value and all derivatives up to second order at (x,y)
    //!
    //! - `dd[0]` value, `dd[1]` `x` derivative, `dd[2]` `y` derivative
    //! - `dd[3]` `xx` second derivative (always 0), `dd[4]` `xy` mixed derivative, `dd[5]` `yy` second derivative (always 0)
    //!
    //! \param[in]  x  first coordinate of the point
    //! \param[in]  y  second coordinate of the point
    //! \param[out] dd array receiving the six values
    void DD( real_type const x, real_type const y, std::span<real_type,6> dd ) const override;

    //! Second derivative respect to `x`, identically zero for a bilinear spline.
    //!
    //! \return 0
    [[nodiscard]] real_type Dxx( real_type const, real_type const ) const override { return 0; }

    //! Mixed second derivative at (x,y), constant on each patch
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_{xy}(x,y) \f$
    [[nodiscard]] real_type Dxy( real_type const x, real_type const y ) const override;

    //! Second derivative respect to `y`, identically zero for a bilinear spline.
    //!
    //! \return 0
    [[nodiscard]] real_type Dyy( real_type const, real_type const ) const override { return 0; }

#ifdef AUTODIFF_SUPPORT
    //!
    //! \name Autodiff
    //!
    ///@{
    //! Evaluate spline at point \f$ (x,y) \f$ with first order automatic differentiation.
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return value of the spline as a dual number
    [[nodiscard]] autodiff::dual1st eval( autodiff::dual1st const & x, autodiff::dual1st const & y ) const override;
    //! Evaluate spline at point \f$ (x,y) \f$ with second order automatic differentiation.
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return value of the spline as a dual number
    [[nodiscard]] autodiff::dual2nd eval( autodiff::dual2nd const & x, autodiff::dual2nd const & y ) const override;

    template <typename T1, typename T2>
    //! Evaluate spline at point \f$ (x,y) \f$ with automatic differentiation
    //! of the order given by the types of the arguments.
    //!
    //! \tparam T1 type of the first coordinate (arithmetic or dual)
    //! \tparam T2 type of the second coordinate (arithmetic or dual)
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return value of the spline as a dual number
    [[nodiscard]] autodiff::HigherOrderDual<autodiff::detail::DualOrder<T1, T2>::value, real_type> eval( T1 const & x, T2 const & y )
      const
    {
      autodiff::HigherOrderDual<autodiff::detail::DualOrder<T1, T2>::value, real_type> X{ x }, Y{ y };
      return eval( X, Y );
    }
    ///@}
#endif

    //! Write spline information to output stream
    //!
    //! \param[in,out] s output stream
    void write_to_stream( ostream_type & s ) const override;

    //! Return spline type name
    //!
    //! \return the string `"bilinear"`
    [[nodiscard]] char const * type_name() const override { return "bilinear"; }
  };

}  // namespace Splines
