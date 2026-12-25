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

//
// FILE: SplineBiCubicBase.hxx
//

#pragma once

#ifndef SPLINE_BICUBIC_BASE_HXX
#define SPLINE_BICUBIC_BASE_HXX

namespace Splines
{

  /*\
   |   ____  _  ____      _     _      ____        _ _            ____
   |  | __ )(_)/ ___|   _| |__ (_) ___/ ___| _ __ | (_)_ __   ___| __ )  __ _ ___  ___
   |  |  _ \| | |  | | | | '_ \| |/ __\___ \| '_ \| | | '_ \ / _ \  _ \ / _` / __|/ _ \
   |  | |_) | | |__| |_| | |_) | | (__ ___) | |_) | | | | | |  __/ |_) | (_| \__ \  __/
   |  |____/|_|\____\__,_|_.__/|_|\___|____/| .__/|_|_|_| |_|\___|____/ \__,_|___/\___|
   |                                        |_|
  \*/

  //! \brief Base class of the bicubic spline surfaces.
  //!
  //! Bi-cubic spline base class: piecewise bicubic Hermite patches built from
  //! the node values and the estimated derivatives `x`, `y` and mixed `xy`.
  class BiCubicSplineBase : public SplineSurf
  {
  protected:
    //! Estimated `x` derivatives at the nodes, `m_nx` x `m_ny`.
    EigenMatrix mDX;
    //! Estimated `y` derivatives at the nodes, `m_nx` x `m_ny`.
    EigenMatrix mDY;
    //! Estimated mixed `xy` derivatives at the nodes, `m_nx` x `m_ny`.
    EigenMatrix mDXY;

    //! Method used to estimate the nodal derivatives.
    Spline_sub_type m_sub_type;

    using SplineSurf::m_nx;
    using SplineSurf::m_ny;

    using SplineSurf::mX;
    using SplineSurf::mY;
    using SplineSurf::mZ;

    //! Load the data of the patch `[x_i,x_{i+1}] x [y_j,y_{j+1}]` in a 4x4 matrix
    //! made of the 2x2 blocks `[ Z, DY; DX, DXY ]` of the values at the four corners.
    //!
    //! \param[in]  i     patch index along `x`
    //! \param[in]  j     patch index along `y`
    //! \param[out] bili3 4x4 matrix of the patch data
    void load( integer const i, integer const j, Mat4x4 & bili3 ) const;

    //! Writable reference to the `x` derivative at node `(i,j)`.
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return reference to the stored value
    real_type & Dx_node_ref( integer const i, integer const j ) { return mDX.coeffRef( i, j ); }
    //! Writable reference to the `y` derivative at node `(i,j)`.
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return reference to the stored value
    real_type & Dy_node_ref( integer const i, integer const j ) { return mDY.coeffRef( i, j ); }
    //! Writable reference to the mixed `xy` derivative at node `(i,j)`.
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return reference to the stored value
    real_type & Dxy_node_ref( integer const i, integer const j ) { return mDXY.coeffRef( i, j ); }

  public:
    using SplineSurf::eval;

    //! Spline constructor
    //!
    //! \param[in] sub_type method used to estimate the nodal derivatives
    //!                     (`CUBIC`, `PCHIP`, `AKIMA`, `VANLEER`)
    //! \param[in] name     name of the spline, used in error messages
    explicit BiCubicSplineBase(
      Spline_sub_type sub_type = Spline_sub_type::PCHIP,
      string_view     name     = "BiCubicSplineBase" )
      : SplineSurf( name ), m_sub_type( sub_type )
    {
    }

    //! Spline destructor.
    ~BiCubicSplineBase() override {}

    //!
    //! \name Estimated derivatives at interpolation nodes
    //!
    ///@{

    //! Estimated `x` derivatives at node `(i,j)`
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return estimated \f$ S_x \f$ at the node
    [[nodiscard]] real_type Dx_node( integer const i, integer const j ) const { return mDX.coeff( i, j ); }

    //! Estimated `y` derivatives at node `(i,j)`
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return estimated \f$ S_y \f$ at the node
    [[nodiscard]] real_type Dy_node( integer const i, integer const j ) const { return mDY.coeff( i, j ); }

    //! Estimated mixed `xy` derivatives at node `(i,j)`
    //!
    //! \param[in] i node index along `x`
    //! \param[in] j node index along `y`
    //! \return estimated \f$ S_{xy} \f$ at the node
    [[nodiscard]] real_type Dxy_node( integer const i, integer const j ) const { return mDXY.coeff( i, j ); }

    ///@}

    //!
    //! \name Evaluate
    //!
    ///@{
    //! Evaluate spline at point \f$ (x,y) \f$.
    //! Out of the grid the first/last patch is extrapolated along an open direction,
    //! the point is wrapped along a closed one.
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return value of the spline
    [[nodiscard]] real_type eval( real_type const x, real_type const y ) const override;

    //! Evaluate spline with derivative at point \f$ (x,y) \f$
    //!
    //! - `d[0]` the value of the spline
    //! - `d[1]` the value of the spline `x` derivative
    //! - `d[2]` the value of the spline `y` derivative
    //!
    //! \param[in]  x first coordinate of the point
    //! \param[in]  y second coordinate of the point
    //! \param[out] d array receiving the three values
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    void D( real_type const x, real_type const y, std::span<real_type,3> d ) const override;

    //! Evaluate spline with first and second derivatives at point \f$ (x,y) \f$
    //!
    //! - `dd[0]` the value of the spline
    //! - `dd[1]` the value of the spline `x` derivative
    //! - `dd[2]` the value of the spline `y` derivative
    //! - `dd[3]` the value of the spline `x` second derivative
    //! - `dd[4]` the value of the spline `xy` mixed derivative
    //! - `dd[5]` the value of the spline `y` second derivative
    //!
    //! \param[in]  x  first coordinate of the point
    //! \param[in]  y  second coordinate of the point
    //! \param[out] dd array receiving the six values
    //! \throw Utils::Runtime_Error if `x` or `y` is not finite
    void DD( real_type const x, real_type const y, std::span<real_type,6> dd ) const override;

    //! Evaluate spline `x` derivative at point \f$ (x,y) \f$
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_x(x,y) \f$
    [[nodiscard]] real_type Dx( real_type const x, real_type const y ) const override;

    //! Evaluate spline `y` derivative at point \f$ (x,y) \f$
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_y(x,y) \f$
    [[nodiscard]] real_type Dy( real_type const x, real_type const y ) const override;

    //! Evaluate spline `x` second derivative at point \f$ (x,y) \f$
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_{xx}(x,y) \f$
    [[nodiscard]] real_type Dxx( real_type const x, real_type const y ) const override;

    //! Evaluate spline `xy` mixed derivative at point \f$ (x,y) \f$
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_{xy}(x,y) \f$
    [[nodiscard]] real_type Dxy( real_type const x, real_type const y ) const override;

    //! Evaluate spline `y` second derivative at point \f$ (x,y) \f$
    //!
    //! \param[in] x first coordinate of the point
    //! \param[in] y second coordinate of the point
    //! \return \f$ S_{yy}(x,y) \f$
    [[nodiscard]] real_type Dyy( real_type const x, real_type const y ) const override;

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
    ///@}
#endif

    ///@}
  };

}  // namespace Splines

#endif

//
// EOF: SplineBiCubicBase.hxx
//
