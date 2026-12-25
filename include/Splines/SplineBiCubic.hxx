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

#ifndef SPLINE_BICUBIC_HXX
#define SPLINE_BICUBIC_HXX

namespace Splines
{

  /*\
   |   ____  _  ____      _     _      ____        _ _
   |  | __ )(_)/ ___|   _| |__ (_) ___/ ___| _ __ | (_)_ __   ___
   |  |  _ \| | |  | | | | '_ \| |/ __\___ \| '_ \| | | '_ \ / _ \
   |  | |_) | | |__| |_| | |_) | | (__ ___) | |_) | | | | | |  __/
   |  |____/|_|\____\__,_|_.__/|_|\___|____/| .__/|_|_|_| |_|\___|
   |                                        |_|
  \*/
  //! \brief Bicubic spline surface with estimated nodal derivatives.
  //!
  //! Bi-cubic spline: nodal derivatives estimated with the 1D spline selected by
  //! `Spline_sub_type` (cubic, PCHIP, Akima, van Leer).
  class BiCubicSpline final : public BiCubicSplineBase
  {
    using BiCubicSplineBase::mDX;
    using BiCubicSplineBase::mDXY;
    using BiCubicSplineBase::mDY;

    //! Compute the nodal derivatives `x`, `y` and `xy` with the 1D spline selected by the sub type.
    void make_spline() override;

  public:
    using BiCubicSplineBase::eval;

    //! Build an empty spline of `BiCubicSpline` type
    //!
    //! \param[in] sub_type method used to estimate the nodal derivatives
    //! \param[in] name     the name of the spline
    explicit BiCubicSpline( Spline_sub_type sub_type = Spline_sub_type::PCHIP, string_view name = "BiCubicSpline" )
      : BiCubicSplineBase( sub_type, name )
    {
    }

    //! Build an empty spline of `BiCubicSpline` type (PCHIP derivatives)
    //!
    //! \param[in] name the name of the spline
    explicit BiCubicSpline( string_view name ) : BiCubicSplineBase( Spline_sub_type::PCHIP, name ) {}

    //!
    //! Spline destructor.
    //!
    ~BiCubicSpline() override {}

    //! Write spline information to output stream
    //!
    //! \param[in,out] s output stream
    void write_to_stream( ostream_type & s ) const override;

    //! Return spline type name
    //!
    //! \return the string `"BiCubic"`
    [[nodiscard]] char const * type_name() const override { return "BiCubic"; }
  };

}  // namespace Splines

#endif

//
// EOF: SplineBiCubic.hxx
//
