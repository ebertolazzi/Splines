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
 |   ____  _  ___        _       _   _      ____        _ _            ____
 |  | __ )(_)/ _ \ _   _(_)_ __ | |_(_) ___/ ___| _ __ | (_)_ __   ___| __ )  __ _ ___  ___
 |  |  _ \| | | | | | | | | '_ \| __| |/ __\___ \| '_ \| | | '_ \ / _ \  _ \ / _` / __|/ _ \
 |  | |_) | | |_| | |_| | | | | | |_| | (__ ___) | |_) | | | | | |  __/ |_) | (_| \__ \  __/
 |  |____/|_|\__\_\\__,_|_|_| |_|\__|_|\___|____/| .__/|_|_|_| |_|\___|____/ \__,_|___/\___|
 |                                               |_|
\*/

#pragma once

#ifndef SPLINE_BIQUINTIC_SPLINE_HXX
#define SPLINE_BIQUINTIC_SPLINE_HXX

namespace Splines
{

  /*\
   |   ____  _  ___        _       _   _      ____        _ _
   |  | __ )(_)/ _ \ _   _(_)_ __ | |_(_) ___/ ___| _ __ | (_)_ __   ___
   |  |  _ \| | | | | | | | | '_ \| __| |/ __\___ \| '_ \| | | '_ \ / _ \
   |  | |_) | | |_| | |_| | | | | | |_| | (__ ___) | |_) | | | | | |  __/
   |  |____/|_|\__\_\\__,_|_|_| |_|\__|_|\___|____/| .__/|_|_|_| |_|\___|
   |                                               |_|
  \*/
  //! \brief Biquintic spline surface with estimated nodal derivatives.
  //!
  //! Bi-quintic spline: nodal derivatives up to order `xxyy` estimated with the 1D spline
  //! selected by `Spline_sub_type` (cubic, PCHIP, Akima, van Leer).
  class BiQuinticSpline final : public BiQuinticSplineBase
  {
    //! Compute the nodal derivatives up to `xxyy` with the 1D spline selected by the sub type.
    void make_spline() override;

  public:
    //! Build an empty spline of `BiQuinticSpline` type
    //!
    //! \param[in] sub_type method used to estimate the nodal derivatives
    //! \param[in] name     the name of the spline
    explicit BiQuinticSpline( Spline_sub_type sub_type = Spline_sub_type::PCHIP, string_view name = "BiQuinticSpline" )
      : BiQuinticSplineBase( sub_type, name )
    {
    }

    //! Build an empty spline of `BiQuinticSpline` type (PCHIP derivatives)
    //!
    //! \param[in] name the name of the spline
    explicit BiQuinticSpline( string_view name ) : BiQuinticSplineBase( Spline_sub_type::PCHIP, name ) {}

    //!
    //! Spline destructor.
    //!
    ~BiQuinticSpline() override {}

    //! Write spline information to output stream
    //!
    //! \param[in,out] s output stream
    void write_to_stream( ostream_type & s ) const override;

    //! Return spline type name
    //!
    //! \return the string `"BiQuintic"`
    [[nodiscard]] char const * type_name() const override { return "BiQuintic"; }
  };

}  // namespace Splines

#endif

//
// EOF: SplineBiQuintic.cc
//
