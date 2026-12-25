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

#ifndef SPLINE_HERMITE_HXX
#define SPLINE_HERMITE_HXX

namespace Splines
{

  /*\
   |    _   _                     _ _       ____        _ _
   |   | | | | ___ _ __ _ __ ___ (_) |_ ___/ ___| _ __ | (_)_ __   ___
   |   | |_| |/ _ \ '__| '_ ` _ \| | __/ _ \___ \| '_ \| | | '_ \ / _ \
   |   |  _  |  __/ |  | | | | | | | ||  __/___) | |_) | | | | | |  __/
   |   |_| |_|\___|_|  |_| |_| |_|_|\__\___|____/| .__/|_|_|_| |_|\___|
   |                                             |_|
  \*/

  //! Hermite Spline Management Class
  class HermiteSpline final : public CubicSplineBase
  {
  public:
    using CubicSplineBase::build;
    using CubicSplineBase::reserve;

    //!
    //! Build an empty spline of `HermiteSpline` type
    //!
    //! \param name the name of the spline
    //!
    HermiteSpline( string_view name = "HermiteSpline" ) : CubicSplineBase( name ) {}

    //!
    //! Spline destructor.
    //!
    ~HermiteSpline() override {}

    //! \return spline type SplineType1D::HERMITE
    [[nodiscard]] SplineType1D type() const override { return SplineType1D::HERMITE; }

    // --------------------------- VIRTUALS -----------------------------------

    //!
    //! Finalize the spline. The derivatives `Yp` must have been provided
    //! (`build(x,y,yp,n)`, `build(x,y,yp)`, `setup()` with `ypdata`, or
    //! external storage); data-only builds (`build(x,y)`, `push_back(x,y)`)
    //! leave `Yp` undefined and raise an error.
    //!
    void build() override;

    //!
    //! Allocate memory for `npts` points; `Yp` is filled with NaN so that a
    //! data-only build is detected by `build()`.
    //!
    //! \param[in] npts number of points to allocate
    //!
    void reserve( integer npts ) override;

    //!
    //! Not available: a Hermite spline needs the derivative at each node.
    //! Always raises an error (use `build(x,y,yp,n)`).
    //!
    //! \param[in] x abscissa (ignored)
    //! \param[in] y ordinate (ignored)
    //! \throw std::runtime_error always
    //!
    void push_back( real_type const x, real_type const y );

    //!
    //! Setup a spline using a `GenericContainer`
    //!
    //! - gc("xdata")  vector with the `x` coordinate of the data
    //! - gc("ydata")  vector with the `y` coordinate of the data
    //! - gc("ypdata") vector with the `y` derivative of the data
    //!
    //! \param[in] gc container with the data
    //! \throw std::runtime_error if a field is missing or the data are invalid
    //!
    void setup( GenericContainer const & gc ) override;
  };

}  // namespace Splines

#endif  // SPLINE_HERMITE_HXX
