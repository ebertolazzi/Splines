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
 |      Versione Ottimizzata con Eigen - 2026                               |
 |                                                                          |
\*--------------------------------------------------------------------------*/

/**
 * @file SplineCubic.hxx
 * @brief Interpolating \f$ C^2 \f$ cubic splines with selectable boundary conditions
 *
 * The nodal derivatives are obtained by solving the tridiagonal system of
 * the cubic spline (unknowns: the second derivatives at the nodes).
 */

namespace Splines
{

  /**
   * @brief Boundary conditions for cubic splines
   *
   * Condition applied at one end of a cubic spline (see
   * CubicSpline::set_initial_BC() and CubicSpline::set_final_BC()).
   */
  using CubicSpline_BC = enum class CubicSpline_BC : integer {
    EXTRAPOLATE      = 0,  ///< end second derivative set to a finite difference estimate on the first/last 3--5 points (default)
    NATURAL          = 1,  ///< zero second derivative at the end
    PARABOLIC_RUNOUT = 2,  ///< equal second derivatives on the first/last two nodes (zero third derivative on the end interval)
    NOT_A_KNOT       = 3   ///< de Boor "not-a-knot": continuous third derivative at the second/second-to-last node
  };

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /**
   * @brief Compute the nodal derivatives of an interpolating cubic spline
   *
   * Solves the tridiagonal system for the second derivatives \f$ Z_i \f$
   * and derives the first derivatives \f$ Y'_i \f$ used by the cubic
   * Hermite representation. With `NOT_A_KNOT` the end equation is used to
   * eliminate the end unknown, so the reduced system is still tridiagonal
   * and exact; cubics are reproduced on any grid. With 2 points the result
   * is the line; with 3 points and `NOT_A_KNOT` at both ends the
   * interpolating parabola.
   *
   * @param[in]  X    x-coordinates, strictly increasing
   * @param[in]  Y    corresponding y-coordinates
   * @param[out] Yp   first derivatives at the nodes (`npts` values)
   * @param[out] Ypp  second derivatives at the nodes (`npts` values), may be `nullptr`
   * @param[in]  npts number of points (at least 2)
   * @param[in]  bc0  boundary condition at x = X[0]
   * @param[in]  bcn  boundary condition at x = X[npts-1]
   *
   * @throw std::runtime_error if `npts < 2`
   *
   * @par Mathematical details
   * On [X[i], X[i+1]] the cubic spline is
   * \f[
   * S_i(x) = Y[i] + Yp[i](x-X[i]) + \frac{Z[i]}{2}(x-X[i])^2 +
   *          \frac{Z[i+1]-Z[i]}{6h_i}(x-X[i])^3
   * \f]
   * where \f$ h_i = X[i+1] - X[i] \f$ and Z[i] is the second derivative at X[i].
   */
  void CubicSpline_build(
    real_type const      X[],
    real_type const      Y[],
    real_type            Yp[],
    real_type            Ypp[],
    integer const        npts,
    CubicSpline_BC const bc0,
    CubicSpline_BC const bcn );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /**
   * @class CubicSpline
   * @brief Interpolating cubic spline
   *
   * The spline is \f$ C^2 \f$ inside the domain; the boundary conditions
   * (CubicSpline_BC, default `EXTRAPOLATE` at both ends) select the
   * behaviour at the ends. Duplicated nodes split the data in independent
   * pieces, each one built with `NOT_A_KNOT` at the internal break points.
   *
   * @par Typical use
   * @code
   * CubicSpline spline("my_spline");
   * spline.set_initial_BC(CubicSpline_BC::NATURAL);
   * spline.set_final_BC(CubicSpline_BC::NATURAL);
   * spline.build(x_data, y_data);
   * real_type y = spline.eval(x_query);
   * @endcode
   */
  class CubicSpline final : public CubicSplineBase
  {
  private:
    CubicSpline_BC m_bc0 = CubicSpline_BC::EXTRAPOLATE;  ///< boundary condition at the initial point
    CubicSpline_BC m_bcn = CubicSpline_BC::EXTRAPOLATE;  ///< boundary condition at the final point

  public:
    //!
    //! @name Constructors
    //!
    ///@{

    using CubicSplineBase::build;
    using CubicSplineBase::reserve;

    /**
     * @brief Build an empty spline of `CubicSpline` type
     *
     * @param[in] name name of the spline
     */
    explicit CubicSpline( string_view name = "CubicSpline" ) : CubicSplineBase( name ) {}

    /**
     * @brief Spline destructor
     */
    ~CubicSpline() override = default;

    ///@}

    //!
    //! @name Setup
    //!
    ///@{

    /**
     * @brief Set the boundary condition at the initial point x = X[0]
     *
     * Takes effect at the next build().
     *
     * @param[in] bc0 boundary condition
     *
     * @see CubicSpline_BC for the available conditions
     */
    void set_initial_BC( CubicSpline_BC bc0 ) { m_bc0 = bc0; }

    /**
     * @brief Set the boundary condition at the final point x = X[npts-1]
     *
     * Takes effect at the next build().
     *
     * @param[in] bcn boundary condition
     *
     * @see CubicSpline_BC for the available conditions
     */
    void set_final_BC( CubicSpline_BC bcn ) { m_bcn = bcn; }

    // --------------------------- VIRTUALS -----------------------------------

    /**
     * @brief Build the spline from the stored data
     *
     * The nodes must be non-decreasing. The data are split at duplicated
     * nodes into strictly increasing pieces; a cubic spline is built on each
     * piece (the user boundary conditions at the two ends, `NOT_A_KNOT` at
     * the internal break points). An isolated node between two duplicates
     * gets `Yp = 0`.
     *
     * @throw std::runtime_error if `npts < 2`, if the data contain NaN or
     *        if the nodes are decreasing
     */
    void build() override;

    /**
     * @brief Setup the spline using a GenericContainer
     *
     * @param[in] gc GenericContainer with data and options
     *
     * @par Required fields
     * - `"xdata"`: vector of x-coordinates
     * - `"ydata"`: vector of y-coordinates
     *
     * @par Optional fields
     * - `"bc_begin"`: initial boundary condition (`"extrapolate"`, `"natural"`,
     *                 `"parabolic"`, `"not_a_knot"`)
     * - `"bc_end"`: final boundary condition (same values as `bc_begin`)
     *
     * @throw std::runtime_error if a required field is missing or invalid,
     *        or if a boundary condition name is unknown
     * @warning a warning is printed when `bc_begin`/`bc_end` is missing
     *          (`extrapolate` is used) and for unrecognized fields
     *
     * @code
     * GenericContainer gc;
     * gc["xdata"].set_vec_real( { 0, 1, 2, 3 } );
     * gc["ydata"].set_vec_real( { 0, 1, 4, 9 } );
     * gc["bc_begin"] = "natural";
     * gc["bc_end"]   = "natural";
     * spline.setup(gc);
     * @endcode
     */
    void setup( GenericContainer const & gc ) override;

    ///@}

    /**
     * @brief Return the spline type
     *
     * @return SplineType1D::CUBIC
     */
    [[nodiscard]] SplineType1D type() const override { return SplineType1D::CUBIC; }

#ifdef SPLINES_BACK_COMPATIBILITY
    /// @deprecated use set_initial_BC()
    /// @param[in] bc0 boundary condition
    void setInitialBC( CubicSpline_BC bc0 ) { m_bc0 = bc0; }

    /// @deprecated use set_final_BC()
    /// @param[in] bcn boundary condition
    void setFinalBC( CubicSpline_BC bcn ) { m_bcn = bcn; }
#endif
  };

}  // namespace Splines

// EOF: SplineCubic.hxx
