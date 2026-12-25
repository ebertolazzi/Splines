/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2026                                                      |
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

/**
 * @file SplineUtils.hxx
 * @brief Utility functions for checking monotonicity of cubic and quintic splines
 * @author Enrico Bertolazzi
 * @date 2026
 */

#pragma once

#ifndef SPLINE_UTILS_HXX
#define SPLINE_UTILS_HXX

namespace Splines
{
  /**
   * @brief Check if a cubic spline is monotone
   *
   * This function verifies monotonicity of a cubic Hermite spline. On each interval
   * the derivative is a quadratic polynomial; the spline is monotone iff its minimum
   * on the interval is non-negative (this is the exact Fritsch-Carlson region, tested
   * without dividing by the interval slope, so flat intervals are handled). Both the
   * input data and the resulting spline interpolant are checked.
   * Only non-decreasing data are considered monotone: non-increasing data
   * (Y[i] < Y[i-1]) are reported as -2.
   *
   * @param[in] X     Array of x-coordinates (assumed monotonically increasing)
   * @param[in] Y     Array of y-coordinates
   * @param[in] Yp    Array of first derivatives at each point
   * @param[in] npts  Number of data points
   *
   * @return Monotonicity status:
   *         - -2: Non-monotone data (Y values are not monotone)
   *         - -1: Non-monotone spline (violations of Fritsch-Carlson conditions)
   *         -  0: Monotone but not strictly (flat data interval, or derivative vanishing
   *               at an interior node or inside an interval)
   *         -  1: Strictly monotone (increasing throughout)
   *
   * @note Based on Fritsch & Carlson (1980), "Monotone Piecewise Cubic Interpolation"
   *       and related work in "Methods of Shape-Preserving Spline Approximation"
   *
   * @see Fritsch, F. N., & Carlson, R. E. (1980). SIAM Journal on Numerical Analysis
   */
  integer check_cubic_spline_monotonicity(
    real_type const X[],
    real_type const Y[],
    real_type const Yp[],
    integer const   npts );

  /**
   * @brief Check if a quintic spline is monotone
   *
   * This function verifies monotonicity of a quintic Hermite spline. On each interval
   * the derivative is a quartic polynomial, determined by the end values of Yp, Ypp and
   * by the data increment; the spline is monotone iff this quartic is non-negative on
   * the interval, which is checked exactly at the end points and at the real roots of
   * its (cubic) derivative. Non-increasing data (Y[i] < Y[i-1]) are reported as -2.
   *
   * @param[in] X     Array of x-coordinates (assumed monotonically increasing)
   * @param[in] Y     Array of y-coordinates
   * @param[in] Yp    Array of first derivatives at each point
   * @param[in] Ypp   Array of second derivatives at each point
   * @param[in] npts  Number of data points
   *
   * @return Monotonicity status:
   *         - -2: Non-monotone data (Y values are not monotone)
   *         - -1: Non-monotone spline (derivative becomes negative in some interval)
   *         -  0: Monotone but not strictly (flat data interval, or derivative vanishing
   *               at an interior node or inside an interval)
   *         -  1: Strictly monotone (increasing throughout)
   *
   * @note Based on shape-preserving quintic Hermite interpolation theory.
   *       For quintic splines, the derivative is a quartic polynomial, making
   *       monotonicity analysis more complex than for cubic splines.
   *
   * @see Botsch & Kobbelt, "Shape preserving quintic Hermite interpolation"
   * @see Nielson, G. M., "Monotonicity preserving interpolation of data by quintic splines"
   */
  integer check_quintic_spline_monotonicity(
    real_type const X[],
    real_type const Y[],
    real_type const Yp[],
    real_type const Ypp[],
    integer const   npts );

}  // namespace Splines

#endif

//
// EOF: SplineUtils.hxx
//
