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
 | file: SplinesCinterface.h
 */

/*!
 * \file SplinesCinterface.h
 * \brief Plain C interface to the one-dimensional splines of the library.
 *
 * The functions keep a registry of named splines and operate on the one
 * currently selected (see SPLINE_new() and SPLINE_select()); they can be
 * called from C or from any language with a C foreign function interface.
 * They are implemented in `SplinesCinterface.cc`, compiled into the
 * Splines library.
 */

#pragma once

#ifndef SPLINES_C_INTERFACE_H
#define SPLINES_C_INTERFACE_H

#ifdef __cplusplus
extern "C" {
#endif

  /*!
   *  \name Splines C interface
   *
   *  A process-wide registry of named 1D splines with a "currently
   *  selected" spline. All functions are serialized by a single mutex and
   *  never throw: a C++ exception (e.g. invalid data) is converted into the
   *  error return value of the function (`-1` for `int`, `0` for `double`,
   *  `"ERROR"` for strings, `NULL` for pointers).
   */

  /* @{ */

  /*!
   * Create a new `Spline` object `id` and make it the current one.
   * An existing spline with the same `id` is replaced (it is kept if
   * `type` is invalid).
   *
   * \param[in] id   name of the spline
   * \param[in] type spline type: `constant`, `linear`, `cubic`, `akima`,
   *                 `vanleer`, `pchip`, `quintic_cubic`, `quintic_akima`,
   *                 `quintic_vanleer`, `quintic_pchip` (alias `quintic`);
   *                 case insensitive
   * \return 0 on success, -1 on error (null argument, unknown or unsupported type)
   */
  int
  SPLINE_new(
    char const id[],
    char const type[]
  );

  /*!
   * Select a `Spline` object `id` as the current one.
   *
   * \param[in] id name of the spline
   * \return 0 on success, -1 if `id` does not exist
   */
  int SPLINE_select( char const id[] );

  /*!
   * Delete the `Spline` object `id` (if it is the current one no spline
   * is selected afterwards).
   *
   * \param[in] id name of the spline
   * \return 0 on success, -1 if `id` does not exist
   */
  int SPLINE_delete( char const id[] );

  /*!
   * Print the coefficients of the current `Spline` on `stdout`.
   *
   * \return 0 on success, -1 if no spline is selected
   */
  int SPLINE_print( void );

  /*!
   * Get type of the current `Spline`.
   *
   * \return the type name (e.g. `"SPLINE_CUBIC"`), or a string starting
   *         with `"NOTYPE"` if no spline is selected
   */
  char const * SPLINE_get_type_name( void );

  /*!
   * Get pointer to the internal `Spline` object 'id' (a `Splines::Spline *`,
   * owned by the registry).
   *
   * \param[in] id name of the spline
   * \return the pointer, or `NULL` if `id` does not exist
   */
  void * SPLINE_mem_ptr( char const id[] );

  /*!
   * Set the current `Spline` to an empty spline (remove all its points).
   *
   * \return 0 on success, -1 if no spline is selected
   */
  int SPLINE_init( void );

  /*!
   * Push `(x,y)` interpolation point to the current spline.
   *
   * \param[in] x abscissa, not smaller than the previous one
   * \param[in] y ordinate
   * \return 0 on success, -1 if no spline is selected or `x` decreases
   */
  int SPLINE_push( double x, double y );

  /*!
   * Build the current spline with the points previously inserted.
   *
   * \return 0 on success, -1 if no spline is selected or the build fails
   */
  int SPLINE_build( void );

  /*!
   * Build the current spline with the points passed as arguments.
   *
   * \param[in] x abscissae (non-decreasing)
   * \param[in] y ordinates
   * \param[in] n number of points
   * \return 0 on success, -1 if no spline is selected or the build fails
   */
  int
  SPLINE_build2(
    double const x[],
    double const y[],
    int          n
  );

  /*!
   * Evaluate the current spline at `x`.
   *
   * \param[in] x abscissa
   * \return the value; 0 if no spline is selected or on error
   */
  double SPLINE_eval( double x );

  /*!
   * Evaluate the current spline first derivative at `x`.
   *
   * \param[in] x abscissa
   * \return the first derivative; 0 if no spline is selected or on error
   */
  double SPLINE_eval_D( double x );

  /*!
   * Evaluate the current spline second derivative at `x`.
   *
   * \param[in] x abscissa
   * \return the second derivative; 0 if no spline is selected or on error
   */
  double SPLINE_eval_DD( double x );

  /*!
   * Evaluate the current spline third derivative at `x`.
   *
   * \param[in] x abscissa
   * \return the third derivative; 0 if no spline is selected or on error
   */
  double SPLINE_eval_DDD( double x );

  /*!
   * Evaluate the current spline 4th derivative at `x`.
   *
   * \param[in] x abscissa
   * \return the 4th derivative; 0 if no spline is selected or on error
   */
  double SPLINE_eval_DDDD( double x );

  /*!
   * Evaluate the current spline 5th derivative at `x`.
   *
   * \param[in] x abscissa
   * \return the 5th derivative; 0 if no spline is selected or on error
   */
  double SPLINE_eval_DDDDD( double x );

  /* @} */

#ifdef __cplusplus
}
#endif

#endif

/*
// eof: SplineCinterface.hh
*/
