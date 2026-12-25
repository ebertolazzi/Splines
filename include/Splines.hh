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

#pragma once

#ifndef SPLINES_HH
#define SPLINES_HH

#ifdef __GNUC__
#pragma GCC diagnostic push
#endif

#ifdef __clang__
#pragma clang diagnostic ignored "-Wc++98-compat-pedantic"
#pragma clang diagnostic ignored "-Wc++98-compat"
#pragma clang diagnostic ignored "-Wdocumentation-unknown-command"
#pragma clang diagnostic ignored "-Wglobal-constructors"
#pragma clang diagnostic ignored "-Wpoison-system-directories"
#pragma clang diagnostic ignored "-Wundefined-func-template"
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

#include "SplinesConfig.hh"

#include "Utils_fmt.hh"
#include "Utils_FD.hh"
#include "Utils_search_intervals2.hh"
#include "Utils_TridiagonalSolver.hh"
#include "Utils_AlgoHNewton.hh"

//!
//! Namespace of Splines library
//!
namespace Splines
{

  using std::basic_istream;
  using std::basic_ostream;
  using std::cerr;
  using std::cin;
  using std::copy_n;
  using std::cout;
  using std::exception;
  using std::lower_bound;
  using std::pair;
  using std::runtime_error;
  using std::string;
  using std::string_view;
  using std::vector;

  using real_type = double;  //!< Floating point type for splines
  using integer   = int;     //!< Signed integer type for splines

  using Malloc_real  = Utils::Malloc<real_type>;  //!< Memory pool allocator for `real_type` arrays
  using ostream_type = basic_ostream<char>;       //!< Output stream type used by dump/info methods
  using istream_type = basic_istream<char>;       //!< Input stream type

  using EigenVector = Eigen::Array<real_type, Eigen::Dynamic, 1>;               //!< Dynamic column array of `real_type`
  using EigenMatrix = Eigen::Array<real_type, Eigen::Dynamic, Eigen::Dynamic>;  //!< Dynamic 2D array of `real_type` (column-major)

  using Vec2   = Eigen::Matrix<real_type, 2, 1>;  //!< Fixed size 2-vector
  using Vec4   = Eigen::Matrix<real_type, 4, 1>;  //!< Fixed size 4-vector
  using Vec6   = Eigen::Matrix<real_type, 6, 1>;  //!< Fixed size 6-vector
  using Mat2x2 = Eigen::Matrix<real_type, 2, 2>;  //!< Fixed size 2x2 matrix
  using Mat4x4 = Eigen::Matrix<real_type, 4, 4>;  //!< Fixed size 4x4 matrix (bicubic patch data)
  using Mat6x6 = Eigen::Matrix<real_type, 6, 6>;  //!< Fixed size 6x6 matrix (biquintic patch data)

  using VectorStride = Eigen::InnerStride<Eigen::Dynamic>;              //!< Run-time inner stride for vector maps
  using MatrixStride = Eigen::Stride<Eigen::Dynamic, Eigen::Dynamic>;  //!< Run-time outer/inner strides for matrix maps

  using MapVector        = Eigen::Map<EigenVector>;                          //!< Contiguous mutable vector view on raw memory
  using MapVectorC       = Eigen::Map<EigenVector const>;                    //!< Contiguous read-only vector view on raw memory
  using StridedMapVector = Eigen::Map<EigenVector, 0, VectorStride>;         //!< Strided mutable vector view on raw memory
  using StridedMapVectorC = Eigen::Map<EigenVector const, 0, VectorStride>;  //!< Strided read-only vector view on raw memory

  using MapMatrix        = Eigen::Map<EigenMatrix>;                          //!< Contiguous mutable matrix view (column-major)
  using MapMatrixC       = Eigen::Map<EigenMatrix const>;                    //!< Contiguous read-only matrix view (column-major)
  using StridedMapMatrix = Eigen::Map<EigenMatrix, 0, MatrixStride>;         //!< Strided mutable matrix view
  using StridedMapMatrixC = Eigen::Map<EigenMatrix const, 0, MatrixStride>;  //!< Strided read-only matrix view

  using RefVector  = Eigen::Ref<EigenVector, 0, VectorStride>;        //!< Mutable reference to any (strided) vector expression
  using RefVectorC = Eigen::Ref<EigenVector const, 0, VectorStride>;  //!< Read-only reference to any (strided) vector expression
  using RefMatrix  = Eigen::Ref<EigenMatrix, 0, MatrixStride>;        //!< Mutable reference to any (strided) matrix expression
  using RefMatrixC = Eigen::Ref<EigenMatrix const, 0, MatrixStride>;  //!< Read-only reference to any (strided) matrix expression

  using GC_namespace::GC_type;
  using GC_namespace::map_type;
  using GC_namespace::mat_real_type;
  using GC_namespace::vec_int_type;
  using GC_namespace::vec_real_type;
  using GC_namespace::vec_string_type;
  using GC_namespace::vector_type;

  //!
  //! Print a `std::format` formatted message on `std::cout`.
  //!
  //! \param[in] fmt  format string
  //! \param[in] args arguments to be formatted
  //!
  template <typename... Args> inline void print( std::format_string<Args...> fmt, Args &&... args ) { std::cout << std::format( fmt, std::forward<Args>( args )... ); }

  //!
  //! Print a `std::format` formatted message on `std::cerr`.
  //!
  //! \param[in] fmt  format string
  //! \param[in] args arguments to be formatted
  //!
  template <typename... Args> inline void eprint( std::format_string<Args...> fmt, Args &&... args ) { std::cerr << std::format( fmt, std::forward<Args>( args )... ); }

  //!
  //! Throw a `std::runtime_error` with a `std::format` formatted message.
  //!
  //! \param[in] fmt  format string
  //! \param[in] args arguments to be formatted
  //! \throw std::runtime_error always
  //!
  template <typename... Args> [[noreturn]] inline void SPLINE_error( std::format_string<Args...> fmt, Args &&... args )
  { throw std::runtime_error( std::format( fmt, std::forward<Args>( args )... ) ); }

  //!
  //! Throw a `std::runtime_error` with message `last_error`.
  //!
  //! \param[in] last_error error message
  //! \throw std::runtime_error always
  //!
  [[noreturn]] inline void SPLINE_error( std::string const & last_error ) { throw std::runtime_error( last_error ); }

  //!
  //! Throw a `std::runtime_error` with message `last_error` if `cond` is `false`.
  //!
  //! \param[in] cond       condition that must hold
  //! \param[in] last_error error message
  //! \throw std::runtime_error if `cond` is `false`
  //!
  template <typename... Args> inline void SPLINE_assert( bool cond, char const last_error[] )
  {
    if ( !cond ) SPLINE_error( std::string(last_error) );
  }

  //!
  //! Throw a `std::runtime_error` with message `last_error` if `cond` is `false`.
  //!
  //! \param[in] cond       condition that must hold
  //! \param[in] last_error error message
  //! \throw std::runtime_error if `cond` is `false`
  //!
  template <typename... Args> inline void SPLINE_assert( bool cond, std::string const & last_error )
  {
    if ( !cond ) SPLINE_error( last_error );
  }

  //!
  //! Throw a `std::runtime_error` with a formatted message if `cond` is `false`.
  //!
  //! \param[in] cond condition that must hold
  //! \param[in] fmt  format string of the error message
  //! \param[in] args arguments to be formatted
  //! \throw std::runtime_error if `cond` is `false`
  //!
  template <typename... Args> inline void SPLINE_assert( bool cond, std::format_string<Args...> fmt, Args &&... args )
  {
    if ( !cond ) SPLINE_error( fmt, std::forward<Args>( args )... );
  }

  //!
  //! Print the warning `warn` on `std::cout` if `cond` is `false`.
  //!
  //! \param[in] cond condition that should hold
  //! \param[in] warn warning message
  //!
  template <typename... Args> inline void SPLINE_warning( bool cond, std::string const & warn )
  {
    if ( !cond ) std::cout << warn;
  }

  //!
  //! Print a formatted warning on `std::cout` if `cond` is `false`.
  //!
  //! \param[in] cond condition that should hold
  //! \param[in] fmt  format string of the warning
  //! \param[in] args arguments to be formatted
  //!
  template <typename... Args> inline void SPLINE_warning( bool cond, std::format_string<Args...> fmt, Args &&... args )
  {
    if ( !cond ) print( fmt, std::forward<Args>( args )... );
  }

  //!
  //! Print the current call stack on a stream (declared for back
  //! compatibility; it is not defined by the Splines library itself).
  //!
  void backtrace( ostream_type & );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Associate a number for each type of splines implemented
  using SplineType1D = enum class SplineType1D : integer {
    CONSTANT        = 0,   //!< piecewise constant (ConstantSpline)
    LINEAR          = 1,   //!< piecewise linear (LinearSpline)
    CUBIC           = 2,   //!< \f$ C^2 \f$ cubic spline (CubicSpline)
    AKIMA           = 3,   //!< modified Akima (`makima`) cubic (AkimaSpline)
    VANLEER         = 4,   //!< Van Leer limited cubic (VanLeerSpline)
    PCHIP           = 5,   //!< monotone piecewise cubic Hermite (PchipSpline)
    QUINTIC_CUBIC   = 6,   //!< quintic spline, derivatives from a cubic spline
    QUINTIC_AKIMA   = 7,   //!< quintic spline, derivatives from Akima
    QUINTIC_VANLEER = 8,   //!< quintic spline, derivatives from Van Leer
    QUINTIC_PCHIP   = 9,   //!< quintic spline, derivatives from Pchip
    HERMITE         = 10,  //!< cubic Hermite spline with given derivatives (HermiteSpline)
    SPLINE_SET      = 11,  //!< set of splines sharing the abscissae (SplineSet)
    SPLINE_VEC      = 12   //!< vector valued spline (SplineVec)
  };

  //!
  //! Method used to estimate the nodal derivatives of a quintic, bicubic
  //! or biquintic spline (the same estimators of the 1D cubic splines).
  //!
  using Spline_sub_type = enum class Spline_sub_type : integer {
    CUBIC   = 0,  //!< derivatives of the \f$ C^2 \f$ cubic spline
    PCHIP   = 1,  //!< Fritsch--Butland (Pchip) derivatives
    AKIMA   = 2,  //!< modified Akima (`makima`) derivatives
    VANLEER = 3   //!< Van Leer limited derivatives
  };

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Associate a number for each type of splines implemented
  using SplineType2D = enum class SplineType2D : integer {
    BILINEAR          = 0,  //!< bilinear surface (BilinearSpline)
    BICUBIC_CUBIC     = 1,  //!< bicubic, derivatives from cubic splines
    BICUBIC_AKIMA     = 2,  //!< bicubic, derivatives from Akima
    BICUBIC_VANLEER   = 3,  //!< bicubic, derivatives from Van Leer
    BICUBIC_PCHIP     = 4,  //!< bicubic, derivatives from Pchip
    BIQUINTIC_CUBIC   = 5,  //!< biquintic, derivatives from cubic splines
    BIQUINTIC_AKIMA   = 6,  //!< biquintic, derivatives from Akima
    BIQUINTIC_VANLEER = 7,  //!< biquintic, derivatives from Van Leer
    BIQUINTIC_PCHIP   = 8,  //!< biquintic, derivatives from Pchip
  };

  //!
  //! Convert a (case insensitive) name to a 1D spline type.
  //!
  //! Accepted names: `constant`, `linear`, `cubic`, `akima`, `vanleer`,
  //! `pchip`, `quintic_cubic`, `quintic_akima`, `quintic_vanleer`,
  //! `quintic_pchip` (alias `quintic`), `hermite`, `spline_set`, `spline_vec`.
  //!
  //! \param[in] nin name of the spline type
  //! \return the corresponding SplineType1D
  //! \throw std::runtime_error if the name is unknown
  //!
  SplineType1D string_to_splineType1D( string_view nin );
  //!
  //! Convert a (case insensitive) name to a 2D spline type.
  //!
  //! Accepted names: `bilinear`, `bicubic` (alias of `bicubic_cubic`),
  //! `bicubic_akima`, `bicubic_vanleer`, `bicubic_pchip`, `biquintic`
  //! (alias of `biquintic_cubic`), `biquintic_akima`, `biquintic_vanleer`,
  //! `biquintic_pchip`.
  //!
  //! \param[in] nin name of the spline type
  //! \return the corresponding SplineType2D
  //! \throw std::runtime_error if the name is unknown
  //!
  SplineType2D string_to_splineType2D( string_view nin );
  //!
  //! \param[in] t derivative estimator
  //! \return its name: `"CUBIC"`, `"PCHIP"`, `"AKIMA"` or `"VANLEER"`
  //!
  string       to_string( Spline_sub_type t );
  //!
  //! \param[in] t 1D spline type
  //! \return its name, e.g. `"SPLINE_CUBIC"` (note: QUINTIC_CUBIC gives `"SPLINE_QUINTIC"`)
  //!
  char const * to_string( SplineType1D const t );
  //!
  //! \param[in] t 2D spline type
  //! \return its name, e.g. `"SPLINE2D_BICUBIC_CUBIC"`
  //!
  char const * to_string( SplineType2D const t );

  using GC_namespace::GC_type;
  using GC_namespace::GenericContainer;
  using GC_namespace::map_type;
  using GC_namespace::vec_real_type;
  using GC_namespace::vec_string_type;
  using GC_namespace::vector_type;

  /*
  //   _   _                     _ _
  //  | | | | ___ _ __ _ __ ___ (_) |_ ___
  //  | |_| |/ _ \ '__| '_ ` _ \| | __/ _ \
  //  |  _  |  __/ |  | | | | | | | ||  __/
  //  |_| |_|\___|_|  |_| |_| |_|_|\__\___|
  */

#ifdef AUTODIFF_SUPPORT
  //!
  //! Cubic Hermite basis functions for a generic (e.g. autodiff dual) abscissa,
  //! see Hermite3( real_type, real_type, real_type[] ).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length (must be nonzero)
  //! \param[out] base \f$ h_0, h_1, h_2, h_3 \f$ at `x`
  //!
  template <typename T> inline void Hermite3( T const & x, real_type const H, T base[4] )
  {
    auto X  = x / H;
    base[1] = X * X * ( 3 - 2 * X );
    base[0] = 1 - base[1];
    base[2] = x * ( X * ( X - 2 ) + 1 );
    base[3] = x * X * ( X - 1 );
  }

  //!
  //! Quintic Hermite basis functions for a generic (e.g. autodiff dual) abscissa,
  //! see Hermite5( real_type, real_type, real_type[] ).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length (must be nonzero)
  //! \param[out] base \f$ h_0, \ldots, h_5 \f$ at `x`
  //!
  template <typename T> inline void Hermite5( T const & x, real_type const H, T base[6] )
  {
    // 1. Normalizzazione: t va da 0 a 1
    // Sostituisce le costose divisioni ripetute (invH, invH4, invH5)
    auto s = 1 / H;
    auto t = x * s;
    auto u = 1 - t;  // u è il complemento (H-x)/H

    // 2. Precalcolo delle potenze di t e u
    // Usiamo t*t invece di pow() per velocità
    auto t2 = t * t;
    auto t3 = t2 * t;

    auto u2 = u * u;
    auto u3 = u2 * u;

    // 3. Calcolo delle funzioni di base
    // Polinomio base: h00 = (1 + 3t + 6t^2) * u^3
    auto poly_t = 1 + t * ( 3 + 6 * t );
    auto poly_u = 1 + u * ( 3 + 6 * u );

    // base[0]: Valore al nodo sinistro (x=0)
    base[0] = u3 * poly_t;

    // base[1]: Valore al nodo destro (x=H)
    // Sfrutta la simmetria: scambia t con u
    base[1] = t3 * poly_u;

    // base[2]: Derivata prima al nodo sinistro
    // Scala originale: H * t * (1+3t) * u^3
    base[2] = H * t * u3 * ( 1 + 3 * t );

    // base[3]: Derivata prima al nodo destro
    // Scala originale: -H * u * (1+3u) * t^3
    base[3] = -H * u * t3 * ( 1 + 3 * u );

    // base[4]: Derivata seconda al nodo sinistro
    // Scala originale: 0.5 * H^2 * t^2 * u^3
    const real_type H2_half = ( H * H ) / 2;
    base[4]                 = H2_half * t2 * u3;

    // base[5]: Derivata seconda al nodo destro
    // Scala originale: 0.5 * H^2 * u^2 * t^3
    base[5] = H2_half * u2 * t3;
  }

#endif

  //!
  //! Cubic Hermite basis functions.
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the cubic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 \f$.
  //! The basis is expressed in physical units (no rescaling by \f$ H \f$
  //! is needed by the caller).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base \f$ h_0, h_1, h_2, h_3 \f$ at `x`
  //!
  inline constexpr void Hermite3( real_type const x, real_type const H, real_type base[4] )
  {
    auto X  = x / H;
    base[1] = X * X * ( 3 - 2 * X );
    base[0] = 1 - base[1];
    base[2] = x * ( X * ( X - 2 ) + 1 );
    base[3] = x * X * ( X - 1 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! First derivative of the cubic Hermite basis (see Hermite3()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the cubic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 \f$.
  //! The basis is expressed in physical units (no rescaling by \f$ H \f$
  //! is needed by the caller).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_D first derivatives of \f$ h_0, \ldots, h_3 \f$
  //!
  inline constexpr void Hermite3_D( real_type const x, real_type const H, real_type base_D[4] )
  {
    auto X    = x / H;
    base_D[0] = 6 * X * ( X - 1 ) / H;
    base_D[1] = -base_D[0];
    base_D[2] = ( ( 3 * X - 4 ) * X + 1 );
    base_D[3] = X * ( 3 * X - 2 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Second derivative of the cubic Hermite basis (see Hermite3()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the cubic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 \f$.
  //! The basis is expressed in physical units (no rescaling by \f$ H \f$
  //! is needed by the caller).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_DD second derivatives of \f$ h_0, \ldots, h_3 \f$
  //!
  inline constexpr void Hermite3_DD( real_type const x, real_type const H, real_type base_DD[4] )
  {
    auto X     = x / H;
    base_DD[0] = ( 12 * X - 6 ) / ( H * H );
    base_DD[1] = -base_DD[0];
    base_DD[2] = ( 6 * X - 4 ) / H;
    base_DD[3] = ( 6 * X - 2 ) / H;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Third derivative of the cubic Hermite basis (see Hermite3());
  //! it is constant on the interval, so the abscissa is unused.
  //!
  //! \param[in]  H        interval length (must be nonzero)
  //! \param[out] base_DDD third derivatives of \f$ h_0, \ldots, h_3 \f$
  //!
  inline constexpr void Hermite3_DDD( real_type, real_type const H, real_type base_DDD[4] )
  {
    base_DDD[0] = 12 / ( H * H * H );
    base_DDD[1] = -base_DDD[0];
    base_DDD[2] = 6 / ( H * H );
    base_DDD[3] = base_DDD[2];
  }

  // --------------------------------------------------------------------------

  //!
  //! Quintic Hermite basis functions.
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the quintic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 + y''_0 h_4 + y''_1 h_5 \f$
  //! (basis in physical units).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base \f$ h_0, \ldots, h_5 \f$ at `x`
  //!
  inline constexpr void Hermite5( real_type x, real_type H, real_type base[6] )
  {
    // 1. Normalizzazione: t va da 0 a 1
    // Sostituisce le costose divisioni ripetute (invH, invH4, invH5)
    const real_type s = 1 / H;
    const real_type t = x * s;
    const real_type u = 1 - t;  // u è il complemento (H-x)/H

    // 2. Precalcolo delle potenze di t e u
    // Usiamo t*t invece di pow() per velocità
    const real_type t2 = t * t;
    const real_type t3 = t2 * t;

    const real_type u2 = u * u;
    const real_type u3 = u2 * u;

    // 3. Calcolo delle funzioni di base
    // Polinomio base: h00 = (1 + 3t + 6t^2) * u^3
    const real_type poly_t = 1 + t * ( 3 + 6 * t );
    const real_type poly_u = 1 + u * ( 3 + 6 * u );

    // base[0]: Valore al nodo sinistro (x=0)
    base[0] = u3 * poly_t;

    // base[1]: Valore al nodo destro (x=H)
    // Sfrutta la simmetria: scambia t con u
    base[1] = t3 * poly_u;

    // base[2]: Derivata prima al nodo sinistro
    // Scala originale: H * t * (1+3t) * u^3
    base[2] = H * t * u3 * ( 1 + 3 * t );

    // base[3]: Derivata prima al nodo destro
    // Scala originale: -H * u * (1+3u) * t^3
    base[3] = -H * u * t3 * ( 1 + 3 * u );

    // base[4]: Derivata seconda al nodo sinistro
    // Scala originale: 0.5 * H^2 * t^2 * u^3
    const real_type H2_half = ( H * H ) / 2;
    base[4]                 = H2_half * t2 * u3;

    // base[5]: Derivata seconda al nodo destro
    // Scala originale: 0.5 * H^2 * u^2 * t^3
    base[5] = H2_half * u2 * t3;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! First derivative of the quintic Hermite basis (see Hermite5()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the quintic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 + y''_0 h_4 + y''_1 h_5 \f$
  //! (basis in physical units).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_D first derivatives of \f$ h_0, \ldots, h_5 \f$
  //!
  inline constexpr void Hermite5_D( real_type x, real_type H, real_type base_D[6] )
  {
    // 1. Normalizzazione
    // t = x/H, u = (H-x)/H = 1-t
    const real_type s = 1 / H;
    const real_type t = x * s;
    const real_type u = 1 - t;

    // 2. Precalcolo potenze
    const real_type t2 = t * t;
    const real_type u2 = u * u;

    // 3. Calcolo Derivate
    // Nota: La derivata rispetto a x scala di (1/H) rispetto alla derivata su t.

    // --- Basi 0 e 1 (Valori ai nodi) ---
    // Derivata del Quintic Step: 30 * t^2 * u^2 / H
    // common = 30 * t^2 * u^2 * s
    const real_type common = ( 30 * s ) * t2 * u2;

    base_D[0] = -common;
    base_D[1] = common;

    // --- Basi 2 e 3 (Derivate Prime ai nodi) ---
    // Polinomio derivato base: p(t) = (1 - 3t) * (1 + 5t)
    // base_D[2] = u^2 * p(t)
    // base_D[3] = t^2 * p(u)  <-- Simmetria perfetta

    // Espressione fattorizzata per stabilità e velocità
    base_D[2] = u2 * ( 1 - 3 * t ) * ( 1 + 5 * t );

    base_D[3] = t2 * ( 1 - 3 * u ) * ( 1 + 5 * u );

    // --- Basi 4 e 5 (Derivate Seconde ai nodi) ---
    // Polinomio derivato base: q(t) = t * (2 - 5t)
    // Scala fisica: 0.5 * H

    const real_type h_half = H / 2;

    base_D[4] = h_half * u2 * t * ( 2 - 5 * t );

    // Nota il segno meno per simmetria speculare sulla derivata
    base_D[5] = -h_half * t2 * u * ( 2 - 5 * u );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Second derivative of the quintic Hermite basis (see Hermite5()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the quintic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 + y''_0 h_4 + y''_1 h_5 \f$
  //! (basis in physical units).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_DD second derivatives of \f$ h_0, \ldots, h_5 \f$
  //!
  inline constexpr void Hermite5_DD( real_type x, real_type H, real_type base_DD[6] )
  {
    // 1. Normalizzazione
    // s = 1/H, s2 = 1/H^2
    const real_type s  = 1 / H;
    const real_type s2 = s * s;

    // t = x/H (da 0 a 1), u = 1 - t
    const real_type t = x * s;
    const real_type u = 1 - t;

    // 2. Termini comuni
    // Molte basi condividono il termine t * u
    const real_type tu = t * u;

    // --- Basi 0 e 1 (Valori ai nodi) ---
    // Formula originale normalizzata: 60/H^2 * t * u * (1 - 2t)
    // Nota: (1 - 2t) è equivalente a (u - t)

    const real_type common = ( 60 * s2 ) * tu * ( u - t );

    base_DD[0] = -common;
    base_DD[1] = common;

    // --- Basi 2 e 3 (Derivate Prime ai nodi) ---
    // Scala fisica: 1/H
    // Base 2: 12/H * t * u * (5t - 3)
    // Base 3: 12/H * t * u * (5t - 2)

    const real_type k_tan = ( 12 * s ) * tu;

    base_DD[2] = k_tan * ( 5 * t - 3 );
    base_DD[3] = k_tan * ( 5 * t - 2 );

    // --- Basi 4 e 5 (Derivate Seconde ai nodi) ---
    // Scala fisica: 1 (Adimensionale rispetto a H nella derivata seconda)
    // Base 4: u * (1 - 8t + 10t^2)
    // Base 5: t * (3 - 12t + 10t^2)

    // Sfruttiamo la simmetria: Base5(t) = Base4(u)
    // Calcoliamo il polinomio 'p' usando t per base 4, e u per base 5.
    // p(v) = 1 - 8v + 10v^2

    // Base 4 (lato sinistro, usa t per il polinomio interno)
    // Nota: L'espressione u * (...) deriva dalla fattorizzazione
    base_DD[4] = u * ( 1 + t * ( 10 * t - 8 ) );

    // Base 5 (lato destro, usa u per il polinomio interno per simmetria)
    // Equivale a: t * (3 - 12t + 10t^2)
    base_DD[5] = t * ( 1 + u * ( 10 * u - 8 ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!
  //! Third derivative of the quintic Hermite basis (see Hermite5()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the quintic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 + y''_0 h_4 + y''_1 h_5 \f$
  //! (basis in physical units).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_DDD third derivatives of \f$ h_0, \ldots, h_5 \f$
  //!
  inline constexpr void Hermite5_DDD( real_type x, real_type H, real_type base_DDD[6] )
  {
    // 1. Normalizzazione
    const real_type s = 1 / H;
    const real_type t = x * s;

    // t^2 per valutare le quadratiche
    const real_type t2 = t * t;

    // 2. Fattori di scala precalcolati
    // Base 0,1 scalano con 1/H^3
    // Base 2,3 scalano con 1/H^2
    // Base 4,5 scalano con 1/H
    const real_type s2 = s * s;
    const real_type s3 = s2 * s;

    // --- Basi 0 e 1 ---
    // Polinomio: 60 * (6t - 6t^2 - 1)
    const real_type k0     = 60 * s3;
    const real_type common = k0 * ( 6 * ( t - t2 ) - 1 );

    base_DDD[0] = common;
    base_DDD[1] = -common;

    // --- Basi 2 e 3 ---
    // Base 2: 12 * (16t - 15t^2 - 3)
    // Base 3: 12 * (14t - 15t^2 - 2)
    const real_type k1 = real_type( 12 ) * s2;

    // Fattorizzazione di Horner per risparmiare 1 mul: t*(16 - 15t) - 3
    base_DDD[2] = k1 * ( t * ( 16 - 15 * t ) - real_type( 3 ) );

    // Fattorizzazione: t*(14 - 15t) - 2
    base_DDD[3] = k1 * ( t * ( 14 - 15 * t ) - real_type( 2 ) );

    // --- Basi 4 e 5 ---
    // Base 4: 3 * (12t - 10t^2 - 3)
    // Base 5: 3 * (10t^2 - 8t + 1)
    const real_type k2 = 3 * s;

    base_DDD[4] = k2 * ( t * ( 12 - 10 * t ) - 3 );

    base_DDD[5] = k2 * ( t * ( 10 * t - 8 ) + 1 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Fourth derivative of the quintic Hermite basis (see Hermite5()).
  //!
  //! On an interval of length \f$ H \f$ with local abscissa \f$ x\in[0,H] \f$
  //! the quintic Hermite interpolant is
  //! \f$ p(x) = y_0 h_0 + y_1 h_1 + y'_0 h_2 + y'_1 h_3 + y''_0 h_4 + y''_1 h_5 \f$
  //! (basis in physical units).
  //!
  //! \param[in]  x    local abscissa \f$ x - x_i \f$
  //! \param[in]  H    interval length \f$ x_{i+1} - x_i \f$ (must be nonzero)
  //! \param[out] base_DDDD fourth derivatives of \f$ h_0, \ldots, h_5 \f$
  //!
  inline constexpr void Hermite5_DDDD( real_type x, real_type H, real_type base_DDDD[6] )
  {
    // 1. Normalizzazione
    // s = 1/H, t = x/H
    const real_type s = 1 / H;
    const real_type t = x * s;

    // 2. Fattori di scala
    // Base 0,1 scalano con 1/H^4
    // Base 2,3 scalano con 1/H^3
    // Base 4,5 scalano con 1/H^2
    const real_type s2 = s * s;
    const real_type s3 = s2 * s;
    const real_type s4 = s2 * s2;

    // --- Basi 0 e 1 ---
    // Originale: (360*H - 720*x) / H^5
    // Normalizzato: 360/H^4 * (1 - 2t)
    const real_type k0    = 360 * s4;
    const real_type term0 = k0 * ( 1 - 2 * t );

    base_DDDD[0] = term0;
    base_DDDD[1] = -term0;

    // --- Basi 2 e 3 ---
    // Costante comune: 24 / H^3
    const real_type k1 = 24 * s3;

    // Base 2: k1 * (8 - 15t)
    base_DDDD[2] = k1 * ( 8 - 15 * t );

    // Base 3: k1 * (7 - 15t)
    base_DDDD[3] = k1 * ( 7 - 15 * t );

    // --- Basi 4 e 5 ---
    // Costante comune: 12 / H^2
    const real_type k2 = 12 * s2;

    // Base 4: k2 * (3 - 5t)
    base_DDDD[4] = k2 * ( 3 - 5 * t );

    // Base 5: k2 * (5t - 2)
    base_DDDD[5] = k2 * ( 5 * t - 2 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Fifth derivative of the quintic Hermite basis (see Hermite5());
  //! it is constant on the interval, so the abscissa is unused.
  //!
  //! \param[in]  H          interval length (must be nonzero)
  //! \param[out] base_DDDDD fifth derivatives of \f$ h_0, \ldots, h_5 \f$
  //!
  inline constexpr void Hermite5_DDDDD( real_type /*x*/, real_type H, real_type base_DDDDD[6] )
  {
    // 1. Unica divisione necessaria
    const real_type s = 1 / H;

    // 2. Calcolo delle potenze di s (moltiplicazioni)
    // s3 = 1/H^3, s4 = 1/H^4, s5 = 1/H^5
    const real_type s2 = s * s;
    const real_type s3 = s2 * s;
    const real_type s4 = s2 * s2;  // Oppure s3 * s
    const real_type s5 = s4 * s;

    // 3. Calcolo delle costanti
    // Nota: Le derivate sono costanti, quindi calcoliamo solo i valori scalari.

    // --- Basi 0 e 1 (Valore) ---
    // Derivata 5a scala con 1/H^5
    const real_type c0 = 720 * s5;

    base_DDDDD[0] = -c0;
    base_DDDDD[1] = c0;

    // --- Basi 2 e 3 (Derivata) ---
    // Derivata 5a scala con 1/H^4 (poiché H^1 * H^-5 = H^-4)
    const real_type c1 = 360 * s4;

    // Entrambe negative perché il coefficiente di x^5 nelle basi originali
    // ha lo stesso segno relativo per le derivate (antisimmetria nello sviluppo)
    base_DDDDD[2] = -c1;
    base_DDDDD[3] = -c1;

    // --- Basi 4 e 5 (Curvatura) ---
    // Derivata 5a scala con 1/H^3 (poiché H^2 * H^-5 = H^-3)
    const real_type c2 = 60 * s3;

    base_DDDDD[4] = -c2;
    base_DDDDD[5] = c2;
  }

  //!
  //! Convert polynomial defined using Hermite base
  //!
  //! \f[ p(x) = p_0 h_0(x) + p_1 h_1(x) +  p'_0 h_2(x) + p'_1 h_3(x) \f]
  //!
  //! to standard form in the local abscissa \f$ x \in [0,H] \f$
  //!
  //! \f[ p(x) = A x^3 + B x^2 + C x + D \f]
  //!
  //! \param[in]  H   interval length (must be nonzero)
  //! \param[in]  P0  value at \f$ x=0 \f$
  //! \param[in]  P1  value at \f$ x=H \f$
  //! \param[in]  DP0 first derivative at \f$ x=0 \f$
  //! \param[in]  DP1 first derivative at \f$ x=H \f$
  //! \param[out] A   coefficient of \f$ x^3 \f$
  //! \param[out] B   coefficient of \f$ x^2 \f$
  //! \param[out] C   coefficient of \f$ x \f$
  //! \param[out] D   constant term
  //!
  static inline constexpr void Hermite3_to_poly(
    real_type   H,
    real_type   P0,
    real_type   P1,
    real_type   DP0,
    real_type   DP1,
    real_type & A,
    real_type & B,
    real_type & C,
    real_type & D )
  {
    const real_type invH  = real_type( 1 ) / H;
    const real_type slope = ( P1 - P0 ) * invH;  // Pendenza media (Secante)

    // Precalcolo inverso quadrato
    const real_type invH2 = invH * invH;

    // A = (Sum(derivs) - 2*slope) / H^2
    // Corrisponde a: (DP0 + DP1 - 2*(P1-P0)/H) / H^2
    A = ( ( DP0 + DP1 ) - 2 * slope ) * invH2;

    // B = (3*slope - (2*DP0 + DP1)) / H
    // Corrisponde a: (3*(P1-P0)/H - 2*DP0 - DP1) / H
    B = ( 3 * slope - ( 2 * DP0 + DP1 ) ) * invH;

    // C = Derivata iniziale
    C = DP0;

    // D = Posizione iniziale
    D = P0;
  }

  //!
  //! Convert polynomial defined using Hermite base
  //!
  //! \f[
  //! p(x) = p_0 h_0(t) + p_1 h_1(t) +
  //! p'_0 h_2(t) + p'_1 h_3(t) +
  //! p''_0 h_4(t) + p''_1 h_5(t)
  //! \f]
  //!
  //! to standard form in the local abscissa \f$ x \in [0,h] \f$
  //!
  //! \f[ p(x) = A x^5 + B x^4 + C x^3 + D x^2 + E x + F \f]
  //!
  //! \param[in]  h    interval length (must be nonzero)
  //! \param[in]  P0   value at \f$ x=0 \f$
  //! \param[in]  P1   value at \f$ x=h \f$
  //! \param[in]  DP0  first derivative at \f$ x=0 \f$
  //! \param[in]  DP1  first derivative at \f$ x=h \f$
  //! \param[in]  DDP0 second derivative at \f$ x=0 \f$
  //! \param[in]  DDP1 second derivative at \f$ x=h \f$
  //! \param[out] A    coefficient of \f$ x^5 \f$
  //! \param[out] B    coefficient of \f$ x^4 \f$
  //! \param[out] C    coefficient of \f$ x^3 \f$
  //! \param[out] D    coefficient of \f$ x^2 \f$
  //! \param[out] E    coefficient of \f$ x \f$
  //! \param[out] F    constant term
  //!
  static inline constexpr void Hermite5_to_poly(
    real_type   h,
    real_type   P0,
    real_type   P1,
    real_type   DP0,
    real_type   DP1,
    real_type   DDP0,
    real_type   DDP1,
    real_type & A,
    real_type & B,
    real_type & C,
    real_type & D,
    real_type & E,
    real_type & F )
  {
    // 1. Inverso di h (type-safe)
    const real_type invH = 1 / h;

    // 2. Precalcoli
    // Pendenza media (Velocità secante)
    const real_type slope = ( P1 - P0 ) * invH;

    // Accelerazioni dimezzate (moltiplicazione vs divisione)
    const real_type half_DDP0 = DDP0 / 2;
    const real_type half_DDP1 = DDP1 / 2;

    // 3. Potenze dell'inverso
    const real_type invH2 = invH * invH;
    const real_type invH3 = invH2 * invH;

    // 4. Calcolo Coefficienti

    // Grado 0, 1, 2
    F = P0;
    E = DP0;
    D = half_DDP0;

    // Grado 3 (C)
    // Correzione: Parentesi aggiunte per moltiplicare TUTTO per invH
    // Struttura: ( [Accelerazione] + [Velocità]*invH ) * invH
    // Risultato dimensionale: Accelerazione/H -> P/H^3
    C = ( ( half_DDP1 - 3 * half_DDP0 ) + invH * ( 10 * slope - ( 6 * DP0 + 4 * DP1 ) ) ) * invH;

    // Grado 4 (B)
    // Struttura: ( [Accelerazione] + [Velocità]*invH ) * invH^2
    // Risultato dimensionale: Accelerazione/H^2 -> P/H^4
    B = ( ( 3 * half_DDP0 - 2 * half_DDP1 ) + invH * ( ( 8 * DP0 + 7 * DP1 ) - 15 * slope ) ) * invH2;

    // Grado 5 (A)
    // Struttura: ( [Accelerazione] + [Velocità]*invH ) * invH^3
    // Risultato dimensionale: Accelerazione/H^3 -> P/H^5
    A = ( ( half_DDP1 - half_DDP0 ) + invH * ( 6 * slope - 3 * ( DP0 + DP1 ) ) ) * invH3;
  }

}  // namespace Splines

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#include "Splines/SplineUtils.hxx"
#include "Splines/SplineParametrization.hxx"

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

namespace Splines
{

  //!
  //! Chain rule for a scalar function f evaluated at a first order dual number.
  //! `f0`, `f1` are f(a) and f'(a) at a = x.val.
  //!
  //! \param[in] x  first order dual argument
  //! \param[in] f0 \f$ f(a) \f$
  //! \param[in] f1 \f$ f'(a) \f$
  //! \return the dual number \f$ (f(a), f'(a)\,\dot{x}) \f$
  //!
  [[nodiscard]] inline autodiff::dual1st chain_dual( autodiff::dual1st const & x, real_type const f0, real_type const f1 )
  {
    autodiff::dual1st r;
    r.val  = f0;
    r.grad = f1 * x.grad;
    return r;
  }

  //!
  //! Chain rule for a scalar function f evaluated at a second order dual number.
  //! `f0`, `f1`, `f2` are f(a), f'(a), f''(a) at a = x.val.val.
  //! With x = ( (a, b), (c, d) ) the result is
  //! ( ( f, f' b ), ( f' c, f'' b c + f' d ) ): the two seeds b and c are kept
  //! distinct, so mixed second derivatives (Hessians) are correct.
  //!
  //! \param[in] x  second order dual argument
  //! \param[in] f0 \f$ f(a) \f$
  //! \param[in] f1 \f$ f'(a) \f$
  //! \param[in] f2 \f$ f''(a) \f$
  //! \return \f$ f \f$ applied to `x` with the full second order chain rule
  //!
  [[nodiscard]] inline autodiff::dual2nd
  chain_dual( autodiff::dual2nd const & x, real_type const f0, real_type const f1, real_type const f2 )
  {
    autodiff::dual2nd r;
    r.val.val   = f0;
    r.val.grad  = f1 * x.val.grad;
    r.grad.val  = f1 * x.grad.val;
    r.grad.grad = f2 * x.val.grad * x.grad.val + f1 * x.grad.grad;
    return r;
  }

  /*\
   |   ____        _ _
   |  / ___| _ __ | (_)_ __   ___
   |  \___ \| '_ \| | | '_ \ / _ \
   |   ___) | |_) | | | | | |  __/
   |  |____/| .__/|_|_|_| |_|\___|
   |        |_|
  \*/
  //!
  //! \brief Abstract base class of all the one-dimensional splines.
  //!
  //! Spline Management Class: it stores the nodes, handles the search of the
  //! interval containing `x` and defines the common evaluation interface.
  //!
  class Spline
  {
    friend class SplineSet;

  protected:
    string const m_name;                             //!< name of the spline
    bool         m_curve_is_closed         = false;  //!< `true` if the abscissa is wrapped periodically
    bool         m_curve_can_extend        = true;   //!< `false` if the spline is marked as bounded
    bool         m_curve_extended_constant = false;  //!< `true` if extrapolation is constant

    integer     m_npts          = 0;        //!< number of stored points
    integer     m_npts_reserved = 0;        //!< number of points that fit in the allocated memory
    real_type * m_X             = nullptr;  //!< x-nodes (allocated in the derived class!)
    real_type * m_Y             = nullptr;  //!< y-nodes (allocated in the derived class!)

    Utils::SearchInterval<real_type, integer> m_search;  //!< interval search engine on `m_X`

  protected:
    //!
    //! Copy the closed/bounded/extended-constant flags from another spline.
    //!
    //! \param[in] S spline whose flags are copied
    //!
    void copy_flags( Spline const & S )
    {
      m_curve_is_closed         = S.m_curve_is_closed;
      m_curve_can_extend        = S.m_curve_can_extend;
      m_curve_extended_constant = S.m_curve_extended_constant;
    }

  public:
    //! Copy construction is disabled.
    Spline( Spline const & )                   = delete;
    //! Copy assignment is disabled.
    Spline const & operator=( Spline const & ) = delete;

    //! \name Constructors
    ///@{

    //!
    //! spline constructor
    //!
    //! \param[in] name name of the spline (used in messages)
    //!
    explicit Spline( string_view const name = "Spline" ) : m_name( name )
    { m_search.setup( &m_name, &m_npts, &m_X, &m_curve_is_closed, &m_curve_can_extend ); }

    //!
    //! spline destructor
    //!
    virtual ~Spline() = default;

    ///@}

    //!
    //! \name Open/Close
    //!
    ///@{

    //!
    //! \return string with the name of the spline
    //!
    [[nodiscard]] string_view name() const noexcept { return m_name; }

    //! \return `true` if spline is a closed spline
    [[nodiscard]] bool is_closed() const noexcept { return m_curve_is_closed; }
    //!
    //! Set spline as a closed spline.
    //! When evaluated, a parameter outside the domain
    //! is wrapped cyclically into \f$ [x_{\min}, x_{\max}] \f$ before evaluation.
    //!
    void make_closed() { m_curve_is_closed = true; }
    //!
    //! Set spline as an opened spline (the default).
    //! When evaluated, a parameter outside the domain is not wrapped:
    //! the spline is extrapolated with the polynomial of the first/last
    //! non-degenerate interval (or with a constant, see make_extended_constant()).
    //!
    void make_opened() { m_curve_is_closed = false; }

    //!
    //! \return `true` if the spline is marked as bounded (see make_bounded())
    //!
    [[nodiscard]] bool is_bounded() const noexcept { return !m_curve_can_extend; }
    //!
    //! Set spline as unbounded (the default).
    //! When evaluated, a parameter outside the domain gives an
    //! extrapolated value (constant if make_extended_constant() was called).
    //!
    void make_unbounded() { m_curve_can_extend = true; }
    //!
    //! Set spline as bounded.
    //!
    //! \note The flag is stored (and saved/restored with the spline) but the
    //! interval search does not enforce it yet: evaluation outside the domain
    //! is still extrapolated with the first/last polynomial and does not raise
    //! an error. A bounded spline ignores make_extended_constant().
    //!
    void make_bounded() { m_curve_can_extend = false; }

    //!
    //! \return `true` if the spline extend with a constant value
    //!
    [[nodiscard]] bool is_extended_constant() const noexcept { return m_curve_extended_constant; }
    //!
    //! Set spline to extend constant.
    //! When evaluated, a parameter outside the domain gives the value
    //! at the nearest end node and zero derivatives (only when the spline
    //! is unbounded; supported by the linear, cubic and quintic families).
    //!
    void make_extended_constant() { m_curve_extended_constant = true; }
    //!
    //! Set spline to extend NOT constant (the default).
    //! When evaluated, a parameter outside the domain gives the value
    //! extrapolated with the first/last spline polynomial.
    //!
    void make_extended_not_constant() { m_curve_extended_constant = false; }

    ///@}

    //! \name Spline Data Info
    ///@{

    //!
    //! \return `true` if the spline is empty (no points)
    //!
    [[nodiscard]] bool empty() const noexcept { return m_npts == 0; }

    //!
    //! \return the number of support points of the spline.
    //!
    [[nodiscard]] integer num_points() const noexcept { return m_npts; }

    //!
    //! \return pointer to the `num_points()` x-nodes.
    //!
    [[nodiscard]] real_type const * x_nodes() const noexcept { return m_X; }

    //!
    //! \return pointer to the `num_points()` y-nodes.
    //!
    [[nodiscard]] real_type const * y_nodes() const noexcept { return m_Y; }

    //!
    //! \param[in] i node index, `0 <= i < num_points()` (not checked)
    //! \return the i-th node of the spline (x component).
    //!
    [[nodiscard]] real_type x_node( integer const i ) const noexcept { return m_X[i]; }

    //!
    //! \param[in] i node index, `0 <= i < num_points()` (not checked)
    //! \return the i-th node of the spline (y component).
    //!
    [[nodiscard]] real_type y_node( integer const i ) const noexcept { return m_Y[i]; }

    //!
    //! \return first node of the spline (x component); the spline must not be empty.
    //!
    [[nodiscard]] real_type x_begin() const noexcept { return m_X[0]; }

    //!
    //! \return first node of the spline (y component); the spline must not be empty.
    //!
    [[nodiscard]] real_type y_begin() const noexcept { return m_Y[0]; }

    //!
    //! \return last node of the spline (x component); the spline must not be empty.
    //!
    [[nodiscard]] real_type x_end() const noexcept { return m_X[m_npts - 1]; }

    //!
    //! \return last node of the spline (y component); the spline must not be empty.
    //!
    [[nodiscard]] real_type y_end() const noexcept { return m_Y[m_npts - 1]; }

    //!
    //! \return the first x-node, i.e. the left end of the domain
    //!
    [[nodiscard]] real_type x_min() const noexcept { return m_X[0]; }

    //!
    //! \return the last x-node, i.e. the right end of the domain
    //!
    [[nodiscard]] real_type x_max() const noexcept { return m_X[m_npts - 1]; }

    //!
    //! \return the minimum of the y-nodes (for a ConstantSpline the last
    //!         node, which carries no value, is skipped). It is the minimum of
    //!         the data, not of the spline: see y_min_max() for that.
    //!
    [[nodiscard]] real_type y_min() const
    {
      integer N = ( type() == SplineType1D::CONSTANT ) ? m_npts - 1 : m_npts;
      return *std::min_element( m_Y, m_Y + N );
    }

    //!
    //! \return the maximum of the y-nodes (for a ConstantSpline the last
    //!         node is skipped). See y_min_max() for the maximum of the spline.
    //!
    [[nodiscard]] real_type y_max() const
    {
      integer N = ( type() == SplineType1D::CONSTANT ) ? m_npts - 1 : m_npts;
      return *std::max_element( m_Y, m_Y + N );
    }

    //!
    //! Search the max and min values of `y` along the spline
    //! with the corresponding `x` position
    //!
    //! \param[out] i_min_pos interval where is the minimum
    //! \param[out] x_min_pos where is the minimum
    //! \param[out] y_min     the minimum value
    //! \param[out] i_max_pos interval where is the maximum
    //! \param[out] x_max_pos where is the maximum
    //! \param[out] y_max     the maximum value
    //! \throw std::runtime_error in this base implementation (types that
    //!        support it override the method)
    //!
    virtual void y_min_max(
      integer &   i_min_pos,
      real_type & x_min_pos,
      real_type & y_min,
      integer &   i_max_pos,
      real_type & x_max_pos,
      real_type & y_max ) const
    {
      i_min_pos = i_max_pos = 0;
      x_min_pos = y_min = x_max_pos = y_max = 0;
      SPLINE_error( "In spline: {} y_min_max not implemented\n", info() );
    }

    //!
    //! Search all the local max and min values of `y` along the spline
    //! with the corresponding `x` positions
    //!
    //! \param[out] i_min_pos intervals of the minima
    //! \param[out] x_min_pos positions of the minima
    //! \param[out] y_min     the minimum values
    //! \param[out] i_max_pos intervals of the maxima
    //! \param[out] x_max_pos positions of the maxima
    //! \param[out] y_max     the maximum values
    //! \throw std::runtime_error in this base implementation (types that
    //!        support it override the method)
    //!
    virtual void y_min_max(
      vector<integer> &   i_min_pos,
      vector<real_type> & x_min_pos,
      vector<real_type> & y_min,
      vector<integer> &   i_max_pos,
      vector<real_type> & x_max_pos,
      vector<real_type> & y_max ) const
    {
      i_min_pos.clear();
      i_max_pos.clear();
      x_min_pos.clear();
      x_max_pos.clear();
      y_min.clear();
      y_max.clear();
      SPLINE_error( "In spline: {} y_min_max not implemented\n", info() );
    }
    ///@}

    //! \name Build
    ///@{

    //!
    //! Build a spline using data in `GenericContainer` (same as setup()).
    //!
    //! \param[in] gc data, see setup( GenericContainer const & )
    //!
    void build( GenericContainer const & gc ) { setup( gc ); }

    //!
    //! Build a spline using data in a file `file_name` (same as setup()).
    //!
    //! \param[in] file_name JSON, YAML or TOML file, see setup( string const & )
    //!
    void build( string const & file_name ) { setup( file_name ); }

    //!
    //! Build a spline.
    //!
    //! \param[in] x    vector of x-coordinates (non-decreasing)
    //! \param[in] incx access elements as `x[0]`, `x[incx]`, `x[2*incx]`,...
    //! \param[in] y    vector of y-coordinates
    //! \param[in] incy access elements as `y[0]`, `y[incy]`, `y[2*incy]`,...
    //! \param[in] n    total number of points
    //! \throw std::runtime_error if the data are not valid for the spline
    //!        type (e.g. decreasing `x`)
    //!
    template <typename VectorX, typename VectorY>
    void build( VectorX const & x, integer const incx, VectorY const & y, integer const incy, integer n )
    {
      reserve( n );
      for ( integer i = 0; i < n; ++i )
      {
        m_X[i] = x[i * incx];
        m_Y[i] = y[i * incy];
      }
      m_npts = n;
      this->build();
    }

    //!
    //! Build a spline.
    //!
    //! \param[in] x vector of x-coordinates (non-decreasing)
    //! \param[in] y vector of y-coordinates
    //! \param[in] n total number of points
    //! \throw std::runtime_error if the data are not valid for the spline type
    //!
    template <typename VectorX, typename VectorY> void build( VectorX const & x, VectorY const & y, integer n )
    {
      reserve( n );
      for ( integer i = 0; i < n; ++i )
      {
        m_X[i] = x[i];
        m_Y[i] = y[i];
      }
      m_npts = n;
      this->build();
    }

    //!
    //! Build a spline.
    //!
    //! \param[in] x container of x-coordinates (non-decreasing), with `size()`
    //! \param[in] y container of y-coordinates, with `size()`
    //!
    //! The number of points is `min(x.size(), y.size())`.
    //!
    //! \throw std::runtime_error if the data are not valid for the spline type
    //!
    template <typename VectorX, typename VectorY> void build( VectorX const & x, VectorY const & y )
    {
      integer const nx = static_cast<integer>( x.size() );
      integer const ny = static_cast<integer>( y.size() );
      integer const n  = std::min( nx, ny );
      reserve( n );
      for ( integer i = 0; i < n; ++i )
      {
        m_X[i] = x[i];
        m_Y[i] = y[i];
      }
      m_npts = n;
      this->build();
    }

    //!
    //! Build a spline using internal stored data (e.g. after push_back()).
    //!
    //! \throw std::runtime_error if the data are not valid for the spline type
    //!
    virtual void build() = 0;

    //!
    //! Setup a spline using a `GenericContainer`
    //!
    //! - gc("xdata") vector with the `x` coordinate of the data
    //! - gc("ydata") vector with the `y` coordinate of the data
    //!
    //! Derived classes accept further keys (e.g. `yp` for Hermite, boundary
    //! conditions for cubic splines). Unused keys produce a warning.
    //!
    //! \param[in] gc container with the data
    //! \throw std::runtime_error if a required key is missing or the data are invalid
    //!
    virtual void setup( GenericContainer const & gc );

    //!
    //! Setup a spline using a `GenericContainer` readed from file
    //!
    //! The format is chosen from the extension:
    //!
    //! - `.json`
    //! - `.yaml` or `.yml`
    //! - `.toml`
    //!
    //! \param[in] file_name file name of the file with data
    //! \throw std::runtime_error if the file cannot be read or the data are invalid
    //!
    void setup( string const & file_name )
    {
      GenericContainer gc;
      SPLINE_assert( gc.from_file( file_name ), "Spline::setup( '{}' ) failed to read\n", file_name );
      setup( gc );
    }

    ///@}

    //! \name Incremental Build
    ///@{

    //!
    //! Allocate memory for `npts` points. Previously stored points are
    //! discarded (the spline is emptied).
    //!
    //! \param[in] npts number of points to allocate
    //!
    virtual void reserve( integer const npts ) = 0;

    //!
    //! Add a support point (x,y) to the spline. Call build() afterwards.
    //!
    //! \param[in] x abscissa, must be `>=` the last inserted one (duplicates allowed)
    //! \param[in] y ordinate
    //! \throw std::runtime_error if `x` is smaller than the last abscissa
    //!
    void push_back( real_type const x, real_type const y );

    //!
    //! Drop last inserted point of the spline.
    //!
    void drop_back()
    {
      if ( m_npts > 0 ) --m_npts;
      m_search.must_reset();
    }

    //!
    //! Delete the support points, empty the spline.
    //!
    virtual void clear() = 0;

    ///@}

    //! \name Manipulate
    ///@{

    //!
    //! Translate the spline so that its first node is at `x0`.
    //!
    //! \param[in] x0 new first x-node
    //! \throw std::runtime_error if the spline is empty
    //!
    void set_origin( real_type const x0 )
    {
      SPLINE_assert( m_npts > 0, "Spline[{}]::set_origin: empty spline", m_name );
      real_type const Tx = x0 - m_X[0];
      real_type *     ix = m_X;
      while ( ix < m_X + m_npts ) *ix++ += Tx;
      m_search.must_reset();
    }

    //!
    //! Change X-range of the spline: with `S = (xmax-xmin)/(x_max()-x_min())`
    //! the new nodes are `xmin + S*(X-X[0])`, the spline satisfies
    //! `s_new(xmin+S*(x-X[0])) = s_old(x)` (stored derivatives are rescaled
    //! by the derived classes: by `1/S` for the first and `1/S^2` for the
    //! second derivatives).
    //!
    //! \param[in] xmin new left end of the domain
    //! \param[in] xmax new right end of the domain
    //! \throw std::runtime_error if `xmax <= xmin`, if the spline has less than
    //!        2 points or if its current range is degenerate
    //!
    virtual void set_range( real_type xmin, real_type xmax );

    ///@}

    //! \name Dump Data
    ///@{

    //!
    //! Write `nintervals+1` equally spaced samples `x  s(x)` of the spline
    //! on \f$ [x_{\min}, x_{\max}] \f$, one per line, tab separated.
    //!
    //! \param[out] s          output stream
    //! \param[in]  nintervals number of sampling intervals (must be > 0)
    //! \param[in]  header     first line written to the stream
    //! \throw std::runtime_error if `nintervals <= 0` or the spline is empty
    //!
    void dump( ostream_type & s, integer const nintervals, string_view header = "x\ty" ) const;

    //!
    //! Write a sample of the spline to file `fname` (see dump( ostream_type &, integer, string_view ) const).
    //!
    //! \param[in] fname      file name
    //! \param[in] nintervals number of sampling intervals (must be > 0)
    //! \param[in] header     first line written to the file
    //!
    void dump( string_view fname, integer const nintervals, string_view header = "x\ty" ) const
    {
      std::ofstream file{ std::string{ fname } };
      this->dump( file, nintervals, header );
      file.close();
    }

    //!
    //! Print spline coefficients
    //!
    //! \param[out] s output stream
    //!
    virtual void write_to_stream( ostream_type & s ) const = 0;

    ///@}

    //! \name Evaluation
    ///@{

    //!
    //! Evaluate spline value.
    //!
    //! Outside \f$ [x_{\min}, x_{\max}] \f$ the abscissa is wrapped if the spline
    //! is closed, otherwise the spline is extrapolated (see make_opened(),
    //! make_extended_constant()).
    //!
    //! \param[in] x abscissa (must be finite)
    //! \return \f$ s(x) \f$
    //! \throw std::runtime_error if the spline has less than 2 points or `x` is not finite
    //!
    [[nodiscard]] virtual real_type eval( real_type const x ) const = 0;

#ifdef AUTODIFF_SUPPORT
    //!
    //! Evaluate spline value at a first order dual number (forward mode autodiff).
    //!
    //! \param[in] x dual argument
    //! \return \f$ s(x) \f$ as a dual number (chain rule applied)
    //!
    [[nodiscard]] virtual autodiff::dual1st eval( autodiff::dual1st const & x ) const = 0;
    //!
    //! Evaluate spline value at a second order dual number (full second
    //! order chain rule, mixed seeds allowed).
    //!
    //! \param[in] x dual argument
    //! \return \f$ s(x) \f$ as a second order dual number
    //!
    [[nodiscard]] virtual autodiff::dual2nd eval( autodiff::dual2nd const & x ) const = 0;

    //!
    //! Evaluate the spline at an arithmetic value (promoted to `real_type`)
    //! or at an autodiff expression (converted to the matching dual type).
    //!
    //! \param[in] x argument
    //! \return \f$ s(x) \f$, of type `real_type` or a dual number
    //!
    template <typename T> [[nodiscard]] auto eval( T const & x ) const
    {
      if constexpr ( std::is_arithmetic<T>::value )
      {
        // Se T è un tipo numerico (int, float, double, etc.), promuovi a real_type
        return eval( static_cast<real_type>( x ) );
      }
      else
      {
        // Altrimenti deduce automaticamente il tipo duale appropriato
        return eval( autodiff::detail::to_dual( x ) );
      }
    }

    //!
    //! Alias for eval( T const & ) const.
    //!
    //! \param[in] x argument
    //! \return \f$ s(x) \f$
    //!
    template <typename T> [[nodiscard]] auto operator()( T const & x ) const -> decltype( eval( x ) ) { return eval( x ); }
#endif

    //!
    //! First derivative (same domain handling as eval()).
    //!
    //! \param[in] x abscissa
    //! \return \f$ s'(x) \f$
    //!
    [[nodiscard]] virtual real_type D( real_type const x ) const = 0;

    //!
    //! Second derivative (same domain handling as eval()).
    //!
    //! \param[in] x abscissa
    //! \return \f$ s''(x) \f$
    //!
    [[nodiscard]] virtual real_type DD( real_type const x ) const = 0;

    //!
    //! Third derivative (same domain handling as eval()).
    //!
    //! \param[in] x abscissa
    //! \return \f$ s'''(x) \f$
    //!
    [[nodiscard]] virtual real_type DDD( real_type const x ) const = 0;

    //!
    //! 4th derivative (zero unless overridden, e.g. by quintic splines).
    //!
    //! \return \f$ s^{(4)}(x) \f$
    //!
    [[nodiscard]] virtual real_type DDDD( real_type const ) const { return real_type( 0 ); }

    //!
    //! 5th derivative (zero unless overridden, e.g. by quintic splines).
    //!
    //! \return \f$ s^{(5)}(x) \f$
    //!
    [[nodiscard]] virtual real_type DDDDD( real_type const ) const { return real_type( 0 ); }

    //!
    //! Value and first derivative with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` = \f$ s(x) \f$, `dd[1]` = \f$ s'(x) \f$
    //!
    virtual void D( real_type const x, std::span<real_type,2> dd ) const  = 0;
    //!
    //! Value, first and second derivative with a single interval search.
    //!
    //! \param[in]  x  abscissa
    //! \param[out] dd `dd[0]` = \f$ s(x) \f$, `dd[1]` = \f$ s'(x) \f$, `dd[2]` = \f$ s''(x) \f$
    //!
    virtual void DD( real_type const x, std::span<real_type,3> dd ) const = 0;

    //!
    //! \name Batch evaluation
    //!
    //! Evaluate at every abscissa in `x`, writing to `y` (which must hold at
    //! least `x.size()` elements). These amortize the virtual dispatch of the
    //! scalar `eval`/`D`/`DD` over the whole array -- one dynamic call for the
    //! batch instead of one per point -- while producing results that are
    //! bit-identical to calling the scalar form on each element (same interval
    //! search, same per-segment evaluator). Handy for resampling/plotting.
    //!
    ///@{
    //!
    //! Batch evaluation of the spline value.
    //!
    //! \param[in]  x abscissae
    //! \param[out] y values, `y.size() >= x.size()`
    //! \throw std::runtime_error if `y` is smaller than `x`
    //!
    void eval( std::span<real_type const> x, std::span<real_type> y ) const
    { eval_batch( x, y, [this]( integer const ni, real_type const xx ) { return this->id_eval( ni, xx ); } ); }

    //!
    //! Batch evaluation of the first derivative.
    //!
    //! \param[in]  x abscissae
    //! \param[out] y first derivatives, `y.size() >= x.size()`
    //! \throw std::runtime_error if `y` is smaller than `x`
    //!
    void D( std::span<real_type const> x, std::span<real_type> y ) const
    { eval_batch( x, y, [this]( integer const ni, real_type const xx ) { return this->id_D( ni, xx ); } ); }

    //!
    //! Batch evaluation of the second derivative.
    //!
    //! \param[in]  x abscissae
    //! \param[out] y second derivatives, `y.size() >= x.size()`
    //! \throw std::runtime_error if `y` is smaller than `x`
    //!
    void DD( std::span<real_type const> x, std::span<real_type> y ) const
    { eval_batch( x, y, [this]( integer const ni, real_type const xx ) { return this->id_DD( ni, xx ); } ); }
    ///@}

    ///@}

    //!
    //! \name Evaluation Aliases
    //!
    ///@{
    //!
    //! Alias for `real_type eval( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s(x) \f$
    //!
    [[nodiscard]] real_type operator()( real_type const x ) const { return this->eval( x ); }
    //!
    //! Alias for `real_type D( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s'(x) \f$
    //!
    [[nodiscard]] real_type eval_D( real_type const x ) const { return this->D( x ); }
    //!
    //! Alias for `real_type DD( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s''(x) \f$
    //!
    [[nodiscard]] real_type eval_DD( real_type const x ) const { return this->DD( x ); }
    //!
    //! Alias for `real_type DDD( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s'''(x) \f$
    //!
    [[nodiscard]] real_type eval_DDD( real_type const x ) const { return this->DDD( x ); }
    //!
    //! Alias for `real_type DDDD( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s^{(4)}(x) \f$
    //!
    [[nodiscard]] real_type eval_DDDD( real_type const x ) const { return this->DDDD( x ); }
    //!
    //! Alias for `real_type DDDDD( real_type x )`
    //!
    //! \param[in] x abscissa
    //! \return \f$ s^{(5)}(x) \f$
    //!
    [[nodiscard]] real_type eval_DDDDD( real_type const x ) const { return this->DDDDD( x ); }
    ///@}

    //!
    //! \name Evaluation when segment is known
    //!
    //! `ni` is the index of the interval \f$ [x_{ni}, x_{ni+1}] \f$ and must be
    //! in `[0, num_points()-2]` (not checked); `x` is the (already wrapped)
    //! abscissa, the polynomial of interval `ni` is evaluated at `x` even if
    //! `x` lies outside the interval.
    //!
    ///@{

    //!
    //! Evaluate spline value
    //!
    //! \param[in] ni interval index
    //! \param[in] x  abscissa
    //! \return \f$ s(x) \f$ computed with the polynomial of interval `ni`
    //!
    [[nodiscard]] virtual real_type id_eval( integer const ni, real_type const x ) const = 0;

    //!
    //! First derivative
    //!
    //! \param[in] ni interval index
    //! \param[in] x  abscissa
    //! \return \f$ s'(x) \f$ computed with the polynomial of interval `ni`
    //!
    [[nodiscard]] virtual real_type id_D( integer const ni, real_type const x ) const = 0;

    //!
    //! Second derivative
    //!
    //! \param[in] ni interval index
    //! \param[in] x  abscissa
    //! \return \f$ s''(x) \f$ computed with the polynomial of interval `ni`
    //!
    [[nodiscard]] virtual real_type id_DD( integer const ni, real_type const x ) const = 0;

    //!
    //! Third derivative
    //!
    //! \param[in] ni interval index
    //! \param[in] x  abscissa
    //! \return \f$ s'''(x) \f$ computed with the polynomial of interval `ni`
    //!
    [[nodiscard]] virtual real_type id_DDD( integer const ni, real_type const x ) const = 0;

    //!
    //! 4th derivative (zero unless overridden)
    //!
    //! \return \f$ s^{(4)}(x) \f$ on the given interval
    //!
    [[nodiscard]] virtual real_type id_DDDD( integer const, real_type const ) const { return real_type( 0 ); }

    //!
    //! 5th derivative (zero unless overridden)
    //!
    //! \return \f$ s^{(5)}(x) \f$ on the given interval
    //!
    [[nodiscard]] virtual real_type id_DDDDD( integer const, real_type const ) const { return real_type( 0 ); }

    ///@}

    //! \name Get Info
    ///@{

    //!
    //! Get the piecewise polynomials of the spline.
    //!
    //! On segment \f$ [x_i, x_{i+1}] \f$ the spline is
    //! \f$ \sum_{k=0}^{\mathrm{order}-1} c_{i,k} (x - x_i)^k \f$.
    //! With `transpose == false` the coefficient \f$ c_{i,k} \f$ is stored in
    //! `cfs[i + k*nseg]` (one column per power, as a column-major
    //! `nseg x order` matrix); with `transpose == true` in `cfs[i*order + k]`.
    //! The constant term comes first in both layouts. `nodes` receives the
    //! `nseg + 1` breakpoints. Returns the order (degree + 1).
    //!
    //! \param[out] cfs       coefficients, at least `nseg*order()` elements
    //!                       (`nseg` is the number of polynomial pieces, normally `num_points()-1`)
    //! \param[out] nodes     breakpoints, at least `nseg+1` elements
    //! \param[in]  transpose select the storage layout described above
    //! \return the order of the piecewise polynomial
    //!
    virtual integer  // order
    coeffs( real_type cfs[], real_type nodes[], bool transpose = false ) const = 0;

    //!
    //! \return the order (degree + 1) of the piecewise polynomial
    //!
    [[nodiscard]] virtual integer order() const = 0;

    //!
    //! \return spline type returned as a string (see to_string( SplineType1D ))
    //!
    [[nodiscard]] char const * type_name() const { return to_string( type() ); }

    //!
    //! \return spline type as a SplineType1D value
    //!
    [[nodiscard]] virtual SplineType1D type() const = 0;

    //!
    //! \return string with name, type, order and (if not empty) the ranges of the spline
    //!
    [[nodiscard]] string info() const
    {
      string res = std::format( "Spline `{}` of type: {} of order: {}", m_name, type_name(), order() );
      if ( m_npts > 0 )
        res += std::format( "\nx_min={:.5} x_max={:.5} y_min={:.5} y_max={:.5}", x_min(), x_max(), y_min(), y_max() );
      return res;
    }

    //!
    //! Print information of the kind and order of the spline
    //!
    //! \param[out] stream output stream
    //!
    void info( ostream_type & stream ) const { stream << this->info() << '\n'; }

    ///@}

#ifdef SPLINES_BACK_COMPATIBILITY
    void pushBack( real_type x, real_type y ) { push_back( x, y ); }
    void dropBack() { drop_back(); }
    void setOrigin( real_type x0 ) { set_origin( x0 ); }
    void setRange( real_type xmin, real_type xmax ) { set_range( xmin, xmax ); }
    void writeToStream( ostream_type & s ) const { write_to_stream( s ); }
#endif

  private:
    //!
    //! Shared batch loop: for each abscissa run the interval search once and
    //! apply `f( segment_index, wrapped_abscissa )`. Kept in one place so the
    //! `eval`/`D`/`DD` batch overloads stay bit-identical to their scalar
    //! forms (identical search, identical per-segment evaluator).
    //!
    template <typename PointEval>
    void eval_batch( std::span<real_type const> x, std::span<real_type> y, PointEval f ) const
    {
      SPLINE_assert(
        y.size() >= x.size(),
        "Spline[{}]::batch eval: output span ({}) smaller than input ({})",
        m_name, y.size(), x.size()
      );
      std::size_t const n{ x.size() };
      if ( n == 0 ) return;

      std::pair<integer, real_type> res{ 0, real_type( 0 ) };

      // Both branches below are bit-identical to the scalar path; the only
      // difference is speed, so we pick per input shape. `find()` is the
      // dominant per-point cost, so for monotone non-decreasing input we skip
      // it whenever a query stays in the previous segment (the common
      // resample/plot case -- measured 3-4x faster). For unsorted input that
      // reuse guard almost never hits and its branch just mispredicts, so we
      // fall back to a plain find-per-point loop that matches the scalar cost.
      // The one up-front is_sorted() scan is O(n), branch-predictable, and
      // negligible next to n spline evaluations.
      if ( std::is_sorted( x.begin(), x.end() ) )
      {
        // Interval-reuse fast path. The reuse guard is the strict half-open
        // [X[cur], X[cur+1]) -- exactly the segment find() returns for an
        // in-range x (largest k with X[k] <= x) -- so at an exact upper knot,
        // or anything out of the current segment (out-of-domain, closed-curve
        // wrapping), we fall back to find() and use its possibly-wrapped
        // abscissa. benchmarks/bench_eval.cc asserts the resulting
        // equivalence across knots, out-of-domain points, and closed splines.
        integer cur{ 0 };
        bool    have_cur{ false };
        for ( std::size_t i{ 0 }; i < n; ++i )
        {
          real_type const xi{ x[i] };
          if ( have_cur && xi >= m_X[cur] && xi < m_X[cur + 1] )
          {
            y[i] = f( cur, xi );
          }
          else
          {
            res.first  = 0;
            res.second = xi;
            m_search.find( res );
            cur        = res.first;
            have_cur   = true;
            y[i]       = f( res.first, res.second );
          }
        }
      }
      else
      {
        for ( std::size_t i{ 0 }; i < n; ++i )
        {
          res.first  = 0;
          res.second = x[i];
          m_search.find( res );
          y[i] = f( res.first, res.second );
        }
      }
    }
  };

  //!
  //! Compute the signed curvature of the planar curve \f$ (X(s), Y(s)) \f$.
  //!
  //! \f[ \kappa = \frac{v \times a}{|v|^3},\quad v = (X', Y'),\; a = (X'', Y'') \f]
  //!
  //! \param[in] s parameter
  //! \param[in] X spline of the x component
  //! \param[in] Y spline of the y component
  //! \return the curvature; 0 if \f$ |v|^2 \le 100\,\varepsilon \f$
  //!
  [[nodiscard]] real_type curvature( real_type const s, Spline const & X, Spline const & Y );

  //!
  //! Compute the derivative of the curvature with respect to the parameter `s`.
  //!
  //! \f[ \kappa' = \frac{|v|^2 (v\times j) - 3 (v \times a)(v\cdot a)}{|v|^5},\quad j = (X^{(3)}, Y^{(3)}) \f]
  //!
  //! \param[in] s parameter
  //! \param[in] X spline of the x component
  //! \param[in] Y spline of the y component
  //! \return \f$ \kappa'(s) \f$; 0 if \f$ |v|^2 \le 10^{-12} \f$
  //!
  [[nodiscard]] real_type curvature_D( real_type const s, Spline const & X, Spline const & Y );

  //!
  //! Compute the second derivative of the curvature with respect to the
  //! parameter `s` (closed vector form, uses up to the 4th derivatives of `X`, `Y`).
  //!
  //! \param[in] s parameter
  //! \param[in] X spline of the x component
  //! \param[in] Y spline of the y component
  //! \return \f$ \kappa''(s) \f$; 0 if \f$ |v|^2 \le 10^{-12} \f$
  //!
  [[nodiscard]] real_type curvature_DD( real_type const s, Spline const & X, Spline const & Y );

}  // namespace Splines

#include "Splines/SplineCubicBase.hxx"
#include "Splines/SplineCubic.hxx"

#include "Splines/SplineBuild.hxx"

#include "Splines/SplineHermite.hxx"
#include "Splines/SplineAkima.hxx"
#include "Splines/SplineVanLeer.hxx"
#include "Splines/SplineConstant.hxx"
#include "Splines/SplineLinear.hxx"
#include "Splines/SplinePchip.hxx"
#include "Splines/SplineQuinticBase.hxx"
#include "Splines/SplineQuintic.hxx"

#include "Splines/SplineSurf.hxx"

#include "Splines/SplineBilinear.hxx"

#include "Splines/SplineBiCubicBase.hxx"
#include "Splines/SplineBiCubic.hxx"

#include "Splines/SplineBiQuinticBase.hxx"
#include "Splines/SplineBiQuintic.hxx"

#include "Splines/SplineVec.hxx"
#include "Splines/SplineSet.hxx"
#include "Splines/Splines1D.hxx"
#include "Splines/Splines2D.hxx"

#include "Splines/Splines1Dblend.hxx"
#include "Splines/Splines2Dblend.hxx"

//!
//! Convenience namespace: `using namespace SplinesLoad;` imports the main
//! spline classes and enums of namespace Splines without the other helpers.
//!
namespace SplinesLoad
{

  using Splines::AkimaSpline;
  using Splines::ConstantSpline;
  using Splines::CubicSpline;
  using Splines::CubicSplineBase;
  using Splines::LinearSpline;
  using Splines::PchipSpline;
  using Splines::QuinticSpline;
  using Splines::Spline;
  using Splines::Spline1D;
  using Splines::VanLeerSpline;

  using Splines::BiCubicSpline;
  using Splines::BilinearSpline;
  using Splines::BiQuinticSpline;
  using Splines::Spline2D;

  using Splines::SplineSet;
  using Splines::SplineVec;

  using Splines::SplineType1D;
  using Splines::SplineType2D;
}  // namespace SplinesLoad

#ifdef __GNUC__
#pragma GCC diagnostic pop
#endif
#ifdef __clang__
#pragma clang diagnostic pop
#endif

#endif
