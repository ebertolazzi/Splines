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
// FILE: SplineParametrization.cc
//

#include "Splines.hh"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace Splines
{
  /*\
   |  ____                                _        _          _   _
   | |  _ \ __ _ _ __ __ _ _ __ ___   ___| |_ _ __(_)______ _| |_(_) ___  _ __
   | | |_) / _` | '__/ _` | '_ ` _ \ / _ \ __| '__| |_  / _` | __| |/ _ \| '_ \
   | |  __/ (_| | | | (_| | | | | | |  __/ |_| |  | |/ / (_| | |_| | (_) | | | |
   | |_|   \__,_|_|  \__,_|_| |_| |_|\___|\__|_|  |_/___\__,_|\__|_|\___/|_| |_|
   |
  \*/

  namespace
  {
    //! Normalize the cumulative parameter `t` (t[0] = 0, t[npts-1] = total) to [0,1].
    //! If the total is not strictly positive (all points coincide, or NaN) the
    //! parametrization falls back to the uniform one, `t_k = k/(npts-1)`.
    void normalize_or_uniform( integer const npts, real_type t[] )
    {
      real_type const total = t[npts - 1];
      if ( total > 0 && std::isfinite( total ) )
      {
        for ( integer k = 1; k < npts - 1; ++k ) t[k] /= total;
      }
      else
      {
        for ( integer k = 1; k < npts - 1; ++k ) t[k] = static_cast<real_type>( k ) / static_cast<real_type>( npts - 1 );
      }
      t[0]        = 0;
      t[npts - 1] = 1;
    }
  }  // namespace

  void chordal( integer const dim, integer const npts, real_type const pnts[], integer const ld_pnts, real_type t[] )
  {
    SPLINE_assert( npts >= 2, "Splines::chordal: npts={} must be >= 2\n", npts );
    t[0]                 = 0;
    real_type const * p0 = pnts;
    for ( integer k = 1; k < npts; ++k )
    {
      real_type const * p1  = p0 + ld_pnts;
      real_type         dst = 0;
      for ( integer j = 0; j < dim; ++j )
      {
        real_type const c = p1[j] - p0[j];
        dst += c * c;
      }
      t[k] = t[k - 1] + sqrt( dst );
      p0   = p1;
    }
    normalize_or_uniform( npts, t );
  }

  void centripetal(
    integer const   dim,
    integer const   npts,
    real_type const pnts[],
    integer const   ld_pnts,
    real_type const alpha,
    real_type       t[] )
  {
    SPLINE_assert( npts >= 2, "Splines::centripetal: npts={} must be >= 2\n", npts );
    t[0]                 = 0;
    real_type const * p0 = pnts;
    for ( integer k = 1; k < npts; ++k )
    {
      real_type const * p1  = p0 + ld_pnts;
      real_type         dst = 0;
      for ( integer j = 0; j < dim; ++j )
      {
        real_type const c = p1[j] - p0[j];
        dst += c * c;
      }
      t[k] = t[k - 1] + pow( dst, alpha / 2 );
      p0   = p1;
    }
    normalize_or_uniform( npts, t );
  }

  void universal( integer const dim, integer const npts, real_type const pnts[], integer const ld_pnts, real_type t[] )
  {
    SPLINE_assert( npts >= 2, "Splines::universal: npts={} must be >= 2\n", npts );
    // Initialize t[0] = 0
    t[0] = 0;

    // Calculate Euclidean distances between consecutive points
    real_type const * p0 = pnts;
    for ( integer k = 1; k < npts; ++k )
    {
      real_type const * p1  = p0 + ld_pnts;
      real_type         dst = 0;
      for ( integer j = 0; j < dim; ++j )
      {
        real_type const c = p1[j] - p0[j];
        dst += c * c;
      }
      t[k] = t[k - 1] + sqrt( dst );
      p0   = p1;
    }

    // Calculate total curve length
    real_type const total_length = t[npts - 1];
    if ( !( total_length > 0 && std::isfinite( total_length ) ) )
    {
      normalize_or_uniform( npts, t );  // all points coincide: uniform fallback
      return;
    }

    // Normalize parameters using universal formula
    // combining cumulative distance and uniformly distributed index
    for ( integer k = 1; k < npts - 1; ++k )
    {
      real_type const chord_param   = t[k] / total_length;
      real_type const uniform_param = static_cast<real_type>( k ) / static_cast<real_type>( npts - 1 );
      // Weighted average between chordal and uniform parameterization
      t[k] = ( chord_param + uniform_param ) / 2;
    }

    t[npts - 1] = 1;
  }

  void FoleyNielsen(
    integer const   dim,
    integer const   npts,
    real_type const pnts[],
    integer const   ld_pnts,
    real_type       t[] )
  {
    SPLINE_assert( npts >= 2, "Splines::FoleyNielsen/FangHung: npts={} must be >= 2\n", npts );
    // Initialize t[0] = 0
    t[0] = 0;

    // Calculate distances between consecutive points
    std::vector<real_type> d( npts - 1 );
    real_type const *      p0 = pnts;

    for ( integer k = 0; k < npts - 1; ++k )
    {
      real_type const * p1  = p0 + ld_pnts;
      real_type         dst = 0;
      for ( integer j = 0; j < dim; ++j )
      {
        real_type const c = p1[j] - p0[j];
        dst += c * c;
      }
      d[k] = sqrt( dst );
      p0   = p1;
    }

    // Foley-Nielson (1989): turning angle at the interior point P_k,
    //   theta_hat_k = min( pi - interior angle, pi/2 ),  theta_hat_0 = theta_hat_{n} = 0,
    // and knot spacing of segment k (from P_k to P_{k+1}, chord d_k)
    //   Delta_k = d_k * ( 1 + 3/2 theta_hat_k     d_{k-1} / ( d_{k-1} + d_k )
    //                       + 3/2 theta_hat_{k+1} d_{k+1} / ( d_k + d_{k+1} ) ).
    // Same formula as SplineVec::set_knots_foley.
    integer const          nseg = npts - 1;
    std::vector<real_type> theta( npts, real_type( 0 ) );
    real_type const        half_pi = std::numbers::pi_v<real_type> / 2;
    for ( integer k = 1; k < nseg; ++k )
    {
      real_type const * pm  = pnts + ( k - 1 ) * ld_pnts;
      real_type const * pk  = pm + ld_pnts;
      real_type const * pp  = pk + ld_pnts;
      real_type         dot = 0;
      for ( integer j = 0; j < dim; ++j ) dot += ( pk[j] - pm[j] ) * ( pp[j] - pk[j] );
      real_type const nn = d[k - 1] * d[k];
      if ( nn > 0 )
      {
        real_type const c = std::max( real_type( -1 ), std::min( real_type( 1 ), dot / nn ) );
        theta[k]          = std::min( std::acos( c ), half_pi );  // turning angle
      }
    }
    for ( integer k = 0; k < nseg; ++k )
    {
      real_type w = 1;
      if ( k > 0 && d[k - 1] + d[k] > 0 ) w += real_type( 1.5 ) * theta[k] * d[k - 1] / ( d[k - 1] + d[k] );
      if ( k + 1 < nseg && d[k] + d[k + 1] > 0 ) w += real_type( 1.5 ) * theta[k + 1] * d[k + 1] / ( d[k] + d[k + 1] );
      t[k + 1] = t[k] + d[k] * w;
    }

    // Normalize (uniform fallback if the total length is zero)
    normalize_or_uniform( npts, t );
  }

  void FangHung( integer const dim, integer const npts, real_type const pnts[], integer const ld_pnts, real_type t[] )
  {
    SPLINE_assert( npts >= 2, "Splines::FoleyNielsen/FangHung: npts={} must be >= 2\n", npts );
    // Initialize t[0] = 0
    t[0] = 0;

    // Calculate distances between consecutive points
    std::vector<real_type> d( npts - 1 );
    real_type const *      p0 = pnts;

    for ( integer k = 0; k < npts - 1; ++k )
    {
      real_type const * p1  = p0 + ld_pnts;
      real_type         dst = 0;
      for ( integer j = 0; j < dim; ++j )
      {
        real_type const c = p1[j] - p0[j];
        dst += c * c;
      }
      d[k] = sqrt( dst );
      p0   = p1;
    }

    // Fang-Hung method: uses weighted combination of distances
    for ( integer k = 1; k < npts; ++k )
    {
      real_type weight = 1;

      // Calculate weight based on local curvature
      if ( k > 0 && k < npts - 1 )
      {
        real_type const d_prev = d[k - 1];
        real_type const d_next = d[k];
        real_type const ratio  = d_prev / ( d_next + 1e-10 );

        // Adjustment based on distance ratio
        // to compensate for curvature variations
        weight = 1 + 0.5 * std::abs( ratio - 1 );
      }

      t[k] = t[k - 1] + d[k - 1] * weight;
    }

    // Normalize (uniform fallback if the total length is zero)
    normalize_or_uniform( npts, t );
  }
}  // namespace Splines

//
// EOF: SplineParametrization.cc
//
