/**
 * PYTHON Wrapper for Splines
 *
 * License MIT - See LICENSE file
 * 2019 Matteo Ragni, Claudio Kerov Ghiglianovich, Enrico Bertolazzi
 */

#ifndef PY_QUINTIC_SPLINES_HH
#define PY_QUINTIC_SPLINES_HH

#include <string>

#include <Splines.hh>
#include <pybind11/pybind11.h>

namespace pySpline
{
  using Splines::integer;
  using Splines::ostream_type;
  using Splines::real_type;

  using Splines::QuinticSplineBase;

  using pybind11::module;

  class PythonicQuinticSplineBase : public QuinticSplineBase
  {
  public:
    PythonicQuinticSplineBase( std::string const & name = "QuinticSplineBase" )
    : QuinticSplineBase( Splines::Spline_sub_type::PCHIP, name ) {}

    real_type eval( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, eval, x ); }

    real_type D( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, D, x ); }

    real_type DD( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, DD, x ); }

    real_type DDD( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, DDD, x ); }

    real_type DDDD( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, DDDD, x ); }

    real_type DDDDD( real_type x ) const override { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, DDDDD, x ); }

    integer coeffs( real_type cfs[], real_type nodes[], bool transpose = false ) const override
    { PYBIND11_OVERLOAD( integer, QuinticSplineBase, coeffs, cfs, nodes, transpose ); }

    integer order() const override { PYBIND11_OVERLOAD( integer, QuinticSplineBase, order ); }

    void write_to_stream( ostream_type & s ) const override
    { PYBIND11_OVERLOAD( void, QuinticSplineBase, write_to_stream, s ); }

    Splines::SplineType1D type() const override
    { PYBIND11_OVERLOAD( Splines::SplineType1D, QuinticSplineBase, type ); }

    void reserve( integer npts ) override { PYBIND11_OVERLOAD( void, QuinticSplineBase, reserve, npts ); }

    void build() override { PYBIND11_OVERLOAD_PURE( void, QuinticSplineBase, build ); }

    // D/DD( x, std::span ) are not overridden: a span output buffer cannot be
    // marshalled to Python, so the QuinticSplineBase implementation is used.

    real_type id_eval( integer ni, real_type x ) const override
    { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, id_eval, ni, x ); }

    real_type id_D( integer ni, real_type x ) const override
    { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, id_D, ni, x ); }

    real_type id_DD( integer ni, real_type x ) const override
    { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, id_DD, ni, x ); }

    real_type id_DDD( integer ni, real_type x ) const override
    { PYBIND11_OVERLOAD( real_type, QuinticSplineBase, id_DDD, ni, x ); }
  };

  void python_register_quintic_splines_base_class( module & m );
  void python_register_quintic_splines_class( module & m );

}  // namespace pySpline

#endif /* PY_QUINTIC_SPLINES_HH */
