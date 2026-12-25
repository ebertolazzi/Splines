/**
 * PYTHON Wrapper for Splines
 *
 * License MIT - See LICENSE file
 * 2019 Matteo Ragni, Claudio Kerov Ghiglianovich, Enrico Bertolazzi
 */

#include <string>
#include <vector>

#include <Splines.hh>
#include "py-HermiteSplines.hh"

#include <pybind11/stl.h>

namespace pySpline
{
  namespace py = pybind11;

  using Splines::HermiteSpline;
  using Splines::Spline;

  void python_register_hermite_splines_class( py::module & m )
  {
    py::class_<HermiteSpline, Spline>( m, "HermiteSpline" )
      .def( py::init<std::string const &>(), py::arg( "name" ) = "HermiteSpline" )
      // A Hermite spline needs the nodal derivatives: expose build(x, y, yp).
      // Defining "build" here hides the inherited data-only build(x, y), which
      // always raises for HermiteSpline.
      .def( "build", []( HermiteSpline & self ) { self.build(); } )
      .def(
        "build",
        []( HermiteSpline & self, std::vector<Splines::real_type> const & x, std::vector<Splines::real_type> const & y,
            std::vector<Splines::real_type> const & yp ) { self.build( x, y, yp ); },
        py::arg( "x" ), py::arg( "y" ), py::arg( "yp" ) );
  }

}  // namespace pySpline