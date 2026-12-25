# Splines: Getting Started {#mainpage}

**Splines** is a C++20 library for one- and two-dimensional interpolation:
piecewise polynomial curves through given data points, sets of curves that
share the same abscissae, parametric curves in any dimension, and spline
surfaces on rectangular grids. This is the API reference, generated
directly from the header comments; for build instructions, CMake
integration and the MATLAB toolbox see the project
[README](https://github.com/ebertolazzi/Splines).

Everything lives in namespace Splines. Include the single header
`Splines.hh`; `using namespace SplinesLoad;` imports the main classes only.

## The 1D spline types

Every 1D spline derives from Splines::Spline, which defines the common
interface: building (`build`, `push_back`, `setup`), evaluation (`eval`,
`D`, `DD`, `DDD`, `DDDD`, `DDDDD`, `operator()`), batch evaluation over
`std::span`, domain handling (`make_closed`, `make_extended_constant`, ...),
`set_origin` / `set_range`, and the piecewise-polynomial export `coeffs()`.

| Class                     | SplineType1D        | Continuity | Notes                                              |
|---------------------------|---------------------|------------|----------------------------------------------------|
| Splines::ConstantSpline   | `CONSTANT`          | none       | value `Y[i]` on \f$ [x_i, x_{i+1}) \f$              |
| Splines::LinearSpline     | `LINEAR`            | \f$C^0\f$  | piecewise linear                                    |
| Splines::CubicSpline      | `CUBIC`             | \f$C^2\f$  | boundary conditions, see Splines::CubicSpline_BC    |
| Splines::AkimaSpline      | `AKIMA`             | \f$C^1\f$  | modified Akima (`makima` of MATLAB/SciPy)           |
| Splines::PchipSpline      | `PCHIP`             | \f$C^1\f$  | monotone, Fritsch--Butland (MATLAB `pchip`)         |
| Splines::VanLeerSpline    | `VANLEER`           | \f$C^1\f$  | Van Leer limited derivatives                        |
| Splines::HermiteSpline    | `HERMITE`           | \f$C^1\f$  | the nodal derivatives are given by the user         |
| Splines::QuinticSpline    | `QUINTIC_*`         | \f$C^2\f$  | sub-type selects the derivative estimator           |

The cubic family (Splines::CubicSplineBase) stores values and first
derivatives at the nodes and evaluates a cubic Hermite polynomial on each
interval; the derived classes differ only in how the derivatives are
computed. Splines::QuinticSpline (Splines::QuinticSplineBase) also stores
second derivatives. Its Splines::Spline_sub_type (`CUBIC`, `PCHIP` -- the
default --, `AKIMA`, `VANLEER`) selects the estimator of the first
derivatives; the second derivatives come from a WENO estimator valid on
nonuniform grids.

The boundary conditions of Splines::CubicSpline (default `EXTRAPOLATE` at
both ends) are `EXTRAPOLATE`, `NATURAL`, `PARABOLIC_RUNOUT` and
`NOT_A_KNOT`.

### Minimal example: a cubic spline

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  double const x[] = { 0, 1, 2, 3, 4 };
  double const y[] = { 0, 1, 0, 1, 0 };

  CubicSpline spline( "my_cubic" );
  spline.set_initial_BC( Splines::CubicSpline_BC::NATURAL );
  spline.set_final_BC( Splines::CubicSpline_BC::NATURAL );
  spline.build( x, y, 5 );                       // 5 points

  std::cout << spline( 1.5 )     << '\n'          // value
            << spline.D( 1.5 )   << '\n'          // first derivative
            << spline.DD( 1.5 )  << '\n'          // second derivative
            << spline.DDD( 1.5 ) << '\n';         // third derivative
}
```

Splines can also be built incrementally; the abscissae must be
non-decreasing:

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  PchipSpline spline( "incremental" );
  spline.push_back( 0, 0 );
  spline.push_back( 1, 1 );
  spline.push_back( 2, 1 );
  spline.push_back( 3, 4 );
  spline.build();

  std::cout << spline( 2.5 ) << " monotonicity = " << spline.monotonicity() << '\n';
}
```

### Hermite and quintic splines

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  double const x[]  = { 0, 1, 2, 3 };
  double const y[]  = { 0, 1, 8, 27 };
  double const yp[] = { 0, 3, 12, 27 };          // derivatives of x^3

  Splines::HermiteSpline hermite( "hermite" );
  hermite.build( x, y, yp, 4 );                  // the derivatives are required

  QuinticSpline quintic( Splines::Spline_sub_type::AKIMA, "quintic" );
  quintic.build( x, y, 4 );

  std::cout << hermite( 1.5 ) << ' ' << quintic( 1.5 ) << ' ' << quintic.DDDD( 1.5 ) << '\n';
}
```

## Choosing the type at run time: Spline1D

Splines::Spline1D wraps any of the types above, selected by a
Splines::SplineType1D value or by name (`"cubic"`, `"akima"`, `"pchip"`,
`"quintic"`, ...; see Splines::string_to_splineType1D). Accessing an
unbuilt Spline1D raises an error.

```cpp
#include "Splines.hh"
#include <iostream>
#include <vector>

using namespace SplinesLoad;

int main() {
  std::vector<double> x{ 0, 1, 2, 3, 4 }, y{ 1, 2, 0, 2, 1 };

  Spline1D s( "runtime" );
  s.build( Splines::string_to_splineType1D( "akima" ), x, y );
  std::cout << s.type_name() << ": " << s.eval( 2.5 ) << '\n';
}
```

## Sets, vectors and blends

- Splines::SplineSet -- several splines (of possibly different types)
  sharing the same nodes, each one with a name; it can evaluate all
  splines at once and also use one monotone spline as the independent
  variable (`eval2*` methods).
- Splines::SplineVec -- a parametric curve \f$ t \mapsto (y_0(t), \ldots, y_{d-1}(t)) \f$
  built with Catmull--Rom derivatives; the knots can be uniform,
  chord-length, centripetal or Foley--Nielson. It also computes the
  curvature of planar curves.
- Splines::Spline1Dblend, Splines::Spline2Dblend -- convex blends
  \f$ (1-s)\,S_0 + s\,S_1 \f$ of two curves or two surfaces.

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  // a planar curve through 4 points (stored by component)
  double const px[] = { 0, 1, 1, 0 };
  double const py[] = { 0, 0, 1, 1 };
  double const * const P[] = { px, py };

  SplineVec curve( "curve" );
  curve.setup( 2, 4, P );            // dimension 2, 4 points
  curve.set_knots_centripetal();
  curve.catmull_rom();

  double const t = 0.5 * ( curve.x_min() + curve.x_max() );
  std::cout << curve.eval( t, 0 ) << ' ' << curve.eval( t, 1 )
            << " curvature = " << curve.curvature( t ) << '\n';
}
```

## 2D surfaces

Splines::Spline2D builds a surface on a rectangular grid, selected by a
Splines::SplineType2D (`BILINEAR`, `BICUBIC_*`, `BIQUINTIC_*`). The concrete
classes are Splines::BilinearSpline, Splines::BiCubicSpline and
Splines::BiQuinticSpline, all derived from Splines::SplineSurf. The data
matrix is given as a flat array; by default (C storage) `z[i*ny + j]` is
the value at \f$ (x_i, y_j) \f$.

```cpp
#include "Splines.hh"
#include <iostream>
#include <vector>

using namespace SplinesLoad;

int main() {
  std::vector<double> x{ 0, 1, 2 }, y{ 0, 1 };
  std::vector<double> z;                          // z(i,j) = x_i + 2 y_j, row-major
  for ( double xi : x )
    for ( double yj : y ) z.push_back( xi + 2 * yj );

  Spline2D surf( "surf" );
  surf.build( Splines::SplineType2D::BICUBIC_PCHIP, x, y, z );
  std::cout << surf( 0.5, 0.5 ) << ' ' << surf.Dx( 0.5, 0.5 ) << ' ' << surf.Dy( 0.5, 0.5 ) << '\n';
}
```

## Building from a GenericContainer

Every class can be configured from a `GenericContainer` (and therefore
from a JSON, YAML or TOML file through `setup( file_name )`). The keys are
listed in the documentation of each `setup()` method, e.g.
Splines::Spline1D::setup(), Splines::CubicSpline::setup(),
Splines::SplineSet::setup(), Splines::Spline2D::setup().

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  GC_namespace::GenericContainer gc;
  gc["spline_type"] = "cubic";
  gc["xdata"]       = GC_namespace::vec_real_type{ 0, 1, 2, 3 };
  gc["ydata"]       = GC_namespace::vec_real_type{ 0, 1, 4, 9 };
  gc["bc_begin"]    = "natural";
  gc["bc_end"]      = "natural";

  Spline1D s( "from_gc" );
  s.setup( gc );
  std::cout << s.eval( 1.5 ) << '\n';
}
```

## The C interface

`Splines/SplinesCinterface.h` exposes a small C API: a registry of named
1D splines with a current one (`SPLINE_new`, `SPLINE_select`,
`SPLINE_push`, `SPLINE_build`, `SPLINE_eval`, ...). Errors are reported by
return values (`-1` or `0`), never by exceptions.

```cpp
#include "Splines.hh"
#include "Splines/SplinesCinterface.h"
#include <cstdio>

int main() {
  SPLINE_new( "s", "pchip" );
  SPLINE_push( 0, 0 );
  SPLINE_push( 1, 1 );
  SPLINE_push( 2, 0 );
  SPLINE_build();
  std::printf( "%g %g\n", SPLINE_eval( 0.5 ), SPLINE_eval_D( 0.5 ) );
  SPLINE_delete( "s" );
}
```

## Behaviour to be aware of

These are the semantics of Splines 2.0 (see the README section
"Behaviour changes in Splines 2.0" for the differences with 1.x):

- Nodes must be non-decreasing: decreasing `X` is rejected by every build
  method. Duplicate nodes are allowed and split the spline into independent
  pieces; an isolated node between two duplicates gets `Yp = 0`.
- Outside the domain an open spline is extrapolated with the first/last
  polynomial (or with a constant after `make_extended_constant()`); a closed
  spline (`make_closed()`) wraps the abscissa periodically. `make_bounded()`
  only stores a flag: evaluation outside the domain is not an error.
- `is_monotone()` means *strictly* monotone; `monotonicity()` returns `-2`
  (non-monotone data), `-1` (non-monotone spline), `0` (monotone but not
  strictly) or `1` (strictly monotone).
- The not-a-knot cubic spline reproduces cubics exactly on any grid; 3
  points give the interpolating parabola and 2 points the line.
- `set_range` is virtual: Cubic and Quintic splines rescale their stored
  derivatives by `1/S` and `1/S²`; `set_origin` translates the nodes.
- `coeffs()` uses the same layout for every spline type: the coefficient of
  \f$ (x - x_i)^k \f$ is stored at position `k`, constant term first.
- `HermiteSpline` must be given the nodal derivatives: `build(x, y)` and
  `push_back` raise an error.
- `PchipSpline` uses Fritsch--Butland weights and the three-point end
  formula of MATLAB `pchip`; `AkimaSpline` is `makima`, independent of the
  scale of `Y`.
- Accessors of an unbuilt `Spline1D` / `Spline2D` raise an error.
- `SplineSet` rejects duplicate column names; its `eval2_D*` methods return
  derivatives with respect to the independent variable and raise an error
  where the independent spline has zero slope.
- Autodiff (`autodiff::dual1st`, `autodiff::dual2nd`) evaluation applies
  the full second-order chain rule, also with mixed seeds.

## Where to go next

- Splines::Spline -- the common 1D interface.
- Splines::CubicSplineBase, Splines::QuinticSplineBase -- the Hermite families.
- Splines::Spline1D, Splines::Spline2D -- run-time selection of the type.
- Splines::SplineSet, Splines::SplineVec -- multi-column data and parametric curves.
- Splines::SplineSurf -- the common surface interface.
- The [namespace Splines](namespaces_namespaces.html) index lists every free
  function (Hermite bases, parametrizations, curvature, type conversion, ...).

*This page is generated from `doc_generate/tutorial.md` (Doxygen mainpage).*
