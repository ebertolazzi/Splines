# Splines

```{image} ../logo.png
:alt: Splines
:class: spl-logo dark-light
:align: center
:width: 420px
```

<p class="spl-tagline">
A C++20 library for one- and two-dimensional spline interpolation, with
MATLAB, Python and C interfaces.
</p>

**Splines** builds piecewise polynomial curves through given data points
(constant, linear, cubic, Akima, PCHIP, Van Leer, Hermite and quintic
splines), sets of curves sharing the same abscissae, parametric curves in any
dimension, and spline surfaces on rectangular grids (bilinear, bicubic and
biquintic). Every 1D spline evaluates its value and derivatives up to the
fifth order, can be made closed (periodic) or extended outside its range, and can be built from
raw arrays, `std::vector`, or YAML/JSON data through `GenericContainer`.

```cpp
#include "Splines.hh"

std::vector<double> x = { 0, 1, 2, 3, 4 };
std::vector<double> y = { 0, 1, 4, 9, 16 };

Splines::CubicSpline spline;
spline.build( x, y );

double value      = spline( 2.5 );   // interpolated value
double derivative = spline.D( 2.5 ); // first derivative
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build and install the library, run the tests, first examples in C++ and
MATLAB.
:::

:::{grid-item-card} {octicon}`mortar-board;1.5em;sd-mr-1` Tutorial
:link: doxygen/html/index
:link-type: doc

A guided tour of the C++ API: the 1D spline types, `Spline1D`, sets,
parametric curves, blends and 2D surfaces.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

Every class, method and function of namespace `Splines`, generated from the
header comments, plus the C interface.
:::

:::{grid-item-card} {octicon}`graph;1.5em;sd-mr-1` MATLAB toolbox
:link: index_MATLAB
:link-type: doc

The MATLAB classes `Spline1D`, `Spline2D`, `SplineSet`, `SplineVec`,
blends and the Hermite basis `BaseHermite`.
:::

:::{grid-item-card} {octicon}`terminal;1.5em;sd-mr-1` Python bindings
:link: python
:link-type: doc

The `pybind11` module `Splines`: build it with CMake and use the 1D splines
from Python.
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi, University of Trento.
:::

::::

## Build in one minute

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build              # configure (Release by default)
cmake --build build              # build
ctest --test-dir build           # run the test suite
cmake --install build --prefix /path/to/prefix
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library
rake run     # build and run the tests
rake doc     # build this documentation
```
:::

:::{tab-item} FetchContent
```cmake
include( FetchContent )
FetchContent_Declare(
  Splines
  GIT_REPOSITORY https://github.com/ebertolazzi/Splines.git
  GIT_TAG        develop   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Splines )

target_link_libraries( my_app PRIVATE Splines::Splines )
```
:::

::::

Requires CMake ≥ 3.28 and a C++20 compiler (Clang, GCC or MSVC). The source
code is on [GitHub](https://github.com/ebertolazzi/Splines); see the
[README](https://github.com/ebertolazzi/Splines#readme) for all the CMake
options.

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
MATLAB <index_MATLAB>
Python <python>
Author <author>
License <LICENSE>
```
