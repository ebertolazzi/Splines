# Getting started

`Splines` is a set of C++20 classes for spline interpolation in one and two
dimensions, with a MATLAB toolbox, Python bindings and a plain C interface.

- [GitHub repository](https://github.com/ebertolazzi/Splines)
- [Releases (MATLAB toolbox)](https://github.com/ebertolazzi/Splines/releases)

## Build and install

Requires **CMake ≥ 3.28** and a **C++20** compiler (Clang, GCC or MSVC).
The dependencies (GenericContainer, UtilsLite, quarticRootsFlocke,
nlohmann/json) are taken from sibling checkouts (`../GC`, `../UtilsLite`, ...)
or, with `-DSPLINES_ALLOW_NETWORK_FETCH=ON`, downloaded by `FetchContent`
(the default when Splines is itself pulled in by another project).

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build                             # configure (Release by default)
cmake --build build                             # build
ctest --test-dir build                          # run the test suite
cmake --install build --prefix /path/to/prefix  # install
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library (CMake)
rake run     # build and run the tests
rake debug   # same, with AddressSanitizer + UndefinedBehaviorSanitizer
```
:::

:::{tab-item} scripts
```bash
./build.sh test Release     # macOS / Linux: configure, build and test
./build.ps1 test Release    # Windows (PowerShell)
```
:::

::::

To use the library from another CMake project, fetch it and link the target
`Splines::Splines` (its dependencies come along transitively):

```cmake
include( FetchContent )
FetchContent_Declare(
  Splines
  GIT_REPOSITORY https://github.com/ebertolazzi/Splines.git
  GIT_TAG        develop   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Splines )

add_executable( my_app main.cc )
target_link_libraries( my_app PRIVATE Splines::Splines )
```

See the project README for all the CMake options.

## C++ usage

Include the single header `Splines.hh`. A spline can be built from C arrays:

```cpp
#include "Splines.hh"
#include <iostream>

using namespace SplinesLoad;

int main() {
  CubicSpline spline;
  double x[] = { 1, 2, 3, 4 };
  double y[] = { 3, 1, 1, 3 };
  spline.build( x, y, 4 );  // build a cubic spline with 4 points

  std::cout << spline( 1.1 )     << '\n'   // spline at x = 1.1
            << spline.D( 1.1 )   << '\n'   // first derivative
            << spline.DD( 1.1 )  << '\n'   // second derivative
            << spline.DDD( 1.1 ) << '\n';  // third derivative
}
```

incrementally (the abscissae must be non-decreasing):

```cpp
CubicSpline spline;
spline.push_back( 1, 3 );
spline.push_back( 2, 1 );
spline.push_back( 3, 1 );
spline.push_back( 4, 3 );
spline.build();
```

or from standard vectors, evaluating many points at once:

```cpp
std::vector<double> x{ 1, 2, 3, 4 }, y{ 3, 1, 1, 3 };
CubicSpline spline;
spline.build( x, y );

std::vector<double> xs{ 1.5, 2.5, 3.5 }, ys( xs.size() );
spline.eval( xs, ys );  // ys[i] == spline( xs[i] )
```

The {doc}`tutorial <doxygen/html/index>` covers all the spline types, the run-time
selection with `Spline1D`, sets, parametric curves, blends and surfaces.

## MATLAB toolbox

From the repository root, configure the main project (this populates
`toolbox/src`) and then build the MEX files:

```bash
cmake -S . -B build/toolbox-dependencies \
  -DSPLINES_POPULATE_TOOLBOX=ON -DSPLINES_UPDATE_3RDPARTY=OFF \
  -DSPLINES_INSTALL=OFF -DBUILD_TESTING=OFF
cmake -S toolbox -B toolbox/build
cmake --build toolbox/build --parallel
```

(`ruby toolbox/build.rb` runs both stages.) Then, in MATLAB, run
`splines_setup` once before using the classes; see the
{doc}`MATLAB reference <index_MATLAB>`.

## Python bindings

The `pybind11` module is described in {doc}`Python bindings <python>`.

## References

- **F.N. Fritsch and R.E. Carlson**,
  *Monotone Piecewise Cubic Interpolation*,
  SIAM Journal on Numerical Analysis, Vol. 17, No. 2, pp. 238–246, 1980.

- **Hiroshi Akima**,
  *A New Method of Interpolation and Smooth Curve Fitting Based on Local Procedures*,
  Journal of the ACM, Vol. 17, No. 4, pp. 589–602, 1970.

- **Hiroshi Akima**,
  *A Method of Bivariate Interpolation and Smooth Surface Fitting for Irregularly Distributed Data Points*,
  ACM Transactions on Mathematical Software, Vol. 4, pp. 148–164, 1978.
