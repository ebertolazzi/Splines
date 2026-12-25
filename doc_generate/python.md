# Python bindings

The directory `src_python_interface` contains a [pybind11](https://pybind11.readthedocs.io)
wrapper that exposes the one-dimensional splines of the C++ library as the
Python module **`Splines`**. The wrapper follows the C++ API: method names,
arguments and semantics are those of the classes documented in the
{doc}`C++ API <index_CPP>`.

:::{note}
The bindings cover the 1D splines (`Splines::Spline` and its subclasses) and
the Hermite basis functions. Surfaces (`Spline2D`, ...), `Spline1D`,
`SplineSet` and `SplineVec` are not wrapped. The Python methods have no
docstrings: `help(Splines)` shows the signatures only, so use this page and
the C++ reference.
:::

## Build

The wrapper uses Conda for Python, CMake, the compiler toolchain and
pybind11. From `src_python_interface`:

```bash
conda env create -f environment.yml
conda activate splines-py

cmake -S . -B build -DPython_EXECUTABLE:FILEPATH="${CONDA_PREFIX}/bin/python"
cmake --build build --parallel
cmake --install build            # installs ../lib/lib/Splines.<ext>
```

The CMake project builds the Splines library from the parent directory
(`add_subdirectory(..)`), so no prebuilt library is needed. Test it with

```bash
ctest --test-dir build --output-on-failure
python test_splines.py --module-dir ./../lib/lib
```

See `src_python_interface/README.md` for troubleshooting (wrong Python
picked by CMake, universal binaries on macOS).

## Example

```python
import sys
sys.path.insert(0, "../lib/lib")   # directory containing Splines.<ext>

import Splines

x = [0.0, 1.0, 2.0, 3.0, 4.0]
y = [0.0, 1.0, 0.0, 1.0, 0.0]

s = Splines.CubicSpline("my_cubic")
s.set_initial_BC(Splines.CubicSpline_BC.NATURAL)
s.set_final_BC(Splines.CubicSpline_BC.NATURAL)
s.build(x, y)

print(s(1.5), s.D(1.5), s.DD(1.5))   # value and derivatives
print(s.type_name(), s.num_points(), s.x_min(), s.x_max())

# incremental construction
p = Splines.PchipSpline()
for xi, yi in zip(x, y):
    p.push_back(xi, yi)
p.build()

# quintic spline with Akima estimate of the first derivatives
q = Splines.QuinticSpline(Splines.Spline_sub_type.AKIMA, "quintic")
q.build(x, y)
print(q.DDDD(1.5))

# Hermite spline: the nodal derivatives are required
h = Splines.HermiteSpline()
h.build(x, y, [1.0, 0.0, 0.0, 0.0, -1.0])
```

## Module contents

### Classes

| Python class | C++ class | Constructor |
|--------------|-----------|-------------|
| `Spline` | `Splines::Spline` | abstract base, not constructible |
| `ConstantSpline` | `Splines::ConstantSpline` | `ConstantSpline(name="ConstantSpline")` |
| `LinearSpline` | `Splines::LinearSpline` | `LinearSpline(name="LinearSpline")` |
| `CubicSplineBase` | `Splines::CubicSplineBase` | base of `CubicSpline` |
| `CubicSpline` | `Splines::CubicSpline` | `CubicSpline(name="CubicSpline")` |
| `AkimaSpline` | `Splines::AkimaSpline` | `AkimaSpline(name="AkimaSpline")` |
| `PchipSpline` | `Splines::PchipSpline` | `PchipSpline(name="PchipSpline")` |
| `VanLeerSpline` | `Splines::VanLeerSpline` | `VanLeerSpline(name="VanLeerSpline")` |
| `HermiteSpline` | `Splines::HermiteSpline` | `HermiteSpline(name="HermiteSpline")` |
| `QuinticSplineBase` | `Splines::QuinticSplineBase` | base of `QuinticSpline` |
| `QuinticSpline` | `Splines::QuinticSpline` | `QuinticSpline(name="QuinticSpline")` or `QuinticSpline(type, name="QuinticSpline")` with `type` a `Spline_sub_type` |

In the Python class hierarchy `CubicSpline` derives from `CubicSplineBase`
and `QuinticSpline` from `QuinticSplineBase`; all the other classes derive
directly from `Spline`.

### Methods of `Spline` (inherited by every class)

| Group | Methods |
|-------|---------|
| build | `build()` (from the points pushed so far), `build(x, y)` (lists of floats), `push_back(x, y)`, `drop_back()`, `reserve(n)`, `clear()` |
| evaluation | `s(x)`, `eval(x)`, `D(x)`, `DD(x)`, `DDD(x)`, `DDDD(x)`, `DDDDD(x)`, and the aliases `eval_D(x)` ... `eval_DDDDD(x)` |
| nodes and range | `num_points()`, `x_node(i)`, `y_node(i)`, `x_begin()`, `x_end()`, `y_begin()`, `y_end()`, `x_min()`, `x_max()`, `y_min()`, `y_max()` |
| domain | `is_closed()`, `make_closed()`, `make_opened()`, `is_bounded()`, `make_bounded()`, `make_unbounded()`, `set_origin(x0)`, `set_range(xmin, xmax)` |
| polynomials | `order()`, `coeffs(transpose=False)` → `(cfs, nodes)` |
| information | `name()`, `type()` (a `SplineType1D`), `type_name()`, `str(s)`, `write_to_stream()` → `str`, `dump(nintervals, header="x\ty")` → `str` (sampled table) |

`coeffs` returns the coefficients of the piecewise polynomial
$\sum_k c_{i,k}(x-x_i)^k$ as a flat list, in the layout described in
`Splines::Spline::coeffs` (`transpose=False`: `cfs[i + k*nseg]`;
`transpose=True`: `cfs[i*order + k]`), and the list of breakpoints.

:::{warning}
The current wrapper allocates `num_points()-1` breakpoints for `coeffs`,
while the C++ method writes `num_points()` of them; the last breakpoint is
missing from the returned list (and is written past the end of the buffer).
:::

### Additional methods

| Class | Methods |
|-------|---------|
| `CubicSplineBase` | `copy_spline(other)`, `yp_node(i)` (nodal derivative) |
| `CubicSpline` | `set_initial_BC(bc)`, `set_final_BC(bc)` with `bc` a `CubicSpline_BC` (call them before `build`) |
| `HermiteSpline` | `build(x, y, yp)` (the nodal derivatives are required: `build(x, y)` is not available) |
| `QuinticSplineBase` | `copy_spline(other)`, `yp_node(i)`, `ypp_node(i)` (nodal first and second derivatives) |

### Enumerations

All the values are also exported at module level.

| Enum | Values |
|------|--------|
| `SplineType1D` | `CONSTANT_TYPE`, `LINEAR_TYPE`, `CUBIC_TYPE`, `AKIMA_TYPE`, `VANLEER_TYPE`, `PCHIP_TYPE`, `QUINTIC_CUBIC_TYPE`, `QUINTIC_AKIMA_TYPE`, `QUINTIC_VANLEER_TYPE`, `QUINTIC_PCHIP_TYPE`, `HERMITE_TYPE`, `SPLINE_SET_TYPE`, `SPLINE_VEC_TYPE` |
| `SplineType2D` | `BILINEAR_TYPE`, `BICUBIC_CUBIC_TYPE`, `BICUBIC_AKIMA_TYPE`, `BICUBIC_VANLEER_TYPE`, `BICUBIC_PCHIP_TYPE`, `BIQUINTIC_CUBIC_TYPE`, `BIQUINTIC_AKIMA_TYPE`, `BIQUINTIC_VANLEER_TYPE`, `BIQUINTIC_PCHIP_TYPE` |
| `CubicSpline_BC` | `EXTRAPOLATE`, `NATURAL`, `PARABOLIC_RUNOUT`, `NOT_A_KNOT` |
| `Spline_sub_type` | `CUBIC`, `PCHIP`, `AKIMA`, `VANLEER` (estimator of the nodal derivatives of `QuinticSpline`) |

### Hermite basis functions

Module-level functions returning the values of the Hermite basis on an
interval of length `H`, at the local abscissa `x` in $[0, H]$:

| Function | Returns |
|----------|---------|
| `Hermite3(x, H)`, `Hermite3_D`, `Hermite3_DD`, `Hermite3_DDD` | list of 4 values: the cubic basis and its derivatives |
| `Hermite5(x, H)`, `Hermite5_D`, ..., `Hermite5_DDDDD` | list of 6 values: the quintic basis and its derivatives |

The ordering of the basis functions is the one of `Splines::Hermite3` and
`Splines::Hermite5` in the C++ reference.
