# Splines MATLAB toolbox {#mainpage}

The toolbox wraps the C++ library in MATLAB handle classes; each method
calls a compiled MEX function. Run `splines_setup` once before using them.

| Class          | Purpose                                                                 |
|----------------|-------------------------------------------------------------------------|
| Spline1D       | 1D spline of any type (`'linear'`, `'cubic'`, `'akima'`, `'pchip'`, `'quintic'`, ...) |
| Spline2D       | spline surface on a rectangular grid (bilinear, bicubic, biquintic)     |
| SplineSet      | several splines sharing the same nodes                                  |
| SplineVec      | parametric spline curve in any dimension, Catmull--Rom derivatives      |
| Spline1Dblend  | linear blend \f$ (1-s)S_0(x) + sS_1(x) \f$ of two 1D splines             |
| Spline2Dblend  | linear blend \f$ (1-s)S_0(x,y) + sS_1(x,y) \f$ of two surfaces           |
| BaseHermite    | cubic and quintic Hermite bases, Hermite/Bezier conversions             |

```{matlab}
x   = [ 0, 1, 2, 3, 4 ];
y   = [ 0, 1, 0, 1, 0 ];
spl = Spline1D( 'pchip', x, y );
xx  = linspace( 0, 4, 200 );
[ p, p_D ] = spl.eval( xx );   % values and first derivatives
plot( xx, p, x, y, 'o' );
```
