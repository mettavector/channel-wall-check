# When a nearly exact result hides two errors

In this synthetic channel test, the choice of how to sum the last piece of wall changes which grid looks closer to the analytical answer.

| Grid | Spacing parameter | Error using a full-face mean | Error integrating just the overlap |
| --- | ---: | ---: | ---: |
| A | 2.5 | +0.003117% | −0.189529% |
| B | 3.0 | −0.058745% | −0.185593% |

Grid A appears almost exact with the first calculation. The average over its last face includes larger values beyond the endpoint. That offsets an underestimate in the numerical gradient. With the requested interval integrated directly, B is closer by just **0.003936 percentage points**. The example was selected to illustrate cancellation. It gives no general rule for choosing a mesh.

## What to save

If your reporting interval ends inside a face, save one additional number for that face. Integrate the signed field on the part inside the interval using the original numerical solution. Add it to the complete preceding integrals. If both endpoints cut faces, account for each partial piece once.

A whole-face average can represent a field that really is constant on that face. For a varying field, that single number cannot tell you the exact contribution on a subinterval. [The two-square test](README.md) demonstrates why.

## Run it

From this folder, run `python3 channel.py` to replay the two traces with standard Python. For a new solve, run `python3 channel.py --solve` with NumPy, SciPy and scikit-fem installed. The script checks the endpoint coordinates, preceding integral and three gradient values against the saved inputs. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.16.3 and [scikit-fem 12.0.1](https://pypi.org/project/scikit-fem/12.0.1/).

## The measurement

Solve −Δu = 1 on a 16 × 1 rectangle with u = 0 on all four sides. The quantity of interest is the integral of the **inward** derivative ∂u/∂y on the bottom wall from x = 0 to 1. For fully developed channel flow in this dimensionless example, this is proportional to the force on that wall segment.

Both grids have 32 columns and 16 uniform rows of biquadratic rectangular elements. For each spacing parameter s, take 33 evenly spaced r from −1 to 1 and set x = 8(1 + tanh(sr)/tanh(s)). The finite element gradient along each bottom face is a quadratic in x. Three values determine it on that face. The calculation in [channel.py](channel.py) integrates the polynomial by Simpson's rule over the full face or over the restricted portion. This exactness depends on the polynomial trace and these affine elements.

For grid A the first seven face integrals sum to 0.278859725065. The next face runs from 0.810198262519 to 1.121659464722. Using its full mean gives 0.091038422072 for the part before x = 1. Integrating the actual numerical trace on that part gives 0.090325849758. Neither calculation changes the solved field.

## Analytical reference

The infinite-strip solution y(1−y)/2 has inward derivative 1/2 at the bottom. To cancel the values on the side walls, expand this parabola in sines with odd n and k = nπ. The coefficients are 4/k³. The harmonic correction in x multiplies each coefficient by (exp(−kx) + exp(−k(16−x)))/(1 + exp(−16k)). Subtracting its bottom derivative integrated over the first unit gives

```text
T = 1/2 − 4 Σ [(1 − exp(−k))(1 + exp(−15k)) / ((1 + exp(−16k)) k³)]
```

The sum uses odd n from 1 through 65,535. The remaining terms change T by less than 7.51 × 10⁻¹² before floating-point rounding. To bound the omitted odd inverse cubes, integrate the convex function x⁻³ from 65,536 to infinity and divide by two. The resulting reference is about 0.3698866178. Signed error is 100 × (calculated integral − T) / T.

The width-to-height ratio is motivated by [a published channel study, Methods](https://doi.org/10.1016/j.jbiomech.2018.01.014). The grids, solution, traces and comparison here were generated independently. No inference about the study's software or results follows. This exercise cannot validate a medical device or predict clinical effects.
