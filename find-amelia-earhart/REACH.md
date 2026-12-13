# Arbitrary steering after two modeled crossings

Could either detour in WIND.md be revised to fit a small late range change? Here the aircraft can turn any way at any time. Use only its modeled first crossing, starting time and subsequent true airspeed as a cap. The destination is the R91 point by 1314.385 minutes GMT, the favorable deadline as used by R176. This is a necessary test. Nothing establishes that the aircraft reached the starting points, that the deadline was real, or that it could land safely.

Run `python lens_check.py` for the main result and `python reach.py` for the sensitivity grid after the weather setup in WIND.md. The first two rows use a fixed local plane at 60.10 NM per degree east and 59.70 north. Project the starting locations and G onto that plane. Use the interpolated wind directly on those axes within the weather box. No minimum speed, fuel constraint, required 19:28 direction, 18:15 reception or obstacle.

| Starting case | 19:28 upper NM | 20:13 lower NM | Upper ratio |
|---|---:|---:|---:|
| R189, 147.5043 kt | 45.16 | 105.53 | 0.428 |
| R197, 142.632 kt | 28.40 | 113.86 | 0.250 |

These bounds enclose all paths in the model. They do not identify attainable extrema. Allow each component to vary independently anywhere within one local ensemble spread at each moment, and the ratio bounds rise to 0.670 and 0.495. This is an uncertainty box, not a confidence interval. An additional 10 kt with the mean winds gives about 0.88 and 0.68. Changing several conditions at once can leave the test inconclusive.

## Outer bound

1. Put time nodes at every call and at most 6 seconds apart in the fine calculation. Initially enclose each local wind component in its range over the full data box. Use mean 1,000 ft wind for the main result. On a slab let m be the wind rectangle center and e its half diagonal. An aircraft with airspeed at most V has velocity in a disc of center m and radius V+e. Integrate the disc by summing centers and radii multiplied by durations.
2. Start forward at the crossing and backward at G with opposite wind sign. For a whole slab intersect the forward disc at its end and the backward disc at its start. They cover all intermediate times because each velocity disc contains zero. A disjoint pair excludes the path. On the intersection, bound east and north by supporting lines. The extreme of two overlapping discs in any direction is an extreme of one if inside the other, otherwise one of their common boundary points.
3. Over the resulting rectangle and time slab, evaluate wind at every clipped grid corner. A multilinear function attains extrema at corners in each grid cell. Repeat six refinements. Every pass by itself gives an outer enclosure. No convergence assumption is needed.
4. At a call use the forward and backward discs evaluated at the *same* time. Take the support of their intersection at 720 evenly spaced angles. Divide the largest by cos(0.25°) to cover all intervening directions. The negative of the smallest support, floored at zero, is a lower bound on radius. Divide the earlier upper by the later lower. Numerical tolerances are small relative to the printed precision. These are floating-point enclosures, not formal interval arithmetic.

lens_check.py compares 500 deterministic random lens supports to an independent optimization over parallel slices. Maximum absolute difference locally was below 0.000001 NM. It checks inclusion of both direct and bent WGS84 examples as a diagnostic and prints three time resolutions. At two minutes instead of six seconds the ratio bounds are 0.430 and 0.254. The primary result is conditional on this chart. There is no direct conversion between a radio grade and a range ratio.

