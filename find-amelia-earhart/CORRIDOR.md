# Call ranges over a continuous crossing segment

See [TIDE_GATE.md](TIDE_GATE.md) for an independent test that needs no crossing. [CLEARANCE.md](CLEARANCE.md) asks a different question about the nearest point anywhere after crossing.

## Shared conventions

H is (0.807176° N, 176.617361° W), G is (4.6595° S, 174.5441° W). Use WGS84, nautical miles and knots. Unwrap longitude to 174–191° E. With H at zero, set x = 60.10 times the eastward degree difference and y = 59.70 times the northward degree difference. Constrain the aircraft to this longitude window and |latitude| ≤6°. G is a scenario target in the northwest Gardner reef area, no assertion of safety or identification. Winds are NOAA 20CRv3 interpolated as in [WIND.md](WIND.md). Use 1,000 ft ensemble mean unless stated. A spread test permits any independent offsets up to the specified multiple of the local component spreads.

The WGS84 east and north metric factors in NM per degree are N cos φ and M multiplied by π/(180 × 1852), where N and M are prime vertical and meridional curvature radii in metres. Comparing chart to true units across the band, both ratios lie inside [0.998,1.006]. Thus we add 0.006 times (airspeed cap + maximum wind norm) to the chart speed disc radius. The straight chart chord gives true distance ≤ chart norm / 0.998. Conversely geodesic distance from H is ≥ chart norm / 1.006.

For the last inequality the shortest geodesic stays in the band. The longest straight-chart upper bound from H in the domain is below 710 NM. A curve going above 10° absolute latitude and back to an endpoint within 6° would need over 13° of meridional travel at ≥59 NM/degree. A latitude extremum between 6° and 10° would make the geodesic locally east-west. Along a geodesic N cos φ sin(azimuth) is constant (the longitude coordinate is cyclic in the metric). At such an extremum it would give |sin(azimuth)| ≥ cos(10°) throughout, since N cos φ is largest at the equator. Hence total north-south travel ≤710 sin(10°) NM, far too short to get there from H. The code sometimes further caps the lower range at 300 NM, which only weakens a bound.

## Starting hypotheses

For Wonder R143’s near-modern (Pink) and chart (Williams) points use (0.8067° N, 176.6167° W) and (0°49′ N, 176°43′ W). From either take signed distance s on the WGS84 geodesic with initial azimuth 337°, s in [−60,150] NM. Cover every crossing in this segment between the chosen earliest time and 19:28 GMT. A crossing need not be the first. Allow waiting in the outer bound from the earliest time to the actual crossing. Use the R176 favorable +2 cm deadline 1314.385 minutes GMT on July 2. Compare r, the range at 19:28, with q at 20:13. **Do not assume 19:28 was closest** here.

## Results and computation

At 150 kt maximum true airspeed with 19:28 on or north of H's latitude, the following are upper bounds for r/q. The entire segment is included unless specified.

| Earliest | Pink | Williams |
|---|---:|---:|
| 18:42 | 1.168 | 1.109 |
| 18:42, s ≥ 30 | 0.978 | 0.925 |
| 18:50 | 0.965 | 0.906 |
| 19:00 | 0.711 | 0.653 |
| 19:10 | 0.458 | 0.400 |

A bound above one is inconclusive. At 18:42, 140 kt instead gives ≤0.918 and ≤0.871. Removing the northern condition at 150 kt and 18:42 weakens the bounds to 1.769 and 1.753. One local wind spread at 150 kt, 18:42 and northern 19:28 yields 1.332 and 1.268. This is not evidence for a particular radio calibration.

Start with the wind disc refinement in [REACH.md](REACH.md). Each crossing cell adds a radius 1.006 times half its width. At 19:28 the chart point M belongs to a forward disc. At 20:13 Q belongs to the backward disc from G. Q−M lies in a third disc obtained by integrating velocity between calls. For each square covering M, expand this displacement disc by the square's circumradius, translate by its center and intersect with Q's backward disc. Minimize norm over that intersection using the radial foot of either circle if feasible or one of the two common boundary points. Bound M's norm by center norm plus circumradius. Reject impossible squares and bisect the rest. A running value obtained at square centers is retained in the maximum also for all pruned squares. No assumed convergence or feasible flight witness is needed. These are floating-point outer tests. The check in gate_audit.py compares 600 such minima against one-dimensional searches. Its largest discrepancy was below 0.00002 NM.

After weather setup, run `python coupled.py` for a coarse check. For the tables use the following commands. The full sweep can take tens of minutes. The full suite drops the north condition. The other three retain it. The separate corridor.py program gives a preliminary, looser test by bounding the two ranges separately.

```sh
python coupled.py --suite speed --width 0.5 --dt 0.5 --res 0.0625 --out speed.csv
python coupled.py --suite times --width 0.5 --dt 0.5 --res 0.0625 --out times.csv
python coupled.py --suite weather --width 0.5 --dt 0.5 --res 0.0625 --out weather.csv
python coupled.py --suite full --width 0.5 --dt 0.5 --res 0.0625 --out full.csv
python summarize.py speed.csv times.csv weather.csv full.csv
```

