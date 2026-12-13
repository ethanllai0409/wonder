# Must the aircraft have passed closer than at the last call?

Use the full segment, chart allowances, weather and endpoint described in [CORRIDOR.md](CORRIDOR.md). Let m be the minimum WGS84 distance to Howland from a crossing through 20:13, and q the distance at 20:13. The crossing can occur at any time from 18:42 through 19:28. No restriction on steering or the side of the island. The route must reach G by 21:54:23 GMT, under the favorable reef hypothesis. The result is conditional on those assumptions.

**At a 150 kt cap, m/q ≤ 0.746 on either line.** Thus some point in that interval must be at least 25% closer than the last call position. If the 19:28 report was literally the closest approach, this bound applies to its range as well. It does not show when a closest approach occurred or establish a range from subjective signal strength.

| Speed cap | Pink upper | Williams upper |
|---|---:|---:|
| 140 | 0.527 | 0.511 |
| 145 | 0.617 | 0.623 |
| 150 | 0.742 | 0.746 |
| 155 | 0.878 | 0.880 |
| 160 | inconclusive | inconclusive |

At 150 kt starting no earlier than 18:50 the bound becomes 0.652 across both lines. With the original timing and a coarser 0.125 NM resolution, one component spread gives 0.889, a 10 NM endpoint tolerance 0.866, and both together are inconclusive. A later 22:04 cut is also inconclusive. These are upper bounds, with no assertion that the extrema are attainable.

After the setup in [WIND.md](WIND.md), run the following.

```sh
python clearance.py
python split.py --suite fine --out fine.csv
python split.py --suite stress --out effects.csv
python summarize.py fine.csv effects.csv
```

## Envelope

Enclose each crossing cell by a chart disc about A of radius dc. The target is B with tolerance dg. Enclose the wind over every possible point and time by a constant center w and radius e including the chart distortion allowance. For chart ground velocity g, |g−w| ≤ V+e. Integrate the squared inequality and apply Cauchy–Schwarz. For duration T and endpoint displacement d,

    length² ≤ T² ((V+e)² − |w|²) + 2 T w·d.

Increase the dot product by |w| times the sum of endpoint uncertainties. The path is inside an ellipse with foci A,B and major axis at most this length bound plus dc+dg. Enclose it by a box, tighten the wind range over all bracketing grid nodes and repeat five times. Waiting at either end is permitted because the velocity envelope includes zero. In clearance.py the whole path to B must avoid a disc if the **whole-path** minimum is large. That simpler calculation bounds the whole-path minimum divided by q by 0.807 and 0.834. It need not locate the minimum before 20:13.

## Split at the final call

The tighter split.py calculation only needs the minimum through 20:13. Q must lie in a disc with center E=B−τw and radius U=(V+e)τ+dg, with τ the time remaining. Partition possible chart radii of Q into [l,h]. The largest possible separation in angle from E is the arccosine of

    (x²+|E|²−U²) / (2 x |E|)

at x equal to sqrt(|E|²−U²) clipped to the bin. Call it β. For the pre-call length formula use the largest possible w·Q by taking the minimum angle between w and the sector, then choosing h or l according to the sign of the cosine. Subtract w·A and allow |w| dc. Separately lower-bound the angle A to Q by the angle A to E minus β, floored at zero.

Extend the true initial point to A at cost dc, shrinking any guaranteed clearance by at most dc. Extend Q radially to h at cost at most h−l, without reducing clearance. A trial m/q ≥ k implies avoidance of an open chart disc of radius max(0,0.998 k min(l/1.006,300)−dc) on this extended path. At fixed endpoint radii the shortest avoiding path increases with angular separation. Use the chord if it clears the disc, otherwise two tangents and a circular arc. Bisect on k over surviving bins. Treat impossible cells optimistically at numerical tolerances. The optional northern test reflects a southern start across the horizontal axis up to its first crossing of that axis. Q is south in these runs. The headline results use the unrestricted test.

This is a floating-point geometric enclosure. At 1, 0.25 and 0.0625 NM cell and bin widths, the main Williams upper values were 0.76306, 0.74900 and 0.74549 rounded up. A bound above one adds nothing to the definition of m.

