# Adding the 18:15 call

[The first test](METHOD.md) allows an unrestricted starting point at 19:28 GMT. What if the aircraft also has to get there from the western side at 18:15? This test treats the early signal comparison as a hypothesis, as in Wonder R97 and R111. It does not infer an actual range from radio strength.

## Reproduce

Run `python west.py` (standard library) to bound the speed and `python west_check.py` to rebuild witnesses.csv. This is an original calculation using the two-call construction. The checks independently compute the lengths of all three legs for 171 examples, including clock and target changes. Angles are true azimuths from the origin and negative angles wrap around. Distances are nautical miles. Times in the CSV are minutes after midnight GMT.

* Let p, r and q denote ranges to Howland at 18:15, 19:28 and 20:13. Impose p ≥ q, the weak limiting version of the disputed S4 to S5 inference. As before k q ≤ r ≤ q. Allow any initial position within the sector 270° ± half. That sector is a scenario, not a measured bearing.
* At 19:28 allow the whole closed northern half. By 21:54 require arrival at G. Speed is capped over ground, can change and has no lower bound. Turns are free. No landing, fuel, visibility or line-of-position requirement.
* **Sampled** only compares the call positions. **After** forbids entry inside r after 19:28. **Both** forbids entry inside r from 18:15 through arrival. Ties are allowed. The third reading makes 19:28 one of the closest moments, potentially among many.

## Why the feasibility test works

At fixed angles and r ≤ q, choosing p=q minimizes the path length from the early position. A chord to r increases with outer radius for p ≥ r. For a tangent and circular arc its derivative with respect to p is sqrt(p²−r²)/p. Thus it suffices to use p=q. The weak equality case can be approached with a slightly larger early radius and extra time or speed. It is not evidence for a particular signal calibration.

For q and u=r/q fixed, compute three angular allowances C, A, B. The first two use the chord or tangent formula in METHOD.md at the selected u and the respective time budgets. Reverse the first path. B is the last leg's free angle. Above the tangent maximum for B none of the three allowances increases. For 19:28 let θ range from −90° to 90°. Inbound requires θ ≤ −90° + half + C. Outbound requires θ within A+B of 159.1393° modulo 360°. The western side fits immediately if A+B ≥ 270°−159.1393° and the first leg has feasible radial travel.

Subdivide q,u rectangles. C and A are bounded above using the lowest q and the individually best u (clip sqrt(max(0,1−x²)) to the u interval where x is travel budget divided by q). B is bounded above at the highest q. Prune if even those bounds cannot fit. Accept only after evaluating the same q and u for all legs. If a rectangle is unresolved at the tolerance, return unknown and abort the bisection. All tabulated runs resolved. This is a numerical bracket on the flat model, subject to floating point error.

## Minimum speed cap in knots for 240° to 300° at 18:15

| k | Sampled | After | Both |
|---:|---:|---:|---:|
| 1.00 | 150.44 | 150.88 | 157.95 |
| 0.90 | 148.32 | 148.58 | 154.61 |
| 0.75 | 144.97 | 145.06 | 149.92 |
| 0.50 | 138.97 | 138.97 | 142.56 |

At equal ranges in the both case the solution follows a circle of radius 85.82 NM from 300° to 68.30° then 147.38° before turning for Gardner. Both arcs use virtually the entire speed budget. Moving the middle report by −5 or +2 minutes shifts the intermediate point without changing the minimum to three decimals. Moving the last call to 20:16 raises it to 160.62 kt. A ten-minute later deadline drops it to 146.86 kt. With the original times and k=0.75 changing 18:15 to 18:16 shifts 149.92 to 150.27 kt. The latter timing corresponds to the 100-mile part of the exchange on sheet 2. A sharp 150 kt classification would depend on which minute was used.

