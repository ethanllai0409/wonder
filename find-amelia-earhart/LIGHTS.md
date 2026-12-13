# The July 5 lights do not triangulate to one point

[Black’s cruise report, PDF p 15](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1125/237_A1_6_Box3_Report_of_10th_Cruise_to_American_Equatorial_Islands_of_Jarvis_Howland_Baker.pdf#page=15) describes the second light as green, rising from the horizon and disappearing about a degree up. He links it to Howland by direction and coincident time. [Thompson pp 76–78](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=76) mentions both Howland and Swan, interprets a meteor shower and prints the bearing exchange. The question here is narrower. Could observers have been pointing at the same place? **The two ships' forward sight lines miss even with generous angular and position errors.** Different lights, a moving object, or a shared shower would not need to pass this test. No connection to the aircraft is established.

![Sight lines from the two ships](lights.svg)

## Read the replies and the navigation tables together

* [Thompson p 78](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf#page=78) gives 180° true at 21:32 for Swan and 75° true at 21:05 for Itasca. Use the embedded observation times, not the later times of the messages. The latter observation explicitly uses zone +11½. These are the evening of July 5 locally.
* [Jacobson Swan p 3](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/SWAN.PDF#page=3), row 131 maps local 21:32 to July 6 at **08:32 GMT**, also a course change from nearly west to nearly south. Position 5°23.90′ N, 174°01.50′ W. [Jacobson Itasca p 3](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/NAVIG/ITASCA.PDF#page=3), rows 131–132 span 08:30–09:30 GMT. Interpolate five minutes to **08:35 GMT**, 5.3170° N, 177.2094° W. Bearings are reported independently of this interpolation. These are reconstructed positions, with no claim of fix accuracy. The clocks put the two records three minutes apart.
* [The Howland diary, pp 54–55](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1125/237_A1_6_Box3_Report_of_10th_Cruise_to_American_Equatorial_Islands_of_Jarvis_Howland_Baker.pdf#page=55) puts the green light east-northeast at 22:25. With the island radio convention of GMT−10½ that gives **08:55 GMT**, 20 minutes after Itasca. Coincidence requires a diary clock 80 minutes ahead of the cutter or other timing error. The diary does not certify this clock convention. [RELAY.md](RELAY.md) tests another island account. No assumption that all island records kept identical time.

## Two ships

Run `python ships.py` in this folder. No dependencies. Itasca to Swan is 352.66 km at 88.38° true on a 6,371 km sphere. The 75° ray passes **north** of Swan. A southward ray moves farther away. At nominal coordinates the nearest perpendicular distance of Swan to Itasca's vertical plane is 81.58 km. A separate WGS84 check gives 81.73 km.

Let X be a station's outward unit vector, u its horizontal unit vector at a true bearing, and N = X × u for Itasca. Every straight line of sight at that bearing lies in the plane through Earth's center normal to N. For Swan let Y be its outward vector and v its heading vector toward the light. Any light at or above its geometric horizon has position (R+h)Y + kv with h,k nonnegative, using local vertical and horizontal components. Both N·Y and N·v are negative. Thus the entire ray is strictly on one side of the first plane. On WGS84 replace the first term by the actual station origin, subtract Itasca's origin and add the local vertical and horizontal terms. All three projected coefficients remain negative at nominal values.

For spherical uncertainty tests, maximize N·Y at nominal locations over the whole Itasca bearing interval. This is a sinusoid. Check endpoints and its maximum phase. Moving a station by angular distance d rotates its local frame by at most d/cos(max absolute latitude on the path), since the rotation rate in latitude/longitude coordinates is bounded by the Euclidean norm of the two coordinate rates. The radial vector changes by at most d. Use triangle inequalities to bound the change in each dot product, including both bearing errors for N·v. Multiply the lower bound on −N·Y by R for a plane gap.

| Itasca / Swan position radii, NM | Bearing errors | Guaranteed gap, km |
|---|---|---:|
| 3 / 10 | ±5° / ±10° | 27.28 |
| 3 / 10 | ±8° / ±15° | 8.96 |
| 10 / 20 | ±3° / ±10° | 7.87 |

These are sensitivity scenarios. R47 motivated the first pair of radii. They are neither measured errors nor confidence limits. Straight light paths, no horizontal refraction. Timing errors large enough to move a station outside the chosen disc require a new calculation.

## Howland and Itasca

Run `python green.py`. This test has a different limitation. Use [the deck log p 14](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=14), July 5 at 20:00, 5°19′ N 177°27′ W. Allow a full 25 NM radius for the subsequent 65 minutes and position error. At Howland use R83's island proxy and allow any true azimuth from 56.25° to 78.75° for ENE. At Itasca use 75° true. **Any common point would need altitude above 159 km** in the spherical, zero-dip model. Even allowing the island observer half a degree below horizontal and ±1° at Itasca gives a floor above 132 km. These are geometric tests, with no universal cutoff for meteor altitude.

For altitude H the angular ground range t from Howland is at most acos(R cos(dip)/(R+H)) + dip. The unit subpoint must be X cos t + u sin t. Maximize its projection onto the ship's N first over the island azimuth interval, then over t by the same sinusoid calculation. Bound N for all allowed ship positions as above. Where a bearing interval is used, step by 0.01° and add half the interval in radians to cover intermediate angles. A strictly negative upper projection excludes a common point. Bisection reports a conservative lower floor.

**Sensitivity matters.** At nominal interpolated Itasca position, exact ENE gives 1,070 km minimum height. Substitute 45° from Thompson's less specific northeast wording and the minimum falls to 79 km. The literal diary test cannot exclude loose compass language, unrelated flashes, different portions of a track or multiple meteors. A sighting at one station alone remains unidentified by these calculations.

## Audit

`python -m pip install pypdfium2 pillow` then `python sources.py --render readings ship swan th cruise deck` uses curl, verifies SHA-256 for each linked document and renders selected pages locally. Check bearings visually on Thompson p 78 and diary p 55. It prints Jacobson rows. The figures use the transcribed values in the scripts so arithmetic can also be checked offline. To regenerate the plot install matplotlib and run `python plot_lights.py`.

