# Could the 07:58 position be north of Howland?

All times below are GMT on 2 July 1937 unless marked ship time. This is a test of an interpretation, not a reconstruction. There is no known bearing from the ship to the plane in these entries.

## Read the observations separately from the interpretation

* [Position 2 sheet 2](https://tighar.org/Projects/Earhart/Archives/Research/Bulletins/37_ItascaLogs/pos2page2.pdf) has 07:58 ship time (19:28), S5, and the circling report. [Sheet 3](https://tighar.org/Projects/Earhart/Archives/Research/Bulletins/37_ItascaLogs/pos2page3.pdf) puts S5 alongside the last line report at 08:43 (20:13).
* [Thompson PDF](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf) pp 42–46 assigns strength 4 to the earlier 06:45 exchange, interprets 07:58 as closest, compares the last signal with 07:58 as nearly the same strength and uses a later 08:44–46 time. Page 48 gives a broader interval. Pages 51–52 give the northern interpretation and its reliance on presumed visibility of Baker.
* [Jacobson MSG8](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG8.PDF) pp 25–26 has versions of message 60 with both *close* and *closest*. The Thompson copy also has inconsistent last times. These are related versions, not independent witnesses.
* [Itasca report](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/181_181-0282_92_A4-3EarhartSearchReport.pdf#page=22) p 22 treats the last hour's strength as unchanged. [Deck log](https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf#page=6) pp 6–7 shows the cutter was moving. A fixed Howland center is an assumption.

An equally strong report at two times does **not** establish equal distance. S5 can saturate. No grade-to-distance calibration is assumed. Instead ask what geometry is compatible with each explicit distance hypothesis. No use of the reported 100 or 200 miles, fuel, weather or sightings is needed.

## Model

Use a flat azimuthal equidistant chart centered on H (0.807176 N, 176.617361 W, Wonder R83/R174). G is the modeled NW Gardner reef point (4.6595 S, 174.5441 W, R91/R162). Their WGS84 distance L is 349.33509 NM at azimuth 159.13930°. Bearings here point **from H**. They are not aircraft courses. Use the 21:54 favorable bare-strip scenario from [R162](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) as one deadline, not a physical cutoff. Earlier times are sensitivity tests.

Call the two ranges r and q. Impose k q ≤ r ≤ q. Sampled means only these two points need to obey this relation. Outside means no approach inside r after 19:28. Allow any turns or waiting and cap the speed over ground at V. Let S and T be the distances available before and after the second call. Adding a target tolerance to T allows arrival anywhere inside that disc.

For q from L−T to sqrt(L²−T²), the maximum angle between G and the last position as seen from H is

    B(q) = acos((L²+q²−T²)/(2Lq)).

The segment to G never approaches H more closely than q on this interval. Above the upper endpoint the free angle decreases and so does the pre-call angle, so no greater maximum is lost. The lower endpoint follows by triangle inequality.

For the first leg divide all lengths by q and write x=S/q. If x is below sqrt(1−k²), the limiting point is on the tangent from H to the travel disc centered at the second position. Its radius is sqrt(1−x²) and angle asin(x). Otherwise use radius k. In the sampled case the law of cosines gives the angle. In the outside case travel around the circle of radius k then tangent to the second point. The attainable angle is

    A(x) = acos(k) + (x−sqrt(1−k²))/k.

For a chosen separation a the shortest path starts at the foot of the perpendicular if cos(a) ≥ k. Otherwise it starts at k, since the chord increases in length with initial radius beyond cos(a), and the arc-plus-tangent length has derivative a−acos(k) ≥ 0 there. Cap angles at π. Combining the legs gives min(π,A+B). A nonincreasing first term in q and a nondecreasing second term give an upper bound on each interval by taking opposite endpoints. Bisect the most promising interval until the angular gap is small. This brackets the flat model up to floating point roundoff. Thresholds use bisection in speed.

## Reading the result

At V=150 kt, k=1 and 21:54, the outside model permits separation 83.767° from the Gardner direction. A boundary example has both calls 126.06 NM out. The 19:28 bearing is 75.37° and the 20:13 bearing is 126.50°. Thus the northern half of the compass survives only near east. Due north needs 177.30 kt, or 169.06 if closer approaches between calls are allowed. At k=0.5 those thresholds drop to 163.87 and 159.34. At k=0.25 even a bearing on the western side of the northern half can fit. No conclusion follows for an unbounded distance change.

Run `python cone.py` for the table. E denotes the boundary of the northern semicircle on its more favorable side. N means due north. 337 is a hypothetical position on the northwest ray. The ship did not specify that ray as the 19:28 position. Run `python checks.py` with NumPy, SciPy and pyproj for an independent segment-length optimizer, clock and aim changes and WGS84 checks. Mapping 30 boundary paths onto WGS84 and adding short geodesic segments changes each tested leg by less than 0.13 NM. This checks examples only, not a global ellipsoidal optimum. No allowance for a minimum flying speed, turn radius, wind correction, the moving receiver or time to find and land on the reef.
