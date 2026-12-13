# Two centimetres can reverse a route test

At 18:15 GMT, put the aircraft in a wide western sector as seen from Howland. Suppose the 20:13 signal came from no farther away than the 18:15 one. **Could a 150 kt aircraft still have reached the proposed northwest reef by the time the modeled tide covered it?**

In the 1,000 ft mean wind model and the −16 cm scenario of Wonder R213, no. An outer bound excludes even 152.07 kt. A two-leg example at 153.80 kt fits. Change just the assumed surface to −14 cm and an example below 148 kt fits. The latter is a sensitivity test. R213 did not find a fully classified 400 × 10 m rectangle at −14 cm. A gap in modern mapping can thus matter more than a modest speed adjustment. Nothing shows an actual bare, accessible or safe landing surface in 1937.

## Run

After the weather setup in [WIND.md](WIND.md), run these from this directory.

```sh
python tide_gate.py
python tide_gate.py --suite stress
python pair_gate.py
python pair_check.py
python gate_audit.py
```

The first command covers the two main deadlines at three resolutions. The second includes varying pressure, endpoint and wind errors. Each downloads the same [R84 tide series](https://raw.githubusercontent.com/byrohan/wonder/6d0cb5211f2c8c3bc7f6f31076452cb9889599e5/find-amelia-earhart-olive/out/tide_gardner_1937.csv) if uncached and verifies its hash. We use R213's reported surface scenarios as inputs, without reclassifying satellite images. Linear interpolation in the July 2 rising ocean tide with the R162 favorable 13 minute delay and 128 mm reduction gives deadlines 21:02:44.8 at −160 mm and 21:54:23.1 at +20 mm. All dates and times here are July 2, 1937 GMT. Test arrival on this rise only.

## Geography and units

Use G, H, local chart, winds and domain in [CORRIDOR.md](CORRIDOR.md). Distances to H are WGS84 geodesic ranges. The early position P has **chart bearing** from H in [240°,300°]. This is a deliberately broad scenario. The last position Q is unrestricted. Test p ≥ f q for the two ranges. There is no restriction at all on where the plane was at 19:28 for this test. No fuel, previous crossing, circling or landing constraint. Allow any change of heading or speed up to the cap on true airspeed. A reported signal grade does not establish an actual range or range ratio. See [METHOD.md](METHOD.md).

### Inverting a deadline without either call assumption

For each call separately enclose **all** possible starting points leading to G by the deadline. In 1,000 ft mean 20CRv3 wind, 150 kt cap and exact target, the 7.5 second calculation gives these outward rounded bounds.

| Surface | Call | Minimum range NM | Highest possible chart y, NM |
|---|---|---:|---:|
| −16 cm | 19:12 | 76.29 | −43.28 |
| −16 cm | 19:28 | 115.32 | −84.10 |
| −16 cm | 20:13 | 225.54 | −199.35 |
| +2 cm | 19:12 | 0 | +87.20 |
| +2 cm | 19:28 | 0 | +46.92 |
| +2 cm | 20:13 | 99.17 | −67.19 |

Zero means no restriction from this calculation. Negative y requires being south of Howland. At −16 cm even 185 kt, a 10 NM destination tolerance, unrestricted variation across 750–1,000 hPa and simultaneous variation within twice the local ensemble spread per wind component leave the 19:28 upper y below −6 NM. This is a stress box, with no probability attached. The 20:13 range test is complementary to R220, which uses a ground speed cap and a different Howland point.

### A support bound

In a time slab of duration dt, let [a,b] enclose the two wind components. Set U to the true airspeed cap plus the chart allowance. A displacement D in the slab satisfies, for any vector n,

    −n·D ≤ dt (U |n| − sum_i min(n_i a_i, n_i b_i)).

Call the sum of those right sides over a leg gain(n). Also enclose the entire displacement in a disc with center dt (a+b)/2 and radius dt (U + |b−a|/2). Use hours and knots. These discs contain zero, allowing an early arrival to wait. For variable pressure first take node extrema at all pressure levels from 750 through 1,000 hPa. Multilinear interpolation of extrema encloses interpolation at every permitted pressure.

To test n·X ≥ k at a call, move forward subtracting accumulated gains from k. For a whole slab intersect this lower half-plane at its end with the backward disc at its start from G. Maximize each coordinate over this circular cap using either an unconstrained disc extremum or an endpoint of its cutting chord. Enclose the wind on the resulting box exactly as in [REACH.md](REACH.md). Refine five times. Every rejection is necessary, even without convergence. A bisection lowers an upper bound only when that threshold is excluded. For north use n=(0,1). For range choose a unit vector pointing toward H from the rough wind-shifted target. Its projection bounds the norm regardless of the quality of that guess.

### Coupling two calls

Use unit chart vectors n at 292° and m at 169°. The angles were selected with a constant wind approximation. The proof needs only valid unit vectors. Let c be the smaller cosine of the two sector-edge angles from n. For a path satisfying the range test,

    n·P ≥ c |P| ≥ c 0.998 p ≥ c 0.998 f q ≥ k |Q| ≥ k m·Q,
    k = c 0.998 f / 1.006.

The bars denote chart norm. The WGS84 comparison is justified in CORRIDOR.md. If the receiver can move anywhere within d NM of H at each call, subtract slack c 0.998 d (1+f) on the right. The sector remains relative to H.

Let r=n−k m. Substituting leg displacements, an upper bound on n·P−k m·Q plus slack is

    r·G + |r| target_radius + gain_first(n) + gain_second(r) + slack.

If negative the required route is impossible. Tighten wind boxes as before. Up to Q, start the forward threshold at k times the minimum chart norm in Q's backward disc, less slack. After Q start with r·Q ≥ −slack − gain_first(n). These hold for every qualifying path. Conditional negative residuals certify exclusions. Their sizes need not vary monotonically and are not distances to the nearest feasible path.

### Bracketing examples

The numerical lower threshold comes from rejected caps. Feasibility is monotone in the cap even if a numerical test has varying tightness. Each upper example flies two WGS84 geodesics at constant ground speed within each, with instantaneous turning. We optimize p and the true azimuth of Q, using P just 0.001° inside the sector and p/q = f + 0.0001. Coordinates in pair_checks.csv unwrap longitude around the date line. The check reconstructs both legs using 16,384 inverse geodesic steps per leg and bounds between-sample growth in required airspeed. In any grid cell the wind derivatives are bounded by maximum vector node differences divided by grid spacing. Longitude and latitude rates are each below ground speed divided by 59 in degrees per hour, and absolute geodesic azimuth rate is no greater than absolute longitude rate. Add these worst variations for a whole step to the sampled speed.

| Change from 1,000 ft, −16 cm, 240–300°, f=1 | Excluded through kt | Feasible by kt |
|---|---:|---:|
| None | 152.07 | 153.80 |
| Extend to 235° | 146.60 | 148.34 |
| f=0.90 | 147.34 | 149.18 |
| −14 cm | 146.24 | 147.93 |
| +2 cm | 111.80 | 113.51 |
| 3,000 ft | 154.84 | 156.46 |
| 8,000 ft | 158.45 | 160.31 |

At 150 kt the main rejection persists with 2 NM target and 2 NM receiver tolerances together, or with arbitrary pressure across the above band in mean winds and exact endpoints. It becomes inconclusive with independent full local spread errors. The examples start far from Howland. The main 153.80 kt example starts about 241 NM out, inconsistent with taking the reported hundred miles literally. These are feasibility bounds within a specified experiment, with floating-point safeguards and independent numerical checks, not proofs about the historical flight.

