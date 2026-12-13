# Adding reconstructed wind

## Reproduction

Use Python 3.12 with curl in PATH. Run these commands from this folder.

```sh
python -m pip install numpy scipy pyproj h5py
python weather.py
python wind_paths.py
python wind_paths.py --n 96 --seeds 3 --suite base --out base.csv
python wind_paths.py --n 96 --seeds 3 --suite stress --out stress.csv
python wind_paths.py --n 96 --seeds 3 --suite clocks --out clocks.csv
python bends.py
```

The quick run uses one starting guess and 24 steps per leg. The complete three suites take longer. Each fit is re-evaluated with 512 segments per leg. The columns v1 to v3 are recalculated true airspeeds and peak is their maximum. Fields c, a and b are azimuths clockwise from north, h=p/q, u=r/q. See WEST.md for times, distances and cases. All clock inputs are minutes since midnight GMT. Never mix knots of true airspeed with knots over the ground.

## Inputs

Data provided by NOAA Physical Sciences Laboratory, Boulder, Colorado, from [NOAA-CIRES-DOE 20th Century Reanalysis v3](https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html). Fetch only relevant HDF5 blocks over HTTPS from the [PSL archive](https://downloads.psl.noaa.gov/Datasets/20thC_ReanV3/). No account needed. The four local caches hold only a subset. If interrupted, restart. For an independent test use a fresh directory. Array hashes over times, pressures, latitudes, longitudes and values (little-endian double), confirmed on two extractions:

```
mean_uwnd    92551f961887ecd7d1b0dcaf32f35fc463f2aafb855b42f32d3d121708c80a4f
mean_vwnd    46dc68cac1e86c16d424792143a5b63d6057a85adeaf4ab6bc10d00529ce7576
spread_uwnd  e19f9c2fd2240c24c48e8ebd6f2ca6bbe59714660fb08c8e3ab594bf2487cb6c
spread_vwnd  2f73dc3bca804bbcff5f35145d097b62702eda45eca671a250295e9514f2b820
```

Use 15, 18, 21 and 24 GMT July 2 1937, 8°S to 8°N, 174°E to 191°E, 1000 to 700 hPa. Multilinear interpolation in time, latitude, longitude and log pressure. Pressure conversion follows the approximation in [Pink's crossing model](https://raw.githubusercontent.com/byrohan/wonder/2051e209d09281539879a4c424b3758314be6e01/find-amelia-earhart/crossing.py). The code here was written separately. Winds are reconstructed, not local observations. Spread tests use direction-dependent perturbations of the mean east and north components by (cos θ, sin θ) times their respective ensemble spreads. These are artificial coherent shifts, not ensemble members or probabilities.

## Fitting flights

Use the two types of chart path from WEST.md, straight chords or tangent and arc legs, then the non-inward chord toward G. The earlier azimuth is in a western sector. For this numerical experiment restrict the middle azimuth to 0°–90° and the final azimuth to 90°–169.1393°. Bound q to 50–175 NM and p/q to at most 1.5. Map path points onto WGS84 and calculate the physical length and heading of each short interval. The midpoint ground speed equals along-track wind plus the square root of airspeed squared less crosswind squared. Iterate midpoint times and per-leg constant airspeed to meet the clock. Optimize peak airspeed by sequential least squares programming. These are illustrative fitted paths, not lower bounds for every possible steering law. Some fits imply an abrupt turn or a long curved search. No aircraft handling or fuel check.

At 1,000 ft, 240°–300° at 18:15, p ≥ q, standard times and the favorable 21:54 target, the following are fitted peak true airspeeds (kt). Final precision is numerical only.

| r/q minimum | Sampled | Both | Both across mean and 16 wind shifts |
|---:|---:|---:|---:|
| 1 | 155.09 | 161.23 | 158.17–164.30 |
| 0.75 | 149.91 | 153.56 | 150.46–156.66 |
| 0.50 | 144.33 | 146.69 | 143.53–149.87 |

All 450 base, 918 wind and 648 timing fits returned solver success. The three starting guesses are numerical checks, not independent observations. At 8,000 ft the corresponding both-mode range for k=0.75 is 154.01–160.61 kt. Changing the assumed deadline to 22:04 gives 143.57–145.80 kt at 1,000 ft across the clock suite for this k.

## Published detours

bends.py starts from Wonder R189 and R197's stated Williams offsets, times and later speeds. Use the published initial direction changes for 100 NM then aim for G. This is separate from the fitting experiment. No original agent software is needed. The paths reproduce R200’s close times. The 1,000 ft mean-wind arrivals are 21:49.81 and 21:53.64. From 19:28 to 20:13 the ranges grow from 18.06 to 119.18 NM and 20.92 to 119.02 NM. Across three heights and 32 shifts plus mean, ratios are 0.146–0.157 and 0.171–0.181. The R97 rounded loss proxy, clamped at 20 NM and linearly interpolated in range, increases by about 20 dB. That calculation is **not** a prediction of audio volume. See RADIO.md.

At 20:16 instead, ranges are 126.28 and 125.82 NM in the baseline, exceeding the supplied 18:15 values 123.68 and 123.80. This is a timing sensitivity only. The original sheet gives 08:43. The later 08:44–46 entry may include listening. The switch should not be interpreted as evidence the call occurred at 08:46. This test does not shift the early position, redo the approach, fuel, reef elevation or tide.

