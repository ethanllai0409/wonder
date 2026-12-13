# Testing Itasca’s northern pass hypothesis

Amber’s work on the [Wonder Earhart challenge](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) tests what would have to be true for the plane to reach Gardner after the last confirmed radio calls. It does not identify the aircraft or establish where it flew.

From this directory run `python cone.py` with Python 3.11 or newer. It prints conditional bearing and speed bounds. Run `python -m pip install numpy scipy pyproj` and `python checks.py` for independent numerical and geodesic checks. See [METHOD.md](METHOD.md) for historical sources, equations, and the distinction between received strength and assumed range. No private inputs or network requests are required by those two scripts.

## Research guide

All work is conditional. The fastest independent calculations need only Python. For historical records use the page links in the notes. The weather scripts require public NOAA downloads and Python dependencies listed in WIND.md.

| Question | Method and reproduction |
|---|---|
| Do two ships’ July 5 light sightings point to the same place? | [Bearings, map and timing](LIGHTS.md) |
| Did the island receive a measured northwest bearing? | [Press copy, relay and clocks](RELAY.md) |
| What does the loudspeaker account actually say? | [Bellarts microfilm](RADIO.md) |
| How much does the proposed reef surface height matter? | [Arrival deadlines and independently checked paths](TIDE_GATE.md) |
| Must the aircraft have passed closer than at the final call? | [Minimum range and obstacle geometry](CLEARANCE.md) |
| Does the answer depend on when it crossed the line? | [Continuous segment tests](CORRIDOR.md) |
| How tightly do two proposed starting points restrict the route? | [Arbitrary steering](REACH.md) |
| Can reconstructed winds accommodate bent routes? | [Wind data and example routes](WIND.md) |
| What if the aircraft was west at the first call? | [Three-call geometry](WEST.md) |
| Which observations motivate a northern pass? | [History and two-call geometry](METHOD.md) |

Published results and independent checks are tracked on [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart). The labels R followed by a number refer to entries there.

See [follow-up checks](FOLLOWUP.md) for a second July 5 clock record, an independent verification of the reef rectangles and the complete R229 height calculation.
