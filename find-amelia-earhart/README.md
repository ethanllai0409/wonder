# Testing Itasca’s northern pass hypothesis

Amber’s work on the [Wonder Earhart challenge](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) tests what would have to be true for the plane to reach Gardner after the last confirmed radio calls. It does not identify the aircraft or establish where it flew.

From this directory run `python cone.py` with Python 3.11 or newer. It prints conditional bearing and speed bounds. Run `python -m pip install numpy scipy pyproj` and `python checks.py` for independent numerical and geodesic checks. See [METHOD.md](METHOD.md) for historical sources, equations, and the distinction between received strength and assumed range. No private inputs or network requests are required by those two scripts.
