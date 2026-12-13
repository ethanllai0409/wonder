# Independent checks and a timing qualification

## July 5 lights

The 20-minute difference in [LIGHTS.md](LIGHTS.md) concerns the *diary*. It cannot by itself separate two events. [Bellarts part 6 p 6](https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/BLRTS_ZZ_2210B_Reference_Microfilm_Papers_of_Lt_L_G_Bellarts_USCG_Relating_to_the_Last_Flight_and_Disappearance_of_Amelia_Earhart,_July_2_1937_part_06_of_11.pdf#page=6) puts a green light ENE at **about 22:00** in the text. The 22:38 time at right aligns with a weak voice entry. Compare [Jacobson records 1543, 1377 and 1546](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOLOG/RADREST.PDF#page=51). The island heard the ship's call about the lights at 22:12 vs 21:13 on the ship, and reported the lights at 23:01 vs 22:00–05. About 22:00 on the island is thus roughly 08:30 GMT, only five minutes before Itasca’s 08:35. The ship-side transcription of the island exchange has ESE, 45° from ENE. A transcription difference or separate flashes are possible. Do not combine the dates as exact observations.

## Independent geometry check of R213

With NumPy and curl run `python strip_check.py` then `python strip_clip.py`. The first program downloads the pinned public R91 height grid. On [70:240,95:165] test rectangles 10 m wide and 300, 400 or 500 m long in the union of classified squares above a threshold, including equality. Rectangle coordinates are metres east and south of the full grid’s top left. Bearings are modulo 180°. A center in a valid rectangle belongs to some good cell. Cover each such cell with a box of halfwidth d=5 m at headings with halfwidth h=1°.

Reject a whole box when at least one bad pixel must overlap for every allowed placement. Overlap means there is no separation on either grid axis or either rotated rectangle axis. For half-length L, on the grid axes add d+(L+5)h to the absolute center difference, using radians. On rotated axes add √2 d+(center distance+5√2)h to allow for rotation of both the offset projection and pixel support. Require strict overlap after these allowances. Subdivide remaining boxes in all three variables. The second program separately clips example polygons to pixels and sums area.

The best minimum heights at the three lengths are −10, −16, −26 cm. The three new examples cover 67, 87 and 108 cells, with areas adding to 3,000, 4,000 and 5,000 m². This reproduces the **mapped** condition only. Missing cells could change it.

## Invert the route test

After [weather setup](WIND.md) run `python inversion.py` for R229/R231. For each radius r in NM allow a 19:28 position within r of H on or north of H's latitude. Use [TIDE_GATE.md](TIDE_GATE.md) assumptions with 150 kt and 1,000 ft mean wind. The directional support a west of north must be at least −1.006 r sin(a). Use tan(a)=(155−r)/326 to point approximately away from the wind-shifted target. For each trial deadline the negative residual excludes a route. Compare with flying straight to G from bearing 89.9° at radius r. Each output pair is arrival minutes GMT and tide millimetres at that arrival. At 25 NM this brackets the minimum bare-surface level between −9.12 and −4.51 mm. Model uncertainty is much larger.

