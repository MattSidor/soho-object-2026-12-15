# Data dictionary

`raw/` holds the original files, described in [raw/README.md](raw/README.md). The tables here were made from them.

**Pixels** are in the 1024 × 1024 video frame: (0, 0) is the center of the top-left pixel, x runs right and y runs down. **Times** are UTC on 15 December 2026.

## The model of SOHO

### `soho-model/soho.glb`
NASA's 3D model of SOHO, unchanged, from [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources/tree/master/3D%20Models/Solar%20and%20Heliospheric%20Observatory), where it is named `Solar and Heliospheric Observatory.glb`. Downloaded 18 December 2026. SHA-256: `fac23d6f1032bf08833b08d81a9c945f81e2883ca974f37ff7d99fb94a320d93`.

### `soho-model/mesh.npz`
The triangles of that model, for `code/source_depth.py`. Made by `code/render_soho.py`. `points` holds the corners (Y, Z, X) in the axes below, with X toward the Sun from the height of the solar panels; `triangles` holds three corner numbers each.

### `soho-model-parts.csv`
Where the instruments are in that model. Made by `code/render_soho.py`. Meters from the middle of the sunshield along SOHO's +Y (toward UVCS) and +Z (toward CDS), with the 9.5 m span of the solar panels as the scale. `front_x_m` is the height of the front end above the solar panels, toward the Sun.

### `soho-traced-volume.csv`
The region that 95% of the traced paths of the longest streak cross, at each height `x_m` above the solar panels: an ellipse with its middle, half axes (m) and direction of the long axis (degrees from +Y toward +Z). Made by `code/source_depth.py`.

### `soho-source-areas.png`
Where those paths first meet the model: the areas that hold 95% of the trials that end at the front (red), and at the main body (green) or solar panel (blue) near the rear. Seen from the Sun, 5 mm per pixel; the lower left corner is at Y = −1 m, Z = −1.5 m. Made by `code/source_depth.py`.

## Tables behind the report

### `positions-original-files.csv`
The nine sightings, measured in the original image files. This is the basis of the report's results. `code/measure_positions.py` measures them again and prints the differences.

| Column | Meaning |
|---|---|
| `mid_exposure_utc` | Middle of the exposure |
| `x_px`, `y_px` | Position. Errors (one standard deviation): 0.06 px in x, 0.04 px in y |
| `angle_from_sun_deg` | Angle from the Sun's center |
| `magnitude` | Brightness. Good to 0.03 relative to each other; the shared zero point to about 0.1 |

### `positions-remeasured.csv`
A second, separate measurement of the same sightings. Made by `code/remeasure.py`. `file` is the LASCO file number.

### `star-positions.csv`
1,475 measured positions of 56 Hipparcos stars in 31 frames. Made by `code/calibration.py`.

| Column | Meaning |
|---|---|
| `file`, `hour_utc` | LASCO file number; mid-exposure, hours |
| `hip` | Hipparcos number |
| `sky_x`, `sky_y` | Catalog position relative to the Sun, as tangents (X/Z, Y/Z), in the image's orientation |
| `x_px`, `y_px`, `error_px` | Measured position and its error |

### `reference-stars.csv`
The 60 stars that set the scale, lens and brightness zero point in `code/measure_positions.py`. From the Hipparcos stars of [d3-celestial](https://www.npmjs.com/package/d3-celestial).

| Column | Meaning |
|---|---|
| `hip` | Hipparcos number |
| `east`, `north` | Place relative to the Sun at 21:12 UTC, as tangents |
| `v_mag`, `b_v` | Magnitude and color (B−V) |

### `archive-streaks.csv`
Streaks found in 493 images of the SOHO archive, 8 to 12 December 2026, with the search in `code/shower_rate.py`. One row per streak, or one empty row for an image without any. `angle_deg` runs from 0 to 180, clockwise from right.

### `streaks.csv`
The 25 streaks of the 20:06 frame. Made by `code/trace_streaks.py`. Blank means not measured.

| Column | Meaning |
|---|---|
| `streak` | Number, 1 to 25, used in all streak tables |
| `x1_px` … `y2_px` | The two ends |
| `flat_x1` … `flat_y2` | The ends relative to the Sun with lens distortion removed, in px, x right and **y up** |
| `bend_px`, `bend_error_px` | Bend at the midpoint |
| `outward` | Cosine between the push and the direction away from the Sun: positive is the right way for sunlight |
| `widest_blur_px` | Largest blur disk the streak allows (95%, one-sided) |

### `streak-blur.csv`
Blur along seven of the streaks. Made by `code/trace_streaks.py`. `place_along` runs from −1 (first end) to 1 (second end).

### `streak-origins.csv`
Closest approach of each streak's line to the camera, as a share of its range. Made by `code/streaks.py`. `least_possible` assumes nothing about direction. The other columns assume that all grains flew along one direction 36, 63 or 89° from the Sun.

### `disk-widths.csv`
How far out of focus the object could be. Made by `code/disk_width.py`.

| Column | Meaning |
|---|---|
| `frame` | Time of the frame |
| `motion`, `motion_px` | Whether the object's motion during the exposure is in the model, and how long it is |
| `pixels_beyond_px` | Only pixels farther than this from the center were fitted |
| `best_width_px`, `least_px`, `most_px` | Best, smallest and largest disk allowed |
| `rise_at_zero_width` | Rise in scaled χ² for a perfect point |
| `chi2_per_dof`, `pixels` | Quality of the best fit; number of pixels |
| `distance_m`, `z0_m` | Least distance then, and at 20:18, for perfect focus |
| `z0_focus_m` | Least distance at 20:18 if best focus is 120 m away, not at infinity |

### `horizons.csv`
Positions of the Moon, Venus and spacecraft seen from SOHO at 21:00 UTC, from JPL Horizons: `ra_deg`, `dec_deg`, `distance_km`, `sun_angle_deg`. Made by `code/geometry.py` from the replies in `raw/ephemeris/`.

## From the earlier, video-based analysis

These do **not** match the report's results.

- `positions.csv`: nine positions measured in the video. Made by `code/measure.py`.
- `fit-results.json`: the fit to them. Made by `code/fit.py`.
