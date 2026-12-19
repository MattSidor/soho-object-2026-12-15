# From the report to the code

One script per step. Each takes its inputs from `data/` and prints to a file of the same name in `results/`. The [Makefile](../Makefile) has the exact commands.

## Measurements, from the original files

| Script | What it gives the report | Writes |
|---|---|---|
| `measure_positions.py` | "Measurements": positions, magnitudes, zero point from 43 stars. "From pixels to sky angles": scale and lens from 1,404 star measurements | |
| `remeasure.py` | "Measurements": the second, separate measurement of the positions | `data/positions-remeasured.csv` |
| `calibration.py` | Check of the scale, lens and Sun's center. "Other forces": the result with every version of the calibration | `data/star-positions.csv` |
| `disk_width.py` | "Setting the scale": the lower limit, from sharpness | `data/disk-widths.csv` |
| `star_sharpness.py` | "Aperture and focus": how sharp the stars are, a limit on the camera's focus | |
| `trace_streaks.py` | "The debris shower": the 25 streaks and their blur | `data/streaks.csv`, `data/streak-blur.csv` |
| `blur_check.py` | "Aperture and focus": the fit of the longest streak's blur, tested on drawn streaks with a known blur | |
| `shower_rate.py` | "How rare showers are": 1 in 918 frames | |
| `c2_check.py` | The object is not in the C2 camera's view | |

## Analysis, from the tables

| Script | What it gives the report | Writes |
|---|---|---|
| `optics.py` | "Aperture and focus": the camera's working aperture and focus, from the 1995 instrument paper. The other scripts take the disk formula from here | |
| `fit_original_files.py` | The main result: path, push, departure time. Printed in the report as "Repeat the fit" | |
| `path_predictions.py` | Exit, farthest point, heading, sideways offset, place at 20:06 | |
| `force_models.py` | "Other forces", fits without the first sightings, departure window | |
| `brightness.py` | "Brightness check", the size of a solid grain, and the tables under "Setting the scale" and "Size and material" | |
| `streaks.py` | Directions, bends, forces and origins of the streaks | `data/streak-origins.csv` |
| `source_location.py` | "One source" under "The debris shower": where the streaks and the object started, and the distance this implies | |
| `source_depth.py` | "Place on the spacecraft": how far down SOHO the debris may have started, from NASA's 3D model. The red areas and the blue volume of Figure 7 | `data/soho-source-areas.png`, `data/soho-traced-volume.csv` |
| `lower_right_streak.py` | The lower-right streak is not the object | |
| `geometry.py` | Where the Moon, planets and other spacecraft were | `data/horizons.csv` |

## Figures

| Script | Draws |
|---|---|
| `figure_1.py` | SOHO's path in Figure 1, which is SVG code inside `index.html` |
| `render_soho.py` | The two pictures of SOHO in Figure 7, from NASA's 3D model, with the areas from `source_depth.py`. Runs in Blender: `make soho`. Also writes `data/soho-model-parts.csv` and `data/soho-model/mesh.npz` |
| `figure_7.py` | The labels of Figure 7, which are SVG code inside `index.html`, and the layout of SOHO behind them: "Place on the spacecraft". `--write` puts new ones into the page |
| `make_figures.py` | Figures 2 to 6 and 8, in `assets/`. `--dark` draws them in the colors of the page's dark theme, `assets/figure-*-dark.webp` |
| `optimize_figures.py` | Lossless PNG shrink and a WebP copy of each figure, which `index.html` serves | `assets/figure-*.webp` |
| `make_hero.py` | The picture at the top of the page, `assets/hero-composite.jpg` |

## Shared and supporting

| Script | Purpose |
|---|---|
| `lasco.py` | Reads the LASCO files |
| `raw_manifest.py` | Lists and checksums the files in `data/raw/`. Run it only when adding a raw file |
| `measure.py`, `fit.py` | The earlier analysis, from the video alone. The report links to it and quotes its misfit (0.55 px; `fit.py` gives 0.56). Its other numbers are superseded |

The satellite figures (76 km, push needed) follow by arithmetic from the fitted push and the formulas in the report.
