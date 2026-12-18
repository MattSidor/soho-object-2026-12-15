# The bright object in SOHO's view of the Sun, 15 December 2026

On 15 December 2026 a brilliant point appeared in images from SOHO's LASCO C3 camera, curved away from the Sun and faded over two hours. This report argues that it was most likely a small piece of debris from the spacecraft itself, pushed back by sunlight.

**Read the report:** https://mattsidor.github.io/soho-object-2026-12-15/

Analysis and writing done with Claude (AI). Not peer reviewed. Corrections are welcome as issues.

## What is here

| Path | Contents |
|---|---|
| `index.html`, `assets/` | The report. Plain HTML and CSS, with no build step. The only outside request is the cookie-free [GoatCounter](https://www.goatcounter.com/) visitor counter. |
| `sitemap.xml`, `llms.txt` | Discovery files for search engines and AI agents: a sitemap, and a plain-text summary with links |
| `assets/soho-timelapse.mp4` | The full-quality original video, courtesy of SOHO (ESA & NASA) |
| `assets/soho-timelapse-web.mp4` | The same clip, compressed to 1 MB and slowed, for the page |
| `data/positions-original-files.csv` | Nine positions and magnitudes measured in the original image files (the basis of the report's results) |
| `data/positions-remeasured.csv` | A second, separate measurement of the same positions, used to check the errors |
| `data/star-positions.csv` | 1,354 measured positions of 54 stars, used to check the lens calibration |
| `data/streaks.csv`, `data/streak-blur.csv`, `data/streak-origins.csv` | The 25 streaks of the 20:06 frame: ends, bends, blur, and closest approach to the camera |
| `data/disk-widths.csv` | How far out of focus the object could be in each frame, with and without its motion |
| `data/positions.csv` | Nine positions measured in the video, from the earlier analysis |
| `data/fit-results.json` | Output of `code/fit.py` (earlier video-based analysis) |
| `data/horizons.csv` | JPL Horizons values as seen from SOHO, 15 December 2026, 21:00 UTC |
| `code/fit_original_files.py` | The fit from the report's "Repeat the fit" section. Needs only NumPy and SciPy |
| `code/force_models.py` | Compares the force models ("Other forces") and gives the departure window. Takes about four minutes |
| `code/brightness.py` | Fits the fading and sizes a solid grain |
| `code/streaks.py` | Directions, forces and origins of the streaks, from the tables in `data/` |
| `code/remeasure.py`, `code/calibration.py`, `code/trace_streaks.py` | Make the measurement tables from the original image files. `code/lasco.py` reads those files |
| `code/disk_width.py` | Tests how far out of focus the object could be ("Lower limit"). Also needs the original image files |
| `code/make_figures.py` | Draws Figures 3b, 5 and 7 |
| `code/measure.py` | Measures the object in the video (earlier analysis) |
| `code/fit.py` | Fits the path to the video positions and tests the alternatives (earlier analysis) |
| `code/geometry.py` | Checks where the Moon, planets and other spacecraft were |

## Repeat the analysis

Needs Python 3.10 or later.

```sh
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python code/fit_original_files.py   # the report's main fit
python code/force_models.py
python code/brightness.py
python code/streaks.py
python code/geometry.py
```

`remeasure.py`, `calibration.py`, `trace_streaks.py` and `disk_width.py` also need the original LASCO C3 level-0.5 files, which are not in this repository. The report lists the files with their checksums and links to NASA's archive. Each script says at its top which folders it expects.

The earlier video-based analysis runs with `python code/measure.py` (needs ffmpeg) and `python code/fit.py`. It is kept for reference and no longer matches the report's numbers.

`fit_original_files.py` and `fit.py` use a fixed random seed, but their error ranges may differ in the last digit with other library versions.

To skip `ffmpeg`, leave out `measure.py`. Its output is already in `data/positions.csv`.

## License

The text, diagrams, data and code are licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/) (see `LICENSE`). You may share and adapt them, including commercially, if you credit Matt Sidor, link to the license and say what you changed.

The license does not cover SOHO's images or video, including where they appear inside figures, or the fonts. See the credits below.

## Credits

- **Images and video:** Courtesy of SOHO/LASCO consortium. SOHO is a project of international cooperation between ESA and NASA. SOHO [encourages educational and non-commercial use](https://soho.nascom.nasa.gov/data/summary/copyright.html) of its images.
- **Positions:** [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
- **Fonts:** Public Sans and Source Serif 4, under the SIL Open Font License. The licenses are in `assets/fonts/`.
