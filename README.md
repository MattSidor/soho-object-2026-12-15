# The bright object in SOHO's view of the Sun, 15 December 2026

On 15 December 2026 a brilliant point appeared in images from SOHO's LASCO C3 camera, curved away from the Sun and faded over two hours. This report argues that it was a small flake of the spacecraft itself, most likely insulation, pushed back by sunlight.

**Read the report:** https://mattsidor.github.io/soho-object-2026-12-15/

Analysis and writing done with Claude (AI). Not peer reviewed. Corrections are welcome as issues.

## What is here

| Path | Contents |
|---|---|
| `index.html`, `assets/` | The report. Plain HTML and CSS, with no build step. The only outside request is the cookie-free [GoatCounter](https://www.goatcounter.com/) visitor counter. |
| `sitemap.xml`, `llms.txt` | Discovery files for search engines and AI agents: a sitemap, and a plain-text summary with links |
| `assets/soho-timelapse.mp4` | The full-quality original video, courtesy of SOHO (ESA & NASA) |
| `assets/soho-timelapse-web.mp4` | The same clip, compressed to 1 MB and slowed, for the page |
| `data/positions.csv` | Nine measured positions, in pixels |
| `data/fit-results.json` | Output of `code/fit.py` |
| `data/horizons.csv` | JPL Horizons values as seen from SOHO, 15 December 2026, 21:00 UTC |
| `code/measure.py` | Measures the object in the video |
| `code/fit.py` | Fits the path, tests the alternatives and draws Figure 3 |
| `code/geometry.py` | Checks where the Moon, planets and other spacecraft were |

## Repeat the analysis

Needs Python 3.10 or later.

```sh
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python code/measure.py   # needs ffmpeg
python code/fit.py
python code/geometry.py
```

`fit.py` uses a fixed random seed, but its error ranges may differ in the last digit with other library versions.

To skip `ffmpeg`, leave out `measure.py`. Its output is already in `data/positions.csv`.

## License

The text, diagrams, data and code are licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/) (see `LICENSE`). You may share and adapt them, including commercially, if you credit Matt Sidor, link to the license and say what you changed.

The license does not cover SOHO's images or video, including where they appear inside figures, or the fonts. See the credits below.

## Credits

- **Images and video:** Courtesy of SOHO/LASCO consortium. SOHO is a project of international cooperation between ESA and NASA. SOHO [encourages educational and non-commercial use](https://soho.nascom.nasa.gov/data/summary/copyright.html) of its images.
- **Positions:** [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
- **Fonts:** Public Sans and Source Serif 4, under the SIL Open Font License. The licenses are in `assets/fonts/`.
