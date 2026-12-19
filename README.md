# The bright object in SOHO's view of the Sun, 15 December 2026

On 15 December 2026 a brilliant point appeared in images from SOHO's LASCO C3 camera, curved away from the Sun and faded over two hours. This report argues that it was most likely a small piece of debris from the spacecraft itself, pushed back by sunlight.

**Read the report:** https://mattsidor.github.io/soho-object-2026-12-15/

This repository is the single source for the report and everything behind it: the original image files, the measurements, the code and the outputs. You can check it, rerun it, extend it or prove it wrong.

Analysis and writing done with Claude (AI). Not peer reviewed. Corrections are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).

## What is here

```
index.html, assets/     the report (plain HTML and CSS, no build step), its figures and video
code/                   one script per step; code/README.md links each result in the report to its script
data/raw/               original files, never edited: LASCO images, video, star catalog, ephemeris
data/                   measurement tables, described in data/README.md
results/                the printed output of every script
Makefile                runs everything in order
```

The layout follows the *research compendium* convention ([Marwick, Boettiger and Mullen, 2018](https://doi.org/10.1080/00031305.2017.1375986); [The Turing Way](https://book.the-turing-way.org/reproducible-research/compendia)). What changed over time is in [CHANGELOG.md](CHANGELOG.md). `sitemap.xml`, `llms.txt`, `.nojekyll` and `google672aa622315c1a84.html` serve the website only. The page's only outside request is the cookie-free [GoatCounter](https://www.goatcounter.com/) visitor counter.

## Get it

```sh
git clone https://github.com/MattSidor/soho-object-2026-12-15.git
cd soho-object-2026-12-15
```

The raw files take about 269 MB on disk. No Git LFS is needed. To clone without the raw files (needs Git 2.25 or later):

```sh
git clone --filter=blob:none --sparse https://github.com/MattSidor/soho-object-2026-12-15.git
cd soho-object-2026-12-15
git sparse-checkout set --no-cone '/*' '!/data/raw/'
```

## Reproduce it

Needs Python 3.9 or later, and [ffmpeg](https://ffmpeg.org/) for the steps that read video.

```sh
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-lock.txt   # exact versions used here (Python 3.9)
make                                   # check the raw files, then measure, analyze and draw
git diff --stat                        # what changed against the published results?
```

With a newer Python, use `requirements.txt` instead of the lock file. `make measure`, `make analyze` and `make figures` run one part each. Without `make`, copy the commands out of the [Makefile](Makefile).

The scripts write over `data/`, `results/` and `assets/`, so `git diff` is the test: no change means that the published result was reproduced. The random seeds are fixed. Last digits can differ with other library versions or processors.

To repeat only the main result, with nothing but NumPy and SciPy:

```sh
python code/fit_original_files.py
```

Figure 7's two pictures of SOHO are the exception: `make` does not render them again. `make soho` does, and needs [Blender](https://www.blender.org/).

## Known limits

- **The published positions and magnitudes** were first measured by JavaScript in a web browser. `measure_positions.py` is the same method in Python. It gives every value again to 0.01 px and 0.01 magnitude, and leaves the published table as it is.
- **The 493 archive images** in the shower count are not copied here. `data/archive-streaks.csv` names each one and lists the streaks found. They are at [SOHO](https://soho.nascom.nasa.gov/data/REPROCESSING/Completed/2026/c3/).
- **The image files are quick-look versions.** The permanent ones may differ slightly. See [data/raw/README.md](data/raw/README.md#where-to-find-more).
- **The video-based positions** (`make video`) can differ by up to 0.2 px with another version of ffmpeg. The report's results do not use them.

## License and credits

The text, diagrams, data and code are licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/) (see [LICENSE](LICENSE)). You may share and adapt them, including commercially, if you credit Matt Sidor, link to the license and say what you changed. To cite this work, use [CITATION.cff](CITATION.cff) or GitHub's "Cite this repository" button.

The license does not cover SOHO's images or video, including where they appear inside figures, or the other files in `data/raw/`, or NASA's 3D model of SOHO, or the fonts.

- **Images and video:** Courtesy of SOHO/LASCO consortium. SOHO is a project of international cooperation between ESA and NASA. SOHO [encourages educational and non-commercial use](https://soho.nascom.nasa.gov/data/summary/copyright.html) of its images.
- **Positions:** [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
- **Stars:** Hipparcos (ESA), from the [Gaia archive](https://gea.esac.esa.int/archive/)
- **3D model of SOHO (Figure 7):** NASA, from [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources/tree/master/3D%20Models/Solar%20and%20Heliospheric%20Observatory). NASA material is [generally not subject to copyright](https://www.nasa.gov/nasa-brand-center/images-and-media/) in the United States. NASA does not endorse this work.
- **Fonts:** Public Sans and Source Serif 4, under the SIL Open Font License. The licenses are in `assets/fonts/`.
