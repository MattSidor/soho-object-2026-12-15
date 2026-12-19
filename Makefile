# Reproduce the report. See README.md. Outputs are written over the committed ones, so `git diff` shows any difference.
PYTHON ?= python
BLENDER ?= blender
C3 = data/raw/lasco-c3/261215
C2 = data/raw/lasco-c2/261215
ANTARES = data/raw/lasco-c3/261203
export PYTHONDONTWRITEBYTECODE = 1

.PHONY: all verify measure analyze figures soho video

all: verify measure analyze figures

verify:          ## check the raw files against their checksums
	cd data/raw && shasum -a 256 -c SHA256SUMS

measure:         ## measurements from the original files (shower_rate.py needs ffmpeg)
	$(PYTHON) code/measure_positions.py $(C3) $(ANTARES) > results/measure_positions.txt
	$(PYTHON) code/remeasure.py $(C3) $(ANTARES) > results/remeasure.txt
	$(PYTHON) code/calibration.py $(C3) data/raw/catalogs/hipparcos.csv > results/calibration.txt
	$(PYTHON) code/disk_width.py $(C3) $(ANTARES) > results/disk_width.txt
	$(PYTHON) code/trace_streaks.py $(C3)
	$(PYTHON) code/star_sharpness.py $(C3) data/raw/catalogs/hipparcos.csv > results/star_sharpness.txt
	$(PYTHON) code/blur_check.py $(C3) > results/blur_check.txt
	$(PYTHON) code/c2_check.py $(C2) > results/c2_check.txt
	$(PYTHON) code/shower_rate.py > results/shower_rate.txt

analyze:         ## results that need only the tables in data/ and the ephemeris
	$(PYTHON) code/optics.py > results/optics.txt
	$(PYTHON) code/fit_original_files.py > results/fit_original_files.txt
	$(PYTHON) code/path_predictions.py > results/path_predictions.txt
	$(PYTHON) code/force_models.py > results/force_models.txt
	$(PYTHON) code/brightness.py > results/brightness.txt
	$(PYTHON) code/streaks.py > results/streaks.txt
	$(PYTHON) code/source_location.py > results/source_location.txt
	$(PYTHON) code/source_depth.py > results/source_depth.txt
	$(PYTHON) code/lower_right_streak.py > results/lower_right_streak.txt
	$(PYTHON) code/geometry.py > results/geometry.txt

figures:         ## needs ffmpeg
	$(PYTHON) code/figure_1.py > results/figure_1.txt
	$(PYTHON) code/figure_7.py > results/figure_7.txt
	$(PYTHON) code/make_figures.py
	$(PYTHON) code/make_figures.py --dark
	$(PYTHON) code/optimize_figures.py
	$(PYTHON) code/make_hero.py

soho:            ## the pictures of SOHO in Figure 7 (needs Blender; not part of "all")
	$(BLENDER) --background --factory-startup --python code/render_soho.py -- measure
	$(PYTHON) code/source_depth.py > results/source_depth.txt
	$(BLENDER) --background --factory-startup --python code/render_soho.py

video:           ## the earlier, video-based analysis (needs ffmpeg)
	$(PYTHON) code/measure.py > results/measure.txt
	$(PYTHON) code/fit.py > results/fit.txt
