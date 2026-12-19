# Changelog

Changes to the analysis and to this repository, newest first. The git history has every detail.

## 19 December 2026: how far down SOHO the debris started

- Added `source_depth.py`. The longest streak traces back along a line, but Figure 7 showed only where that line passes the camera. The script follows it on toward the rear, to the first surface it meets in NASA's 3D model.
- About half of the trials end at the Sun-facing end, on UVCS or the parts beside it. About a third end on the main body or a solar panel, 2 to 3 m behind the camera. The other streaks favor the Sun-facing end, if they came from the same place.
- Figure 7 now colors those surfaces, solid for the favored end and striped for the rest, and shows the reach of the traced paths in faint blue. Before, one red ellipse marked the place level with the camera.
- The report no longer says that the main body and the solar panel on that side fit much less well. They fit less well, but are not ruled out.
- The other results are unchanged, including the distance limits and the departure window.

## 18 December 2026: dark theme

No change to the analysis or numbers.

- The report now has a dark theme, shown when the reader's system asks for one. The light theme and print look as before.
- `make_figures.py --dark` draws Figures 2 to 6 and 8 in the dark theme's colors. Figures 1 and 7 are recolored in `assets/style.css`.
- The caption of Figure 8 says "thick bar", not "thick black bar", since the bar is white in the dark theme.

## 18 December 2026: opening reordered

No change to the analysis, numbers or figures.

- The opening paragraph no longer gives the place on SOHO where the debris may have started. That rests mostly on one streak, so the report now first mentions it just after the four findings, marked as tentative.
- The opening paragraph now says that the path curves as light debris would when pushed by sunlight.
- `llms.txt` follows the same order: the place on SOHO comes after the firmer findings.
- The report now links to this changelog, under the byline and in "Data and code".

## 18 December 2026: where the debris started

- Added `source_location.py`. It tests whether the streaks and the object started from one place. The earlier text read the streaks only as grains flying in one shared direction. The blur of the longest streak rules that out for its grain.
- The report now says that the object may have come from the Sun-facing end of SOHO, about a meter from the camera, and gives the evidence and its limits.
- Added `figure_7.py`, `render_soho.py` and a new Figure 7, which marks that place on NASA's 3D model of SOHO. The layout is measured from ESA's labeled drawing and checked against the model. In both, the place falls on the front of UVCS. The materials chart is now Figure 8.
- If the two share a starting place, the object was 25 to 60 m away at 20:18, which favors a paint flake or blanket piece over a solid grain. The wider limits, 7 to 170 m, are unchanged.
- The report no longer says that timing is the only link between the object and the shower, or that their directions do not match.

## 18 December 2026: lens correction

The small twist term of the lens was wrong: 0.00035 where the star fit gives −0.00021. The first script had divided the two parts of a complex number separately. The report, scripts, outputs and Figures 3, 4, 5 and 7 now use the fitted value.

- The simplest departure time is 20:05:49 UTC, not 20:05:53. The window, 19:59 to 20:07, is unchanged.
- The misfit of a steady push is 0.19 px, not 0.17, and its χ² is 114, not 82.
- A push that weakens with time no longer fits within the errors (χ² of 25 for 11 degrees of freedom, not 12). A push that points 0.2° to one side still does. The report used to say that the images could not tell these two apart.
- Leaving out the first two sightings moves the time by about a minute, not half a minute.
- The other changes are in the last digits. The origin, the cause of the curve, the distance limits and the possible materials stay the same.

## 18 December 2026: research compendium

No change to the report's results or conclusions.

- This repository became the single source for the report. Until now it followed a separate document.
- Added the raw inputs, with checksums: 93 LASCO files, the source video, the star catalog and the JPL Horizons replies.
- Added scripts for results that had none here: `measure_positions.py`, `c2_check.py`, `shower_rate.py`, `path_predictions.py`, `lower_right_streak.py` and `figure_1.py`.
- `make_figures.py` now draws all of Figures 2 to 7. Figures 2, 3, 4 and 6 were redrawn with the same content. The "Meters" axis of Figure 3b now uses the corrected 37.52 m for the 20:18 distance, not 37.65 m.
- `horizons.csv` is now made from the saved replies. Some angles changed by 0.00002° or less.
- Added saved outputs, a Makefile, exact package versions, a data dictionary and a guide from the report to the code.
- The report now says that copies of the image files are here, and links to this repository at its top and foot.

## 18 December 2026: second review round

- Error bars estimated from the data: 0.06 and 0.04 px, and 0.03 magnitude. Before: 0.15 and 0.10 px, and 0.1 magnitude.
- Departure given as a window, 19:59 to 20:07 UTC, with 20:05:53 as the simplest fit.
- The fading is called a consistency check, not independent proof.
- Solid grain corrected to 1.8 to 2.7 mm at 12 to 15 m.
- Streak directions, forces and origins worked out again, with uncertainties.
- SOHO's distance from the Sun corrected to 0.9757 au. Focus test repeated with the object's motion included.
- Figures 3, 5 and 7 redrawn. Scripts and measurement tables added.

## 17 December 2026: original image files

- Positions and brightness measured in the original LASCO files instead of the video. The misfit fell from 0.55 to 0.17 px.

## 17 December 2026: first publication

- Report based on positions measured in the public video.
