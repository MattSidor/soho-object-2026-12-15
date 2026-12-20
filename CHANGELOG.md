# Changelog

Changes to the analysis and to this repository, newest first. The git history has every detail.

## 19 December 2026: accessibility

Report:

- The keyboard focus outline is now blue on light backgrounds, where amber was too faint. It is still amber on the blue header.
- The `git clone` command wraps on narrow screens, where its end used to be cut off.
- Each table has its own name for screen readers, and its first column is marked as row headers. Tables, code and equations are Tab stops only when they scroll.
- Figures 2 to 6 and 8 have a link to the full-size image in the caption. The pictures themselves are no longer links.
- Added a table of contents, and distances in Figure 1's description for screen readers.
- Figures 1 and 7 are wider on phones, with larger labels. `figure_7.py` has the new label sizes.
- No finding or number changed.

## 19 December 2026: site deployment

Repository:

- The site is now published by `.github/workflows/pages.yml`, not by GitHub's built-in Pages build, which still used an action made for the deprecated Node.js 20. The published files are the same, apart from hidden ones such as `.gitignore`. No analysis or report text changed.

## 19 December 2026: structured data fix

Report:

- The video's `uploadDate` in the page's structured data now has a time and timezone (2026-12-17T18:18:54-08:00), not a bare date. Google Search Console flagged the old value as invalid and as missing a timezone. No visible text changed.

## 19 December 2026: the camera's aperture and focus

The report took the camera's full 9.6 mm opening as its working aperture, and said that the focus was unknown. The 1995 paper on the instrument (Brueckner and others) answers both. Every distance taken from blur gets about 11% smaller.

Analysis:

- Added `optics.py`. The paper's Table V and its scale drawing give a working aperture of 8.3 to 8.7 mm. All scripts now take the disk formula from there, with 8.5 mm: 30.7 m / distance, not 34.7.
- C3 has no focus mechanism, and the paper places its detectors to within 0.050 mm of the focal plane. The earlier factors of 0.8 and 1.25 on the blur formula were the wrong way to allow for focus, which adds blur and does not multiply it. They are replaced by the range of the aperture, with separate tests of the focus.
- Added `star_sharpness.py`, a limit on the focus from the stars in the day's frames, and `blur_check.py`, which tests the blur fit of the longest streak on drawn streaks.
- `brightness.py` now also prints the tables of push, area per mass and width against distance, and of the distance that each material needs.
- Figure 7's colored areas, and Figures 3 and 8, are redrawn.

Report:

- About three quarters of the traced paths now end at the Sun-facing end, not half, and about a fifth near the rear, not a third. The place level with the camera is 1.0 m to the side, not 1.1 m. It is still a lead, not a finding.
- The distance limits at 20:18 are 6 to 170 m, not 7 to 170 m. If the object and the longest streak share a starting place, it was 27 to 45 m away, not 25 to 60 m.
- A shared starting place now favors a paint flake alone. The report used to add a piece of insulation blanket. The sample it relies on is too light for its area at these distances, unless it started about 3 m behind the camera. Without a shared start, a blanket piece still fits.
- Figure 8 marks the 27 to 45 m range. Its film band, and the film rows of the materials table, are now averages over tumbling, as the blanket and paint values already were: 7 to 46 m²/kg, not 14 to 91 seen flat-on. A single film layer is still ruled out.
- The departure window is 19:58 to 20:07 UTC, not 19:59 to 20:07, because the nearest distance allowed is smaller. The simplest time, 20:05:49, is unchanged.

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
