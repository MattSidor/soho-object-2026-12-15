"""Measure the object's nine positions and magnitudes in the original files: the report's main table.

1. Finds stars in every frame and fits the scale, rotation and lens distortion.
2. Takes the brightness zero point from those stars, and sums the object's counts.
3. Builds the shape of a point source from Antares (3 December) and star HIP 84970.
4. Fits that shape, smeared by the object's motion, to the unsaturated pixels of each sighting.

Usage: python code/measure_positions.py FOLDER_261215 FOLDER_261203   (level-0.5 files for each date)
Reads data/reference-stars.csv and data/fit-results.json. Prints the positions and magnitudes next to
the published ones in data/positions-original-files.csv, which were measured with the same method in JavaScript.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares

from lasco import load

DATA = Path(__file__).resolve().parent.parent / "data"
FRAMES = [*range(33898426, 33898453), *range(33898455, 33898459)]        # all full-size frames of the day
# Rough positions (px) and total counts that start the fits
SIGHTINGS = {33898442: (841.5, 648.3, 5263866), 33898443: (827, 606.9, 1819067), 33898444: (833, 594.1, 944984),
             33898445: (860, 586.2, 376876), 33898446: (879.5, 585.2, 263583), 33898447: (901, 585.4, 210152),
             33898448: (926.5, 586.7, 160947), 33898449: (954.5, 587.9, 128078), 33898450: (989, 590.9, 100557)}
ANTARES = {33896929: 548, 33896948: 551, 33896962: 557, 33896977: 564, 33896992: 573, 33897008: 585, 33897021: 591,
           33897034: 600}                                                # file: column. The row is always 822
ANTARES_COUNTS = 436000                       # total counts, summed as in magnitudes()
CENTER = 504.8, 532.5                         # the Sun, px
OFFSET = 423.4                                # detector offset, counts
EXPOSURE = 17.6                               # every frame is scaled to this exposure, seconds
OBJECT_COLOR = .65                            # assumed B-V: the Sun's, as for a gray surface
KNOTS = np.array([0, .7, 1.4, 2.1, 2.8, 3.5, 4.5, 6, 8, 11, 15])        # radii of the point-source shape, px


def read(folder, numbers):
    """Frames scaled to one exposure with the median frame removed, and the counts above the offset."""
    raw = {n: load(folder, n) for n in numbers}
    scaled = np.array([image*EXPOSURE/exposure for image, _, exposure in raw.values()])
    middle = np.sort(scaled, axis=0)[(len(scaled) - 1)//2]
    return {n: s - middle for n, s in zip(raw, scaled)}, raw


def find_stars(image):
    """x, y, flux and sharpness of every local peak above 60 counts."""
    peaks = (image == maximum_filter(image, 5)) & (image >= 60)
    b, a = np.mgrid[-8:9, -8:9]
    ring, core = (a*a + b*b > 36) & (a*a + b*b <= 64), a*a + b*b <= 10
    out = []
    for y, x in np.argwhere(peaks[12:1012, 12:1012]) + 12:
        if not 90 <= np.hypot(x - 505, y - 532) <= 510:
            continue
        z = image[y-8:y+9, x-8:x+9]
        z = z - np.median(z[ring])
        flux = z[core].sum()
        out.append((x + (z*a)[core].sum()/flux, y + (z*b)[core].sum()/flux, flux, z[8, 8]/flux))
    return np.array(out)


def fit_stars(images, hours, stars):
    """Match peaks to catalog stars, then fit one lens to all frames, with a free pointing for each.

    Sky positions are -east + i north. w is the offset from the Sun's center in px, right and up.
    sky = pointing + (scale and rotation) w (1 + distortion |w/400|^2)
    """
    sky = -stars["east"] + 1j*stars["north"]
    frame, star, xy = [], [], []
    for f, n in enumerate(FRAMES):
        dt = hours[n] - hours[33898440]
        guess = (487.2 + 2.68*dt) + 1j*(531 - .12*dt) + np.conj(sky*np.exp(-1j*np.radians(2.5)))*3667
        peaks = find_stars(images[n])
        peaks = peaks[(peaks[:, 3] < .6) & (peaks[:, 3] > .12)]
        for k, g in enumerate(guess):
            gap = np.hypot(peaks[:, 0] - g.real, peaks[:, 1] - g.imag)
            if abs(g - complex(*CENTER)) >= 95 and gap.min() < 3:
                frame.append(f), star.append(k), xy.append(peaks[gap.argmin(), :2])
    frame, star, xy = np.array(frame), np.array(star), np.array(xy)
    w = (xy[:, 0] - CENTER[0]) - 1j*(xy[:, 1] - CENTER[1])
    keep = np.ones(len(w), bool)
    for step in range(5):
        A = np.c_[np.eye(len(FRAMES))[frame], w/400, w/400*abs(w/400)**2]
        c = np.linalg.lstsq(A[keep], sky[star][keep], rcond=None)[0]
        miss = abs(A @ c - sky[star])/2.72e-4
        if step < 4:
            keep = keep & (miss < max(4*np.median(miss[keep]), .5))
    scale, distortion = abs(c[-2])/400, c[-1]/c[-2]
    print("%d star measurements in %d frames, misfit %.2f px" % (keep.sum(), len(FRAMES), np.sqrt((miss[keep]**2).mean())))
    print("scale %.4f arcsec per px, rotation %.3f deg, distortion %.5f %+.5fi" % (
        scale*206264.806, np.degrees(np.angle(c[-2])), distortion.real, distortion.imag))
    return frame[keep], star[keep], xy[keep], scale, distortion


def aperture(image, x, y, radius=3, inner=6, outer=9):
    b, a = np.mgrid[round(y)-outer-1:round(y)+outer+2, round(x)-outer-1:round(x)+outer+2]
    r, z = np.hypot(a - x, b - y), image[b.clip(0, 1023), a.clip(0, 1023)]
    return (z[r <= radius] - np.median(z[(r > inner) & (r <= outer)])).sum()


def zero_point(images, frame, star, xy, stars):
    """Magnitude that gives one count per second, as a constant and a color term."""
    flux = np.array([aperture(images[FRAMES[f]], *q) for f, q in zip(frame, xy)])
    middle = {k: np.median(flux[star == k]) for k in set(star) if (star == k).sum() > 15}
    use = np.array([k for k in middle if middle[k] > 0])
    zero = stars["v_mag"][use] + 2.5*np.log10([middle[k]/EXPOSURE for k in use])
    A = np.c_[np.ones(len(use)), stars["b_v"][use] - .6]
    for _ in range(5):
        c = np.linalg.lstsq(A, zero, rcond=None)[0]
        miss = zero - A @ c
        ok = abs(miss) < 3*1.48*np.median(abs(miss))
        A, zero = A[ok], zero[ok]
    miss = zero - A @ c
    print("zero point %.3f %+.3f (B-V - 0.6), from %d stars, scatter %.3f mag" % (
        *c, len(zero), np.sqrt((miss**2).sum()/(len(zero) - 2))))
    return c


def column_background(image, x, y):
    """Median of the pixels 17 to 26 rows above and below, for each column in x."""
    return np.median(image[np.r_[y-26:y-16, y+17:y+27]][:, x], axis=0)


def total_counts(image, x, y):
    """Everything within 16 rows and 170 columns, so that charge spilled along the rows is included."""
    x, y = int(x + .5), int(y + .5)
    columns = np.arange(max(2, x - 170), min(1021, x + 170) + 1)
    return (image[y-16:y+17][:, columns] - column_background(image, columns, y)).sum()


def pixels(image, raw, x, y, radius, mask=True):
    """x, y and counts near a source. Rows with a saturated pixel are left out."""
    x, y = int(x + .5), int(y + .5)
    columns = np.arange(max(1, x - radius), min(1022, x + radius) + 1)
    b, a = np.meshgrid(np.arange(y - radius, y + radius + 1), columns, indexing="ij")
    ok = np.hypot(a - x, b - y) <= radius
    if mask:
        ok &= (raw[y-radius:y+radius+1, max(0, x-30):x+31].max(1) <= 7500)[:, None]
    return a[ok], b[ok], (image[b, a] - column_background(image, columns, y))[ok]


def shape(knots):
    """Counts per px against radius, for a source with a total of one count."""
    log = CubicSpline(KNOTS, knots, bc_type=((1, 0), (2, 0)))
    r = np.arange(.005, 15, .01)
    total = (2*np.pi*r*.01*np.exp(log(r))).sum()
    return lambda r: np.where(r < 15.99, np.exp(log(r)), 0)/total


def point_source(sources):
    """Fit places and shape in turn. Antares keeps its known total; the star's total is free."""
    knots = np.array([-1.1, -1.6, -3.1, -5, -6.2, -7.3, -8.6, -9.7, -10.4, -11, -12])
    def miss(f, s, q):
        m = np.exp(q[2])*f(np.hypot(s["px"][0] - q[0], s["px"][1] - q[1]))
        return (s["px"][2] - m)/np.sqrt(225 + (.05*m)**2)
    for _ in range(6):
        f = shape(knots)
        for s in sources:
            if s["free"]:
                s["q"] = least_squares(lambda q: miss(f, s, q), s["q"]).x
            else:
                s["q"][:2] = least_squares(lambda q: miss(f, s, [*q, s["q"][2]]), s["q"][:2]).x
        fit = least_squares(lambda k: np.concatenate([miss(shape(k), s, s["q"]) for s in sources]), knots)
        knots = fit.x
    print("point-source shape: chi-squared %.0f for %d pixels" % (2*fit.cost, len(fit.fun)))
    return shape(knots)


def motion(hour, exposure):
    """Pixels crossed during the exposure, right and down, from the earlier fit to the video."""
    b = json.loads((DATA / "fit-results.json").read_text())["best_fit"]
    t = hour - 20.3 + np.array([-1, 1])*exposure/7200
    z = (1 + b["vz"]*t - b["a"]*t**2/2)*2.715e-4
    return np.diff((b["x0"] + b["vx"]*t)/z)[0], -np.diff((b["y0"] + b["vy"]*t)/z)[0]


def fit_object(f, px, start, smear):
    """Position. The power of r allows for wings that differ from the point source's."""
    along = (np.arange(7) - 3)/7
    def miss(q):
        dx, dy = px[0] - q[0], px[1] - q[1]
        m = np.mean([f(np.hypot(dx - u*smear[0], dy - u*smear[1])) for u in along], axis=0)
        m = m*np.exp(q[2])*(np.maximum(1.5, np.hypot(dx, dy))/4)**q[3]
        return (px[2] - m)/np.sqrt(225 + (.08*m)**2)
    return least_squares(miss, start).x[:2]


if __name__ == "__main__":
    day, antares = sys.argv[1:3]
    images, raw = read(day, FRAMES)
    stars = np.genfromtxt(DATA / "reference-stars.csv", delimiter=",", names=True)
    frame, star, xy, scale, distortion = fit_stars(images, {n: r[1] for n, r in raw.items()}, stars)
    zero, color = zero_point(images, frame, star, xy, stars)

    bright, bright_raw = read(antares, ANTARES)
    sources = [dict(px=pixels(bright[n], bright_raw[n][0] + OFFSET, x, 822, 13), free=False,
                    q=np.array([x, 821.6, np.log(ANTARES_COUNTS)])) for n, x in ANTARES.items()]
    for f, q in [(f, q) for f, k, q in zip(frame, star, xy) if stars["hip"][k] == 84970][::3]:
        sources.append(dict(px=pixels(images[FRAMES[f]], None, *q, 6, mask=False), free=True, q=np.array([*q, np.log(15442)])))
    f = point_source(sources)

    published = list(csv.DictReader(open(DATA / "positions-original-files.csv")))
    print("\ntime        x_px   y_px  angle_deg  magnitude | minus published: x, y, angle, magnitude")
    for k, (n, (x0, y0, counts)) in enumerate(SIGHTINGS.items()):
        image, hour, exposure = raw[n]
        px = pixels(images[n], image + OFFSET, x0, y0, 14 if k < 3 else 11)
        x, y = fit_object(f, px, [x0, y0, np.log(counts), 0], motion(hour, exposure))
        mag = zero + color*(OBJECT_COLOR - .6) - 2.5*np.log10(total_counts(images[n], x0, y0)/EXPOSURE)
        w = (x - CENTER[0]) - 1j*(y - CENTER[1])
        angle = np.degrees(np.arctan(abs(scale*w*(1 + distortion*abs(w/400)**2))))
        old = [float(published[k][c]) for c in ("x_px", "y_px", "angle_from_sun_deg", "magnitude")]
        print("%02d:%02d:%04.1f  %.2f %.2f  %.2f  %5.2f | %5.2f %5.2f %5.2f %5.2f" % (
            hour, hour*60 % 60, hour*3600 % 60, x, y, angle, mag, *(np.round([x, y, angle, mag], 2) - old + 0.)))
