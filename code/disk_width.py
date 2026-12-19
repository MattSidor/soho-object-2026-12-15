"""How far out of focus could the object be? ("Lower limit" in the technical notes)

Fits each sighting with the Antares template spread over a disk, with and without the object's
motion during the exposure. Only unsaturated pixels count. The fits are repeated with the pixels
near the center left out, because a real disk should give the same width either way.
Usage: python code/disk_width.py FOLDER_261215 FOLDER_261203   (level-0.5 files for each date)
Writes data/disk-widths.csv
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from lasco import background, load
from optics import TOLERANCE, distance
from remeasure import motion, p, stamp, t, template, x, y

WIDTHS = np.arange(0, 9.01, .25)
STEP = 8                                      # a width is rejected when scaled chi-squared rises by this


def spots(width, rings=4):
    """Points that fill a disk evenly."""
    if width == 0:
        return np.zeros((1, 2))
    out = []
    for k in range(rings):
        r, n = width/2*np.sqrt((k + .5)/rings), 6*(k + 1)
        a = 2*np.pi*(np.arange(n) + .5*(k % 2))/n
        out.append(np.c_[r*np.cos(a), r*np.sin(a), np.full(n, 1/n)])
    return np.concatenate(out)


def misfit(shape, s, start, width, smear):
    xx, yy, z, raw = s
    sig = np.sqrt(np.maximum(raw, 50)/13 + 25 + (.03*np.maximum(z - np.median(z), 0))**2)
    d = spots(width)
    weight = d[:, 2] if d.shape[1] == 3 else np.ones(1)
    along = (np.arange(7) - 3)/7 if np.hypot(*smear) > 0 else np.zeros(1)

    def f(q):
        dx, dy = xx - q[0], yy - q[1]
        m = sum(w*shape(dy - b - u*smear[1], dx - a - u*smear[0]) for (a, b), w in zip(d[:, :2], weight) for u in along)
        A = np.c_[m, np.ones_like(dx), dx, dy]/sig[:, None]
        return A @ np.linalg.lstsq(A, z/sig, rcond=None)[0] - z/sig
    r = least_squares(f, start, x_scale=.1, diff_step=1e-4)
    return 2*r.cost


if __name__ == "__main__":
    day, antares = sys.argv[1:3]
    shape = template(antares)
    sky_image = background(day, [33898433, 33898434, 33898435, 33898437, 33898439, 33898440, 33898451,
                                 33898452, 33898455, 33898456])
    rows = []
    for k, n in enumerate(range(33898442, 33898451)):
        image, hour, exposure = load(day, n)
        s = stamp(image, x[k], y[k], sky_image)
        z = 1 + p[4]*t[k] - p[5]*t[k]**2/2
        away = np.hypot(s[0] - x[k], s[1] - y[k])
        everything, moved = s, motion(k, exposure)
        for name, smear, inner in (("ignored", (0., 0.), 0), ("included", moved, 0), ("included", moved, 5), ("included", moved, 6)):
            s = tuple(v[away >= inner] for v in everything)
            c = np.array([misfit(shape, s, (x[k], y[k]), w, smear) for w in WIDTHS])
            nu = len(s[0]) - 6
            scaled = (c - c.min())/(c.min()/nu)
            ok = WIDTHS[scaled < STEP]
            far, near = distance(ok.max()), distance(ok.max(), focus=TOLERANCE)      # in perfect focus; with best focus nearer than infinity
            rows.append(["%02d:%02d" % (int(hour), int(hour % 1*60)), name, "%.2f" % np.hypot(*smear), inner, "%.2f" % WIDTHS[c.argmin()],
                         "%.2f" % ok.min(), "%.2f" % ok.max(), "%.1f" % scaled[0], "%.2f" % (c.min()/nu), len(s[0]), "%.1f" % far, "%.1f" % (far/z), "%.1f" % (near/z)])
            print(*rows[-1], "| rise at 1, 2, 3, 4, 5, 6 px:", scaled[[4, 8, 12, 16, 20, 24]].round(1), flush=True)
    with open(Path(__file__).resolve().parent.parent / "data" / "disk-widths.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("frame motion motion_px pixels_beyond_px best_width_px least_px most_px rise_at_zero_width chi2_per_dof pixels distance_m z0_m z0_focus_m".split())
        w.writerows(rows)
