"""Measure the nine positions again, as a check on the position errors.

Builds a point-source template from Antares (3 December), using only unsaturated pixels, and
fits it to the object. The template's core is saturated, so it must not be used on faint stars.
Usage: python code/remeasure.py FOLDER_261215 FOLDER_261203   (level-0.5 files for each date)
Writes data/positions-remeasured.csv
"""
import contextlib
import csv
import io
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline, make_interp_spline
from scipy.optimize import least_squares

from lasco import background, load

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, PX, p, path, t, x, y
import fit_original_files as main

FULL, RADIUS = 8500, 9                        # saturation level, fitting radius in px
ANTARES = [*range(33896929, 33896933), *range(33896947, 33896951), 33896952, *range(33896964, 33896972),
           33896973, 33896983, 33896986, 33896987, 33896988, 33896989, 33897002, 33897003,
           *range(33897005, 33897014)]
GRID = np.arange(-11, 11.25, .5)


def stamp(image, px, py, sky_image=None, radius=RADIUS):
    i, j = round(py), round(px)
    yy, xx = np.mgrid[i-radius:i+radius+1, j-radius:j+radius+1]
    inside = (xx < 1022) & (yy < 1022)
    raw = image[yy.clip(0, 1023), xx.clip(0, 1023)]
    z = raw if sky_image is None else raw - sky_image[yy.clip(0, 1023), xx.clip(0, 1023)]
    full = raw > FULL
    bad = full.copy()
    bad[full.sum(1) >= 4] = True              # rows with charge bleed
    bad[:, 1:] |= full[:, :-1]
    bad[:, :-1] |= full[:, 1:]
    ok = inside & ~bad & (np.hypot(xx - px, yy - py) <= radius)
    return xx[ok], yy[ok], z[ok], raw[ok]


def place(shape, s, start, smear=None):
    """Position, [flux, background, slopes] for one stamp."""
    xx, yy, z, raw = s
    sig = np.sqrt(np.maximum(raw, 50)/13 + 25 + (.03*np.maximum(z - np.median(z), 0))**2)
    def solve(q):
        dx, dy = xx - q[0], yy - q[1]
        if smear is None:
            m = shape(dy, dx)
        else:
            m = np.mean([shape(dy - u*smear[1], dx - u*smear[0]) for u in (np.arange(7) - 3)/7], 0)
        A = np.c_[m, np.ones_like(dx), dx, dy]/sig[:, None]
        c = np.linalg.lstsq(A, z/sig, rcond=None)[0]
        return A @ c - z/sig, c
    r = least_squares(lambda q: solve(q)[0], start, x_scale=.1, diff_step=1e-4)
    return r.x, solve(r.x)[1]


def as_function(v):
    sp = RectBivariateSpline(GRID, GRID, np.log(np.maximum(v, 1e-6)))
    return lambda dy, dx: np.exp(sp.ev(dy, dx))


def template(folder):
    frames = [load(folder, n) for n in ANTARES]
    hour = np.array([f[1] for f in frames])
    pos = np.c_[549 + (hour - 2.11)*2.72, np.full(len(hour), 821.4)]
    v = (1 + (np.hypot(*np.meshgrid(GRID, GRID))/1.3)**2)**-2.2 + 1e-4
    basis, n = make_interp_spline(GRID, np.eye(len(GRID)), k=3), len(GRID)
    bend = np.diff(np.eye(n), 2, axis=0)
    for step in range(8):
        stamps = [stamp(f[0], *q) for f, q in zip(frames, pos)]
        out = [place(as_function(v), s, q) for s, q in zip(stamps, pos)]
        pos = np.array([o[0] for o in out])
        smooth = np.c_[np.polyval(np.polyfit(hour, pos[:, 0], 2), hour), np.polyval(np.polyfit(hour, pos[:, 1], 2), hour)]
        if step == 7:
            break
        A, b = [], []
        for (xx, yy, z, raw), q, (_, c) in zip(stamps, smooth, out):
            dx, dy = xx - q[0], yy - q[1]
            back = c[1] + c[2]*dx + c[3]*dy
            sig = np.sqrt(np.maximum(raw, 50)/13 + 25 + (.02*np.maximum(z - back, 0))**2)/c[0]
            A.append((basis(dy)[:, :, None]*basis(dx)[:, None, :]).reshape(len(dx), -1)/sig[:, None])
            b.append((z - back)/c[0]/sig)
        A, b = np.concatenate(A), np.concatenate(b)
        wx = np.kron(np.eye(n), bend)/(.2*np.maximum(v[:, 1:-1], 1e-3)).ravel()[:, None]
        wy = np.kron(bend, np.eye(n))/(.2*np.maximum(v[1:-1], 1e-3)).ravel()[:, None]
        v = np.maximum(np.linalg.solve(A.T @ A + wx.T @ wx + wy.T @ wy, A.T @ b).reshape(n, n), 1e-5)
        v /= v.max()
    d = pos - smooth
    print("Antares, %d frames: positions repeat to %.3f px in x and %.3f px in y" % (
        len(hour), *(np.sqrt((d**2).sum(0)/(len(hour) - 3)))))
    return as_function(v)


def motion(k, exposure):
    """Pixels crossed during the exposure, from the fitted path."""
    tt = t[k] + np.array([-1, 1])*exposure/7200
    keep, main.t = main.t, tt
    s = (path(p) - DRIFT*tt)/PX
    main.t = keep
    w = s
    for _ in range(40):
        w = s/(1 - (.01252 - .00021j)*abs(w/400)**2)
    return (w[1] - w[0]).real, -(w[1] - w[0]).imag


if __name__ == "__main__":
    day, antares = sys.argv[1:3]
    shape = template(antares)
    sky_image = background(day, [33898433, 33898434, 33898435, 33898437, 33898439, 33898440, 33898451,
                                 33898452, 33898455, 33898456])
    new = []
    for k, n in enumerate(range(33898442, 33898451)):
        image, _, exposure = load(day, n)
        q = (x[k], y[k])
        for _ in range(2):
            q, _ = place(shape, stamp(image, *q, sky_image), q, motion(k, exposure))
        new.append(q)
    new = np.array(new)
    d = new - np.c_[x, y]
    print("new minus published, x:", d[:, 0].round(2), "y:", d[:, 1].round(2))
    print("scatter of the differences, divided by the square root of 2: %.3f and %.3f px" % tuple(d.std(0)/np.sqrt(2)))
    out = Path(__file__).resolve().parent.parent / "data" / "positions-remeasured.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["file", "x_px", "y_px"])
        w.writerows([n, "%.2f" % a, "%.2f" % b] for n, (a, b) in zip(range(33898442, 33898451), new))
