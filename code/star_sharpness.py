"""How sharp are the stars? A limit on the camera's focus from the frames of the day ("Aperture and focus").

A star is at infinity. If the camera were focused much nearer, every star would be a small disk. Each bright, unsaturated star
is fitted in up to eight frames at once with a free point shape, spread over disks of several widths.
Usage: python code/star_sharpness.py FOLDER_261215 HIPPARCOS_CSV     (about 8 minutes)
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from lasco import load
from optics import disk

WIDTHS = np.arange(0, 3.51, .5)
STEP = 9                                      # a width is rejected when scaled chi-squared rises by this
DATA = Path(__file__).resolve().parent.parent / "data"


def spots(width, rings=3):
    """Points that fill a disk evenly, and their weights."""
    if width == 0:
        return np.zeros((1, 2)), np.ones(1)
    out = []
    for k in range(rings):
        r, n = width/2*np.sqrt((k + .5)/rings), 6*(k + 1)
        a = 2*np.pi*(np.arange(n) + .5*(k % 2))/n
        out.append(np.c_[r*np.cos(a), r*np.sin(a), np.full(n, 1/n/rings)])
    out = np.concatenate(out)
    return out[:, :2], out[:, 2]


def fit(stamps, width):
    """Misfit of one star in all its frames, and its full width at half maximum without the disk."""
    xx, yy, z, raw = stamps
    m, points, weights = len(xx), *spots(width)
    sig = np.sqrt(np.maximum(raw, 50)/13 + 25 + (.03*np.maximum(z - np.median(z, axis=(1, 2))[:, None, None], 0))**2)

    def miss(q):
        dx, dy = q[2:2 + m][:, None, None], q[2 + m:][:, None, None]
        shape = sum(w*(1 + ((xx - dx - a)**2 + (yy - dy - b)**2)/q[0]**2)**(-q[1]) for (a, b), w in zip(points, weights))
        out = []
        for k in range(m):
            A = np.c_[shape[k].ravel(), np.ones(xx[k].size), xx[k].ravel(), yy[k].ravel()]/sig[k].ravel()[:, None]
            v = z[k].ravel()/sig[k].ravel()
            out.append(A @ np.linalg.lstsq(A, v, rcond=None)[0] - v)
        return np.concatenate(out)
    r = least_squares(miss, np.r_[1.3, 2.5, np.zeros(2*m)], x_scale=np.r_[.3, 1, np.full(2*m, .1)], max_nfev=12,
                      bounds=(np.r_[.3, 1.2, -np.ones(2*m)], np.r_[8, 30, np.ones(2*m)]))
    return 2*r.cost, 2*r.x[0]*np.sqrt(2**(1/r.x[1]) - 1)


if __name__ == "__main__":
    folder, catalog = sys.argv[1:3]
    numbers = sorted(int(f.stem) for f in Path(folder).glob("*.fts"))
    images = {n: load(folder, n)[0] for n in numbers}
    color = {int(r["hip"]): (float(r["hp_mag"]), float(r["b_v"] or "nan")) for r in csv.DictReader(open(catalog))}
    places = {}
    for r in csv.DictReader(open(DATA / "star-positions.csv")):
        places.setdefault(int(r["hip"]), []).append((int(r["file"]), float(r["x_px"]), float(r["y_px"])))
    result = []
    print("star        Hp    B-V   from Sun (px)   disk (px): best, allowed   width at half maximum (px)   chi2/dof")
    for hip, seen in places.items():
        stamps = []
        for n, x, y in seen:
            i, j = round(y), round(x)
            if not (8 < i < 1015 and 8 < j < 1015):
                continue
            yy, xx = np.mgrid[i-5:i+6, j-5:j+6]
            raw = images[n][yy, xx]
            if raw.max() <= 8000:                                  # not saturated
                sky = [images[k][yy, xx] for k in numbers if abs(k - n) > 14]       # the star has moved on in these
                stamps.append((xx - x, yy - y, raw - (np.median(sky, axis=0) if sky else 0), raw))
        if len(stamps) < 6:
            continue
        stamps = stamps[::max(1, len(stamps)//8)][:8]
        stamps = [np.array([s[k] for s in stamps], float) for k in range(4)]
        if np.median([s.max() - np.median(s) for s in stamps[2]]) < 250:             # too faint
            continue
        got = [fit(stamps, w) for w in WIDTHS]
        c, free = np.array([g[0] for g in got]), len(stamps[0])*(121 - 6)
        ok = WIDTHS[(c - c.min())/(c.min()/free) < STEP]
        result.append((ok.max(), got[0][1]))
        print("HIP %6d  %.2f  %5.2f   %3.0f   %.1f, %.1f to %.1f   %.2f   %.1f" % (
            hip, *color[hip], np.hypot(np.mean([s[1] for s in seen]) - 504.8, np.mean([s[2] for s in seen]) - 532.5),
            WIDTHS[c.argmin()], ok.min(), ok.max(), got[0][1], c.min()/free), flush=True)
    most, width = np.array(result).T
    print("\n%d stars. Widest disk allowed: at most 0.5 px for %d, 1 px for %d, 1.5 px for %d, more for %d. Median width at half maximum %.2f px" % (
        len(most), (most <= .5).sum(), (most <= 1).sum(), (most <= 1.5).sum(), (most > 1.5).sum(), np.median(width)))
    print("a disk of 1 px would put best focus %.0f m away, or as far beyond infinity" % disk(1))
