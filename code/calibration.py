"""Check the scale, lens distortion and Sun's center against stars, then refit the path with each version.

Usage: python code/calibration.py
       python code/calibration.py FOLDER_261215 HIPPARCOS_CSV   (measures the stars again)
HIPPARCOS_CSV holds hip, ra, dec, pm_ra, pm_de, hp_mag from public.hipparcos_newreduction in the Gaia archive.
"""
import contextlib
import csv
import io
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, ERR, PX, t, x, y
from force_models import clock
import force_models

TABLE = Path(__file__).resolve().parent.parent / "data" / "star-positions.csv"
# The Sun seen from SOHO (JPL Horizons, astrometric RA and Dec), 15 December 2026
HOURS = [17., 18., 19., 20., 21., 22., 23., 24.]
SUN_RA = [262.533238953, 262.579077131, 262.624917697, 262.670760653, 262.716605973, 262.762453662, 262.808303709, 262.854156094]
SUN_DEC = [-23.275561841, -23.277674485, -23.279773815, -23.281859831, -23.283932559, -23.285991967, -23.288038048, -23.290070835]


def tangent(ra, dec, hour):
    """Sky position as X/Z + i Y/Z about the Sun, with image up 2.6 degrees from celestial north."""
    r, d, r0, d0 = map(np.radians, (ra, dec, np.interp(hour, HOURS, SUN_RA), np.interp(hour, HOURS, SUN_DEC)))
    c = np.sin(d0)*np.sin(d) + np.cos(d0)*np.cos(d)*np.cos(r - r0)
    east, north = np.cos(d)*np.sin(r - r0)/c, (np.cos(d0)*np.sin(d) - np.sin(d0)*np.cos(d)*np.cos(r - r0))/c
    return np.where(c > .9, np.exp(-1j*np.radians(2.6))*(-east + 1j*north), 9)


def to_pixels(s):
    w = s/PX
    for _ in range(40):
        w = s/PX/(1 - (.01253 + .00035j)*abs(w/400)**2)
    return 504.8 + w.real, 532.5 - w.imag


def measure(folder, catalogue):
    from lasco import load
    rows = [list(map(float, (r["hip"], r["ra"], r["dec"], r["pm_ra"], r["pm_de"], r["hp_mag"]))) for r in csv.DictReader(open(catalogue))]
    hip, ra, dec, pmr, pmd, hp = np.array([r for r in rows if r[5] < 9.5]).T
    years = 2026.955 - 1991.25
    ra, dec = ra + pmr*years/3.6e6/np.cos(np.radians(dec)), dec + pmd*years/3.6e6
    out = []
    for n in [*range(33898426, 33898453), *range(33898455, 33898459)]:
        image, hour, _ = load(folder, n)
        s = tangent(ra, dec, hour)
        near = np.where(abs(s) < .17)[0]
        px, py = to_pixels(s[near])
        for k, a, b in zip(near, px, py):
            if hp[k] > 7 or not (12 < a < 1011 and 12 < b < 1011) or np.hypot(a - 505, b - 532) < 90:
                continue
            gap = np.hypot(px - a, py - b)
            if ((gap > 0) & (gap < 12) & (hp[near] < hp[k] + 2.5)).any():
                continue
            i, j = round(b), round(a)
            yy, xx = np.mgrid[i-4:i+5, j-4:j+5]
            z = image[i-4:i+5, j-4:j+5]
            if z.shape != (9, 9) or z.max() > 8500:
                continue
            g = lambda q: (q[0]*np.exp(-((xx-q[1])**2 + (yy-q[2])**2)/2/q[3]**2) + q[4] + q[5]*(xx-j) + q[6]*(yy-i) - z).ravel()
            q = least_squares(g, [z.max() - np.median(z), a, b, .9, np.median(z), 0, 0], loss="soft_l1", f_scale=60).x
            if abs(q[1] - a) < 2.5 and abs(q[2] - b) < 2.5 and q[0] > 60 and .4 < abs(q[3]) < 1.6:
                error = np.hypot(.03, 1.2*np.sqrt(max(np.median(z), 50)/13 + 25)/q[0])
                out.append([n, "%.4f" % hour, int(hip[k]), "%.7f" % s[k].real, "%.7f" % s[k].imag, "%.3f" % q[1], "%.3f" % q[2], "%.3f" % error])
    count = {h: sum(r[2] == h for r in out) for h in {r[2] for r in out}}
    steady = lambda h: np.std([float(r[5]) - 2.69*float(r[1]) for r in out if r[2] == h]) < 1.5
    good = {h for h in count if count[h] >= 10 and steady(h)}
    with open(TABLE, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["file", "hour_utc", "hip", "sky_x", "sky_y", "x_px", "y_px", "error_px"])
        w.writerows(r for r in out if r[2] in good)


def lens(q, a, b):
    """Center, scale, rotation, distortion; then an offset optical axis and a fifth-order term."""
    q = np.r_[q, np.zeros(9 - len(q))]
    w = (a - q[0]) - 1j*(b - q[1])
    v = w - (q[6] - 1j*q[7])
    r2 = abs(v/400)**2
    return (v*(1 - (q[4] + 1j*q[5])*r2 - q[8]*r2**2) + (q[6] - 1j*q[7]))*(1 + q[2])


if __name__ == "__main__":
    if len(sys.argv) == 3:
        measure(*sys.argv[1:])
    star = np.genfromtxt(TABLE, delimiter=",", names=True)
    target = (star["sky_x"] + 1j*star["sky_y"])/PX
    print(len(star), "measurements of", len(set(star["hip"])), "stars")
    versions = [("as published", None)]
    for name, n in (("same terms, refitted", 6), ("plus offset axis", 8), ("plus fifth order", 9)):
        miss = lambda q: lens(q, star["x_px"], star["y_px"])*np.exp(1j*q[3]) - target
        fun = lambda q: np.r_[miss(q).real/star["error_px"], miss(q).imag/star["error_px"]]
        q = least_squares(fun, np.r_[504.8, 532.5, 0, 0, .0125, np.zeros(4)][:n], loss="soft_l1", f_scale=2,
                          x_scale=np.r_[1, 1, 1e-3, 1e-3, 1e-2, 1e-2, 1, 1, 1e-2][:n]).x
        d = miss(q)
        print("%-22s center (%.1f, %.1f), scale %.3f, distortion %.4f, star misfit %.2f px in x, %.2f in y" % (
            name, q[0], q[1], 57.034*(1 + q[2]), q[4], d.real.std(), d.imag.std()))
        versions.append((name, q))
    print("\nchi-squared of the path with each version (12, 11 and 10 degrees of freedom)")
    published = force_models.S
    for name, q in versions:
        force_models.S = published if q is None else lens(q, x, y)*PX + DRIFT*t
        got = [force_models.fit(free, follow=True) for free in ((), ("k",), ("qx", "qy"))]
        print("%-22s steady %.1f (%s), decaying %.1f (%s), any direction %.1f (%s)" % (
            name, *sum(((g[1], clock(g[4])) for g in got), ())))
