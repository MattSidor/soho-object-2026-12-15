"""Trace the 25 streaks in the 20:06 frame (file 33898441).

The ends below were found by eye and by the signal along each streak. The line between them is
then fitted to the pixels: its center in steps along the streak, its bend, and its blur.
Usage: python code/trace_streaks.py FOLDER_261215
Writes data/streaks.csv and data/streak-blur.csv
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import curve_fit, least_squares

from lasco import background, load

ENDS = {1: (158, 94, 161, 119), 2: (192, 86, 338, 412), 3: (328, 142, 308, 432), 4: (548, 7, 588, 94),
        5: (618, 293, 639, 357), 6: (742, 310, 762, 365), 7: (908, 236, 934, 319), 8: (328, 324, 351, 431),
        9: (349, 344, 393, 405), 10: (281, 362, 286, 398), 11: (559, 387, 574, 409), 12: (849, 338, 705, 543),
        13: (906, 485, 908, 497), 14: (843, 558, 867, 612), 15: (162, 495, 196, 568), 16: (548, 599, 572, 632),
        17: (30, 654, 59, 766), 18: (157, 688, 172, 717), 19: (222, 731, 270, 799), 20: (119, 770, 186, 862),
        21: (681, 701, 704, 783), 22: (727, 759, 761, 831), 23: (784, 736, 805, 780), 24: (885, 697, 943, 837),
        25: (925, 811, 931, 873)}
CURVED = {2: 11.6, 3: 4., 12: 8.}             # starting bend (px) for the three strongly curved ones
BLUR = (2, 3, 8, 9, 12, 15, 24)              # streaks whose blur is measured
CAMERA = .8                                  # the camera's own blur (px, one sigma)


def flat(a, b):
    """Pixels -> undistorted offset from the Sun in px, X right and Y up."""
    w = (np.asarray(a) - 504.8) - 1j*(np.asarray(b) - 532.5)
    return w*(1 - (.01252 - .00021j)*abs(w/400)**2)


def across(image, ends, co, half):
    """Profiles at right angles to the curve with offset polynomial co, one per px of length."""
    a, b = np.array(ends[:2], float), np.array(ends[2:], float)
    length = np.hypot(*(b - a))
    e = (b - a)/length
    n = np.array([-e[1], e[0]])
    l = np.arange(.5, length)
    q = 2*l/length - 1
    slope = np.polyval(np.polyder(co), q)*2/length
    normal = (n - slope[:, None]*e)/np.hypot(1, slope)[:, None]
    center = a + l[:, None]*e + np.polyval(co, q)[:, None]*n
    u = np.arange(-half, half + .01, .5)
    pts = center[:, None] + u[None, :, None]*normal[:, None]
    return q, u, map_coordinates(image, [pts[..., 1], pts[..., 0]], order=1), (a, e, n, length)


def gauss(u, height, center, sigma, level):
    return height*np.exp(-(u - center)**2/2/sigma**2) + level


def trace(image, n):
    ends, co = ENDS[n], np.zeros(3)
    if n in CURVED:                          # choose the side on which the signal lies
        co = max((np.array([-s*CURVED[n], 0, s*CURVED[n]]) for s in (1, -1)),
                 key=lambda c: across(image, ends, c, 1)[2].mean())
    for _ in range(6):
        q, u, v, (a, e, nrm, length) = across(image, ends, co, 8)
        rows = []
        for k in np.array_split(np.arange(len(q)), int(np.clip(length/10, 3, 14))):
            pr = np.median(v[k], 0) if len(k) > 3 else v[k].mean(0)
            try:
                c, cov = curve_fit(gauss, u, pr, [max(pr.max() - np.median(pr), 5), 0, 1.2, np.median(pr)],
                                   bounds=([0, -5, .5, -1e4], [1e5, 5, 6, 1e4]))
            except RuntimeError:
                continue
            error = max(1.4*np.sqrt(cov[1, 1]), .04)
            if error < 1.5:
                rows.append((q[k].mean(), c[1] + np.polyval(co, q[k].mean()), error))
        rows = np.array(rows)
        deg = 2 if len(rows) >= 4 else 1
        co = np.r_[np.zeros(2 - deg), np.polyfit(rows[:, 0], rows[:, 1], deg, w=1/rows[:, 2])]
    at = lambda qq, off: a + ((qq + 1)*length/2)[:, None]*e + off[:, None]*nrm
    tips = at(np.array([-1., 1.]), np.polyval(co, np.array([-1., 1.])))
    mid = at(rows[:, 0], rows[:, 1])
    w, tip = flat(mid[:, 0], mid[:, 1]), flat(tips[:, 0], tips[:, 1])
    chord = tip[1] - tip[0]
    z = (w - tip[0])*np.conj(chord)/abs(chord)
    xi = 2*z.real/abs(chord) - 1
    bend = error = toward = np.nan
    if len(xi) >= 4:
        A = np.vander(xi, 3)/rows[:, 2:]
        c = np.linalg.lstsq(A, z.imag/rows[:, 2], rcond=None)[0]
        spread = max(1, ((A @ c - z.imag/rows[:, 2])**2).sum()/max(len(xi) - 3, 1))
        bend, error = abs(c[0]), np.sqrt(np.linalg.inv(A.T @ A)[0, 0]*spread)
        force = c[0]*1j*chord/abs(chord)     # the force acts away from the bulge
        middle = tip.mean()
        toward = np.real(force*np.conj(middle))/abs(force)/abs(middle)
    return dict(tips=tips, flat=tip, bend=bend, error=error, outward=toward, co=co)


def disc(u, center, width, camera=CAMERA):
    """Profile of a line swept by a disc of this width, blurred by the camera."""
    s = np.linspace(-1, 1, 61)[None]
    wt = np.sqrt(1 - s**2)
    return (np.exp(-(u[:, None] - center - width/2*s)**2/2/camera**2)*wt).sum(1)/wt.sum()


def widest(image, n, co):
    """Largest blur disc (px) the streak's average profile allows, 95% one-sided."""
    q, u, v, (a, e, nrm, length) = across(image, ENDS[n], co, 12)
    rows = []
    for k in np.array_split(np.arange(len(q)), max(3, int(length/8))):      # center each piece, then average
        pr = np.median(v[k], 0)
        r = least_squares(lambda c: c[2]*disc(u, c[0], 1.) + c[1] - pr, [0, 0, pr.max()])
        rows.append(np.interp(u, u - r.x[0], pr))
    mean, error = np.mean(rows, 0), np.std(rows, 0)/np.sqrt(len(rows)) + .5
    widths = np.arange(.1, 8, .1)
    chi2 = np.array([min(2*least_squares(lambda c: (c[0]*disc(u, c[1], w, cam) + c[2] - mean)/error, [mean.max(), 0, 0]).cost
                         for cam in (.7, .75, .8, .85)) for w in widths])
    return widths[chi2 < chi2.min() + 2.7].max()


def blur(image, n, co, parts=10):
    q, u, v, (a, e, nrm, length) = across(image, ENDS[n], co, 10)
    rows = []
    for k in np.array_split(np.arange(len(q)), parts):
        pr = np.median(v[k], 0)
        noise = 1.25*np.std(v[k] - pr, 0).mean()/np.sqrt(len(k)) + .5
        f = lambda c: (c[2]*disc(u, c[0], abs(c[1])) + c[3] + c[4]*u - pr)/noise
        r = min((least_squares(f, [0, w, pr.max() - np.median(pr), np.median(pr), 0], x_scale=[1, 1, 20, 20, 1])
                 for w in (1, 3, 6)), key=lambda r: r.cost)
        cov = np.linalg.pinv(r.jac.T @ r.jac)
        if abs(r.x[1]) > .3:
            rows.append((q[k].mean(), abs(r.x[1]), 1.4*np.sqrt(cov[1, 1]*max(1, 2*r.cost/(len(u) - 5)))))
    return rows


if __name__ == "__main__":
    image = load(sys.argv[1], 33898441)[0] - background(sys.argv[1], [33898433, 33898434, 33898435, *range(33898437, 33898441),
                                                                  *range(33898442, 33898446)])
    data = Path(__file__).resolve().parent.parent / "data"
    with open(data / "streaks.csv", "w", newline="") as f, open(data / "streak-blur.csv", "w", newline="") as g:
        a, b = csv.writer(f, lineterminator="\n"), csv.writer(g, lineterminator="\n")
        a.writerow("streak x1_px y1_px x2_px y2_px flat_x1 flat_y1 flat_x2 flat_y2 bend_px bend_error_px outward widest_blur_px".split())
        b.writerow(["streak", "place_along", "blur_px", "error_px"])
        for n in ENDS:
            s = trace(image, n)
            num = lambda v, d=2: "" if np.isnan(v) else "%.*f" % (d, v)
            a.writerow([n, *("%.1f" % v for v in s["tips"].ravel()), *("%.2f" % v for w in s["flat"] for v in (w.real, w.imag)),
                        num(s["bend"]), num(s["error"]), num(s["outward"]),
                        "%.1f" % widest(image, n, s["co"]) if n in BLUR else ""])
            if n in BLUR:
                b.writerows([n, *("%.2f" % v for v in r)] for r in blur(image, n, s["co"], 10 if n == 2 else 6))
