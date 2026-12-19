"""Did the debris shower and the object start from the same place? For "One source for the streaks and the object".

Grains that spread from one point draw lines that all meet at that point, as seen from the camera. This tests
that, traces the longest streak back to SOHO with its blur, and compares the place with the object's fitted path.
Reads data/streaks.csv, data/streak-blur.csv and the positions in fit_original_files.py.

Usage: python code/source_location.py
"""
import contextlib
import csv
import io
from pathlib import Path

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import ERR, fit, sky, x, y
from optics import APERTURE, APERTURES, OPENING, TOLERANCE, distance

DATA = Path(__file__).resolve().parent.parent / "data"
PX = np.radians(57.034/3600)                 # rad per px
EXPOSURE = 17.596                            # s
BENT = (2, 3, 9, 12, 15, 24)                 # bends of 5 sigma or more, as in streaks.py
SCATTER = 10.                                # scatter of the directions (deg), from streaks.py
PUSH = 1.645e-7                              # push per meter of Z0 (m/s2)
SUNLIGHT = 1.3*4.77e-6                       # C_R times sunlight pressure (N/m2)
rng = np.random.default_rng(4)
rows = list(csv.DictReader(open(DATA / "streaks.csv")))
ends = {int(r["streak"]): np.array([[float(r["flat_x1"]), float(r["flat_y1"])], [float(r["flat_x2"]), float(r["flat_y2"])]]) for r in rows}


def show(v, f="%.2f"):
    return (f + " (" + f + " to " + f + ")") % tuple(np.percentile(v, [50, 2.5, 97.5]))


def bearing(v):
    """Direction on the image in degrees: 0 right, 90 up, -90 down."""
    return np.degrees(np.arctan2(v[..., 1], v[..., 0]))


# 1. One source in the camera's plane, 90 deg from the Sun. There the lines to it are parallel on the image.
def misses(names, angles, turn=0.):
    own = np.array([bearing(ends[n][1] - ends[n][0]) for n in names]) + turn
    error = np.hypot(SCATTER, [np.degrees(.35/np.hypot(*(ends[n][1] - ends[n][0]))) for n in names])
    return ((((own[:, None] - angles + 90) % 180) - 90)/error[:, None])**2


angles = np.arange(-160, 20, .5)
print("ONE SOURCE BESIDE THE CAMERA: direction of the shared line on the image (deg), either way along it")
for name, names in (("all 25 streaks", list(ends)), ("19 without a clear bend", [n for n in ends if n not in BENT]),
                    ("24, without streak 2", [n for n in ends if n != 2])):
    m = misses(names, angles)
    again = [angles[m[rng.integers(0, len(names), len(names))].sum(0).argmin()] for _ in range(4000)]
    chance = [misses(names, angles, rng.uniform(0, 180, len(names))).sum(0).min() for _ in range(4000)]
    print("%-24s %s, chi-squared %.0f on %d; random directions: lowest of 4000 %.0f, median %.0f"
          % (name, show(again, "%.0f"), m.sum(0).min(), len(names) - 1, min(chance), np.median(chance)))

# 2. Which way did the grains move? A grain is nearer where its blur is wider.
print("\nBLUR ALONG THE STREAK: slope from first to second end (px per half length). Positive: nearer at the lower end")
fits = {}
for n in sorted({int(r["streak"]) for r in csv.DictReader(open(DATA / "streak-blur.csv"))}):
    v = np.array([[float(r[k]) for k in ("place_along", "blur_px", "error_px")] for r in csv.DictReader(open(DATA / "streak-blur.csv"))
                  if int(r["streak"]) == n])
    e = np.maximum(v[:, 2], .2)
    A = np.vander(v[:, 0], 2)/e[:, None]
    cov = np.linalg.inv(A.T @ A)
    c = cov @ A.T @ (v[:, 1]/e)
    cov = cov*max(1, ((A @ c - v[:, 1]/e)**2).sum()/max(len(v) - 2, 1))
    fits[n] = c, cov
    print("streak %2d  %.2f +/- %.2f (%.1f sigma), lower end toward %.0f deg" % (n, c[0], np.sqrt(cov[0, 0]), c[0]/np.sqrt(cov[0, 0]),
                                                                        bearing(ends[n][1] - ends[n][0])))

# One shared flight direction would also make the lines meet. Its grains would change range by much less along a streak
a, b = (np.r_[v*PX, 1.] for v in ends[2])
c, cov = fits[2]
q = rng.multivariate_normal(c, cov, 1500)
ratio = (q[:, 1] + q[:, 0])/(q[:, 1] - q[:, 0])
path = a/(q[:, 1] - q[:, 0])[:, None] - b/(q[:, 1] + q[:, 0])[:, None]
print("streak 2: far range / near range %s; flight %s deg from the Sun" % (show(ratio), show(np.degrees(np.arccos(path[:, 2]/np.linalg.norm(path, axis=1))), "%.0f")))
for away in (36, 63, 89):                                      # shared directions from streaks.py, 69 deg below right
    d = np.array([np.sin(np.radians(away))*np.cos(np.radians(-69)), np.sin(np.radians(away))*np.sin(np.radians(-69)), np.cos(np.radians(away))])
    r = [1/np.linalg.norm(np.cross(v/np.linalg.norm(v), d)) for v in (a, b)]     # range = closest approach / sine of the angle
    z = [r[i]*v[2]/np.linalg.norm(v) for i, v in enumerate((a, b))]
    print("   shared flight %d deg from the Sun would give %.2f" % (away, z[0]/z[1]))

# 3. The object where it crossed the camera's plane, as a share of Z0
cross, slope, when = [], [], []
for _ in range(1500):
    p, t0 = fit(sky(x + rng.normal(0, ERR[0], 9), y + rng.normal(0, ERR[1], 9), 504.8 + rng.normal(), 532.5 + rng.normal()), err=ERR)
    speed = np.sqrt(p[4]**2 + 2*p[5])
    t = (p[4] - speed)/p[5]
    cross.append((p[0] + p[2]*t, p[1] + p[3]*t))
    slope.append((p[2]/speed, p[3]/speed))
    when.append((t0 - 20)*60)
cross, slope = np.array(cross), np.array(slope)
print("\nOBJECT at the camera's plane: %s deg, %s Z0 from the camera, at 20:%s" % (
    show(bearing(cross), "%.1f"), show(np.hypot(*cross.T), "%.4f"), show(when, "%05.2f")))

# 4. Streak 2 traced back, and the Z0 that puts the object at the same place
print("\nSTREAK 2 TRACED BACK. Plane: distance behind the camera (m). Aperture: its range, then the full opening. Focus: disk of a star (px), positive if best focus is nearer than infinity")
a, b = ends[2]*PX
along = (a - b)/np.hypot(*(a - b))
side = np.array([-along[1], along[0]])
side = side if side @ (a + b) < 0 else -side                   # its push has a part toward the Sun (streaks.csv, outward)


def back(depth, aperture, bend, focus=0.):
    """Where the grain crossed the plane this far (m) behind the camera, and how long before the exposure.
    An error of focus adds about the same blur at both ends, so it nearly cancels here. The aperture does not."""
    za, zb = distance(q[:, 1] - q[:, 0], aperture, focus), distance(q[:, 1] + q[:, 0], aperture, focus)
    far, near = np.c_[a*za[:, None], za], np.c_[b*zb[:, None], zb]
    u = -(near[:, 2] + depth)/(far[:, 2] - near[:, 2])         # 0 at the near end, 1 at the far end
    place = near + u[:, None]*(far - near)
    place[:, :2] += (4*bend*PX*(za + zb)/2*(u*u - u))[:, None]*side    # steady push that gives the bend
    return place[:, :2], -u*EXPOSURE


A, (LOW, _, HIGH), T = APERTURE, APERTURES, TOLERANCE
for depth, aperture, bend, focus in ((0, A, 0, 0), (0, A, 11.62, 0), (0, LOW, 0, 0), (0, LOW, 11.62, 0), (0, HIGH, 0, 0), (0, HIGH, 11.62, 0),
                                     (0, OPENING, 0, 0), (0, OPENING, 11.62, 0), (0, A, 0, T), (0, A, 11.62, T), (0, A, 0, -T), (0, A, 11.62, -T),
                                     (0, A, 0, 1), (0, A, 11.62, 1), (0, A, 0, -1), (0, A, 11.62, -1), (1, A, 0, 0), (2, A, 0, 0), (3, A, 0, 0), (3, LOW, 0, 0), (3, HIGH, 0, 0)):
    place, ago = back(depth, aperture, bend, focus)
    drift = -depth*slope
    z0 = ((place - drift)*cross).sum(1)/(cross**2).sum(1)
    gap = np.hypot(*(place - drift - z0[:, None]*cross).T)
    print("plane %d, %.1f mm, focus %+.2f, %s: %s m from the camera at %s deg, right %s, down %s | Z0 %s m, gap %s m, A/m %s m2/kg | %s s before the exposure" % (
        depth, aperture, focus, "bent    " if bend else "straight", show(np.hypot(*place.T)), show(bearing(place), "%.0f"), show(place[:, 0]), show(-place[:, 1]),
        show(z0, "%.0f"), show(gap),
        show(z0*PUSH/SUNLIGHT), show(ago, "%.0f")))
