"""Directions, forces and origins of the streaks in the 20:06 frame. Reads data/streaks.csv and data/streak-blur.csv,
writes data/streak-origins.csv.

Usage: python code/streaks.py
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from optics import disk

DATA = Path(__file__).resolve().parent.parent / "data"
PX = np.radians(57.034/3600)                 # rad per px
EXPOSURE = 17.596                            # s
BLUR = disk(1)                               # blur disc (px) = BLUR / range (m)
BENT = (2, 3, 9, 12, 15, 24)                 # bends of 5 sigma or more
SCATTER = 3.                                 # assumed scatter of the directions (deg)


def sky(w):
    v = np.array([w.real*PX, w.imag*PX, 1.])
    return v/np.linalg.norm(v)


def toward(angle, image):
    """Unit vector at an angle from the Sun, in an image direction counted from the right (deg)."""
    t, p = np.radians(angle), np.radians(image)
    return np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)])


streaks = {}
for r in csv.DictReader(open(DATA / "streaks.csv")):
    a, b = complex(float(r["flat_x1"]), float(r["flat_y1"])), complex(float(r["flat_x2"]), float(r["flat_y2"]))
    num = lambda k: float(r[k]) if r[k] else np.nan
    streaks[int(r["streak"])] = dict(a=a, b=b, mid=(a + b)/2, length=abs(b - a), bend=num("bend_px"), error=num("bend_error_px"),
                                     outward=num("outward"), blur=num("widest_blur_px"), at=[float(r[k]) for k in ("x1_px", "y1_px", "x2_px", "y2_px")])


def miss(s, m):
    """Angle (deg) between a streak and the great circle from its middle to the sky point m."""
    u, t = sky(s["mid"]), sky(s["b"]) - sky(s["a"])
    t = t - u*(t @ u)
    g = m - u*(m @ u)
    return (np.degrees(np.arctan2(np.cross(t, g) @ u, t @ g)) + 90) % 180 - 90


def meeting(names, starts=((10, -60), (30, -60), (50, -70), (65, -70), (85, -70), (85, 110), (60, 30), (60, 150))):
    f = lambda p: [miss(streaks[n], toward(*p))/np.hypot(SCATTER, np.degrees(.35/streaks[n]["length"])) for n in names]
    r = min((least_squares(f, s, x_scale=[10, 10]) for s in starts), key=lambda r: r.cost)
    v = toward(*r.x)
    v = -v if v[2] < 0 else v
    return np.degrees(np.arccos(v[2])), np.degrees(np.arctan2(v[1], v[0])), 2*r.cost, np.abs(r.fun)


print("DIRECTIONS: one shared meeting point, in degrees from the Sun")
everything = list(streaks)
straight = [n for n in everything if n not in BENT]
worst = np.argsort(-meeting(straight)[3])[:2]
for name, names in (("all 25 streaks", everything), ("19 without a clear bend", straight),
                    ("17, also without the 2 worst", [n for i, n in enumerate(straight) if i not in worst])):
    angle, image, chi2, _ = meeting(names)
    rng = np.random.default_rng(3)
    again = [meeting(list(rng.choice(names, len(names))), ((30, -60), (65, -70), (85, -70), (85, 110)))[0] for _ in range(400)]
    heading = sum((miss(streaks[n], toward(4.2, -5.2))/SCATTER)**2 for n in names)
    print("%-30s %3.0f deg (95%%: %.0f to %.0f), image direction %.0f deg, chi-squared %.0f on %d, scatter needed %.1f deg; "
          "at the object's heading chi-squared %.0f"
          % (name, angle, *np.percentile(again, [2.5, 97.5]), image, chi2, len(names) - 2, SCATTER*np.sqrt(chi2/(len(names) - 2)), heading))

print("\nFORCES: angular acceleration = 8 bend / exposure squared")
for n in BENT:
    s = streaks[n]
    need = 8*PX/EXPOSURE**2*s["bend"]*BLUR/s["blur"]/(abs(s["mid"])*PX)/(1.3*4.77e-6)    # if sunlight alone did it
    k = 8*PX/EXPOSURE**2
    near = BLUR/s["blur"]
    print("streak %2d (%.0f, %.0f)-(%.0f, %.0f): bend %.2f +/- %.2f px, %.1e +/- %.1e rad/s2, range at least %.0f m, "
          "sideways acceleration at least %.1e m/s2, push points %s the Sun (cosine %.2f), sunlight would need %.0f m2/kg"
          % (n, *s["at"], s["bend"], s["error"], k*s["bend"], k*s["error"], near, k*s["bend"]*near,
             "away from" if s["outward"] > 0 else "toward", s["outward"], need))
print("the object: %.1e m/s2 at 6 m, %.1e at 170 m" % (1.645e-7*6, 1.645e-7*170))

with open(DATA / "streak-origins.csv", "w", newline="") as f:      # closest approach of each line / its range
    w = csv.writer(f, lineterminator="\n")
    w.writerow("streak least_possible if_shared_36deg if_shared_63deg if_shared_89deg".split())
    for n, s in streaks.items():
        w.writerow([n, "%.3f" % np.linalg.norm(np.cross(sky(s["a"]), sky(s["b"])))]
                   + ["%.2f" % np.sqrt(1 - (sky(s["mid"]) @ toward(a, -69))**2) for a in (36, 63, 89)])

print("\nORIGINS: closest approach to the camera, as a share of the range")
for angle in (36, 63, 89):
    v = [np.sqrt(1 - (sky(s["mid"]) @ toward(angle, -69))**2) for s in streaks.values()]
    print("if all fly along %d deg: %.2f to %.2f" % (angle, min(v), max(v)))
v = [np.linalg.norm(np.cross(sky(s["a"]), sky(s["b"]))) for s in streaks.values()]
print("least that a single streak allows: %.3f to %.3f" % (min(v), max(v)))
rows = np.array([[float(r[k]) for k in ("place_along", "blur_px", "error_px")] for r in csv.DictReader(open(DATA / "streak-blur.csv"))
                 if r["streak"] == "2"])
A = np.vander(rows[:, 0], 2)/np.maximum(rows[:, 2:], .2)
y = rows[:, 1]/np.maximum(rows[:, 2], .2)
c = np.linalg.lstsq(A, y, rcond=None)[0]
cov = np.linalg.inv(A.T @ A)*max(1, ((A @ c - y)**2).sum()/(len(y) - 2))
p = np.random.default_rng(0).multivariate_normal(c, cov, 20000)
r1, r2 = BLUR/(p[:, 1] - p[:, 0]), BLUR/(p[:, 1] + p[:, 0])
turn = np.arccos(sky(streaks[2]["a"]) @ sky(streaks[2]["b"]))
path = np.sqrt(r1**2 + r2**2 - 2*r1*r2*np.cos(turn))
closest = r1*r2*np.sin(turn)/path
q = lambda v: "%.2f (95%%: %.2f to %.2f)" % tuple(np.percentile(v, [50, 2.5, 97.5]))
print("streak 2: blur %.1f to %.1f px, range %s to %s m, closest approach %s m, share of range %s, speed %s m/s"
      % (c[1] - c[0], c[1] + c[0], q(r1), q(r2), q(closest), q(2*closest/(r1 + r2)), q(path/EXPOSURE)))
