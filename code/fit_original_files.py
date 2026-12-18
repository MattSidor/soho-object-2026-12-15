"""Fit the path of the object from positions measured in the original LASCO C3 files.

Copied from the report's technical notes ("Repeat the fit"). Needs NumPy and SciPy.
Usage: python code/fit_original_files.py
"""
import numpy as np
from scipy.optimize import least_squares

# Mid-exposure time (UTC) and position (px, 1024 px frame, top left = 0)
data = """20 18 20.7  841.19 648.03
20 30 34.3  827.12 606.80
20 42 18.5  832.93 594.28
21 06 18.2  860.67 586.12
21 18 34.3  879.90 585.26
21 30 18.7  901.22 585.48
21 42 34.2  926.77 586.55
21 54 18.3  955.02 588.26
22 06 34.2  989.50 590.78"""
h, m, s, x, y = np.array([r.split() for r in data.split("\n")], float).T
utc = h + m/60 + s/3600
t = utc - utc[0]                          # hours after the first sighting

PX = 57.034 / 206264.8                    # radians per pixel at the center
ERR = np.array([0.06, 0.04])              # position errors in x and y (px)
DRIFT = -7.365e-4 + 1.6e-6j               # Sun's drift against the stars, per hour
def sky(x, y, cx=504.8, cy=532.5):        # pixels -> X/Z + i Y/Z
    w = (x - cx) - 1j*(y - cy)
    lens = 1 - (0.01253 + 0.00035j) * abs(w/400)**2
    return PX*w*lens + DRIFT*t
def path(p, follow=0):                    # follow=1: the push turns with the Sun
    x0, y0, vx, vy, vz, a = p
    side = x0 + vx*t + 1j*(y0 + vy*t) - follow*a*DRIFT*t**3/6
    return side / (1 + vz*t - a*t**2/2)
def fit(S, follow=0, err=np.ones(2)):
    miss = lambda p: ((path(p, follow) - S).view(float).reshape(-1, 2) / PX / err).ravel()
    p = least_squares(miss, [.09, -.03, .37, -.03, 4.6, 2.1], x_scale="jac").x
    return p, utc[0] + (p[4] - np.sqrt(p[4]**2 + 2*p[5])) / p[5]
def report(name, p, t0, follow=0):
    d = (path(p, follow) - S).view(float).reshape(-1, 2) / PX
    print("%-18s misfit %.3f px, chi-squared %.1f, Z = 0 at 20:%05.2f" % (
        name, np.sqrt((d**2).sum()/9), ((d/ERR)**2).sum(), (t0 - 20)*60))

S = sky(x, y)
p, t0 = fit(S)
print("x0 y0 vx vy vz a =", p.round(4))
report("steady push", p, t0)
report("same, weighted", *fit(S, err=ERR))
report("push follows Sun", *fit(S, 1), 1)

rng = np.random.default_rng(1)            # pixel noise and Sun-center error
runs = [fit(sky(x + rng.normal(0, ERR[0], 9), y + rng.normal(0, ERR[1], 9),
                504.8 + rng.normal(), 532.5 + rng.normal()))
        for _ in range(2000)]
lo, hi = (np.percentile([r[1] for r in runs], [2.5, 97.5]) - 20)*60
print("95%% range 20:%05.2f to 20:%05.2f" % (lo, hi))
for name, v in zip("x0 y0 vx vy vz a".split(), np.array([r[0] for r in runs]).T):
    print("%-2s %.4f to %.4f" % (name, *np.percentile(v, [2.5, 97.5])))
