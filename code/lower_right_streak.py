"""Is the lower-right streak of the 20:06 frame the object? ("The debris shower" in the technical notes)

Adds the two ends of the streak to the nine sightings and fits the steady push to all eleven, for both
directions of travel and for errors of 1 px and 0.35 px on the ends of the streak.
Usage: python code/lower_right_streak.py
"""
import contextlib
import io

import numpy as np
from scipy.optimize import least_squares

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, ERR, PX, S, path, utc

TIMES = np.array([20 + 6/60 + 25.687/3600, 20 + 6/60 + 43.283/3600]) - utc[0]      # shutter opens, closes
ENDS = (885.3, 696.9), (943.0, 837.0)
STARTS = ([.09, -.03, .37, -.03, 4.6, 2.1], [.09, -.03, .4, -.2, 4.3, 2], [.09, -.03, .3, 0, 5, 2.5],
          [.09, -.03, .37, -.03, 3.5, 1.], [.09, -.03, .37, -.03, 4.9, 2.5])

for name, ends in (("inward end first", ENDS), ("outward end first", ENDS[::-1])):
    a, b = np.array(ends).T
    w = (a - 504.8) - 1j*(b - 532.5)
    streak = PX*w*(1 - (.01253 + .00035j)*abs(w/400)**2) + DRIFT*TIMES
    for error in (1., .35):
        def miss(p):
            nine = ((path(p) - S).view(float).reshape(-1, 2)/PX/ERR).ravel()
            two = (p[0] + p[2]*TIMES + 1j*(p[1] + p[3]*TIMES))/(1 + p[4]*TIMES - p[5]*TIMES**2/2) - streak
            return np.r_[nine, two.view(float)/PX/error]
        best = min((least_squares(miss, s, x_scale="jac", max_nfev=4000) for s in STARTS), key=lambda r: r.cost)
        print("%-18s %.2f px on the ends of the streak: chi-squared %.0f" % (name, error, 2*best.cost))
