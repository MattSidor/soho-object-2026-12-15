"""What the fitted path predicts: exit, farthest point, heading, and where the object was during the shower.

These are the "Results" rows "Predicted position at 22:18", "Predicted farthest point", "Sideways offset
when Z = 0" and "Heading when Z = 0", and the off-axis angle quoted for the 20:06 exposure.
Uses the same fit as fit_original_files.py.
Usage: python code/path_predictions.py
"""
import contextlib
import io

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, PX, p, utc


def at(tt):
    """X/Z + i Y/Z on the fitted path, tt hours after the first sighting."""
    x0, y0, vx, vy, vz, a = p
    return (x0 + vx*tt + 1j*(y0 + vy*tt))/(1 + vz*tt - a*tt**2/2)


def pixel(s, tt):
    """Sky position -> pixel, undoing the drift and the lens distortion."""
    w0 = (s - DRIFT*tt)/PX
    w = w0
    for _ in range(40):
        w = w0/(1 - (.01252 - .00021j)*abs(w/400)**2)
    return 504.8 + w.real, 532.5 - w.imag


def clock(tt):
    s = round((utc[0] + tt)*3600)
    return "%02d:%02d:%02d" % (s//3600, s % 3600//60, s % 60)


gone = 22 + 18/60 + 20/3600 - utc[0]
print("predicted pixel at 22:18:20: (%.1f, %.1f); the last column is 1023" % pixel(at(gone), gone))
far = p[4]/p[5]
print("farthest point: %.2f Z0 at %s" % (1 + p[4]*far - p[5]*far**2/2, clock(far)))
zero = (p[4] - np.sqrt(p[4]**2 + 2*p[5]))/p[5]
print("Z = 0 at %s, %.4f Z0 to the side" % (clock(zero), abs(p[0] + p[2]*zero + 1j*(p[1] + p[3]*zero))))
heading = (p[2] + 1j*p[3])/(p[4] - p[5]*zero)
print("heading then: %.1f deg from the Sun, toward pixel (%.0f, %.0f)" % (np.degrees(np.arctan(abs(heading))), *pixel(heading, zero)))
start = 20 + 6/60 + 25.687/3600 - utc[0]                    # the 20:06 exposure
print("off axis during the shower exposure: %.1f to %.1f deg" % tuple(np.degrees(np.arctan(abs(at(u)))) for u in (start, start + 17.596/3600)))
