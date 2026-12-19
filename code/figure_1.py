"""Work out SOHO's path around L1 for Figure 1, and check it against the drawing in index.html.

The drawing shows the Sun-Earth line across the page and the plane of Earth's orbit, seen from the north.
Usage: python code/figure_1.py
Reads data/raw/ephemeris/horizons-soho-from-earth.txt
"""
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.interpolate import CubicSpline

from geometry import replies

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent.parent
KM_PER_UNIT, EARTH = 3500, (600, 380)         # drawing scale, and Earth's place in it
TILT = np.radians(23.4393)                    # Earth's equator against its orbit
TO_ORBIT = np.array([[1, 0, 0], [0, np.cos(TILT), np.sin(TILT)], [0, -np.sin(TILT), np.cos(TILT)]])


def to_drawing(ra, dec, km, when):
    """Place in the drawing of something seen from Earth's center."""
    ra, dec = np.radians([ra, dec])
    v = TO_ORBIT @ (km*np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]))
    sun = TO_ORBIT @ (get_body_barycentric("sun", when) - get_body_barycentric("earth", when)).xyz.to(u.km).value
    sunward = sun/np.linalg.norm(sun)
    north = np.array([0, 0, 1.]) - sunward[2]*sunward
    side = np.cross(north/np.linalg.norm(north), sunward)
    return EARTH[0] - v @ sunward/KM_PER_UNIT, EARTH[1] + v @ side/KM_PER_UNIT


if __name__ == "__main__":
    rows = replies("horizons-soho-from-earth")
    when = [Time(r[0]) for r in rows]
    points = np.array([to_drawing(*r[1:4], w) for r, w in zip(rows, when)])
    days = np.array([w.jd for w in when])
    curve = CubicSpline(days, points)(np.linspace(days[0], days[-1], 721)[::12])
    drawn = "M" + "L".join("%.1f %.1f" % tuple(q) for q in curve)
    print("SOHO's path, %s to %s, in the units of Figure 1:" % (rows[0][0], rows[-1][0]))
    print(drawn)
    print("\nSame as the path in index.html:", drawn in (ROOT / "index.html").read_text())
