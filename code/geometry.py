"""Where were the Moon, planets and other spacecraft, seen from SOHO? For "Why it is not something else".

Usage: python code/geometry.py

Reads the JPL Horizons replies in data/raw/ephemeris and writes data/horizons.csv (values at 21:00 UTC).
SOHO's own position comes from the Moon's direction and distance as seen from SOHO. The angles of
the Moon, Venus and Mercury are then worked out again with Astropy's built-in ephemeris, as a check.
"""
import csv
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
DATA = Path(__file__).resolve().parent.parent / "data"
TARGETS = ["Moon", "Venus", "ACE", "Wind", "DSCOVR", "IMAP", "Mercury"]
WHEN = Time("2026-12-15T21:00")


def replies(name):
    """Rows of a Horizons table: date, then the numbers. Distances are in km, angles in degrees."""
    text = (DATA / "raw" / "ephemeris" / (name + ".txt")).read_text()
    out = []
    for line in text.split("$$SOE\n")[1].split("$$EOE")[0].splitlines():
        day, clock, *rest = line.split()
        year, month, date = day.split("-")
        month = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split().index(month) + 1
        out.append(["%s-%02d-%s %s" % (year, month, date, clock)] + [float(v) for v in rest if v not in ("n.a.", "/T", "/L")])
    return out


def where(body):
    return get_body_barycentric(body, WHEN).xyz.to(u.km).value


def angle(a, b):
    return np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))


if __name__ == "__main__":
    seen = {}
    for target in TARGETS:
        row = next(r for r in replies("horizons-%s-from-soho" % target.lower()) if r[0].endswith("21:00"))
        seen[target] = row[1], row[2], row[-3], row[-1]          # RA, Dec, distance, angle from the Sun
    with open(DATA / "horizons.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["target", "ra_deg", "dec_deg", "distance_km", "sun_angle_deg"])
        w.writerows([k, "%.5f" % v[0], "%.5f" % v[1], "%.0f" % v[2], "%.4f" % v[3]] for k, v in seen.items() if k != "Mercury")

    ra, dec, distance, _ = seen["Moon"]
    soho = where("moon") - distance*SkyCoord(ra*u.deg, dec*u.deg).cartesian.xyz.value
    print(f"SOHO to Earth: {np.linalg.norm(soho - where('earth')):,.0f} km")
    print(f"Earth to Moon: {np.linalg.norm(where('moon') - where('earth')):,.0f} km")
    print(f"Earth to Sun:  {np.linalg.norm(where('sun') - where('earth')):,.0f} km")
    print("\nAngle from the Sun, seen from SOHO at 21:00 UTC (degrees)")
    for target, v in seen.items():
        check = f"{angle(where(target.lower()) - soho, where('sun') - soho):8.2f} with Astropy" if target in ("Moon", "Venus", "Mercury") else ""
        print(f"  {target:8s} {v[3]:6.2f} {check}")
