"""Where were the Moon, planets and SOHO? Checks the "not something else" table.

Usage: python code/geometry.py

Reads data/horizons.csv (values from JPL Horizons). SOHO's position comes from
the Moon's direction and distance as seen from SOHO; planet directions from
there use Astropy's built-in ephemeris.
"""
import csv
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent.parent
WHEN = Time("2026-12-15T21:00")


def where(body):
    return get_body_barycentric(body, WHEN).xyz.to(u.km).value


def angle(a, b):
    return np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))


with open(ROOT / "data" / "horizons.csv") as fh:
    rows = {r["target"]: r for r in csv.DictReader(fh)}
moon = rows["Moon"]
seen = SkyCoord(float(moon["ra_deg"]) * u.deg, float(moon["dec_deg"]) * u.deg).cartesian.xyz.value
soho = where("moon") - seen * float(moon["distance_km"])
print(f"SOHO to Earth: {np.linalg.norm(soho - where('earth')):,.0f} km")
print(f"Earth to Moon: {np.linalg.norm(where('moon') - where('earth')):,.0f} km")
print(f"Earth to Sun:  {np.linalg.norm(where('sun') - where('earth')):,.0f} km")
print("\nAngle from the Sun, seen from SOHO at 21:00 UTC")
for body in ("moon", "venus", "mercury"):
    print(f"  {body:8s} {angle(where(body) - soho, where('sun') - soho):6.2f} deg")
for name, r in rows.items():
    print(f"  {name:8s} {float(r['sun_angle_deg']):6.2f} deg (Horizons)")
