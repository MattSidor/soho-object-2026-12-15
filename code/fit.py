"""Fit the trajectory and test alternatives (earlier, video-based analysis).

Usage: python code/fit.py

Reads data/positions.csv. Writes data/fit-results.json.

Model: the camera is at the origin, X right, Y up, Z toward the Sun. Lengths
are in units of Z0, the object's Z distance at 20:18. Time is in hours.
    X/Z = (x0 + vx t) / (1 + vz t - a t^2 / 2), and the same for Y/Z.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent.parent
SUN = np.array([505.4789, 530.3493])
DEG_PER_PX = 56 / 3600
PRESSURE = 1361 / 2.998e8 / 0.99 ** 2   # sunlight pressure near L1, N/m^2
C_R = 1.3                               # assumed reflectivity factor
SEED = 1

with open(ROOT / "data" / "positions.csv") as fh:
    ROWS = list(csv.DictReader(fh))
TIMES = [r["time_utc"] for r in ROWS]
PIX = np.array([[float(r["x_px"]), float(r["y_px"])] for r in ROWS])
MINUTES = np.array([int(s[:2]) * 60 + int(s[3:]) for s in TIMES], float)
T = (MINUTES - MINUTES[0]) / 60


def tangents(scale=DEG_PER_PX):
    q = np.tan(np.radians((PIX - SUN) * scale))
    q[:, 1] *= -1
    return q


OBS = tangents()
PX = 1 / np.tan(np.radians(DEG_PER_PX))     # pixels per unit tangent


def path(p, t):
    """p = x0, vx, y0, vy, vz, a and optionally sideways ax, ay."""
    ax, ay = (p[6], p[7]) if len(p) == 8 else (0, 0)
    z = 1 + p[4] * t - p[5] * t * t / 2
    return np.c_[(p[0] + p[1] * t + ax * t * t / 2) / z,
                 (p[2] + p[3] * t + ay * t * t / 2) / z]


def fit(start, obs=OBS, t=T, shape=lambda p: p):
    return least_squares(lambda p: (path(shape(p), t) - obs).ravel() * PX,
                         start, x_scale="jac", max_nfev=20000)


def rms(result, n=len(T)):
    return float(np.sqrt(2 * result.cost / n))


def zero_time(p):
    """Latest time before 20:18 at which Z = 0, in hours."""
    roots = np.roots([-p[5] / 2, p[4], 1])
    roots = roots[(abs(roots.imag) < 1e-9) & (roots.real < 0)].real
    return roots.max() if len(roots) else np.nan


def clock(h):
    m = MINUTES[0] + h * 60
    return f"{int(m // 60):02d}:{m % 60:04.1f}"


def best_of(starts, shape):
    return min((fit(s, shape=shape) for s in starts), key=lambda r: r.cost)


def main():
    rng = np.random.default_rng(SEED)
    out = {}
    start = [OBS[0, 0], 0.36, OBS[0, 1], -0.03, 4.5, 2.2]
    best = fit(start)
    p = best.x
    t0 = zero_time(p)
    out["best_fit"] = dict(zip(["x0", "vx", "y0", "vy", "vz", "a"], p.round(4).tolist()))
    out["rms_px"] = {"with_push": round(rms(best), 2)}

    none = best_of([np.r_[OBS[0, 0], rng.normal(0, .03), OBS[0, 1], rng.normal(0, .03),
                          rng.uniform(-.3, 5)] for _ in range(150)],
                   lambda q: np.r_[q, 0])
    side = best_of([np.r_[OBS[0, 0], rng.normal(0, .1), OBS[0, 1], rng.normal(0, .1),
                          rng.uniform(0, 5), rng.normal(0, .1, 2)] for _ in range(150)],
                   lambda q: np.r_[q[:5], 0, q[5:]])
    free = fit(np.r_[p, 0, 0])
    angle = lambda q: float(np.degrees(np.arctan2(np.hypot(q[6], q[7]), q[5])))
    out["rms_px"].update(no_push=round(rms(none), 2), sideways_only=round(rms(side), 2),
                         any_direction=round(rms(free), 2))
    tilt = [angle(q) for q in (fit(free.x, OBS + rng.normal(0, 1 / PX, OBS.shape)).x
                               for _ in range(800)) if q[5] > 0]
    out["push_vs_antisunward_deg"] = {"best": round(angle(free.x), 2),
                                      "95th_percentile_1px_noise": round(float(np.percentile(tilt, 95)), 2)}

    dep = {"best": clock(t0)}
    for noise in (0.7, 1.5):
        z = [zero_time(fit(p, OBS + rng.normal(0, noise / PX, OBS.shape)).x) for _ in range(600)]
        dep[f"95pct_{noise}px_noise"] = [clock(v) for v in np.nanpercentile(z, [2.5, 97.5])]
    z = [zero_time(fit(p, OBS + rng.normal(0, .5 / PX, OBS.shape),
                       T + rng.uniform(-.5, .5, len(T)) / 60).x) for _ in range(400)]
    dep["95pct_half_minute_timing"] = [clock(v) for v in np.nanpercentile(z, [2.5, 97.5])]
    for k in (1, 2):
        dep[f"without_first_{k}"] = clock(zero_time(fit(p, OBS[k:], T[k:]).x))
    for arcsec in (55, 57):
        dep[f"scale_{arcsec}_arcsec"] = clock(zero_time(fit(p, tangents(arcsec / 3600)).x))
    out["departure_time_utc"] = dep

    offset = float(np.hypot(p[0] + p[1] * t0, p[2] + p[3] * t0))
    far = 1 + p[4] ** 2 / 2 / p[5]
    q = path(p, np.array([2.0]))[0] * [1, -1]
    out["sideways_offset_at_departure_Z0"] = round(offset, 3)
    out["farthest"] = {"distance_Z0": round(far, 2), "time_utc": clock(p[4] / p[5])}
    out["predicted_22:18_px"] = [round(float(v), 0) for v in SUN + np.degrees(np.arctan(q)) / DEG_PER_PX]
    out["distance_ratio_22:06_to_20:18"] = round(float(1 + p[4] * T[-1] - p[5] * T[-1] ** 2 / 2), 2)

    out["scale"] = []
    for z0 in (10, 35, 170):
        acc = p[5] * z0 / 3600 ** 2
        out["scale"].append({"Z0_m": z0, "acceleration_m_s2": float(f"{acc:.2g}"),
                             "area_to_mass_m2_kg": round(acc / PRESSURE / C_R, 1),
                             "departure_speed_m_s": round((p[4] - p[5] * t0) * z0 / 3600, 2),
                             "farthest_m": round(z0 * far)})
    out["push_needed_m_s2"] = {name: float(f"{p[5] * d / 3600 ** 2:.2g}") for name, d in
                               [("35 m", 35), ("40 km", 4e4), ("ACE, 475,000 km", 4.75e8), ("Sun, 1 au", 1.496e11)]}

    (ROOT / "data" / "fit-results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
