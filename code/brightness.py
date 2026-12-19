"""Fit the fading with distance and angle, and size a solid grain ("Brightness check", "Size and material").

Usage: python code/brightness.py
"""
import contextlib
import io
from math import pi

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import ERR, PX, fit, p, sky, t, x, y

mag = np.array([-2.62, -1.47, -.76, .24, .63, .88, 1.17, 1.41, 1.68])
angle = np.degrees(np.arctan(np.abs(sky(x, y) - sky(504.8, 532.5))))    # from the Sun
MAG = .4*np.log(10)                                                       # magnitudes -> ln(brightness)
SIGMA = 0.03                                                              # magnitude error per point
light = -MAG*mag
far = lambda p: np.log(1 + p[4]*t - p[5]*t**2/2)
lnz, lna = far(p), np.log(angle/angle[0])


def law(name, columns, fixed=0.):
    A = np.c_[tuple([np.ones(9)] + columns)]
    c = np.linalg.lstsq(A, light - fixed, rcond=None)[0]
    r = (light - fixed - A @ c)/MAG
    cov = np.linalg.inv(A.T @ A)*(SIGMA*MAG)**2
    print("%-38s chi2 %6.1f on %d, scatter %.3f mag, exponents %s +- %s" % (
        name, (r**2).sum()/SIGMA**2, 9 - A.shape[1], np.sqrt((r**2).sum()/(9 - A.shape[1])),
        c[1:].round(2), np.sqrt(np.diag(cov))[1:].round(3)))
    return c, cov


print("fade %.0f-fold, distance ratio %.2f, distance alone %.0f-fold" % (
    np.exp(light[0] - light[-1]), np.exp(lnz[-1]), np.exp(2*lnz[-1])))
c, cov = law("distance and angle", [lnz, lna])
print("   correlation of the two exponents %.2f" % (cov[1, 2]/np.sqrt(cov[1, 1]*cov[2, 2])))
law("distance alone, inverse square", [], -2*lnz)
law("distance alone, any power", [lnz])
law("inverse square, angle free", [lna], -2*lnz)
law("inverse square, angle to the -3", [], -2*lnz - 3*lna)

rng = np.random.default_rng(2)                       # add the path's own uncertainty
runs = []
for _ in range(1000):
    q, _ = fit(sky(x + rng.normal(0, ERR[0], 9), y + rng.normal(0, ERR[1], 9),
                   504.8 + rng.normal(), 532.5 + rng.normal()))
    A = np.c_[np.ones(9), far(q), lna]
    runs.append(np.linalg.lstsq(A, light + rng.normal(0, SIGMA*MAG, 9), rcond=None)[0][1:])
print("   errors with the path's uncertainty", np.std(runs, 0).round(2))

# A solid opaque ball that matches the push and, by diffraction alone, the brightness at 20:18
P = 1361/299792458/.9757**2
flux = 10**(-.4*(mag[0] + 26.76 - 5*np.log10(.9757)))                      # relative to direct sunlight
width = lambda z: flux*4*pi**2*np.radians(angle[0])**3*z**2/.6e-6         # meters
print("\nsolid grain: density, C_R, distance (m), width (mm), area per mass (m2/kg)")
for factor in (1, 1/3, 3):
    for rho in (1400, 2700):
        for cr in (1.3, 1, 2):
            z = (1.5*cr*P/(p[5]/3600**2)/rho/(factor*width(1)))**(1/3)
            d = factor*width(z)
            if factor == 1 or cr == 1.3:
                print("  %d  %.1f  %5.1f  %.1f  %.2f%s" % (rho, cr, z, d*1e3, 1.5/rho/d, "" if factor == 1 else "  (width x %.2f)" % factor))
w = np.exp(light + 2*lnz + 3*lna)
print("width implied by diffraction at each sighting, 20:18 = 1:", (w/w[0]).round(2))

print("\nFOR EACH DISTANCE AT 20:18: push (m/s2), A/m for C_R 1.3 (and 2 to 1), departure speed (m/s), farthest distance (m), width (mm) if opaque, if 30% of light passes")
push, speed = p[5]/3600**2, np.sqrt(p[4]**2 + 2*p[5])/3600                # per meter of Z0
top = 1 + p[4]**2/(2*p[5])
for z in (6, 13, 38, 79, 170):
    through = 2*z*np.sqrt(flux/.3)                                        # spread evenly in angle, as from a matte sheet
    print("%4d  %.1e  %.2f (%.2f to %.2f)  %.3f  %4.0f  %.2f  %.2f" % (
        z, push*z, push*z/1.3/P, push*z/2/P, push*z/P, speed*z, top*z, width(z)*1e3, through*1e3))

# Films are flat sheets: the average over tumbling is half the flat-on area. The sources of the other samples give that average already
print("\nMATERIALS: A/m averaged over tumbling (m2/kg), and the distance at 20:18 that it needs (m) for C_R 1.3 (and 1 to 2)")
for name, ratio in (("film, 0.3 mil", 91/2), ("film, 1 mil", 28/2), ("film, 2 mil", 14/2), ("blanket, interior layer", 10.86), ("blanket, space-facing layer", 5.43),
                    ("blanket, spacecraft-facing layer", 4.15), ("blanket, intact", 2.10), ("paint, 0.1 mm", 2.04), ("paint, 0.2 mm", 1.04)):
    print("%-33s %5.2f  %5.0f (%.0f to %.0f)" % (name, ratio, *(ratio*cr*P/push for cr in (1.3, 1, 2))))
