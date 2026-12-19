"""How wide is C3's working aperture, and how well is it focused? ("Aperture and focus" in the technical notes)

A near point is out of focus. Its disk is as wide as the aperture seen from that distance, so the aperture sets every distance
taken from blur. The 9.6 mm opening is not the working aperture: the Lyot stop behind it trims the beam.
Source: Brueckner and others (1995), Solar Physics 162, 357, https://doi.org/10.1007/BF00733434: Table V, Figure 16 and page 387.

Usage: python code/optics.py       The other scripts import APERTURE, APERTURES, TOLERANCE, disk and distance.
"""
import numpy as np

PX = np.radians(57.034/3600)                  # rad per px
PIXEL = .021                                  # mm
OPENING = 9.6                                 # mm, entrance aperture A1
FOCAL, F_NUMBER = 77.6, 9.3                   # Table V: effective focal length (mm) and effective f-number
PLACED = .050                                 # mm, how closely the detectors were placed at the focal plane (page 387)
APERTURE, APERTURES = 8.5, (8.3, 8.5, 8.7)    # mm, the value used and its range, from the two estimates printed below
TOLERANCE = round(PLACED/F_NUMBER/PIXEL, 2)   # px, blur of a distant point if the detector is off by that much

# Figure 16, a drawing to scale with traced rays. Places in px of the journal's scan at 216 px per inch, good to about 0.3 px.
SCALE = 149.0/100                             # px per mm, from the drawing's 100 mm bar
AXIAL = [(613.3, 626.2), (613.2, 626.2), (613.3, 626.3), (613.3, 626.2), (613.5, 626.3), (613.7, 626.7)]       # outer rays, at six heights
SLANTED = [(666.5, 679.5), (660.8, 674.0), (655.2, 668.2), (648.8, 661.2), (641.8, 654.0), (634.7, 647.5)]    # the same, 8 deg off axis
CONE = [(171, 18.3), (151, 17.7), (111, 11.7)]                                                                 # distance to the detector, width


def disk(distance, aperture=APERTURE, focus=0.):
    """Width (px) of the disk of a point at a distance (m). focus: disk of a distant star (px), positive if best focus is nearer than infinity."""
    return abs(aperture/1000/PX/distance - focus)


def distance(width, aperture=APERTURE, focus=0.):
    """Distance (m) of a point with this disk (px), measured with a point model that already holds the star's own disk."""
    return aperture/1000/PX/(np.hypot(np.maximum(width, 0), focus) + focus)


if __name__ == "__main__":
    print("TABLE V: %.1f mm at f/%.1f: %.1f mm across. With the full %.1f mm opening it would be f/%.1f" % (
        FOCAL, F_NUMBER, FOCAL/F_NUMBER, OPENING, FOCAL/OPENING))
    for name, rays, tilt in (("along the axis", AXIAL, 0), ("8 deg off axis", SLANTED, 8)):
        w = np.diff(rays).ravel()*np.cos(np.radians(tilt))/SCALE
        print("FIGURE 16, beam %s: %.2f mm across (scatter %.2f). The full opening would be %.1f px wide, these are %.1f" % (
            name, w.mean(), w.std(), OPENING*SCALE, w.mean()*SCALE))
    print("FIGURE 16, cone at the detector: f/" + ", f/".join("%.1f" % (a/b) for a, b in CONE))
    print("used: %.1f mm (%.1f to %.1f). Disk (px) = %.1f (%.1f to %.1f) / distance (m); %.1f with the full opening" % (
        APERTURE, APERTURES[0], APERTURES[-1], *(disk(1, a) for a in (APERTURE, APERTURES[0], APERTURES[-1], OPENING))))
    print("\nFOCUS: a detector %.3f mm out of place blurs a star by %.2f px, as if best focus were at %.0f m" % (
        PLACED, TOLERANCE, FOCAL**2/PLACED/1000))
    print("a star's disk of 1 px would mean best focus at %.0f m" % (disk(1)))
    print("at 3.7 m, a dozen feet, the disk is %.1f px wide" % disk(3.7))
