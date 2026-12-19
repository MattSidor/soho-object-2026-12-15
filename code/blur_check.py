"""Does the fit of the longest streak's blur give the right answer? A check on trace_streaks.py ("Aperture and focus").

Draws the streak with a known blur, from points as sharp as the stars in star_sharpness.py, adds noise and measures it the same way.
Usage: python code/blur_check.py FOLDER_261215
"""
import sys

import numpy as np

from lasco import background, load
from trace_streaks import ENDS, across, blur, trace

FAR, NEAR, SHARP = 3.8, 6.8, 1.06             # px: blur at the two ends, width of a star at half maximum
rng = np.random.default_rng(1)


def ends_of(rows):
    v = np.array(rows)
    e = np.maximum(v[:, 2], .2)
    slope, middle = np.linalg.lstsq(np.vander(v[:, 0], 2)/e[:, None], v[:, 1]/e, rcond=None)[0]
    return middle - slope, middle + slope


def draw(co, fall, peak):
    """The streak without noise. fall: how fast the wings of a point fade."""
    _, _, _, (start, e, normal, length) = across(np.zeros((1024, 1024)), ENDS[2], co, 10)
    core = SHARP/2/np.sqrt(2**(1/fall) - 1)
    s = np.linspace(-.5, .5, 15)
    chord = np.sqrt(1 - (2*s)**2)                                  # a disk seen edge on
    chord /= chord.sum()
    out = np.zeros((1024, 1024))
    for t in np.arange(-1, 1, 1/length):
        x, y = start + (t + 1)*length/2*e + np.polyval(co, t)*normal
        yy, xx = np.mgrid[int(y)-12:int(y)+14, int(x)-12:int(x)+14]
        width = FAR + (NEAR - FAR)*(t + 1)/2
        out[yy, xx] += sum(w*(1 + ((xx - x - v*width*normal[0])**2 + (yy - y - v*width*normal[1])**2)/core**2)**-fall for v, w in zip(s, chord))
    return out/np.median(out[out > .3*out.max()])*peak


if __name__ == "__main__":
    image = load(sys.argv[1], 33898441)[0] - background(sys.argv[1], [33898433, 33898434, 33898435, *range(33898437, 33898441),
                                                                  *range(33898442, 33898446)])
    co = trace(image, 2)["co"]
    peak = np.median(across(image, ENDS[2], co, 10)[2][:, 18:23])
    part = image[60:440, 150:400]
    noise = 1.4826*np.median(abs(part - np.median(part)))
    print("streak 2: %.0f counts at its middle, noise %.0f per pixel. Blur measured: %.2f to %.2f px" % (peak, noise, *ends_of(blur(image, 2, co))))
    print("drawn with %.1f to %.1f px, a difference of %.1f:" % (FAR, NEAR, NEAR - FAR))
    for fall in (2.5, 5):
        clean = draw(co, fall, peak)
        got = np.array([ends_of(blur(clean + rng.normal(0, noise, clean.shape), 2, co)) for _ in range(40)])
        d = got[:, 1] - got[:, 0]
        print("points fading as r^-%d: measured %.2f to %.2f px, a difference of %.2f, scatter %.2f" % (2*fall, *got.mean(0), d.mean(), d.std()))
