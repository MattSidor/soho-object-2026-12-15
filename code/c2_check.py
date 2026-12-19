"""Look for the object in SOHO's other camera, C2: list the brightest sources in every frame.

A star stays in step with its neighbors from frame to frame. A cosmic ray or dust streak shows once.
Usage: python code/c2_check.py FOLDER_261215   (C2 level-0.5 files)
"""
import sys

import numpy as np
from scipy.ndimage import maximum_filter

from lasco import load

FRAMES = [*range(23909928, 23909938), *range(23909940, 23909953)]         # all full-size frames, 19:00 to 23:37
EXPOSURE, FAINTEST = 25.1, 400                # every frame is scaled to this exposure (s); least peak, counts

if __name__ == "__main__":
    frames = [load(sys.argv[1], n) for n in FRAMES]
    scaled = np.array([image*EXPOSURE/exposure for image, _, exposure in frames])
    scaled -= np.median(scaled, axis=0)
    print("time      peaks   brightest seven, by peak and extent: x, y (px), peak counts, pixels above 30% of it")
    for image, (_, hour, exposure) in zip(scaled, frames):
        start = hour - exposure/7200
        peaks = (image == maximum_filter(image, 7)) & (image >= FAINTEST)
        found = []
        for y, x in np.argwhere(peaks[8:1016, 8:1016]) + 8:
            found.append((x, y, round(image[y, x]), (image[y-2:y+3, x-2:x+3] > .3*image[y, x]).sum()))
        found.sort(key=lambda s: -s[2]*s[3])
        print("%02d:%02d:%02d  %3d    " % (start, start*60 % 60, start*3600 % 60, len(found)),
              "; ".join("%d %d %d %d" % s for s in found[:7]))
