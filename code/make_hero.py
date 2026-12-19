"""Draw the picture at the top of the page: the nine sightings overlaid on one image, with the fitted path on top.

Usage: python code/make_hero.py   (needs ffmpeg)
Takes the video frames from assets/soho-timelapse.mp4 and the fitted path from fit_original_files.py
Writes assets/hero-composite.jpg
"""
import contextlib
import io
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, PX, p, t, x, y

ASSETS = Path(__file__).resolve().parent.parent / "assets"
START = 20 + 18/60 + 20.7/3600               # first sighting, hours UTC
CROP = (400, 1024, 380, 1004)                # x0, x1, y0, y1 in pixels: the Sun's edge and the whole path


def seen_frames():
    """The nine frames of the clip that hold the object (frames 19 to 27, counted from 0)."""
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(ASSETS / "soho-timelapse.mp4"), "-vsync", "0", "-f", "rawvideo",
                          "-pix_fmt", "rgb24", "-"], capture_output=True, check=True, stdin=subprocess.DEVNULL).stdout
    return np.frombuffer(raw, np.uint8).reshape(-1, 1024, 1024, 3)[19:28]


def to_px(sky):
    """Direction from the Sun (X/Z + i Y/Z) to pixels."""
    w = s = np.atleast_1d(sky)/PX
    for _ in range(40):
        w = s/(1 - (.01252 - .00021j)*abs(w/400)**2)
    return 504.8 + w.real, 532.5 - w.imag


depth = lambda u: 1 + p[4]*u - p[5]*u**2/2
side = lambda u: p[0] + p[2]*u + 1j*(p[1] + p[3]*u)
x0, x1, y0, y1 = CROP

fig = plt.figure(figsize=(6.24, 6.24), dpi=200)
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(np.max(seen_frames(), axis=0), interpolation="nearest")
tt = np.linspace(0, 22 + 17/60 - START, 500)
ax.plot(*to_px(side(tt)/depth(tt) - DRIFT*tt), color="#ffb000", lw=3)
ax.plot(x, y, "o", mfc="none", mec="white", ms=11, mew=2)
for k, name, offset in ((0, "20:18", (0, -26)), (1, "20:30", (-44, 20)), (8, "22:06", (-5, -26))):
    ax.annotate(name, (x[k], y[k]), xytext=offset, textcoords="offset points", color="white", ha="center", va="center", size=13, weight="bold")
ax.set(xlim=(x0, x1), ylim=(y1, y0))
ax.axis("off")
fig.savefig(ASSETS / "hero-composite.jpg", pil_kwargs=dict(quality=88))
