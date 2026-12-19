"""How rare are showers like the one at 20:06? Finds streaks in every frame of the source video.

A shower is four or more streaks within 15 degrees of a common direction. The same search was run on
493 images of the SOHO archive, 8 to 12 December 2026. Its results are in data/archive-streaks.csv.
Usage: python code/shower_rate.py   (needs ffmpeg and 450 MB of memory; takes a minute)
Reads data/raw/video/SOHO.mp4 and data/archive-streaks.csv
"""
import csv
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.stats import beta

DATA = Path(__file__).resolve().parent.parent / "data"
yy, xx = np.mgrid[:1024, :1024]
r = np.hypot(xx - 505.5, yy - 530.3)
VIEW = (r > 110) & (r < 510) & ~((yy > 975) & (xx < 420))                # inside the round view, without the time stamp
NEAR = np.maximum(ndi.uniform_filter(VIEW.astype(np.float32), 31, mode="mirror"), .05)
CLOSE = np.ones((5, 5), bool)
CLOSE[[0, 0, 0, 0, 4, 4, 4, 4], [0, 1, 3, 4, 0, 1, 3, 4]] = False


def find_streaks(frames, f):
    """x, y, length, width (px) and angle (degrees) of each thin, straight feature that the frames around do not have."""
    others = [i for i in range(max(0, f - 4), min(len(frames), f + 5)) if i != f]
    diff = np.where(VIEW, frames[f].astype(np.float32) - np.median(frames[others], axis=0).astype(np.float32), 0)
    noise = ndi.uniform_filter(np.minimum(abs(diff), 30), 31, mode="mirror")/NEAR
    mask = VIEW & (ndi.gaussian_filter(diff, .8, mode="mirror", radius=3) > np.maximum(12, 2.6*noise))
    labels, n = ndi.label(ndi.binary_closing(np.pad(mask, 4), CLOSE)[4:-4, 4:-4], np.ones((3, 3)))
    out = []
    for k, box in enumerate(ndi.find_objects(labels), 1):
        y, x = np.nonzero(labels[box] == k)
        if len(x) < 20 or max(np.ptp(x), np.ptp(y)) < 17:
            continue
        (small, large), v = np.linalg.eigh(np.cov(x, y))
        length, width = np.sqrt(12*large), np.sqrt(12*max(small, .08))
        angle = np.degrees(np.arctan2(v[1, 1], v[0, 1])) % 180
        if length >= 20 and length/width >= 6 and 8 < angle < 172:
            out.append((box[1].start + x.mean(), box[0].start + y.mean(), length, width, angle))
    return out


def largest_group(streaks):
    """Most streaks within 15 degrees of one of them."""
    angles = np.array([s[4] for s in streaks])
    turn = abs(angles[:, None] - angles)
    return int((np.minimum(turn, 180 - turn) <= 15).sum(1).max()) if len(angles) else 0


def count(name, images):
    """images: {name: streaks}"""
    thin = {k: [s for s in v if s[3] < 15] for k, v in images.items()}
    groups = {k: largest_group(v) for k, v in thin.items()}
    print("\n%s: %d frames" % (name, len(images)))
    print("  frames by size of the largest group:", dict(sorted(Counter(groups.values()).items())))
    for least in (40, 60):
        print("  frames with a streak of %d px or more: %d" % (least, sum(any(s[2] >= least for s in v) for v in thin.values())))
    for k, g in groups.items():
        if g >= 3:
            print("  %s: %d streaks in one direction, longest %.0f px" % (k, g, max(s[2] for s in thin[k])))


if __name__ == "__main__":
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(DATA / "raw" / "video" / "SOHO.mp4"), "-vf", "format=gray", "-vsync", "0",
                          "-f", "rawvideo", "-pix_fmt", "gray", "-"], capture_output=True, check=True, stdin=subprocess.DEVNULL).stdout
    frames = np.frombuffer(raw, np.uint8).reshape(-1, 1024, 1024)
    video = {"frame %d" % f: [s for s in find_streaks(frames, f) if not (s[1] > 940 and s[0] < 480)] for f in range(len(frames))}
    archive = {}
    for row in csv.DictReader(open(DATA / "archive-streaks.csv")):
        streaks = archive.setdefault(row["image"], [])
        if row["x_px"]:
            streaks.append([float(row[c]) for c in ("x_px", "y_px", "length_px", "width_px", "angle_deg")])
    count("Source video, 13 to 17 December (frame 257 is 15 December 20:06)", video)
    count("SOHO image archive, 8 to 12 December", archive)
    n = len(video) + len(archive)
    rate = np.array([1/n, beta.ppf(.025, 1, n), beta.ppf(.975, 2, n - 1)])
    print("\n1 shower of four or more in %d frames: %.2f%% (95%% range %.3f to %.2f%%)" % (n, *100*rate))
    chance = 100*(1 - (1 - rate)**3)
    print("Chance of one within a frame of an unrelated event: %.1f%%, upper limit %.1f%%" % (chance[0], chance[2]))
