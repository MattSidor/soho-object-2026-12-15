"""Measure the object's position in each video frame.

Usage: python code/measure.py [path/to/video.mp4]

Needs ffmpeg on the PATH. Writes data/positions.csv, assets/track-composite.png
(the nine frames overlaid) used by fit.py to draw Figure 3.

Without a path it uses assets/soho-timelapse.mp4, the clip used for the report:
35 frames of 1024 x 1024 pixels, 16:30 to 23:54 UTC on 15 December 2026.
"""
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
SUN = (505.4789, 530.3493)      # centre of the white circle, pixels
DEG_PER_PX = 56 / 3600          # LASCO C3 plate scale in these frames

# Frame number in the clip: (time, approximate x, approximate y)
SIGHTINGS = {
    19: ("20:18", 842, 649), 20: ("20:30", 828, 607), 21: ("20:42", 834, 595),
    22: ("21:06", 861, 586), 23: ("21:18", 881, 585), 24: ("21:30", 902, 585),
    25: ("21:42", 927, 587), 26: ("21:54", 955, 588), 27: ("22:06", 990, 591),
}


def load_frames(video):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["ffmpeg", "-v", "error", "-i", str(video), "-vsync", "0",
                        f"{tmp}/f%03d.png"], check=True)
        return np.stack([np.array(Image.open(f).convert("RGB"))
                         for f in sorted(Path(tmp).glob("*.png"))])


def centroid(grey, i, gx, gy, half=14):
    """Centre of the bright core after subtracting the median of other frames."""
    others = [j for j in range(len(grey)) if abs(j - i) > 3]
    diff = grey[i] - np.median(grey[others], axis=0)
    yy, xx = np.mgrid[gy - half:gy + half + 1, gx - half:gx + half + 1]
    xx = np.clip(xx, 0, 1023)
    mask = diff[yy, xx] > 60
    labels, n = ndi.label(mask)
    biggest = 1 + int(np.argmax(ndi.sum(mask, labels, range(1, n + 1))))
    mask = labels == biggest
    height = mask.sum(0)                       # ignore the thin bleed line
    core = height >= max(2, 0.4 * height.max())
    return xx[0][core].mean(), (yy * mask)[:, core].sum() / mask[:, core].sum()


def main(video):
    frames = load_frames(video)
    if frames.shape[:3] != (35, 1024, 1024):
        sys.exit(f"Expected 35 frames of 1024 x 1024, got {frames.shape[:3]}")
    grey = frames.astype(np.float32).mean(3)
    with open(ROOT / "data" / "positions.csv", "w", newline="") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(["time_utc", "x_px", "y_px", "angle_from_sun_deg"])
        for i, (time, gx, gy) in SIGHTINGS.items():
            x, y = centroid(grey, i, gx, gy)
            angle = np.hypot(x - SUN[0], y - SUN[1]) * DEG_PER_PX
            out.writerow([time, f"{x:.2f}", f"{y:.2f}", f"{angle:.2f}"])
            print(time, f"{x:.1f}", f"{y:.1f}", f"{angle:.2f}")
    composite = frames[19:28].max(axis=0)
    Image.fromarray(composite[480:1000, 680:1024]).save(ROOT / "assets" / "track-composite.png")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        sys.exit(__doc__)
    main(sys.argv[1] if len(sys.argv) == 2 else ROOT / "assets" / "soho-timelapse.mp4")
