"""Read LASCO C2 and C3 level-0.5 files. Frames are turned to match the video: top-left pixel = (0, 0).

Get the files from https://umbra.nascom.nasa.gov/pub/lasco/lastimage/level_05/
"""
from pathlib import Path

import numpy as np
from astropy.io import fits


def load(folder, number):
    """Counts above the detector offset, mid-exposure time in hours UTC, exposure in seconds."""
    with fits.open(Path(folder) / ("%d.fts" % number), ignore_missing_end=True) as f:
        h, data = f[0].header, f[0].data.astype(float)
    hh, mm, ss = map(float, h["TIME-OBS"].split(":"))
    return data[:, ::-1] - h["OFFSET"], hh + mm/60 + (ss + h["EXPTIME"]/2)/3600, h["EXPTIME"]


def background(folder, numbers):
    return np.median([load(folder, n)[0] for n in numbers], axis=0)
