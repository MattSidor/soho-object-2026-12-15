"""List the raw LASCO files with their header values, source address and SHA-256 checksum.

Usage: python code/raw_manifest.py
Writes data/raw/lasco-manifest.csv and data/raw/SHA256SUMS
"""
import csv
import hashlib
from pathlib import Path

from astropy.io import fits

RAW = Path(__file__).resolve().parent.parent / "data" / "raw"
SOURCE = "https://umbra.nascom.nasa.gov/pub/lasco/lastimage/level_05/%s/%s/%s"

checksum = {f: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(RAW.rglob("*"))
            if f.is_file() and f.suffix in (".fts", ".mp4", ".csv", ".txt") and f.name != "lasco-manifest.csv"}
(RAW / "SHA256SUMS").write_text("".join("%s  %s\n" % (c, f.relative_to(RAW).as_posix()) for f, c in checksum.items()))
with open(RAW / "lasco-manifest.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow("camera folder file date_obs exposure_start_utc exposure_s filter width_px height_px sha256 source_url".split())
    for f, c in checksum.items():
        if f.suffix == ".fts":
            h = fits.getheader(f, ignore_missing_end=True)
            camera = f.parent.parent.name[-2:]
            w.writerow([camera, f.parent.name, f.name, h["DATE-OBS"].replace("/", "-"), h["TIME-OBS"], h["EXPTIME"], h["FILTER"].strip(),
                        h["NAXIS1"], h["NAXIS2"], c, SOURCE % (f.parent.name, camera, f.name)])
