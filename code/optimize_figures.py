"""Shrink the figure PNGs without changing any pixel, and write a lossless WebP beside each.

index.html serves the WebP and falls back to the PNG. Run after make_figures.py.
"""
from pathlib import Path

from PIL import Image

for png in sorted(Path(__file__).resolve().parent.parent.joinpath("assets").glob("figure-[0-9]-*.png")):
    im = Image.open(png)
    if im.mode == "RGBA" and im.getchannel("A").getextrema() == (255, 255):
        im = im.convert("RGB")  # the alpha channel is fully opaque
    im.save(png, optimize=True)
    im.save(png.with_suffix(".webp"), lossless=True, quality=100, method=6)
