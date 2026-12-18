"""Draw Figures 3b, 5 and 7. Figure 3a is kept from the existing image.

Usage: python code/make_figures.py
"""
import contextlib
import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

with contextlib.redirect_stdout(io.StringIO()):
    from brightness import SIGMA, angle, c, far, light, lnz, mag
    from fit_original_files import p, t

ASSETS = Path(__file__).resolve().parent.parent / "assets"
ORANGE, GRAY = "#b85c00", "#5f5f5f"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
START = 20 + 18/60 + 20.7/3600               # first sighting, hours UTC
hours = lambda h, m, s=0: h + m/60 + s/3600
clock = lambda h: "%02d:%02d" % (int(h + 1e-6), round((h % 1)*60) % 60)


def ticks(axis, values):
    axis.set_xticks(values)
    axis.set_xticklabels([clock(v) for v in values])
    axis.set_xlabel("15 December 2026 (UTC)")


# Figure 3b: distance along the path
old = Image.open(ASSETS / "figure-3-track.png").convert("RGB")
fig = plt.figure(figsize=(old.width/200, old.height/200), dpi=200)
plt.rcParams["font.size"] = 9.5
ax = fig.add_axes([874/1568, 1 - 608/720, 560/1568, 541/720])
zero = min(r.real for r in np.roots([-p[5]/2, p[4], 1]) if abs(r.imag) < 1e-9)
tt = np.linspace(zero, hours(22, 30) - START, 400)
ax.axvspan(hours(19, 59), hours(20, 7), color="#e2e2e2", lw=0)
ax.axvline(hours(20, 6, 35), color="#7a7a7a", lw=.8)
ax.plot(tt + START, 1 + p[4]*tt - p[5]*tt**2/2, color=ORANGE, lw=2)
ax.plot(t + START, np.exp(far(p)), "o", mfc="white", mec="black", mew=1.5, ms=6.5)
ax.text(hours(20, 11), 6.55, "debris shower, 20:06", color=GRAY, size=9, va="center")
ax.text(hours(20, 11), 6.02, "gray: could have left", color=GRAY, size=9, va="center")
ax.text(hours(20, 11), 5.62, "19:59 to 20:07", color=GRAY, size=9, va="center")
ax.annotate("simplest path reaches\nthe camera at 20:05:53", (hours(20, 7), .02), (hours(20, 29), .35), size=9, va="center",
            arrowprops=dict(arrowstyle="-", lw=.9))
ax.set(xlim=(hours(19, 55.5), hours(22, 36)), ylim=(-.25, 6.9), yticks=range(7))
ax.set_ylabel("Distance (20:18 distance = 1)", size=10)
ticks(ax, [20, 20.5, 21, 21.5, 22, 22.5])
ax.xaxis.label.set_size(10)
ax.tick_params(labelsize=8.5)
ax.set_title("Traced back, it left at about 20:06", loc="left", size=10.5, pad=6)
fig.text(785/1568, 1 - 48/720, "b", weight="bold", size=11)
meters = ax.twinx()
meters.spines["right"].set_visible(True)
meters.set_ylim(*(37.52*v for v in ax.get_ylim()))
meters.set_yticks(range(0, 251, 50))
meters.set_ylabel("Meters, if 1 m² per kg", size=10)
meters.tick_params(labelsize=8.5)
fig.canvas.draw()
new = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
new.paste(old.crop((0, 0, 760, old.height)), (0, 0))
new.save(ASSETS / "figure-3-track.png", optimize=True)
plt.close(fig)

# Figure 5: brightness
fig, (ax, low) = plt.subplots(2, 1, figsize=(1333/200, 1050/200), dpi=200, sharex=True, height_ratios=[3.4, 1],
                              gridspec_kw=dict(hspace=.12, left=.113, right=.979, top=.935, bottom=.105))
tt = np.linspace(0, t[-1], 300)
lz = np.log(1 + p[4]*tt - p[5]*tt**2/2)
s = (p[0] + p[2]*tt + 1j*(p[1] + p[3]*tt))/np.exp(lz) - (-7.365e-4 + 1.6e-6j)*tt
la = np.log(np.degrees(np.arctan(abs(s)))/angle[0])
to_mag = -1/(.4*np.log(10))
alone = np.mean(light + 2*lnz)
ax.plot(tt + START, to_mag*(alone - 2*lz), "--", color=GRAY, lw=1.6)
ax.plot(tt + START, to_mag*(c[0] + c[1]*lz + c[2]*la), color=ORANGE, lw=2.4)
ax.plot(t + START, mag, "o", mfc="white", mec="black", mew=1.5, ms=7)
ax.text(hours(20, 55), .95, "distance and angle\nfrom the Sun", color="#a04c00", ha="right", va="center")
ax.text(hours(22, 7), .55, "distance alone", color=GRAY, ha="right")
ax.set(ylim=(1.95, -2.9), yticks=[-2, -1, 0, 1], ylabel="Magnitude (brighter is up)")
ax.set_title("Distance alone does not explain the fading", loc="left", size=11)
ax.tick_params(labelsize=8.5)
low.axhline(0, color=ORANGE, lw=2)
low.plot(t + START, mag - to_mag*(alone - 2*lnz), "s", color=GRAY, ms=4.5)
low.errorbar(t + START, mag - to_mag*(c[0] + c[1]*lnz + c[2]*np.log(angle/angle[0])), SIGMA, fmt="o", mfc="white", mec="black",
             ecolor="black", mew=1.3, ms=5, lw=1)
low.set(ylim=(.6, -.6), yticks=[-.5, 0, .5], ylabel="Misfit (mag)", xlim=(hours(20, 13), hours(22, 12)))
ticks(low, [hours(20, 15) + .25*i for i in range(8)])
low.tick_params(labelsize=8.5)
fig.align_ylabels()
fig.savefig(ASSETS / "figure-5-brightness.png")
plt.close(fig)

# Figure 7: area per mass against distance
fig = plt.figure(figsize=(1405/200, 874/200), dpi=200)
ax = fig.add_axes([139/1405, 1 - 758/874, 1242/1405, 690/874])
z = np.array([4, 5000])
ax.axhspan(14, 91, color="#f8ead3", lw=0)
ax.axhspan(2.1, 5.4, color="#dbe9df", lw=0)
ax.axhspan(1.05, 2.05, color="#e5deed", lw=0)
for span in ((4, 7), (170, 5000)):
    ax.axvspan(*span, color="black", alpha=.16, lw=0)
ax.fill_between(z, z/37.52*1.3/2, z/37.52*1.3, color=ORANGE, alpha=.2, lw=0)
ax.plot(z, z/37.52, color=ORANGE, lw=2.4)
ax.plot([8.2, 21.3], [8.2/37.52, 21.3/37.52], color="black", lw=1.4, marker="|", ms=8)
ax.plot([11.8, 14.7], [11.8/37.52, 14.7/37.52], color="black", lw=6, solid_capstyle="round")
ax.text(8, 37, "single film layer, 0.3 to 2 mil", va="center")
ax.text(8, 3.5, "insulation blanket", va="center")
ax.text(8, 1.5, "paint flake, 1 cm", va="center")
ax.text(17.5, .26, "solid grain, about 2 to 3 mm", va="center")
ax.text(5.3, .45, "would look\nblurred", rotation=90, ha="center", va="center", linespacing=1.1)
ax.text(900, .52, "would have left from\nmore than 5 m to the side", ha="center", va="center")
ax.set(xscale="log", yscale="log", xlim=(4, 5000), ylim=(.08, 200), xlabel="Distance at 20:18 (m)", ylabel="Area per mass (m² per kg)")
ax.set_xticks([5, 10, 20, 50, 100, 200, 500, 1000, 2000], ["5", "10", "20", "50", "100", "200", "500", "1k", "2k"])
ax.set_yticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"])
ax.minorticks_off()
ax.tick_params(labelsize=8.5)
ax.set_title("The allowed distances rule out a single film layer", loc="left", size=11)
fig.savefig(ASSETS / "figure-7-materials.png")
