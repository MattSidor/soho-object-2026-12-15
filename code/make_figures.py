"""Draw Figures 2 to 6 and 8. Figures 1 and 7 are drawn in index.html itself: see figure_1.py and figure_7.py.

Usage: python code/make_figures.py           (needs ffmpeg)
       python code/make_figures.py --dark    the same figures in the colors of the page's dark theme
Takes the video frames from assets/soho-timelapse.mp4 and the fitted path from fit_original_files.py
"""
import contextlib
import io
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from brightness import P, SIGMA, angle, c, far, light, lnz, mag
    from fit_original_files import DRIFT, PX, p, t, x, y

ASSETS = Path(__file__).resolve().parent.parent / "assets"
DARK = "--dark" in sys.argv
if DARK:                                     # PAPER, INK and GRAY follow --paper, --text and --quiet in assets/style.css
    PAPER, INK, GRAY, ORANGE, ORANGE_TEXT, BLUE = "#0c1120", "#e4e8f0", "#a4adbd", "#ff9a3d", "#ffb06a", "#8db4ff"
    SIGHT, BAND, EDGE, FILM, BLANKET, PAINT = "#46536b", "#333842", "#8a909c", "#43351a", "#1c3a2b", "#33294c"
    SHADE, SHADE_ALPHA = "white", .2
    plt.rcParams.update({"figure.facecolor": PAPER, "axes.facecolor": PAPER, "text.color": INK, "axes.edgecolor": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
else:
    PAPER, INK, GRAY, ORANGE, ORANGE_TEXT, BLUE = "white", "black", "#5f5f5f", "#b85c00", "#a04c00", "#1f5fa8"
    SIGHT, BAND, EDGE, FILM, BLANKET, PAINT = "#b9c7db", "#e2e2e2", "#7a7a7a", "#f8ead3", "#dbe9df", "#e5deed"
    SHADE, SHADE_ALPHA = "black", .16
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
METERS = 1.3*P/(p[5]/3600**2)                 # 20:18 distance (m) for 1 m2 per kg and C_R = 1.3
START = 20 + 18/60 + 20.7/3600               # first sighting, hours UTC
hours = lambda h, m, s=0: h + m/60 + s/3600
clock = lambda h: "%02d:%02d" % (int(h + 1e-6), round((h % 1)*60) % 60)


def save(fig, name):
    """A PNG for optimize_figures.py, or the finished WebP of a dark figure."""
    if DARK:
        fig.savefig(ASSETS / (name + "-dark.webp"), pil_kwargs=dict(lossless=True, quality=100, method=6))
    else:
        fig.savefig(ASSETS / (name + ".png"))


def ticks(axis, values):
    axis.set_xticks(values)
    axis.set_xticklabels([clock(v) for v in values])
    axis.set_xlabel("15 December 2026 (UTC)")

def video_frames(first, last):
    """Frames of the clip, counted from 0: 17 is 19:54, 18 is 20:06, and 19 to 27 hold the object."""
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(ASSETS / "soho-timelapse.mp4"), "-vsync", "0", "-f", "rawvideo",
                          "-pix_fmt", "rgb24", "-"], capture_output=True, check=True, stdin=subprocess.DEVNULL).stdout
    return np.frombuffer(raw, np.uint8).reshape(-1, 1024, 1024, 3)[first:last + 1]


def to_px(sky):
    """Direction from the Sun (X/Z + i Y/Z) to pixels."""
    w = s = np.atleast_1d(sky)/PX
    for _ in range(40):
        w = s/(1 - (.01252 - .00021j)*abs(w/400)**2)
    return 504.8 + w.real, 532.5 - w.imag


quiet, shower, *seen = video_frames(17, 27)
depth = lambda u: 1 + p[4]*u - p[5]*u**2/2
side = lambda u: p[0] + p[2]*u + 1j*(p[1] + p[3]*u)

# Figure 2: the frames before, during and after the shower
fig, axes = plt.subplots(1, 3, figsize=(1600/278, 606/278), dpi=278, gridspec_kw=dict(wspace=.04, left=.004, right=.996, top=.9, bottom=.004))
for ax, image, name in zip(axes, (quiet, shower, seen[0]), ("19:54  quiet", "20:06  debris streaks", "20:18  object appears")):
    ax.imshow(image)
    ax.set(xticks=[], yticks=[])
    ax.set_title(name, loc="left", size=9)
    ax.spines[:].set_visible(False)
ax.annotate("", xy=(842, 680), xytext=(842, 800), arrowprops=dict(arrowstyle="-|>", color="#ffb000", lw=1.5))
save(fig, "figure-2-debris")
plt.close(fig)

# Figure 3a: the path on the image
fig = plt.figure(figsize=(1568/200, 720/200), dpi=200)
ax = fig.add_axes([123/1568, 1 - 608/720, 560/1568, 541/720])
ax.imshow(np.max(seen, axis=0), interpolation="nearest", aspect="auto")
tt = np.linspace(0, hours(22, 17) - START, 500)
ax.plot(*to_px(side(tt)/depth(tt) - DRIFT*tt), color="#ffb000", lw=2)
ax.plot(x, y, "o", mfc="none", mec="white", ms=8, mew=1.4)
degrees = lambda v: np.tan(np.radians(v))
ax.set_xticks([to_px(degrees(v))[0][0] for v in (4, 5, 6, 7)], ["4", "5", "6", "7"])
ax.set_yticks([to_px(1j*degrees(v))[1][0] for v in (0, -1, -2, -3, -4)], ["0", "−1", "−2", "−3", "−4"])
ax.set(xlim=(to_px(degrees(3.2))[0][0], 1023), ylim=(to_px(1j*degrees(-4.3))[1][0], to_px(1j*degrees(.5))[1][0]))
for k, name, offset in ((0, "20:18", (0, -19)), (1, "20:30", (-38, 16)), (8, "22:06", (-5, -19))):
    ax.annotate(name, (x[k], y[k]), xytext=offset, textcoords="offset points", color="white", ha="center", va="center", size=9)
ax.set_xlabel("Degrees right of the Sun", size=10)
ax.set_ylabel("Degrees above the Sun", size=10)
ax.tick_params(labelsize=8.5)
ax.set_title("One curve fits all nine sightings", loc="left", size=10.5, pad=6)
fig.text(32/1568, 1 - 48/720, "a", weight="bold", size=11)

# Figure 3b: distance along the path
plt.rcParams["font.size"] = 9.5
ax = fig.add_axes([874/1568, 1 - 608/720, 560/1568, 541/720])
zero = min(r.real for r in np.roots([-p[5]/2, p[4], 1]) if abs(r.imag) < 1e-9)
tt = np.linspace(zero, hours(22, 30) - START, 400)
ax.axvspan(hours(19, 58), hours(20, 7), color=BAND, lw=0)
ax.axvline(hours(20, 6, 35), color=EDGE, lw=.8)
ax.plot(tt + START, 1 + p[4]*tt - p[5]*tt**2/2, color=ORANGE, lw=2)
ax.plot(t + START, np.exp(far(p)), "o", mfc=PAPER, mec=INK, mew=1.5, ms=6.5)
ax.text(hours(20, 11), 6.55, "debris shower, 20:06", color=GRAY, size=9, va="center")
ax.text(hours(20, 11), 6.02, "gray: could have left", color=GRAY, size=9, va="center")
ax.text(hours(20, 11), 5.62, "19:58 to 20:07", color=GRAY, size=9, va="center")
s = round((START + zero)*3600)
ax.annotate("simplest path reaches\nthe camera at " + "%02d:%02d:%02d" % (s // 3600, s // 60 % 60, s % 60), (hours(20, 7), .02), (hours(20, 29), .35), size=9, va="center",
            arrowprops=dict(arrowstyle="-", color=INK, lw=.9))
ax.set(xlim=(hours(19, 55.5), hours(22, 36)), ylim=(-.25, 6.9), yticks=range(7))
ax.set_ylabel("Distance (20:18 distance = 1)", size=10)
ticks(ax, [20, 20.5, 21, 21.5, 22, 22.5])
ax.xaxis.label.set_size(10)
ax.tick_params(labelsize=8.5)
ax.set_title("Traced back, it left at about 20:06", loc="left", size=10.5, pad=6)
fig.text(785/1568, 1 - 48/720, "b", weight="bold", size=11)
meters = ax.twinx()
meters.spines["right"].set_visible(True)
meters.set_ylim(*(METERS*v for v in ax.get_ylim()))
meters.set_yticks(range(0, 251, 50))
meters.set_ylabel("Meters, if 1 m² per kg", size=10)
meters.tick_params(labelsize=8.5)
save(fig, "figure-3-track")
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
ax.plot(t + START, mag, "o", mfc=PAPER, mec=INK, mew=1.5, ms=7)
ax.text(hours(20, 55), .95, "distance and angle\nfrom the Sun", color=ORANGE_TEXT, ha="right", va="center")
ax.text(hours(22, 7), .55, "distance alone", color=GRAY, ha="right")
ax.set(ylim=(1.95, -2.9), yticks=[-2, -1, 0, 1], ylabel="Magnitude (brighter is up)")
ax.set_title("Distance alone does not explain the fading", loc="left", size=11)
ax.tick_params(labelsize=8.5)
low.axhline(0, color=ORANGE, lw=2)
low.plot(t + START, mag - to_mag*(alone - 2*lnz), "s", color=GRAY, ms=4.5)
low.errorbar(t + START, mag - to_mag*(c[0] + c[1]*lnz + c[2]*np.log(angle/angle[0])), SIGMA, fmt="o", mfc=PAPER, mec=INK,
             ecolor=INK, mew=1.3, ms=5, lw=1)
low.set(ylim=(.6, -.6), yticks=[-.5, 0, .5], ylabel="Misfit (mag)", xlim=(hours(20, 13), hours(22, 12)))
ticks(low, [hours(20, 15) + .25*i for i in range(8)])
low.tick_params(labelsize=8.5)
fig.align_ylabels()
save(fig, "figure-5-brightness")
plt.close(fig)

# Figure 4: the path seen from above
plt.rcParams["font.size"] = 8
fig = plt.figure(figsize=(1216/280, 1010/280), dpi=280)
ax = fig.add_axes([120/1216, 1 - 876/1010, 1064/1216, 797/1010])
tt = np.linspace(zero, hours(22, 30) - START, 300)
for u in t:
    ax.plot([0, side(u).real], [0, depth(u)], color=SIGHT, lw=.9)
ax.plot(side(tt).real, depth(tt), color=ORANGE, lw=1.8)
ax.plot(side(t).real, depth(t), "o", mfc=PAPER, mec=INK, ms=5.5, mew=1.2)
ax.plot(0, 0, "s", color=INK, ms=8, clip_on=False)
for k, name, offset in ((0, "20:18", (8, -2)), (1, "20:30", (8, -4)), (2, "20:42", (8, -5)), (5, "21:30", (8, -9)), (8, "22:06", (4, -13))):
    ax.annotate(name, (side(t[k]).real, depth(t[k])), xytext=offset, textcoords="offset points")
ax.text(.035, -.05, "SOHO’s camera", va="center")
ax.annotate("", xy=(-.07, 6.2), xytext=(-.07, 4.6), arrowprops=dict(arrowstyle="-|>", color=GRAY, lw=1.2))
ax.text(-.05, 5.4, "to the Sun", color=GRAY, va="center")
ax.annotate("", xy=(.8, 2.3), xytext=(.8, 3.9), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.6))
ax.text(.78, 3.1, "steady push", color=BLUE, ha="right", va="center")
ax.set(xlim=(-.1, .95), ylim=(-.35, 6.6), xlabel="Distance to the right (20:18 distance = 1)", ylabel="Distance towards the Sun")
ax.set_title("Seen from above, the path is a gentle arc", loc="left", size=9)
ax.xaxis.label.set_size(9)
ax.yaxis.label.set_size(9)
ax.tick_params(labelsize=7.5)
save(fig, "figure-4-top-view")
plt.close(fig)

# Figure 6: the streaks on the 20:06 frame. These are the first tracings, as published: both ends and the
# middle (px), and the bend (1: wrong way for sunlight, 2: right way). data/streaks.csv has the final ones.
TRACED = [(191.6, 85.6, 254.5, 253.1, 338.2, 411.5, 1), (157.4, 92.9, 159.3, 105.5, 161.2, 118, 0), (327.6, 142, 314.2, 286.8, 307.7, 432, 1),
          (327.8, 323.8, 339.4, 376.8, 350.8, 429.8, 0), (348.2, 343.9, 370.5, 373.6, 391.9, 404.1, 0), (549, 5, 568.5, 49.5, 588, 94, 0),
          (618.5, 295.5, 631.1, 332.3, 643.8, 369.1, 0), (559, 388, 566, 397, 573, 406, 0), (741.7, 313.1, 752.7, 339.6, 762.5, 366.5, 0),
          (848.8, 337.6, 770.4, 435.9, 704.5, 542.6, 2), (908.8, 236.7, 920.9, 278.4, 933.9, 319.7, 0), (162.3, 494.8, 180.2, 530.9, 195.9, 568.1, 2),
          (29.5, 655.4, 44.1, 709.1, 57.6, 763.1, 0), (156.8, 687.5, 165.1, 703, 172.3, 718.9, 0), (221.7, 731.2, 245.8, 765, 270.3, 798.5, 0),
          (121.3, 773.5, 152.4, 815.2, 182.5, 857.7, 0), (844.6, 560.2, 855.5, 585.2, 866.4, 610.3, 0), (547.6, 596.9, 559.4, 614, 570.6, 631.6, 0),
          (682.2, 705.2, 694, 744.8, 704.7, 784.6, 0), (730, 765, 745.6, 796.8, 760.3, 829, 0), (784, 738, 794, 757, 804, 776, 0),
          (281.8, 364.9, 283.1, 381.6, 287.2, 397.8, 0), (906.6, 487, 907.5, 493, 908.9, 499, 0), (920, 760, 925, 822, 930, 885, 0),
          (885.5, 696.8, 912.9, 767.4, 943, 837, 2)]
STYLE = {0: dict(color="white", lw=1.1), 1: dict(color="#ff8c42", lw=2.2), 2: dict(color="#7fd6ff", lw=2.2, ls="--")}
fig = plt.figure(figsize=(978/240, 1020/240), dpi=240)
ax = fig.add_axes([24/978, 1 - 996/1020, 930/978, 930/1020])
ax.imshow((shower*.45).astype(np.uint8))
u = np.linspace(0, 1, 30)
for x1, y1, xm, ym, x2, y2, kind in TRACED:
    ax.plot(*((1 - u)**2*a + 2*u*(1 - u)*(2*m - (a + b)/2) + u*u*b for a, m, b in ((x1, xm, x2), (y1, ym, y2))), **STYLE[kind])
heading = [float(v[0]) for v in to_px((p[2] + 1j*p[3])/np.sqrt(p[4]**2 + 2*p[5]))]
ax.plot(*heading, "+", color="#ffb000", ms=13, mew=2.2)
ax.text(heading[0], heading[1] + 34, "object’s\nheading", color="#ffb000", ha="center", va="top")
ax.text(360, 205, "bend the wrong\nway for sunlight", color="#ffb07a", va="center")
ax.text(600, 440, "bends the\nright way", color="#a9e4ff", ha="center", va="center")
ax.text(505, 578, "Sun", color="white", ha="center", va="center")
ax.set(xticks=[], yticks=[], xlim=(0, 1023), ylim=(1023, 0))
ax.set_title("The streaks do not point where the object was going", loc="left", size=9)
save(fig, "figure-6-streaks")
plt.close(fig)
plt.rcParams["font.size"] = 9.5

# Figure 8: area per mass against distance. The areas are averages over tumbling (see brightness.py)
fig = plt.figure(figsize=(1405/200, 874/200), dpi=200)
ax = fig.add_axes([139/1405, 1 - 758/874, 1242/1405, 690/874])
z = np.array([4, 5000])
ax.axhspan(7, 45.5, color=FILM, lw=0)
ax.axhspan(2.1, 5.4, color=BLANKET, lw=0)
ax.axhspan(1.05, 2.05, color=PAINT, lw=0)
for span in ((4, 6), (170, 5000)):
    ax.axvspan(*span, color=SHADE, alpha=SHADE_ALPHA, lw=0)
ax.axvspan(27, 45, color=SIGHT, alpha=.45, lw=0)                 # a start shared with the longest streak, from source_location.py
ax.fill_between(z, z/METERS*1.3/2, z/METERS*1.3, color=ORANGE, alpha=.2, lw=0)
ax.plot(z, z/METERS, color=ORANGE, lw=2.4)
ax.plot([8.2, 21.3], [8.2/METERS, 21.3/METERS], color=INK, lw=1.4, marker="|", ms=8)
ax.plot([11.8, 14.7], [11.8/METERS, 14.7/METERS], color=INK, lw=6, solid_capstyle="round")
ax.text(8, 18, "single film layer, 0.3 to 2 mil", va="center")
ax.text(8, 3.5, "insulation blanket", va="center")
ax.text(8, 1.5, "paint flake, 1 cm", va="center")
ax.text(17.5, .26, "solid grain, about 2 to 3 mm", va="center")
ax.text(35, 95, "27 to 45 m: if it started\nwhere the longest streak did", ha="center", va="center")
ax.text(4.9, .45, "would look\nblurred", rotation=90, ha="center", va="center", linespacing=1.1)
ax.text(900, .52, "would have left from\nmore than 5 m to the side", ha="center", va="center")
ax.set(xscale="log", yscale="log", xlim=(4, 5000), ylim=(.08, 200), xlabel="Distance at 20:18 (m)", ylabel="Area per mass (m² per kg)")
ax.set_xticks([5, 10, 20, 50, 100, 200, 500, 1000, 2000], ["5", "10", "20", "50", "100", "200", "500", "1k", "2k"])
ax.set_yticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"])
ax.minorticks_off()
ax.tick_params(labelsize=8.5)
ax.set_title("The allowed distances rule out a single film layer", loc="left", size=11)
save(fig, "figure-8-materials")
