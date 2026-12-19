"""How far down SOHO did the debris start? For "Place on the spacecraft" and Figure 7.

source_location.py traces the longest streak back to the camera's plane. The streak only gives a line, so this follows
each traced path on toward the rear and finds the first surface it meets in NASA's 3D model. It then asks whether the
other streaks or the object's path favor a depth. Axes are SOHO's, in meters: Y toward UVCS, Z toward CDS, X toward the
Sun, from the middle of the sunshield and the height of the solar panels.
Reads data/soho-model/mesh.npz and data/soho-model-parts.csv, both from render_soho.py.

Usage: python code/source_depth.py
Writes data/soho-source-areas.png (the red areas of Figure 7) and data/soho-traced-volume.csv (its blue volume).
"""
import contextlib
import csv
import io

import numpy as np
from PIL import Image

with contextlib.redirect_stdout(io.StringIO()):
    from source_location import BENT, DATA, PX, SCATTER, back, cross, ends, q, show, slope
from optics import APERTURE, APERTURES, OPENING, TOLERANCE

CASES = [(a, b) for a in APERTURES for b in (0, 11.62)]        # aperture (mm) and bend, as in figure_7.py
LAYOUT = .15                                                   # m, error of a place in the layout (one standard deviation)
FRONT, REAR = 2.9, 1.4                                         # X above which a surface is at the front end; below which at the rear
parts = {r["part"]: {k: float(v) for k, v in r.items() if k != "part"} for r in csv.DictReader(open(DATA / "soho-model-parts.csv"))}
camera = np.array([parts["LASCO"]["y_m"], parts["LASCO"]["z_m"]])
BOX = parts["LASCO"]["front_x_m"]                              # X of the front of LASCO's box
levels = np.r_[3.2:-.05:-.1]
rng = np.random.default_rng(6)

# The model, with the open front of UVCS closed
mesh = np.load(DATA / "soho-model/mesh.npz")
turn = np.linspace(0, 2*np.pi, 48, endpoint=False)
u = parts["UVCS"]
rim = np.c_[u["y_m"] + u["width_y_m"]/2*np.cos(turn), u["z_m"] + u["width_y_m"]/2*np.sin(turn), np.full(48, u["front_x_m"])]
hub = np.broadcast_to([u["y_m"], u["z_m"], u["front_x_m"]], rim.shape)
triangles = np.concatenate([mesh["points"][mesh["triangles"]].astype(float), np.stack([rim, np.roll(rim, -1, 0), hub], 1)])


def paths(height, jitter=0., cases=CASES):
    """Every traced path at the levels (path, level, YZX), for a camera at a height X. Right in the image is +Y, down is +Z."""
    side = np.concatenate([np.stack([back(height - x, *case)[0]*[1, -1] for x in levels], 1) for case in cases]) + camera
    side = side + rng.normal(0, 1, (len(side), 1, 2))*jitter
    return np.concatenate([side, np.broadcast_to(levels[:, None], (*side.shape[:2], 1))], 2)


def first_surface(p):
    """Where each path, followed from the Sun's side toward the rear, first meets the model; NaN if it never does."""
    found = np.full((len(p), 3), np.nan)
    for k in range(len(levels) - 1):
        left = np.flatnonzero(np.isnan(found[:, 0]))
        a, d = p[left, k], p[left, k + 1] - p[left, k]
        lo, hi = np.minimum(a, a + d).min(0), np.maximum(a, a + d).max(0)
        t = triangles[((triangles.min(1) <= hi + 1e-9) & (triangles.max(1) >= lo - 1e-9)).all(1)]
        e1, e2 = t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]
        normal = np.cross(e1, e2)
        for i in range(0, len(left), 400):                     # Moller and Trumbore's test, rays by triangles
            o, w = a[i:i + 400, None] - t[:, 0], d[i:i + 400, None]
            with np.errstate(divide="ignore", invalid="ignore"):
                det = -(w*normal).sum(2)
                s = (o*normal).sum(2)/det
                c = np.cross(o, w)
                g, h = (e2*c).sum(2)/det, -(e1*c).sum(2)/det
                s = np.where((g >= -1e-9) & (h >= -1e-9) & (g + h <= 1 + 1e-9) & (s >= 0) & (s <= 1), s, np.inf)
            s = s.min(1) if s.shape[1] else np.full(len(o), np.inf)
            ok = np.isfinite(s)
            found[left[i:i + 400][ok]] = a[i:i + 400][ok] + s[ok, None]*d[i:i + 400][ok]
    return found


def groups(h):
    x, panel = h[:, 2], abs(h[:, 0]) > 1.32                    # the main body ends at Y = 1.32
    near = lambda n, r: np.hypot(h[:, 0] - parts[n]["y_m"], h[:, 1] - parts[n]["z_m"]) < r
    top = x > FRONT
    uvcs, eit = top & near("UVCS", .27), top & near("EIT", .2)
    return {"front end": top, "  UVCS": uvcs, "  EIT": eit & ~uvcs, "  sunshield, other": top & ~uvcs & ~eit, "sides between": (x <= FRONT) & (x >= REAR),
            "rear": x < REAR, "  main body": (x < REAR) & ~((x < .25) & panel), "  solar panel": (x < .25) & panel, "misses SOHO": np.isnan(x)}


def table(h):
    return ", ".join("%s %.0f%%" % (n.strip(), 100*v.mean()) for n, v in groups(h).items())


def sky(v):
    return np.array([*(v*PX), 1.])/np.linalg.norm([*(v*PX), 1.])


def misfit(n, to):
    """Squared miss, in errors, between streak n and the directions from the camera to some places (right, up, toward the Sun)."""
    a, b = ends[n]
    m, along = sky((a + b)/2), sky(b) - sky(a)
    along = along - m*(along @ m)
    g = to/np.linalg.norm(to, axis=-1, keepdims=True)
    off = (np.degrees(np.arctan2(np.cross(along, g) @ m, g @ along)) + 90) % 180 - 90
    return (off/np.hypot(SCATTER, np.degrees(.35/np.hypot(*(b - a)))))**2


straight = [n for n in ends if n not in BENT]
others = [n for n in ends if n != 2]

# 1. The region the paths cross, level by level
print("THE TRACED REGION behind the camera's plane: middle Y, Z from the camera (m), and the 95% ellipse (m)")
with open(DATA / "soho-traced-volume.csv", "w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow("x_m middle_y_m middle_z_m half_long_m half_short_m turn_deg".split())
    for x in np.r_[u["front_x_m"], np.arange(3.1, -.01, -.1)]:
        c = np.vstack([back(BOX - x, *case)[0] for case in CASES])*[1, -1] + camera
        middle = np.median(c, 0)
        spread = np.cov((c - middle).T)
        size, axes = np.linalg.eigh(spread)
        half = np.sqrt(size[::-1]*np.percentile(np.einsum("ij,jk,ik->i", c - middle, np.linalg.inv(spread), c - middle), 95))
        out.writerow(["%.3f" % v for v in (x, *middle, *half)] + ["%.1f" % (np.degrees(np.arctan2(axes[1, 1], axes[0, 1])) % 180)])
middles = []
for depth in (0, 1, 2, 3):
    c = np.vstack([back(depth, *case)[0] for case in CASES])*[1, -1]
    middle = np.median(c, 0)
    middles.append(middle)
    spread = np.cov((c - middle).T)
    half = np.sqrt(np.linalg.eigvalsh(spread)[::-1]*np.percentile(np.einsum("ij,jk,ik->i", c - middle, np.linalg.inv(spread), c - middle), 95))
    print("%d m behind: %.2f, %.2f; %.2f by %.2f" % (depth, *middle, *(2*half)))
print("the middle leans outward by %.0f deg" % np.degrees(np.arctan2(np.hypot(*(middles[-1] - middles[0])), 3)))

# 2. The first surface met
print("\nFIRST SURFACE MET in NASA's model, share of trials")
print("layout as it is:            ", table(first_surface(paths(BOX))))
hits = np.concatenate([first_surface(paths(BOX, LAYOUT)) for _ in range(2)])
print("layout error of %.2f m:     " % LAYOUT, table(hits))
for step in (.35, .75):
    print("same, camera %.2f m lower:  " % step, table(first_surface(paths(BOX - step, LAYOUT))))
case = np.tile(np.repeat(np.arange(len(CASES)), len(q)), 2)
for f in APERTURES:
    h = hits[np.isin(case, [i for i, c in enumerate(CASES) if c[0] == f])]
    g = groups(h)
    print("aperture %.1f mm: front end %.0f%%, rear %.0f%%" % (f, 100*g["front end"].mean(), 100*g["rear"].mean()))
rear = hits[groups(hits)["rear"]]
print("the rear surfaces met are %.1f to %.1f m behind the camera" % tuple(BOX - np.percentile(rear[:, 2], [97.5, 2.5])))

# 3. Do the other streaks favor a depth?
print("\nTHE OTHER STREAKS, if they came from the same place")
to = (hits - [*camera, BOX])*[1, -1, 1]
met = ~np.isnan(hits[:, 2])
for name, names in (("19 without a clear bend", straight), ("24, without streak 2", others)):
    miss = np.sum([misfit(n, to[met]) for n in names], 0)/(max(1, 56/23) if names is others else 1)      # 56 on 23: source_location.py
    w = np.exp(-(miss - miss.min())/2)
    g = groups(hits[met])
    print("%s: shares of the trials that meet SOHO, weighted by their fit: front end %.0f%%, sides %.0f%%, rear %.0f%%"
          % (name, *(100*w[g[k]].sum()/w.sum() for k in ("front end", "sides between", "rear"))))
ratio, side = np.arange(-3, 3.01, .1), np.radians(np.arange(-110, -29, 4))
grid = np.stack(np.broadcast_arrays(np.cos(side), np.sin(side), -ratio[:, None]), -1)      # depth behind, per meter to the side
for name, names in (("19 without a clear bend", straight), ("24, without streak 2", others)):
    m = np.array([misfit(n, grid) for n in names])
    best = [ratio[np.unravel_index(s.argmin(), s.shape)[0]] for s in (m[rng.integers(0, len(names), len(names))].sum(0) for _ in range(4000))]
    print("%s: best source, meters behind the camera per meter to the side: %s" % (name, show(best, "%.1f")))

# 4. Does the object's path?
print("\nTHE OBJECT'S PATH: least gap to the traced streak (m)")
for bend in (0, 11.62):
    for depth in (0, 3):
        place = back(depth, APERTURE, bend)[0] + depth*slope
        z0 = (place*cross).sum(1)/(cross**2).sum(1)
        print("%s, %d m behind: %s" % ("bent    " if bend else "straight", depth, show(np.hypot(*(place - z0[:, None]*cross).T))))

# 5. What if the aperture or the focus is wrong?
print("\nOTHER APERTURES AND FOCUS, layout error of %.2f m. Focus: disk of a star (px), positive if best focus is nearer than infinity" % LAYOUT)
for aperture, focus in ((APERTURE, 0), (OPENING, 0), (APERTURE, TOLERANCE), (APERTURE, -TOLERANCE), (APERTURE, 1), (APERTURE, -1)):
    h = np.concatenate([first_surface(paths(BOX, LAYOUT, [(aperture, b, focus) for b in (0, 11.62)])) for _ in range(2)])
    print("%.1f mm, focus %+.2f: %s" % (aperture, focus, table(h)))

# 6. The areas of Figure 7: the smallest that hold 95% of the trials that end at the front (red channel), and at the rear:
#    main body (green) and solar panel (blue). Seen from the Sun, +Z up, 5 mm per pixel, from Y = -1 and Z = -1.5 m.
SIDE, STEP, CORNER = 800, .005, (-1., -1.5)


def smooth(a, sigma):
    k = np.arange(-int(4*sigma), int(4*sigma) + 1)
    k = np.exp(-k**2/2/sigma**2)/np.exp(-k**2/2/sigma**2).sum()
    for axis in (0, 1):
        a = np.apply_along_axis(np.convolve, axis, a, k, "same")
    return a


def density(h):
    box = [[c, c + SIDE*STEP] for c in CORNER]
    return smooth(np.histogram2d(h[:, 1], h[:, 0], SIDE, box[::-1])[0], .06/STEP)


def area(maps):
    v = np.sort(np.concatenate([m.ravel() for m in maps]))[::-1]
    level = v[np.searchsorted(np.cumsum(v), .95*v.sum())]
    return [m >= level for m in maps]


g = groups(hits)
deck = hits[:, 2] > .25                                        # the panels and the edge of the body beside them are at X = 0
masks = area([density(hits[g["front end"]])]) + area([density(hits[g["rear"] & deck]), density(hits[g["rear"] & ~deck])])
Image.fromarray(np.dstack([np.rint(255*smooth(m.astype(float), 3.5)) for m in masks]).astype(np.uint8)[::-1]).save(DATA / "soho-source-areas.png", optimize=True)
