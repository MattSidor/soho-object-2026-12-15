"""Place SOHO's instruments from ESA's labeled drawing, and annotate Figure 7: where the debris may have started.

The drawing (eoPortal, SOHO_Auto4A.jpeg, 1267 x 939 px) is a parallel projection. The span of the solar panels sets
its scale, and each part is placed by assuming that it touches the side of the instrument section it is mounted on.
Places are in meters from the center of the sunshield: Y toward UVCS, Z toward CDS, X toward the Sun.

NASA's 3D model of SOHO gives a second layout (data/soho-model-parts.csv) and the two pictures. Both come from render_soho.py.

Usage: python code/figure_7.py            prints the layout and checks the annotations in index.html
       python code/figure_7.py --write    also puts new annotations into index.html
"""
import contextlib
import csv
import io
import re
import sys
from pathlib import Path

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from source_location import back, cross, show

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "index.html"

# 1. The projection, in px of the drawing
SPAN = 9.5                                                     # m, tip to tip of the solar panels
tips = np.array([[126.6, 418.5], [1137.3, 868.4]])             # middle of the outer edge of each wing, +Y first
y_axis = (tips[0] - tips[1])/SPAN                              # px per m toward +Y
z_axis = np.array([-104., 50.])                                # px per m toward +Z: edges of the sunshield and of LASCO's box
x_axis = np.array([0, -np.sqrt(y_axis[0]**2 + z_axis[0]**2 - y_axis[1]**2 - z_axis[1]**2)])      # a parallel projection needs this
CENTER = np.array([623.7, 164.3])                              # center of the sunshield, from its corners
HALF = .69, .66                                                # half its size along Y and Z (m)


def place(px, **known):
    """Y, Z and X (m) of a point in the drawing, with Y or Z known."""
    d = np.array(px) - CENTER
    if "y" in known:
        y = known["y"]
        z = (d[0] - y*y_axis[0])/z_axis[0]
    else:
        z = known["z"]
        y = (d[0] - z*z_axis[0])/y_axis[0]
    return y, z, (d[1] - y*y_axis[1] - z*z_axis[1])/x_axis[1]


# Middle of each front end in the drawing; size along Y and Z (m); the side it touches; length toward the rear (m, rough)
PARTS = {"LASCO": ((670, 92.3), (.34, .32), "-z", 1.35), "SUMER": ((755, 133.3), (.58, .35), "-z", 1.5),
         "UVCS": ((499, 94), (.64, .64), "+y", 2.6), "EIT": ((481, 149.7), (.34, .24), "+y", 1.6),
         "CDS": ((526, 222.7), (.45, .53), "+z", 1.7), "GOLF": ((708.3, 240.7), (.22, .25), "-y", .8),
         "MDI": ((760, 266.7), (.36, .40), "-y", .75)}
layout = {}
for name, (px, (wy, wz), side, length) in PARTS.items():
    touch = {"+y": dict(y=HALF[0] + wy/2), "-y": dict(y=-HALF[0] - wy/2), "+z": dict(z=HALF[1] + wz/2), "-z": dict(z=-HALF[1] - wz/2)}[side]
    layout[name] = (*place(px, **touch), wy, wz, length)

# 2. The source, from source_location.py. SOHO was rolled by 180 deg: right in the image is +Y, down is +Z
camera = np.array(layout["LASCO"][:2])                         # C3 is somewhere in the front end of LASCO's box
cases = [(f, b) for f in (.8, 1, 1.25) for b in (0, 11.62)]
cloud = np.vstack([back(0, f, b)[0] for f, b in cases])*[1, -1] + camera
middle = np.median(cloud, 0)
spread = np.cov((cloud - middle).T)
size, turn = np.linalg.eigh(spread)
radius = np.sqrt(np.percentile(np.einsum("ij,jk,ik->i", cloud - middle, np.linalg.inv(spread), cloud - middle), 95))
REGION = radius*np.sqrt(size[::-1]), np.degrees(np.arctan2(turn[1, 1], turn[0, 1]))      # half axes (m), direction of the long one
track = np.median(cross, 0)*[1, -1]                            # the object at the camera's plane, per meter of Z0


# The same parts in NASA's model: Y, Z, size along Y and Z, front (X), all in m
model = {q["part"]: tuple(float(q[k]) for k in ("y_m", "z_m", "width_y_m", "width_z_m", "front_x_m"))
         for q in csv.DictReader(open(ROOT / "data/soho-model-parts.csv"))}
to_model = np.array(model["LASCO"][:2]) - camera              # the source is fixed to the camera, so it moves with LASCO


def edge(point, part, nasa=False):
    """Distance (m) from a place to the footprint of a part; 0 inside."""
    if nasa:
        y, z, wy, wz, _ = model[part]
    elif part == "sunshield":
        y, z, wy, wz = 0, 0, 2*HALF[0], 2*HALF[1]
    else:
        y, z, _, wy, wz, _ = layout[part]
    d = np.atleast_2d(point) - [y, z]
    if part == "UVCS":
        return np.maximum(np.hypot(*d.T) - wy/2, 0)
    return np.hypot(*np.maximum(abs(d) - [wy/2, wz/2], 0).T)


def report():
    print("PROJECTION: px per meter along Y %.0f, Z %.0f, X %.0f" % tuple(np.hypot(*v) for v in (y_axis, z_axis, x_axis)))
    a = np.array([y_axis, z_axis, x_axis])
    g = a.T @ a
    print("check: the three axes are at right angles if this is near 0: %.3f" % (g[0, 1]/g[0, 0]))
    print("check: LASCO's box is %.2f m wide in the drawing, 0.34 m in the LASCO handbook" % (np.hypot(*(np.array([705, 93.3]) - [668.3, 76.7]))/np.hypot(*y_axis)))
    print("check: VIRGO, at the middle of the sunshield, is %.2f m from the center used" % (np.hypot(*(np.array([621.7, 165]) - CENTER))/100))
    print("\nFRONT ENDS, meters from the center of the sunshield: Y, Z, X")
    for n, v in layout.items():
        print("%-6s %5.2f %5.2f %5.2f" % (n, *v[:3]))
    print("\nSOURCE at the camera's plane: Y %s, Z %s" % (show(cloud[:, 0]), show(cloud[:, 1])))
    print("95%% region: %.2f by %.2f m across, long side at %.0f deg from Y toward Z" % (2*REGION[0][0], 2*REGION[0][1], REGION[1]))
    for n in ("sunshield", *layout):
        print("%-9s middle of the region is %.2f m from its edge; %2.0f%% of the trials fall on it" % (n, edge(middle, n)[0], 100*(edge(cloud, n) == 0).mean()))
    print("\nNASA'S MODEL: Y, Z of each part, and its distance from the place in ESA's drawing")
    for n in layout:
        print("%-6s %5.2f %5.2f  %.2f m" % (n, *model[n][:2], np.hypot(*(np.array(model[n][:2]) - layout[n][:2]))))
    print("UVCS is %.2f m across in the model and %.2f m in the drawing" % (model["UVCS"][2], layout["UVCS"][3]))
    print("source in the model: middle of the region Y %.2f, Z %.2f" % tuple(middle + to_model))
    for n in ("sunshield", "UVCS", "EIT"):
        print("%-9s middle of the region is %.2f m from its edge; %2.0f%% of the trials fall on it" % (n, edge(middle + to_model, n, True)[0], 100*(edge(cloud + to_model, n, True) == 0).mean()))
    print()
    for f, b in cases:
        q = np.median(back(0, f, b)[0], 0)*[1, -1] + camera
        print("blur x%.2f, %s: Y %.2f, Z %.2f, %.2f m from the edge of UVCS" % (f, "bent    " if b else "straight", *q, edge(q, "UVCS")[0]))
    for z0 in (25, 37, 60):
        print("object's path for Z0 = %d m: Y %.2f, Z %.2f" % (z0, *(camera + z0*track)))


# 3. The annotations, over the two pictures from render_soho.py
INK, QUIET = "#1a1a1a", "#555b66"
MARK = "fill='#d92b1c' fill-opacity='0.32' stroke='#c01508' stroke-width='2' stroke-dasharray='5 3'"
# As in render_soho.py: direction to the eye, up, middle of the picture, width and height (m). Axes here: Y, Z, X
VIEWS = {"side": ((1, -1, .95), (0, 0, 1), (0, 0, .46), (8.8, 5.7)), "front": ((0, 0, 1), (0, 1, 0), (.1, -.04, 0), (2.4, 2.24))}


def picture(name, corner, scale):
    """The picture with its upper left corner at a place, and its projection: Y, Z, X (m) to px."""
    toward, up, center, (width, height) = VIEWS[name]
    back_ = np.array(toward)/np.linalg.norm(toward)
    right = np.cross(up, back_)/np.linalg.norm(np.cross(up, back_))
    above = np.cross(back_, right)
    see = lambda y, z, x: np.array(corner) + scale*np.array([width/2 + right @ (np.array([y, z, x]) - center), height/2 - above @ (np.array([y, z, x]) - center)])
    return "<image href='assets/soho-%s.webp' x='%g' y='%g' width='%.1f' height='%.1f'/>" % (name, *corner, width*scale, height*scale), see


def text(x, y, words, quiet=False, anchor="start", bold=False, size=None, on=False):
    """A label. "on" marks one that sits on the picture: it stays dark in the page's dark theme."""
    return "<text%s x='%.1f' y='%.1f'%s%s%s fill='%s'>%s</text>" % (
        " class='on'" if on else "", x, y, " text-anchor='%s'" % anchor if anchor != "start" else "", " font-size='%s'" % size if size else "",
        " font-weight='600'" if bold else "", QUIET if quiet else INK, words)


def lead(x1, y1, x2, y2, dot=True):
    line = "x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f'" % (x1, y1, x2, y2)
    return "<line %s stroke='#fff' stroke-width='3' stroke-opacity='0.7'/><line %s stroke='%s'/>" % (line, line, INK) + (
        "<circle cx='%.1f' cy='%.1f' r='2.25' fill='%s' stroke='#fff' stroke-width='0.75'/>" % (x2, y2, INK) if dot else "")


def region(see, n=48):
    """Edge of the 95% region, at the front of UVCS in NASA's model."""
    a, turn_ = np.linspace(0, 2*np.pi, n, endpoint=False), np.radians(REGION[1])
    u, v = REGION[0][0]*np.cos(a), REGION[0][1]*np.sin(a)
    y, z = middle[0] + to_model[0] + u*np.cos(turn_) - v*np.sin(turn_), middle[1] + to_model[1] + u*np.sin(turn_) + v*np.cos(turn_)
    points = " ".join("%.1f,%.1f" % tuple(see(*q, model["UVCS"][4])) for q in zip(y, z))
    return "<polygon points='%s' fill='none' stroke='#fff' stroke-width='4' stroke-opacity='0.75'/><polygon points='%s' %s/>" % (points, points, MARK)


def drawing(phone):
    name = "NASA’s 3D model of SOHO with its Sun-facing end up, and that end seen from the Sun. A red area, about a meter from the camera, covers the front of the instrument UVCS and reaches the edge of the sunshield beside it."
    width, height, size = (380, 696, 12.5) if phone else (760, 378, 13)
    out = ["<svg viewBox='0 0 %d %d' role='img' aria-label='%s' font-size='%s'>" % (width, height, name, size)]
    key = "ph" if phone else "wd"
    out.append("<defs><marker id='sun-%s' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='6' markerHeight='6' orient='auto'><path d='M0 0L10 5L0 10z' fill='%s'/></marker></defs>" % (key, QUIET))
    img, see = picture("side", (1, 62) if phone else (0, 92), 42.5 if phone else 45.5)
    out += [text(1 if phone else 4, 16, "SOHO", bold=True), img, region(see)]
    x, y = (12, 66) if phone else (16, 72)
    out += ["<line x1='%d' y1='%d' x2='%d' y2='%d' stroke='%s' stroke-width='1.25' marker-end='url(#sun-%s)'/>" % (x, y + 40, x, y, QUIET, key), text(x - 8, y - 8, "To the Sun", quiet=True, size=11.5)]
    front = model["UVCS"][4]
    at = see(*(middle + to_model), front)
    out += [lead(at[0] + 26, at[1] - 62, *at), text(at[0] + 14, at[1] - 84, "Where the debris", bold=True), text(at[0] + 14, at[1] - 69, "may have started", bold=True)]
    at = see(model["UVCS"][0] + .2, model["UVCS"][1] + .15, 2.3)
    out += [lead(at[0] + 44, at[1] - 4, *at), text(at[0] + 48, at[1], "UVCS")]
    at = see(*model["LASCO"][:2], model["LASCO"][4])
    out += [lead(at[0] - 30, at[1] - 74, *at), text(at[0] - 34, at[1] - 94, "LASCO, with", anchor="middle"), text(at[0] - 34, at[1] - 79, "the camera", anchor="middle")]
    at = see(3.3, -1.45, 0)
    out.append(text(at[0] - 18, at[1] + 6, "Solar panel", anchor="end", quiet=True, size=11.5))

    scale = 136 if phone else 128
    x, y = (1, 350) if phone else (412, 16)
    img, see = picture("front", (22, 372) if phone else (408, 48), scale)
    out += [text(x, y, "The end that faces the Sun, seen from the Sun", bold=True), img, region(see)]
    flat = lambda y, z: see(y, z, 0)
    for n, shift in (("SUMER", (-.02, .125)), ("CDS", (0, .015)), ("MDI", (0, .05)), ("GOLF", (0, 0))):
        out.append(text(*(flat(model[n][0] + shift[0], model[n][1] + shift[1]) + [0, 4]), n, anchor="middle", size=10.5, on=True))
    out.append(text(*(flat(-.1, .3) + [0, 4]), "Sunshield", anchor="middle", on=True))
    at = flat(*model["LASCO"][:2])
    out += ["<circle cx='%.1f' cy='%.1f' r='4.5' fill='#0b5fd0' stroke='#fff' stroke-width='1.25'/>" % tuple(at), lead(at[0] + 44, at[1] + 16, *(at + [6, 2]), dot=False), text(at[0] + 48, at[1] + 20, "LASCO’s camera")]
    at = flat(model["UVCS"][0] + .17, model["UVCS"][1] - .17)
    out += [lead(at[0] + 14, at[1] + 42, *at), text(at[0] + 16, at[1] + 56, "UVCS", anchor="middle")]
    at = flat(*model["EIT"][:2])
    out += [lead(at[0] + 12, at[1] - 36, *at), text(at[0] + 14, at[1] - 41, "EIT", anchor="middle")]
    at = flat(-1.08, -1.13)
    out += ["<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='2'/>" % (at[0], at[1], at[0] + scale, at[1], INK), text(at[0] + scale/2, at[1] + 16, "1 meter", anchor="middle", quiet=True, size=11.5)]
    return "".join(out) + "</svg>"


def figure():
    return "<div class=\"for-wide\">%s</div><div class=\"for-phone\">%s</div>" % (drawing(False), drawing(True))


if __name__ == "__main__":
    report()
    page = PAGE.read_text(encoding="utf-8")
    slot = re.compile(r'(<figure class="wide diagram" id="figure-7">)(.*?)(<figcaption>)', re.S)
    if "--write" in sys.argv:
        page = slot.sub(lambda m: m[1] + figure() + m[3], page)
        PAGE.write_text(page, encoding="utf-8")
    print("\nSame as the annotations in index.html:", figure() in page)
