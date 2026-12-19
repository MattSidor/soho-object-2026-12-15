"""Compare force models for the path ("Other forces" in the technical notes).

Every model is fitted to the same nine positions with errors of 0.06 px in x and
0.04 px in y. Also gives the departure time under an extra force near SOHO.
Usage: python code/force_models.py
"""
import contextlib
import io

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

with contextlib.redirect_stdout(io.StringIO()):
    from fit_original_files import DRIFT, ERR, PX, sky, t, utc, x, y

S = sky(x, y)
START = [.09, -.03, .37, -.03, 4.6, 2.1]
SCALE = dict(qx=.003, qy=.003, k=.03, b=.3, px=.1, py=.1)


def accel(u, s, a, follow=False, qx=0., qy=0., k=0., b=0., side=None):
    """Push a away from the Sun, tilted by (qx, qy), decaying at rate k, plus b*a/r^2 from SOHO."""
    r = np.sqrt(s[0]**2 + s[1]**2 + s[2]**2)
    d = DRIFT*u if follow else 0j
    amp, g = a*np.exp(-k*u), b*a/r**3
    if side is not None:                       # push at right angles to the Sun's direction
        return [s[3], s[4], s[5], a*np.cos(side), a*np.sin(side), 0.]
    return [s[3], s[4], s[5], -amp*(d.real + qx) + g*s[0], -amp*(d.imag + qy) + g*s[1], -amp + g*s[2]]


def track(p, kw, t_eval=None, back=False):
    x0, y0, vx, vy, vz, a = p
    f = lambda u, s: accel(u, s, a, **kw)
    s0 = [x0, y0, 1, vx, vy, vz]
    if back:
        return solve_ivp(f, [0, -.5], s0, rtol=1e-9, atol=1e-11, dense_output=True).sol
    s = solve_ivp(f, [0, t[-1] + 1e-9], s0, t_eval=t, rtol=1e-9, atol=1e-11).y
    return (s[0] + 1j*s[1]) / s[2]


def fit(free=(), push=True, start=None, **fixed):
    """Returns parameters, chi-squared, rms misfit, errors, and time and distance of closest approach."""
    base = START if push else START[:5]
    unpack = lambda p: (list(p[:len(base)]) + ([] if push else [0.]),
                        {**fixed, **dict(zip(free, p[len(base):]))})
    def miss(p):
        d = (track(*unpack(p)) - S) / PX
        return np.r_[d.real/ERR[0], d.imag/ERR[1]]
    p0 = list(base) + list(start or [.3 if n == "b" else 1e-3 for n in free])
    scale = np.r_[[.09, .03, .37, .03, 4.6, 2.1][:len(base)], [SCALE.get(n, 1.) for n in free]]
    r = least_squares(miss, p0, x_scale=scale, diff_step=1e-5)
    se = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)))[len(base):]
    d = r.fun.reshape(2, 9) * ERR[:, None]
    pos = track(*unpack(r.x), back=True)(np.linspace(0, -.45, 20001))[:3]
    dist = np.sqrt((pos**2).sum(0))
    i = dist.argmin()
    return r.x, 2*r.cost, np.sqrt((d**2).sum()/9), se, utc[0] - .45*i/20000, dist[i]


def centered(power, sign, z0):
    """Best fit for a force from a point within 3 m of the camera only, falling as 1/r^power."""
    lim = 3/z0
    def run(p):
        c = lim*np.tanh(p[6:9])                # keeps each coordinate inside 3 m
        def f(u, s):
            r = np.array(s[:3]) - c
            g = sign*np.exp(p[5])*r/np.linalg.norm(r)**(power + 1)
            return [*s[3:], *g]
        sol = solve_ivp(f, [0, t[-1] + 1e-9], [p[0], p[1], 1, *p[2:5]], t_eval=t, rtol=1e-8, atol=1e-10)
        if sol.y.shape[1] < 9 or (sol.y[2] < .05).any():
            return np.full(18, 1e4)
        d = ((sol.y[0] + 1j*sol.y[1])/sol.y[2] - S)/PX
        return np.r_[d.real/ERR[0], d.imag/ERR[1]]
    best = None
    for cx in (-1., 1.):
        for cy in (-1., 1.):
            for vz, la in ((4.6, .7), (2.5, 1.5), (6., 0.)):
                r = least_squares(run, [.09, -.03, .37, -.03, vz, la, cx, cy, 0.], diff_step=1e-5, max_nfev=150,
                                  x_scale=[.09, .03, .37, .03, 4.6, 1, 1, 1, 1])
                best = r if best is None or r.cost < best.cost else best
    return 2*best.cost, np.sqrt(((best.fun.reshape(2, 9)*ERR[:, None])**2).sum()/9)


def without(skip, *where):
    """Time when Z = 0 for an unweighted steady push, leaving out the first sightings."""
    seen = sky(*where)
    f = lambda p: (((p[0] + p[2]*t + 1j*(p[1] + p[3]*t))/(1 + p[4]*t - p[5]*t**2/2) - seen)/PX)[skip:].view(float)
    p = least_squares(f, START, x_scale="jac").x
    return utc[0] + (p[4] - np.sqrt(p[4]**2 + 2*p[5]))/p[5]


def clock(u):
    return "20:%05.2f" % ((u - 20)*60)


if __name__ == "__main__":
    tests = [
        ("Steady push", (), {}),
        ("Steady push, follows the Sun", (), dict(follow=True)),
        ("Push decaying with time", ("k",), {}),
        ("Push in any direction", ("qx", "qy"), {}),
        ("Any direction, follows the Sun", ("qx", "qy"), dict(follow=True)),
        ("Push plus 1/r^2 force from SOHO", ("b",), {}),
        ("Any direction plus 1/r^2 force", ("b", "qx", "qy"), dict(follow=True)),
    ]
    print("%-34s %s %9s %9s %6s  closest" % ("model", "par", "chi2", "BIC", "rms"))
    for name, free, kw in tests:
        p, c, rms, se, when, _ = fit(free, **kw)
        extra = "  ".join("%s %.4f +- %.4f" % (n, v, e) for n, v, e in zip(free, p[6:], se))
        print("%-34s %3d %9.1f %9.1f %6.3f  %s  %s" % (name, len(p), c, c + len(p)*np.log(18), rms, clock(when), extra))
    best = min((fit(("side",), start=[s]) for s in (-2., 0., 2.)), key=lambda r: r[1])
    print("%-34s %3d %9.0f %9.0f %6.2f" % ("Push at right angles to the Sun", 7, best[1], best[1] + 7*np.log(18), best[2]))
    none = fit((), push=False)
    print("%-34s %3d %9.0f %9.0f %6.2f" % ("No force", 5, none[1], none[1] + 5*np.log(18), none[2]))

    for z0 in (6, 35):
        got = [centered(n, s_, z0) for n in (1, 2, 3) for s_ in (-1, 1)]
        print("SOHO-centered force only, center free within 3 m, Z0 = %d m: chi2 %.0f to %.0f, rms %.2f to %.2f" % (
            z0, min(g[0] for g in got), max(g[0] for g in got), min(g[1] for g in got), max(g[1] for g in got)))
        print("   ", ["%+d/r^%d: %.0f, rms %.2f" % (s_, n, g[0], g[1]) for (n, s_), g in zip([(n, s_) for n in (1, 2, 3) for s_ in (-1, 1)], got)])

    print("\nDeparture time against the strength b of an extra 1/r^2 force (direction free)")
    for b in (-.5, -.2, 0, .2, .5, .8, 1.2, 1.6, 2.0):
        p, c, _, _, when, dist = fit(("qx", "qy"), follow=True, b=b)
        print("b %5.1f  chi2 %5.1f  closest approach %s at %.3f Z0" % (b, c, clock(when), dist))

    with contextlib.redirect_stdout(io.StringIO()):
        from fit_original_files import p as main
    print("\nUnweighted steady push without the first sightings, with pixel and Sun-center errors")
    rng = np.random.default_rng(1)
    for skip in (0, 1, 2):
        runs = [without(skip, x + rng.normal(0, ERR[0], 9), y + rng.normal(0, ERR[1], 9), 504.8 + rng.normal(), 532.5 + rng.normal())
                for _ in range(2000)]
        print("without %d: %s (%s to %s)" % (skip, clock(without(skip, x, y)), *map(clock, np.percentile(runs, [2.5, 97.5]))))
    speed = np.sqrt(main[4]**2 + 2*main[5])
    print("\nExtra minutes for a start 3 m behind the camera:",
          ", ".join("%d m: %.1f" % (z, 180/(speed*z)) for z in (6, 13, 38, 79, 170)))
