"""Second quadrature: angular cells first; clip radial strips explicitly."""

import numpy as np
from pathlib import Path
from scipy.special import roots_legendre
import json

F = np.longdouble
P = np.arccos(F(-1))
R = F(1) / 40
center = F(4) / 5


def jac(theta, r):
    z = center + r * (np.sin(theta) - np.cos(theta)) / 2
    return z / (2 * np.sqrt(1 - z * z))


def offset(ell, theta):
    c = np.maximum(-np.cos(4 * theta), 0) ** 6
    return c * np.sin(2 * ell * theta) / (10**6 * ell * ell * R * jac(theta, R))


def rule(m):
    z, w = roots_legendre(m)
    a = (1 + z.astype(F)) * P / 4
    return np.sin(a) ** 2, w.astype(F) * np.sin(2 * a) * P / 4


def reverse(ell, time):
    t = F(time)
    ingress = t < 0
    trig = np.cos if ingress else np.sin
    d = t + center if ingress else t - center
    y, wy = rule(35)
    x, wx = rule(25)
    total = F(0)
    for j in range(4):
        lo = P * (1 + 4 * j) / 8
        hi = lo + P / 4
        edges = [lo, hi]
        # both actual boundary crossings, instead of intersections of interpolants
        for sign in (-1, 1):

            def eq(a):
                return (R + sign * offset(ell, a)) * trig(a) - d

            if eq(lo) * eq(hi) < 0:
                a, b = lo, hi
                for _ in range(75):
                    m = (a + b) / 2
                    if (eq(a) < 0) == (eq(m) < 0):
                        a = m
                    else:
                        b = m
                edges.append((a + b) / 2)
        edges += [
            i * P / (2 * ell) for i in range(1, 4 * ell) if lo < i * P / (2 * ell) < hi
        ]
        edges = np.unique(edges)
        length = np.diff(edges)[:, None]
        u = edges[:-1, None] + length * y
        delta = offset(ell, u)
        r0 = -abs(delta)
        r1 = abs(delta)
        cut = d / trig(u) - R
        cap = (trig(u) > 0) == ingress
        r1 = np.where(cap, np.minimum(r1, cut), r1)
        r0 = np.where(cap, r0, np.maximum(r0, cut))
        length_r = np.maximum(0, r1 - r0)
        r = R + np.where(length_r > 0, r0, 0)[:, :, None] + length_r[:, :, None] * x
        angle = u[:, :, None]
        sky_x = r * (np.cos(angle) + np.sin(angle)) / 2
        half = center + r * (np.sin(angle) - np.cos(angle)) / 2
        response = 1 + np.sqrt(np.maximum(half**2 - (sky_x - t) ** 2, 0))
        mass = (r * jac(angle, r) * response) @ wx
        total += np.sum(length * wy * np.sign(delta) * length_r * mass)
    return total


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("examples.json").read_text())
    for d in data:
        primary = np.add(d["uniform"], d["soft"])
        j = np.argmax(abs(primary))
        t = d["times"][j]
        value = reverse(d["ell"], t)
        err = abs(value / primary[j] - 1)
        print(
            d["ell"],
            "t",
            round(t, 9),
            "reverse %.12g relative discrepancy %.4g" % (value, err),
        )
        assert err < 1e-5
