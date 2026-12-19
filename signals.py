"""Direct quadrature for the finite differences of section 5. Not a proof of a rate."""

import numpy as np
from scipy.special import roots_legendre
from pathlib import Path
import json

R = 1 / 40
center = np.array([-0.8, 0.8])
strength = 1e-6


def weight(u, v):
    z = (v - u) / 2
    return z / (2 * np.sqrt(1 - z * z))


def point(theta, r=R):
    return center[0] + r * np.cos(theta), center[1] + r * np.sin(theta)


def profile(theta, ell):
    p, q = point(theta)
    chi = np.maximum(-np.cos(4 * theta), 0) ** 6
    return chi * np.sin(2 * ell * theta) / (R * weight(p, q))


def signals(ell, t, nangle, ntau):
    # integrate signed radial strips at the actual displaced entry/exit points
    tau_nodes, tau_weights = roots_legendre(ntau)
    h = strength / ell**2
    ts = t[None, :]
    tau = h * tau_nodes[:, None]
    response = np.zeros((2, len(t)))
    ax, aw = roots_legendre(nangle)
    theta_map = (1 + np.sin(np.pi * ax / 2)) / 2
    theta_wt = aw * np.pi / 4 * np.cos(np.pi * ax / 2)
    for i in range(4):
        left = np.pi / 8 + i * np.pi / 2
        right = left + np.pi / 4

        def gate(z):
            p, q = point(z, R + tau * profile(z, ell))
            return np.where(ts <= 0, ts - p, q - ts)

        gl = gate(left) >= 0
        gr = gate(right) >= 0
        lower = np.full((ntau, len(t)), left)
        upper = np.full_like(lower, right)
        # Each patch has a monotone coordinate, hence at most one cut.
        for _ in range(55):
            mid = (lower + upper) / 2
            first = (gate(mid) >= 0) == gl
            lower = np.where(first, mid, lower)
            upper = np.where(first, upper, mid)
        cut = (lower + upper) / 2
        a = np.where(gl, left, cut)
        b = np.where(gr, right, cut)
        theta = a[:, :, None] + (b - a)[:, :, None] * theta_map
        speed = profile(theta, ell)
        r = R + tau[:, :, None] * speed
        u, v = point(theta, r)
        base = weight(u, v) * r * speed
        coeff = h * tau_weights[:, None] * (b - a)
        response[0] += np.sum(coeff * (base @ theta_wt), axis=0)
        root = np.sqrt(np.maximum(0, (ts[:, :, None] - u) * (v - ts[:, :, None])))
        response[1] += np.sum(coeff * ((base * root) @ theta_wt), axis=0)
    return response


def difference_area(ell, count):
    # Integrate the physical absolute area; split at every sine zero.
    x, w = roots_legendre(count)
    a, b = roots_legendre(10)
    h = strength / ell**2
    edges = np.unique(
        np.round(
            np.r_[
                np.arange(4 * ell + 1) * np.pi / (2 * ell),
                (1 + 2 * np.arange(8)) * np.pi / 8,
            ],
            14,
        )
    )
    widths = np.diff(edges)
    theta = edges[:-1, None] + widths[:, None] * (x + 1) / 2
    r = R + h * profile(theta, ell)[:, :, None] * a
    u, v = point(theta[:, :, None], r)
    y = np.abs(profile(theta, ell)) * ((r * weight(u, v)) @ b)
    return h * np.sum((widths * 0.5) * (y @ w))


def main():
    ts = np.r_[np.linspace(-0.825, -0.775, 61), 0, np.linspace(0.775, 0.825, 61)]
    results = []
    for ell in (8, 16, 32, 64, 128):
        area = difference_area(ell, 18)
        low = signals(ell, ts, 60 + 2 * ell, 5)
        high = signals(ell, ts, 100 + 3 * ell, 9)
        peak = np.max(np.abs(high.sum(axis=0)))
        rel = np.max(np.abs(low - high)) / peak
        assert rel < 2e-6 and abs(area / difference_area(ell, 30) - 1) < 2e-10
        print(
            ell,
            "area %.9g sampled peak %.9g scaled %.9g %.9g disagreement %.3g"
            % (area, peak, area * ell * ell, peak * ell**3.5, rel),
            flush=True,
        )
        results.append(
            dict(
                ell=ell,
                area=float(area),
                times=ts.tolist(),
                uniform=high[0].tolist(),
                soft=high[1].tolist(),
                peak=float(peak),
            )
        )
    Path(__file__).with_name("examples.json").write_text(
        json.dumps(results, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
