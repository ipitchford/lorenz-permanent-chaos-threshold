#!/usr/bin/env python3
"""Floating-point data for the first figure. Requires NumPy. Nothing in the proofs uses this file.

    python3 section_data.py > data/section.txt

For each r the program prints the saddle cycle (S), the first two hits of a branch of the unstable
manifold of the origin (T, folded), and the ordinates of successive downward hits of z = r-1,
folded by the symmetry (O). Orbits are stopped when they pass the cycle.
"""
import sys
import numpy as np

B, STEP = 8 / 3, 0.004


def field(p, r):
    x, y, z = p
    return np.array([10 * (y - x), r * x - y - x * z, x * y - B * z])


def rk4(p, r, h):
    a = field(p, r)
    b = field(p + h / 2 * a, r)
    c = field(p + h / 2 * b, r)
    return p + h / 6 * (a + 2 * b + 2 * c + field(p + h * c, r))


def hit(p, r, limit=20000):
    """Next downward hit of z = r-1 for a whole batch of starting points."""
    p, out = p.copy(), np.full(p.shape, np.nan)
    wait = np.ones(p.shape[1], bool)
    for _ in range(limit):
        q = rk4(p, r, STEP)
        new = wait & (p[2] > r - 1) & (q[2] <= r - 1)
        if new.any():
            s, h = p[:, new], np.zeros(new.sum())
            for _ in range(4):
                e = rk4(s, r[new], h)
                h = h - (e[2] - r[new] + 1) / field(e, r[new])[2]
            out[:, new] = rk4(s, r[new], h)
            wait &= ~new
        p = q
        if not wait.any():
            break
    return out


def cycles(r):
    """Newton iteration for the saddle cycle around the positive equilibrium."""
    a, c = np.sqrt(B * (r - 1)), np.sqrt((470 / 19 - r) / 0.6789)
    w = np.array([a - 1.733 * c, a - 3.049 * c])
    F = lambda v: hit(np.array([v[0], v[1], r - 1]), r)[:2] - v
    for _ in range(12):
        f, e = F(w), 1e-5
        g, k = (F(w + [[e], [0]]) - f) / e, (F(w + [[0], [e]]) - f) / e
        det = g[0] * k[1] - g[1] * k[0]
        w = w - np.array([f[0] * k[1] - f[1] * k[0], g[0] * f[1] - g[1] * f[0]]) / det
    if np.abs(F(w)).max() > 1e-6:
        raise RuntimeError("Newton iteration failed")
    return w


def tips(r):
    l = (np.sqrt(81 + 40 * r) - 11) / 2
    u = 1e-3
    z = (1 + l / 10) * u * u / (2 * l + B)
    q = hit(np.array([u + 0 * r, (1 + l / 10) * u, z]), r)
    return q, hit(-q * [[1], [1], [-1]], r)


def main():
    r = np.round(np.arange(23.6, 24.7301, 0.01), 4)
    p = cycles(r)
    for k in range(len(r)):
        print("S", r[k], f"{p[0, k]:.6f} {p[1, k]:.6f}")
    r = np.round(np.arange(23.6, 25.0001, 0.01), 4)
    q, a = tips(r)
    for k in range(len(r)):
        print("T", r[k], f"{abs(a[1, k]):.6f} {-abs(q[1, k]):.6f}")
    top = np.where(r < 24.735, np.interp(r, np.round(np.arange(23.6, 24.7301, 0.01), 4), p[1]), 99.0)
    n = 6
    rr, stop = np.repeat(r, n), np.repeat(top, n)
    rng = np.random.default_rng(1)
    w = np.repeat(q, n, axis=1)
    w[1] += rng.uniform(0.5, 4.5, w.shape[1])
    w[0] += 1.3 * (w[1] - np.repeat(q, n, axis=1)[1])
    live = np.ones(len(rr), bool)
    for step in range(70):
        w = hit(w, rr, 2500)
        y = np.where(w[0] > w[1], 1, -1) * w[1]
        live &= np.isfinite(y) & (y < stop)
        w[:, ~live] = np.nan
        if step >= 10:
            for k in np.flatnonzero(live):
                print("O", rr[k], f"{y[k]:.4f}")


if __name__ == "__main__":
    np.seterr(all="ignore")
    main()
