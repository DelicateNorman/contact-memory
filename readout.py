"""Read independent area splits from sample.cpp, including the iid control."""
import math
import sys

import numpy as np
from scipy.integrate import quad


def overlap(x):
    return (2 * math.acos(x / 2) - x * math.sqrt(1 - (x / 2) ** 2)) / math.pi


def local(t):
    def integrand(x):
        y = t * overlap(x)
        return 2 * x * (math.expm1(y) - y)

    return quad(integrand, 0, 2, epsabs=2e-14, epsrel=2e-14)[0]


def stats(a, m):
    # Cross-products between independent grids conditional on one trajectory.
    b = a - a.mean(axis=0)
    b[:, :2] *= m * math.exp(0.5)
    b[:, 2:4] *= m * math.e
    v, w, x, y, d, _ = b.T
    factor = len(a) / (len(a) - 1)
    return np.array([
        np.mean(a[:, 2:4]), np.mean(a[:, 5]),
        factor * (v @ y + w @ x) / (2 * len(v)),
        factor * (x @ y) / len(v),
        factor * ((x + y) @ d) / (2 * len(v)),
    ])


def run(m, k, data):
    table = np.loadtxt(data)
    assert len(table) >= 1000 and table.shape[1] == 6 and np.isfinite(table).all()
    assert (table[:, :4] >= 0).all() and (table[:, :4] <= 1).all()
    assert (table[:, :2] >= table[:, 2:4]).all()
    r = (1 / k) if k else 0
    target = np.array([
        math.exp(-1), math.exp(-2 * k / m) if k else 0,
        local(0.5) + 0.5 * r**2, local(1) + 2 * r**2, 3 * r,
    ])
    val = stats(table, m)
    batches = [stats(b, m) for b in np.array_split(table, 40)]
    err = np.std(batches, axis=0, ddof=1) / math.sqrt(len(batches))
    print("m", m, "kappa", k or "iid", "N", len(table))
    print("estimate", val.round(6))
    print("batch SE", err.round(6))
    print("targets ", target.round(6))
    assert abs(val[1] - target[1]) < 7 * err[1] + 1e-6


if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3])
