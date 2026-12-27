"""Stationary avoidance by cap integration; independent of path sampling."""
import math
import sys

import numpy as np
from scipy.special import roots_legendre, eval_legendre


def quad(n, a, b):
    u, w = roots_legendre(n)
    return (b - a) / 2 * u + (b + a) / 2, (b - a) / 2 * w


def patch(n, radius, angle):
    # One quarter of a two-cap union. Sum weights over the symmetry orbit.
    c, s = math.cos(angle / 2), math.sin(angle / 2)
    parts = []
    cut = min(radius, angle / 2)
    r, w = quad(n, 0, cut)
    parts.append((r, w, np.zeros(n)))
    if radius > cut:
        # The square-root angular endpoint is smoothed by r=cut+u^2.
        u, w = quad(n, 0, math.sqrt(radius - cut))
        r = cut + u**2
        parts.append((r, 2 * u * w, np.arccos(np.clip(s / c / np.tan(r), -1, 1))))
    nodes = []
    v, z = quad(n + 1, 0, 1)
    for r, w, lo in parts:
        for a, b, start in zip(r, w, lo):
            p = start + (np.pi - start) * v
            x = s * np.cos(a) - c * np.sin(a) * np.cos(p)
            y = np.sin(a) * np.sin(p)
            height = c * np.cos(a) + s * np.sin(a) * np.cos(p)
            wt = b * np.sin(a) * (np.pi - start) / np.pi * z
            nodes.append(np.array([x, y, height, wt]))
    x, y, height, wt = np.hstack(nodes)
    assert x.min() >= -1e-13 and y.min() >= -1e-13
    return x, y, height, wt


def pair_polys(x, y, z, count):
    # Average Legendre polynomials over the two reflections.
    size = len(x)
    out = np.zeros((count, size, size))
    for i in (-1, 1):
        for j in (-1, 1):
            u = i * np.outer(x, x) + j * np.outer(y, y) + np.outer(z, z)
            a, b = 1, u
            for ell in range(1, count + 1):
                out[ell - 1] += b / 4
                a, b = b, ((2 * ell + 1) * u * b - ell * a) / (ell + 1)
    return out


def mode(polys, wt, degrees, decay):
    # Top mode normalized to constant component 1, then its squared norm.
    vec = np.sqrt(wt)
    shape = (len(vec), len(vec))
    table = polys.reshape(len(degrees), -1)
    scale = 2 * degrees + 1
    loss = wt.sum()
    for _ in range(40):
        coeff = scale * decay / (1 - loss - decay)
        kernel = (coeff @ table).reshape(shape)
        sol = np.linalg.solve(np.eye(len(wt)) + kernel * np.outer(vec, vec), vec)
        if abs(sol @ vec - loss) < 2e-15 * loss:
            break
        loss = sol @ vec
    else:
        raise RuntimeError("eigenvalue iteration")
    mass = sol * vec
    amplitudes = table @ np.outer(mass, mass).ravel()
    norm = 1 + (coeff / (1 - loss - decay)) @ amplitudes
    return loss, norm, mass

def compute(m, order, cutoff):
    n = m * m
    radius = 2 * math.asin(1 / m)
    degree = np.arange(1, math.ceil(math.sqrt(m * cutoff)) + 1)
    decay = np.exp(-degree * (degree + 1) / m)
    z, w = quad(order + 2, 0, 1 / n)
    basis = eval_legendre(degree[:, None], 1 - 2 * z)
    loss, norm, mass = mode(basis[:, :, None] * basis[:, None, :], w, degree, decay)
    mean = np.exp(n * np.log1p(-loss)) / norm
    moments = basis @ mass
    variance = covariance = total = 0
    edges = [0, 2 * radius, 2 / math.sqrt(m), 6 / math.sqrt(m), math.pi]
    for left, right in zip(edges, edges[1:]):
        angles, weights = quad(2 * order + 5, left, right)
        for angle, weight in zip(angles, weights):
            x, y, z, wt = patch(order, radius, angle)
            pol = pair_polys(x, y, z, len(degree))
            l2, n2, measure = mode(pol, wt, degree, decay)
            s, c = math.sin(angle / 2), math.cos(angle / 2)
            proj = sum(eval_legendre(degree[:, None], c*z + sign*s*x)
                       for sign in [-1, 1]) / 2
            cross = (2 * degree + 1) * decay / ((1-loss-decay)*(1-l2-decay))
            product = 1 + (cross * moments) @ (proj @ measure)
            d = n * (np.log1p(-l2) - 2 * np.log1p(-loss))
            w = weight * math.sin(angle) / 2
            variance += w * np.expm1(d + np.log(norm * norm / n2))
            covariance += w * np.expm1(d / 2 + np.log(norm * product / n2))
            total += w
    assert abs(total-1) < 1e-12
    # moment normalizations used by readout.py
    first = np.exp(n / 2 * np.log1p(-loss)) / norm
    return mean, covariance * n * np.exp(1.5) * mean * first, variance * n * math.exp(2)*mean**2


if __name__ == "__main__":
    for m in map(int, sys.argv[1:]):
        for order, cutoff in [(3, 30), (5, 43)]:
            print("operator", m, order, *np.round(compute(m, order, cutoff), 8), flush=True)
