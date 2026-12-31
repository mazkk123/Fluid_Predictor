"""
    Smoothing kernels with compact support h, and the tables that describe how
    much of a kernel is cut off by a flat wall at a given distance.
"""
import math

import numpy as np
from numba import njit

CUBIC, WENDLAND, MULLER = 0, 1, 2


@njit(cache=True, fastmath=True, inline="always")
def W(r, h, kind):
    if r >= h:
        return 0.0
    q = r / h
    if kind == CUBIC:
        k = 8.0 / (math.pi * h * h * h)
        if q <= 0.5:
            return k * (6.0 * q * q * (q - 1.0) + 1.0)
        return k * 2.0 * (1.0 - q) ** 3
    if kind == WENDLAND:
        return 21.0 / (2.0 * math.pi * h ** 3) * (1.0 - q) ** 4 * (4.0 * q + 1.0)
    return 315.0 / (64.0 * math.pi * h ** 3) * (1.0 - q * q) ** 3


@njit(cache=True, fastmath=True, inline="always")
def dW(r, h, kind):
    """ radial derivative, always <= 0. MULLER pairs the Poly6 value with the Spiky gradient """
    if r >= h or r < 1e-9:
        return 0.0
    q = r / h
    if kind == CUBIC:
        k = 48.0 / (math.pi * h ** 4)
        if q <= 0.5:
            return k * q * (3.0 * q - 2.0)
        return -k * (1.0 - q) ** 2
    if kind == WENDLAND:
        return -210.0 / (math.pi * h ** 4) * q * (1.0 - q) ** 3
    return -45.0 / (math.pi * h ** 4) * (1.0 - q) ** 2


def lattice_volume(spacing, h, kind):
    """ particle volume that makes a perfect cubic lattice sum to exactly rest density """
    m = int(math.ceil(h / spacing))
    total = 0.0
    for i in range(-m, m + 1):
        for j in range(-m, m + 1):
            for k in range(-m, m + 1):
                total += W(spacing * math.sqrt(i * i + j * j + k * k), h, kind)
    return 1.0 / total


def wall_tables(h, kind, n=256):
    """
        returns (share, slope) sampled at distances 0..h from a flat wall.
        share is the kernel volume behind the wall, slope its derivative
    """
    r = np.linspace(0.0, h, n * 8 + 1)
    w = np.array([W(x, h, kind) for x in r])
    dr = r[1] - r[0]
    f = w * r * 2.0 * np.pi
    seg = 0.5 * (f[1:] + f[:-1]) * dr
    area = np.append(np.cumsum(seg[::-1])[::-1], 0.0)           # kernel integral over the plane
    seg = 0.5 * (area[1:] + area[:-1]) * dr
    share = np.append(np.cumsum(seg[::-1])[::-1], 0.0)
    share *= 0.5 / share[0]
    return share[::8].copy(), -area[::8].copy()
