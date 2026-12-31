"""
    Tanks and colliders as signed distance shapes. Walls act on the fluid by
    filling in the part of each particle's kernel that lies behind them, so no
    boundary particles are needed.
"""
import math

import numpy as np
from numba import njit, prange

SHAPE_ID = {"Box": 0, "Cuboid": 0, "Sphere": 1, "Cylinder": 2, "Capsule": 3}


@njit(cache=True, inline="always")
def sdf(t, x, y, z, sx, sy, sz):
    """ distance (negative inside) and outward normal of a centred shape with full extents s """
    if t == 0:
        ax, ay, az = abs(x) - sx * 0.5, abs(y) - sy * 0.5, abs(z) - sz * 0.5
        gx, gy, gz = (1.0 if x >= 0 else -1.0), (1.0 if y >= 0 else -1.0), (1.0 if z >= 0 else -1.0)
        ox, oy, oz = max(ax, 0.0), max(ay, 0.0), max(az, 0.0)
        o = math.sqrt(ox * ox + oy * oy + oz * oz)
        if o > 1e-12:
            return o, gx * ox / o, gy * oy / o, gz * oz / o
        if ax >= ay and ax >= az:
            return ax, gx, 0.0, 0.0
        if ay >= az:
            return ay, 0.0, gy, 0.0
        return az, 0.0, 0.0, gz
    if t == 2:
        r = math.sqrt(x * x + z * z)
        nx, nz = (x / r, z / r) if r > 1e-9 else (1.0, 0.0)
        ar, ay = r - sx * 0.5, abs(y) - sy * 0.5
        gy = 1.0 if y >= 0 else -1.0
        orr, oy = max(ar, 0.0), max(ay, 0.0)
        o = math.sqrt(orr * orr + oy * oy)
        if o > 1e-12:
            return o, nx * orr / o, gy * oy / o, nz * orr / o
        if ar >= ay:
            return ar, nx, 0.0, nz
        return ay, 0.0, gy, 0.0
    if t == 3:
        half = max(sy * 0.5 - sx * 0.5, 0.0)
        y = y - min(max(y, -half), half)
    r = math.sqrt(x * x + y * y + z * z)
    if r < 1e-9:
        return -sx * 0.5, 0.0, 1.0, 0.0
    return r - sx * 0.5, x / r, y / r, z / r


@njit(cache=True, inline="always")
def _surface(s, px, py, pz, tt, tc, ts, cols):
    """
        surface s of the scene: distance to it, normal pointing into the fluid
        and the wall velocity. Flat tank faces are separate surfaces so that
        corners are handled properly
    """
    x, y, z = px - tc[0], py - tc[1], pz - tc[2]
    if s < 6:
        if tt == 0:
            a = s // 2
            sign = 1.0 if s % 2 == 0 else -1.0
            v = x if a == 0 else (y if a == 1 else z)
            d = ts[a] * 0.5 + sign * v
            return d, (sign if a == 0 else 0.0), (sign if a == 1 else 0.0), (sign if a == 2 else 0.0), 0.0, 0.0, 0.0
        if tt == 2 and s < 3:
            if s < 2:
                sign = 1.0 if s == 0 else -1.0
                return ts[1] * 0.5 + sign * y, 0.0, sign, 0.0, 0.0, 0.0, 0.0
            r = math.sqrt(x * x + z * z)
            if r < 1e-9:
                return ts[0] * 0.5, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0
            return ts[0] * 0.5 - r, -x / r, 0.0, -z / r, 0.0, 0.0, 0.0
        if tt != 2 and s == 0:
            d, nx, ny, nz = sdf(tt, x, y, z, ts[0], ts[1], ts[2])
            return -d, -nx, -ny, -nz, 0.0, 0.0, 0.0
        return 1e9, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0
    c = cols[s - 6]
    x, y, z = px - c[1], py - c[2], pz - c[3]
    # columns of the rotation matrix are the collider's axes
    lx = c[7] * x + c[10] * y + c[13] * z
    ly = c[8] * x + c[11] * y + c[14] * z
    lz = c[9] * x + c[12] * y + c[15] * z
    d, nx, ny, nz = sdf(int(c[0]), lx, ly, lz, c[4], c[5], c[6])
    return (d, c[7] * nx + c[8] * ny + c[9] * nz, c[10] * nx + c[11] * ny + c[12] * nz,
            c[13] * nx + c[14] * ny + c[15] * nz, c[16], c[17], c[18])


@njit(cache=True, parallel=True, fastmath=True)
def wall_terms(x, h, share, slope, tt, tc, ts, cols):
    """ kernel share behind walls, its gradient, and gradient . wall velocity """
    n = x.shape[0]
    lam = np.zeros(n)
    g = np.zeros((n, 3))
    bf = np.zeros(n)
    m = len(share) - 1
    ns = 6 + len(cols)
    for i in prange(n):
        free = 1.0
        g0 = g1 = g2 = b = 0.0
        for s in range(ns):
            d, nx, ny, nz, vx, vy, vz = _surface(s, x[i, 0], x[i, 1], x[i, 2], tt, tc, ts, cols)
            if d >= h:
                continue
            q = max(d, 0.0) / h * m
            k = min(int(q), m - 1)
            f = q - k
            L = share[k] * (1 - f) + share[k + 1] * f
            D = slope[k] * (1 - f) + slope[k + 1] * f
            u = 1.0 - L
            g0 = g0 * u + free * D * nx
            g1 = g1 * u + free * D * ny
            g2 = g2 * u + free * D * nz
            b = b * u + free * D * (nx * vx + ny * vy + nz * vz)
            free *= u
        lam[i] = 1.0 - free
        g[i, 0], g[i, 1], g[i, 2] = g0, g1, g2
        bf[i] = b
    return lam, g, bf


@njit(cache=True, parallel=True)
def collide(x, v, margin, skin, bounce, friction, tt, tc, ts, cols):
    """ keep particles outside walls. friction acts within skin of a surface """
    n = x.shape[0]
    ns = 6 + len(cols)
    for i in prange(n):
        for s in range(ns):
            d, nx, ny, nz, wx, wy, wz = _surface(s, x[i, 0], x[i, 1], x[i, 2], tt, tc, ts, cols)
            if d >= skin:
                continue
            rx, ry, rz = v[i, 0] - wx, v[i, 1] - wy, v[i, 2] - wz
            vn = rx * nx + ry * ny + rz * nz
            tx, ty, tz = rx - vn * nx, ry - vn * ny, rz - vn * nz
            if d < margin:
                push = margin - d
                x[i, 0] += push * nx
                x[i, 1] += push * ny
                x[i, 2] += push * nz
                if vn < 0:
                    vn = -vn * bounce
            k = 1.0 - friction
            v[i, 0] = wx + tx * k + vn * nx
            v[i, 1] = wy + ty * k + vn * ny
            v[i, 2] = wz + tz * k + vn * nz


@njit(cache=True, parallel=True)
def clearance(x, tt, tc, ts, cols):
    """ distance from each point to the nearest wall, negative when outside the fluid domain """
    out = np.empty(len(x))
    for i in prange(len(x)):
        m = 1e9
        for s in range(6 + len(cols)):
            m = min(m, _surface(s, x[i, 0], x[i, 1], x[i, 2], tt, tc, ts, cols)[0])
        out[i] = m
    return out


@njit(cache=True, parallel=True)
def inside(x, t, c, s, grow):
    """ mask of points within a shape enlarged by grow """
    out = np.empty(len(x), np.bool_)
    for i in prange(len(x)):
        out[i] = sdf(t, x[i, 0] - c[0], x[i, 1] - c[1], x[i, 2] - c[2], s[0], s[1], s[2])[0] < grow
    return out


def rotation(deg):
    a, b, c = np.radians(deg)
    rx = np.array([[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]])
    ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    rz = np.array([[math.cos(c), -math.sin(c), 0], [math.sin(c), math.cos(c), 0], [0, 0, 1]])
    return rz @ ry @ rx


def pack_colliders(colliders, t=0.0):
    """ collider table at time t: shape, centre, size, rotation, velocity """
    out = np.zeros((len(colliders), 19))
    for row, c in zip(out, colliders):
        w = 2 * math.pi * c["frequency"]
        sway = np.array(c["sway"], float)
        row[0] = SHAPE_ID[c["shape"]]
        row[1:4] = np.array(c["position"]) + sway * math.sin(w * t)
        row[4:7] = c["size"]
        row[7:16] = rotation(c["rotation"]).ravel()
        row[16:19] = sway * w * math.cos(w * t)
    return out


def pack_tank(tank):
    return SHAPE_ID[tank["type"]], np.array(tank["position"], float), np.array(tank["size"], float)
