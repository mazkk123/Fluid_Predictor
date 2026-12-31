"""
    Fluid surface reconstruction: particles are splatted onto a grid and the
    half-density surface is extracted with naive surface nets.
"""
import numpy as np
from numba import njit, prange

from .engine import COMPUTE_LOCK

MAX_CELLS = 16_000_000


@njit(cache=True, parallel=True, fastmath=True)
def _splat(x, first, field, lo, cell, reach, volume):
    nx, ny, nz = field.shape
    r = int(np.ceil(reach / cell))
    k = 315.0 / (64.0 * np.pi * reach ** 3) * volume
    for i in prange(nx):
        for p in range(first[max(i - r, 0)], first[min(i + r + 1, nx)]):
            dx = (lo[0] + i * cell - x[p, 0]) ** 2
            if dx >= reach * reach:
                continue
            cj, ck = int((x[p, 1] - lo[1]) / cell), int((x[p, 2] - lo[2]) / cell)
            for j in range(max(cj - r, 0), min(cj + r + 2, ny)):
                dy = dx + (lo[1] + j * cell - x[p, 1]) ** 2
                if dy >= reach * reach:
                    continue
                for m in range(max(ck - r, 0), min(ck + r + 2, nz)):
                    d = dy + (lo[2] + m * cell - x[p, 2]) ** 2
                    if d < reach * reach:
                        field[i, j, m] += k * (1.0 - d / (reach * reach)) ** 3


@njit(cache=True)
def _nets(f, iso, lo, cell):
    nx, ny, nz = f.shape
    index = np.full((nx, ny, nz), -1, np.int32)
    count = 0
    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                s = 0
                for c in range(8):
                    s += f[i + (c & 1), j + ((c >> 1) & 1), k + (c >> 2)] > iso
                if 0 < s < 8:
                    index[i, j, k] = count
                    count += 1
    verts = np.empty((count, 3), np.float32)
    faces = np.empty((count * 6 + 6, 3), np.int32)
    nf = 0
    off = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]])
    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                v = index[i, j, k]
                if v < 0:
                    continue
                px = py = pz = 0.0
                m = 0
                for a in range(8):
                    for bit in (1, 2, 4):
                        if a & bit:
                            continue
                        b = a | bit
                        fa = f[i + off[a, 0], j + off[a, 1], k + off[a, 2]]
                        fb = f[i + off[b, 0], j + off[b, 1], k + off[b, 2]]
                        if (fa > iso) != (fb > iso):
                            t = (iso - fa) / (fb - fa)
                            px += off[a, 0] + t * (off[b, 0] - off[a, 0])
                            py += off[a, 1] + t * (off[b, 1] - off[a, 1])
                            pz += off[a, 2] + t * (off[b, 2] - off[a, 2])
                            m += 1
                verts[v, 0] = lo[0] + (i + px / m) * cell
                verts[v, 1] = lo[1] + (j + py / m) * cell
                verts[v, 2] = lo[2] + (k + pz / m) * cell
                # one quad for each crossed edge leaving this cell's low corner
                inside = f[i, j, k] > iso
                for axis in range(3):
                    di, dj, dk = int(axis == 0), int(axis == 1), int(axis == 2)
                    if (f[i + di, j + dj, k + dk] > iso) == inside:
                        continue
                    if axis == 0:
                        if j == 0 or k == 0:
                            continue
                        q = (index[i, j - 1, k - 1], index[i, j, k - 1], v, index[i, j - 1, k])
                    elif axis == 1:
                        if i == 0 or k == 0:
                            continue
                        q = (index[i - 1, j, k - 1], index[i - 1, j, k], v, index[i, j, k - 1])
                    else:
                        if i == 0 or j == 0:
                            continue
                        q = (index[i - 1, j - 1, k], index[i, j - 1, k], v, index[i - 1, j, k])
                    a, b, c, d = q
                    if not inside:
                        b, d = d, b
                    faces[nf] = (a, b, c)
                    faces[nf + 1] = (a, c, d)
                    nf += 2
    return verts, faces[:nf].copy()


def surface(x, spacing, detail=1.0):
    """ vertices, outward normals and triangles of the fluid surface """
    x = np.asarray(x, np.float64)
    reach = 2.6 * spacing
    cell = spacing / max(detail, 0.25)
    lo, hi = x.min(0) - reach - cell, x.max(0) + reach + cell
    cell = max(cell, float((np.prod(hi - lo) / MAX_CELLS) ** (1 / 3)))
    shape = tuple(np.ceil((hi - lo) / cell).astype(int) + 2)
    col = ((x[:, 0] - lo[0]) / cell).astype(np.int64)
    order = np.argsort(col, kind="stable")
    first = np.searchsorted(col[order], np.arange(shape[0] + 1))
    field = np.zeros(shape, np.float32)
    with COMPUTE_LOCK:
        _splat(x[order], first, field, lo, cell, reach, spacing ** 3)
        verts, faces = _nets(field, 0.42, lo, cell)
    normals = np.zeros_like(verts)
    if len(faces):
        a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
        fn = np.cross(b - a, c - a)
        for i in range(3):
            for axis in range(3):
                normals[:, axis] += np.bincount(faces[:, i], fn[:, axis], len(verts)).astype(np.float32)
        normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-12)
    return verts, normals, faces
