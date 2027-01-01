"""
    Fluid surface reconstruction.

    Particles are splatted onto a grid, and the half-density level of that field
    is turned into a signed distance field (negative inside the fluid). Walls and
    colliders are cut out of it as distance shapes, so water lies flat against
    them. The field is then meshed with marching cubes or surface nets, or sent
    to the viewer, which ray marches it directly.
"""
import numpy as np
from numba import njit, prange

from . import boundaries as bd
from .engine import COMPUTE_LOCK

METHODS = {"cubes": "Marching cubes", "nets": "Surface nets"}
MAX_CELLS = 16_000_000
ISO = 0.42
BAND = 12                       # cells of distance kept in a volume sent to the viewer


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


@njit(cache=True, parallel=True)
def _start_distance(f, iso, cell):
    """ distance next to the surface from the field gradient. Far nodes get a large value """
    nx, ny, nz = f.shape
    out = np.empty((nx, ny, nz), np.float32)
    big = np.float32(1e6)
    for i in prange(nx):
        for j in range(ny):
            for k in range(nz):
                c = f[i, j, k]
                inside = c > iso
                near = False
                g = 0.0
                for axis in range(3):
                    di, dj, dk = int(axis == 0), int(axis == 1), int(axis == 2)
                    a = f[max(i - di, 0), max(j - dj, 0), max(k - dk, 0)]
                    b = f[min(i + di, nx - 1), min(j + dj, ny - 1), min(k + dk, nz - 1)]
                    near = near or (a > iso) != inside or (b > iso) != inside
                    # the steeper side, which stays correct where the field levels off
                    g += max(abs(b - a) * 0.5, abs(b - c), abs(c - a)) ** 2 if near else (0.5 * (b - a)) ** 2
                if near:
                    d = min(abs(iso - c) / max(np.sqrt(g), 1e-9), 1.0) * cell
                else:
                    d = big
                out[i, j, k] = -d if inside else d
    return out


@njit(cache=True)
def _sweep(d, cell):
    """ fast sweeping: spread the distance outwards from the nodes next to the surface """
    nx, ny, nz = d.shape
    fixed = np.abs(d) < 1e5
    for s in range(8):
        for a in range(nx):
            i = a if s & 1 else nx - 1 - a
            for b in range(ny):
                j = b if s & 2 else ny - 1 - b
                for c in range(nz):
                    k = c if s & 4 else nz - 1 - c
                    if fixed[i, j, k]:
                        continue
                    x = min(abs(d[max(i - 1, 0), j, k]), abs(d[min(i + 1, nx - 1), j, k]))
                    y = min(abs(d[i, max(j - 1, 0), k]), abs(d[i, min(j + 1, ny - 1), k]))
                    z = min(abs(d[i, j, max(k - 1, 0)]), abs(d[i, j, min(k + 1, nz - 1)]))
                    if x > y:
                        x, y = y, x
                    if y > z:
                        y, z = z, y
                    if x > y:
                        x, y = y, x
                    u = x + cell
                    if u > y:
                        u = 0.5 * (x + y + np.sqrt(max(2 * cell * cell - (x - y) ** 2, 0.0)))
                        if u > z:
                            q = x + y + z
                            u = (q + np.sqrt(max(q * q - 3 * (x * x + y * y + z * z - cell * cell), 0.0))) / 3
                    if u < abs(d[i, j, k]):
                        d[i, j, k] = u if d[i, j, k] > 0 else -u


@njit(cache=True, parallel=True)
def _cut(d, lo, cell, skin, walls, tt, tc, ts, cols):
    """ keep the fluid inside the tank and outside the colliders """
    nx, ny, nz = d.shape
    for i in prange(nx):
        x = lo[0] + i * cell
        for j in range(ny):
            y = lo[1] + j * cell
            for k in range(nz):
                z = lo[2] + k * cell
                v = d[i, j, k]
                if walls:
                    v = max(v, bd.sdf(tt, x - tc[0], y - tc[1], z - tc[2], ts[0], ts[1], ts[2])[0] + skin)
                for n in range(len(cols)):
                    c = cols[n]
                    px, py, pz = x - c[1], y - c[2], z - c[3]
                    v = max(v, -bd.sdf(int(c[0]), c[7] * px + c[10] * py + c[13] * pz, c[8] * px + c[11] * py + c[14] * pz,
                                       c[9] * px + c[12] * py + c[15] * pz, c[4], c[5], c[6])[0])
                d[i, j, k] = v


def _blur(f):
    """ one binomial smoothing pass along every axis """
    for axis in range(3):
        g = np.moveaxis(f, axis, 0)
        inner = 0.25 * (g[:-2] + g[2:]) + 0.5 * g[1:-1]
        g[1:-1] = inner


def _mirrored(x, tank, reach):
    """ reflect particles in flat walls, so that the field does not fade out next to them """
    if tank["type"] not in ("Cuboid", "Cylinder"):
        return x
    axes = range(3) if tank["type"] == "Cuboid" else (1,)
    for a in axes:
        for sign in (-1, 1):
            wall = tank["position"][a] + sign * tank["size"][a] / 2
            near = x[np.abs(x[:, a] - wall) < reach].copy()
            near[:, a] = 2 * wall - near[:, a]
            x = np.concatenate([x, near])
    return x


def volume(x, spacing, detail=1.0, smooth=1, tank=None, colliders=(), time=0.0, limit=MAX_CELLS, side=None):
    """
        signed distance to the fluid surface on a grid: (field, corner, cell size).
        tank is left out for imported particles, whose walls are not known
    """
    x = np.asarray(x, np.float64)
    reach = 2.6 * spacing
    cell = spacing / max(detail, 0.25)
    lo, hi = x.min(0) - reach, x.max(0) + reach
    cell = max(cell, float((np.prod(hi - lo) / limit) ** (1 / 3)))
    if side:
        cell = max(cell, float((hi - lo).max()) / (side - 6))
    lo, hi = lo - 2 * cell, hi + 2 * cell
    shape = tuple(np.ceil((hi - lo) / cell).astype(int) + 1)
    if tank:
        x = _mirrored(x, tank, reach)
        x = x[((x > lo - reach) & (x < hi + reach)).all(1)]
    col = np.clip(np.floor((x[:, 0] - lo[0]) / cell).astype(np.int64), 0, shape[0] - 1)
    order = np.argsort(col, kind="stable")
    first = np.searchsorted(col[order], np.arange(shape[0] + 1))
    field = np.zeros(shape, np.float32)
    with COMPUTE_LOCK:
        _splat(x[order], first, field, lo, cell, reach, spacing ** 3)
        for _ in range(smooth):
            _blur(field)
        d = _start_distance(field, ISO, cell)
        _sweep(d, cell)
        packed = bd.pack_tank(tank or dict(type="Box", position=(0, 0, 0), size=(1, 1, 1)))
        _cut(d, lo, cell, 1e-3 * cell, tank is not None, *packed, bd.pack_colliders(colliders, time))
    for axis in range(3):                       # the surface must close before the grid ends
        g = np.moveaxis(d, axis, 0)
        g[0], g[-1] = np.maximum(g[0], cell), np.maximum(g[-1], cell)
    return d, lo, cell


# --------------------------------------------------------------- MARCHING CUBES --------------------------------------------------------------

def _cases():
    """
        triangle table of all 256 cases, derived instead of typed in. On every
        cube face the inside corners are cut off run by run. Both cubes that
        share a face make the same cuts, so the mesh has no holes
    """
    edges = [(a, a | bit) for bit in (1, 2, 4) for a in range(8) if not a & bit]
    number = {frozenset(e): i for i, e in enumerate(edges)}
    corner = lambda axis, side, u, v: side << axis | u << (axis + 1) % 3 | v << (axis + 2) % 3
    faces = []
    for axis in range(3):
        ring = [(0, 0), (1, 0), (1, 1), (0, 1)]
        faces.append([corner(axis, 1, *q) for q in ring])
        faces.append([corner(axis, 0, *q) for q in ring[::-1]])
    table = []
    for case in range(256):
        follow = {}
        for face in faces:
            on = [case >> c & 1 for c in face]
            for i in range(4):
                if on[i] and not on[i - 1]:     # an inside run starts here, find where it ends
                    j = i
                    while on[(j + 1) % 4]:
                        j += 1
                    start = number[frozenset((face[i - 1], face[i]))]
                    end = number[frozenset((face[j % 4], face[(j + 1) % 4]))]
                    follow[start] = end
        tris = []
        while follow:
            loop = [next(iter(follow))]
            while (n := follow.pop(loop[-1])) != loop[0]:
                loop.append(n)
            tris += [(loop[0], loop[i], loop[i + 1]) for i in range(1, len(loop) - 1)]
        table.append(tris)
    width = max(map(len, table))
    out = np.full((256, width, 3), -1, np.int8)
    for row, tris in zip(out, table):
        if tris:
            row[:len(tris)] = tris
    return out, np.array(edges, np.int64)


TRIANGLES, EDGES = _cases()


@njit(cache=True)
def _cubes(d, lo, cell, table, edges):
    """ marching cubes with shared vertices, negative values are inside """
    nx, ny, nz = d.shape
    nv = nt = 0
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                s = d[i, j, k] < 0
                nv += (i + 1 < nx and (d[i + 1, j, k] < 0) != s) + (j + 1 < ny and (d[i, j + 1, k] < 0) != s)
                nv += k + 1 < nz and (d[i, j, k + 1] < 0) != s
                if i + 1 < nx and j + 1 < ny and k + 1 < nz:
                    case = 0
                    for c in range(8):
                        case |= int(d[i + (c & 1), j + (c >> 1 & 1), k + (c >> 2)] < 0) << c
                    for t in range(table.shape[1]):
                        nt += table[case, t, 0] >= 0
    verts, faces = np.empty((nv, 3), np.float32), np.empty((nt, 3), np.int32)
    ids = np.full((2, ny, nz, 3), -1, np.int32)         # vertices on the edges that leave each node of two layers
    v = f = 0
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                a = d[i, j, k]
                for axis in range(3):
                    p, q, r = i + (axis == 0), j + (axis == 1), k + (axis == 2)
                    if p >= nx or q >= ny or r >= nz:
                        continue
                    b = d[p, q, r]
                    if (a < 0) == (b < 0):
                        continue
                    t = a / (a - b)
                    verts[v, 0] = lo[0] + (i + (t if axis == 0 else 0.0)) * cell
                    verts[v, 1] = lo[1] + (j + (t if axis == 1 else 0.0)) * cell
                    verts[v, 2] = lo[2] + (k + (t if axis == 2 else 0.0)) * cell
                    ids[i & 1, j, k, axis] = v
                    v += 1
        if i == 0:
            continue
        for j in range(ny - 1):
            for k in range(nz - 1):
                case = 0
                for c in range(8):
                    case |= int(d[i - 1 + (c & 1), j + (c >> 1 & 1), k + (c >> 2)] < 0) << c
                for t in range(table.shape[1]):
                    if table[case, t, 0] < 0:
                        break
                    for m in range(3):
                        e = table[case, t, m]
                        c = edges[e, 0]
                        faces[f, m] = ids[(i - 1 + (c & 1)) & 1, j + (c >> 1 & 1), k + (c >> 2), e // 4]
                    f += 1
    return verts, faces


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


@njit(cache=True, parallel=True)
def _occlusion(d, lo, cell, verts, normals, reach):
    """ how open the surroundings of each vertex are, from distances sampled along its normal """
    out = np.empty(len(verts), np.float32)
    top = np.array(d.shape) - 1.001
    for v in prange(len(verts)):
        shut, weight = 0.0, 1.0
        for s in range(1, 6):
            h = reach * s / 5
            p = np.empty(3)
            for a in range(3):
                p[a] = min(max((verts[v, a] + normals[v, a] * h - lo[a]) / cell, 0.0), top[a])
            i, j, k = int(p[0]), int(p[1]), int(p[2])
            x, y, z = p[0] - i, p[1] - j, p[2] - k
            q = 0.0
            for c in range(8):
                a, b, e = c & 1, c >> 1 & 1, c >> 2
                q += d[i + a, j + b, k + e] * (x if a else 1 - x) * (y if b else 1 - y) * (z if e else 1 - z)
            shut += weight * max(h - q, 0.0)
            weight *= 0.7
        out[v] = max(1.0 - 1.2 * shut / reach, 0.0)
    return out


def _normals(verts, faces):
    normals = np.zeros_like(verts)
    if len(faces):
        a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
        fn = np.cross(b - a, c - a)
        for i in range(3):
            for axis in range(3):
                normals[:, axis] += np.bincount(faces[:, i], fn[:, axis], len(verts)).astype(np.float32)
        normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-12)
    return normals


def surface(x, spacing, detail=1.0, method="cubes", occlusion=False, **options):
    """ vertices, outward normals and triangles of the fluid surface, and openness per vertex if asked for """
    if method not in METHODS:
        raise ValueError("Unknown surface method")
    d, lo, cell = volume(x, spacing, detail, **options)
    with COMPUTE_LOCK:
        verts, faces = _cubes(d, lo, cell, TRIANGLES, EDGES) if method == "cubes" else _nets(-d, 0.0, lo, cell)
        normals = _normals(verts, faces)
        if occlusion:
            return verts, normals, faces, _occlusion(d, lo, cell, verts, normals, 4 * spacing)
    return verts, normals, faces


def tint(x, rgb, spacing):
    """ colours of the particles spread over a coarse grid: (colours, corner, cell size) """
    lo, hi = x.min(0) - 3 * spacing, x.max(0) + 3 * spacing
    step = max(1.5 * spacing, float((hi - lo).max()) / 160)
    shape = tuple(np.ceil((hi - lo) / step).astype(int) + 2)
    cell = np.ravel_multi_index(np.round((x - lo) / step).astype(np.int64).T, shape)
    grid = np.stack([np.bincount(cell, w, minlength=int(np.prod(shape))) for w in (*np.asarray(rgb, float).T, None)], -1).reshape(*shape, 4)
    near = grid
    for _ in range(2):                          # one pass keeps borders crisp, the second reaches the surface
        for axis in range(3):
            padded = np.pad(near, [(1, 1) if a == axis else (0, 0) for a in range(4)])
            cut = lambda a, b: padded[tuple(slice(a, b) if k == axis else slice(None) for k in range(4))]
            near = 0.25 * cut(0, -2) + 0.5 * cut(1, -1) + 0.25 * cut(2, None)
        grid = grid + 0.02 * near
    full = grid[..., 3:]
    return np.where(full > 1e-9, grid[..., :3] / np.maximum(full, 1e-9), np.mean(rgb, 0)).astype(np.float32), lo, step


def tint_at(points, rgb, lo, step):
    """ colours at any points, interpolated """
    size = np.array(rgb.shape[:3])
    q = np.clip((points - lo) / step, 0, size - 1.001)
    i = q.astype(np.int64)
    f = q - i
    out = np.zeros((len(points), 3))
    for c in np.ndindex(2, 2, 2):
        w = np.prod(np.where(c, f, 1 - f), 1)
        out += w[:, None] * rgb[i[:, 0] + c[0], i[:, 1] + c[1], i[:, 2] + c[2]]
    return out
