"""
    Neighbour search. Every method returns the same neighbour lists in
    compressed form (offsets, indices); they differ in how grid cells are found.

    Spatial Hashing  cells hashed into a prime-sized table that covers all particles
    Compact Hashing  open-addressed table holding occupied cells only
    Z-Sorting        cells in Morton order, located with a binary search
    Neighbour        brute force over all pairs, O(n^2)
"""
import numpy as np
from numba import njit, prange

P1, P2, P3 = 73856093, 19349663, 83492791
BIAS = 1 << 20


@njit(cache=True)
def _is_prime(n):
    if n < 4:
        return n > 1
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def next_prime(n):
    n += 1
    while not _is_prime(n):
        n += 1
    return n


@njit(cache=True, inline="always")
def _hash(i, j, k):
    return ((i * P1) ^ (j * P2) ^ (k * P3)) & 0x7FFFFFFFFFFF


@njit(cache=True, inline="always")
def _spread(v):
    v &= 0x1FFFFF
    v = (v | (v << 32)) & 0x1F00000000FFFF
    v = (v | (v << 16)) & 0x1F0000FF0000FF
    v = (v | (v << 8)) & 0x100F00F00F00F00F
    v = (v | (v << 4)) & 0x10C30C30C30C30C3
    return (v | (v << 2)) & 0x1249249249249249


@njit(cache=True, inline="always")
def _pack(i, j, k):
    return ((i + BIAS) << 42) | ((j + BIAS) << 21) | (k + BIAS)


@njit(cache=True, parallel=True)
def cell_keys(x, h, morton):
    n = x.shape[0]
    cell = np.empty((n, 3), np.int64)
    key = np.empty(n, np.int64)
    for i in prange(n):
        for a in range(3):
            cell[i, a] = int(np.floor(x[i, a] / h))
        if morton:
            key[i] = (_spread(cell[i, 0] + BIAS) | (_spread(cell[i, 1] + BIAS) << 1)
                      | (_spread(cell[i, 2] + BIAS) << 2))
        else:
            key[i] = _pack(cell[i, 0], cell[i, 1], cell[i, 2])
    return cell, key


@njit(cache=True)
def _runs(key, order):
    n = len(order)
    start = np.empty(n + 1, np.int64)
    m = 0
    for a in range(n):
        if a == 0 or key[order[a]] != key[order[a - 1]]:
            start[m] = a
            m += 1
    start[m] = n
    return start[:m + 1].copy()


@njit(cache=True)
def _table_spatial(bucket_of_cell, size):
    table = np.full(size, -1, np.int64)
    for c in range(len(bucket_of_cell) - 1, -1, -1):
        table[bucket_of_cell[c]] = c
    return table


@njit(cache=True)
def _table_compact(cells, size):
    table = np.full(size, -1, np.int64)
    for c in range(len(cells)):
        b = _hash(cells[c, 0], cells[c, 1], cells[c, 2]) & (size - 1)
        while table[b] >= 0:
            b = (b + 1) & (size - 1)
        table[b] = c
    return table


@njit(cache=True, parallel=True)
def _adjacent(cells, ckey, bucket, table, mode):
    """ index of each of the 27 surrounding occupied cells, -1 when empty """
    m = len(cells)
    adj = np.full((m, 27), -1, np.int64)
    size = max(len(table), 1)
    for c in prange(m):
        s = 0
        for di in range(-1, 2):
            for dj in range(-1, 2):
                for dk in range(-1, 2):
                    i, j, k = cells[c, 0] + di, cells[c, 1] + dj, cells[c, 2] + dk
                    if mode == 0:
                        b = _hash(i, j, k) % size
                        q = table[b]
                        while q >= 0 and q < m and bucket[q] == b:
                            if cells[q, 0] == i and cells[q, 1] == j and cells[q, 2] == k:
                                adj[c, s] = q
                                break
                            q += 1
                    elif mode == 1:
                        b = _hash(i, j, k) & (size - 1)
                        while table[b] >= 0:
                            q = table[b]
                            if cells[q, 0] == i and cells[q, 1] == j and cells[q, 2] == k:
                                adj[c, s] = q
                                break
                            b = (b + 1) & (size - 1)
                    else:
                        want = _spread(i + BIAS) | (_spread(j + BIAS) << 1) | (_spread(k + BIAS) << 2)
                        q = np.searchsorted(ckey, want)
                        if q < m and ckey[q] == want:
                            adj[c, s] = q
                    s += 1
    return adj


@njit(cache=True, parallel=True, fastmath=True)
def _collect(x, h, order, start, adj):
    n = x.shape[0]
    m = len(start) - 1
    h2 = h * h
    count = np.zeros(n + 1, np.int64)
    for c in prange(m):
        for a in range(start[c], start[c + 1]):
            i = order[a]
            t = 0
            for s in range(27):
                q = adj[c, s]
                if q < 0:
                    continue
                for b in range(start[q], start[q + 1]):
                    j = order[b]
                    d = (x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2
                    if d < h2 and i != j:
                        t += 1
            count[i + 1] = t
    off = np.cumsum(count)
    nb = np.empty(off[n], np.int32)
    for c in prange(m):
        for a in range(start[c], start[c + 1]):
            i = order[a]
            t = off[i]
            for s in range(27):
                q = adj[c, s]
                if q < 0:
                    continue
                for b in range(start[q], start[q + 1]):
                    j = order[b]
                    d = (x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2
                    if d < h2 and i != j:
                        nb[t] = j
                        t += 1
    return off, nb


@njit(cache=True, parallel=True, fastmath=True)
def _brute(x, h):
    n = x.shape[0]
    h2 = h * h
    count = np.zeros(n + 1, np.int64)
    for i in prange(n):
        t = 0
        for j in range(n):
            d = (x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2
            if d < h2 and i != j:
                t += 1
        count[i + 1] = t
    off = np.cumsum(count)
    nb = np.empty(off[n], np.int32)
    for i in prange(n):
        t = off[i]
        for j in range(n):
            d = (x[i, 0] - x[j, 0]) ** 2 + (x[i, 1] - x[j, 1]) ** 2 + (x[i, 2] - x[j, 2]) ** 2
            if d < h2 and i != j:
                nb[t] = j
                t += 1
    return off, nb


def find_neighbours(x, h, method="Compact Hashing"):
    """ all pairs closer than h, as (offsets, indices) """
    if method == "Neighbour":
        return _brute(x, h)
    morton = method == "Z-Sorting"
    cell, key = cell_keys(x, h, morton)
    bucket = table = np.empty(0, np.int64)
    if method == "Spatial Hashing":
        size = next_prime(2 * len(x))
        pb = _hash_all(cell) % size
        order = np.lexsort((key, pb))
    else:
        order = np.argsort(key, kind="stable")
    start = _runs(key, order)
    first = order[start[:-1]]
    cells, ckey = cell[first], key[first]
    if method == "Spatial Hashing":
        mode, bucket = 0, pb[first]
        table = _table_spatial(bucket, size)
    elif morton:
        mode = 2
    else:
        mode = 1
        table = _table_compact(cells, 1 << int(np.ceil(np.log2(max(2 * len(cells), 4)))))
    return _collect(x, h, order, start, _adjacent(cells, ckey, bucket, table, mode))


@njit(cache=True)
def _hash_all(cell):
    out = np.empty(len(cell), np.int64)
    for i in range(len(cell)):
        out[i] = _hash(cell[i, 0], cell[i, 1], cell[i, 2])
    return out


def memory_order(x, h):
    """ permutation that places nearby particles close together in memory """
    return np.argsort(cell_keys(x, h, True)[1], kind="stable")
