"""
    Disk-backed storage of simulated or imported frames.
"""
import shutil
import tempfile
import threading
from pathlib import Path

import numpy as np

# column layout of a stored frame
LAYOUT = dict(position=(0, 3), velocity=(3, 6), density=(6, 7), pressure=(7, 8),
              temperature=(8, 9), vorticity=(9, 10), phase=(10, 11))
# volume fractions of up to six mixing fluids
FRACTIONS = tuple(f"fraction{k + 1}" for k in range(6))
LAYOUT.update({a: (11 + k, 12 + k) for k, a in enumerate(FRACTIONS)})
SCALARS = ("speed", "density", "pressure", "temperature", "vorticity", "phase", "height") + FRACTIONS


class FrameCache:
    """ frames of one run. Every frame holds the same particles in the same order """

    def __init__(self, count, attributes):
        self.count = count
        self.attributes = [a for a in LAYOUT if a in attributes]
        self.width = max(LAYOUT[a][1] for a in self.attributes)
        self.folder = Path(tempfile.mkdtemp(prefix="fluid-frames-"))
        self.times = []
        self.stats = []
        self.ranges = {}
        self.predictions = {}
        self._lock = threading.Lock()

    def __len__(self):
        return len(self.times)

    def append(self, data, time, stats=None):
        block = np.zeros((self.count, self.width), np.float32)
        for name in self.attributes:
            a, b = LAYOUT[name]
            block[:, a:b] = np.asarray(data[name], np.float32).reshape(self.count, b - a)
        index = len(self.times)
        np.save(self.folder / f"{index:05d}.npy", block)
        for name in self.scalars():
            v = self._scalar(block, name)
            # percentiles, so that a few extreme particles do not wash out the colours
            lo, hi = (float(q) for q in np.percentile(v, (0.5, 99.5)))
            old = self.ranges.get(name, (lo, hi))
            self.ranges[name] = (min(lo, old[0]), max(hi, old[1]))
        with self._lock:
            self.stats.append(stats or {})
            self.times.append(float(time))

    def scalars(self):
        have = {"speed": "velocity", "height": "position"}
        return [s for s in SCALARS if have.get(s, s) in self.attributes]

    def block(self, index):
        if not 0 <= index < len(self.times):
            raise IndexError(f"Frame {index} has not been simulated")
        return np.load(self.folder / f"{index:05d}.npy", mmap_mode="r")

    def get(self, index, name):
        a, b = LAYOUT[name]
        out = np.array(self.block(index)[:, a:b])
        return out if b - a > 1 else out[:, 0]

    @staticmethod
    def _scalar(block, name):
        if name == "speed":
            return np.sqrt((block[:, 3:6] ** 2).sum(1))
        if name == "height":
            return block[:, 1]
        return block[:, LAYOUT[name][0]]

    def scalar(self, index, name):
        if name not in self.scalars():
            raise KeyError(f"No attribute called {name}")
        return np.array(self._scalar(self.block(index), name))

    def bounds(self):
        lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
        for i in range(len(self)):
            x = self.block(i)[:, :3]
            lo, hi = np.minimum(lo, x.min(0)), np.maximum(hi, x.max(0))
        return lo, hi

    def close(self):
        shutil.rmtree(self.folder, ignore_errors=True)


def fractions(cache, index):
    """ volume fraction of each fluid per particle, or None for fluids that do not mix """
    names = [a for a in FRACTIONS if a in cache.attributes]
    return np.column_stack([cache.get(index, a) for a in names]) if names else None


class Timeline:
    """ simulated frames up to `start`, then forecast frames. Reads like a FrameCache """

    def __init__(self, past, future, start):
        self.past, self.future, self.start = past, future, start
        self.count = past.count
        self.attributes = [a for a in past.attributes if a in future.attributes]
        self.times = past.times[:start + 1] + future.times
        self.stats = past.stats[:start + 1] + future.stats
        self.ranges = {}
        for name in self.scalars():
            (a, b), (c, d) = past.ranges[name], future.ranges[name]
            self.ranges[name] = min(a, c), max(b, d)

    scalars = FrameCache.scalars

    def __len__(self):
        return len(self.times)

    def _at(self, index):
        if index < 0:
            raise IndexError(f"Frame {index} does not exist")
        return (self.past, index) if index <= self.start else (self.future, index - self.start - 1)

    def get(self, index, name):
        cache, i = self._at(index)
        return cache.get(i, name)

    def scalar(self, index, name):
        cache, i = self._at(index)
        return cache.scalar(i, name)

    def error(self, index):
        """ distance of every particle from the simulation, or None where there is nothing to compare """
        if not self.start < index < len(self.past):
            return None
        d = self.get(index, "position") - self.past.get(index, "position")
        return np.sqrt((d ** 2).sum(1))

    def close(self):
        self.future.close()
