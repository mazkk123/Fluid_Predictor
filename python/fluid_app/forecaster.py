"""
    AI forecast: a learned simulator.

    A network looks at the neighbourhood of a particle and predicts how its
    velocity changes over one whole frame. Feeding its own output back in moves
    the fluid forward for as long as wanted, without running a solver. Training
    inputs are disturbed with noise so that the model learns to correct its own
    drift (the idea behind graph network simulators, Sanchez-Gonzalez et al. 2020).

    The optional volume guard adds a few density projections per frame, which
    makes the forecast a hybrid of learned motion and one physical constraint.
"""
import time

import numpy as np

from . import boundaries as bd
from . import operators as op
from .cache import FrameCache, FRACTIONS, fractions
from .engine import COMPUTE_LOCK
from .kernels import CUBIC, W, lattice_volume, wall_tables
from .neighbours import find_neighbours
from .predictor import Model, TrainingError

SAMPLES = 120_000
GUARD_ITERATIONS = 6


class World:
    """ geometry shared by training and rollout """

    def __init__(self, scene, spacing):
        self.spacing, self.h = spacing, 2.0 * spacing
        self.colliders = scene["colliders"]
        self.tank = bd.pack_tank(scene["tank"])
        self.V = lattice_volume(spacing, self.h, CUBIC)
        self.tables = wall_tables(self.h, CUBIC)
        self.dt = 1.0 / scene["fps"]

    def walls(self, x, t):
        return bd.wall_terms(x, self.h, *self.tables, *self.tank, bd.pack_colliders(self.colliders, t))

    def features(self, x, u, t):
        """ what the model sees of each particle: motion, crowding and walls around it """
        h, V, n = self.h, self.V, len(x)
        with COMPUTE_LOCK:
            off, nb = find_neighbours(x, h)
            Wp, G = op.pairs(x, off, nb, h, CUBIC)
            lam, gL, bf = self.walls(x, t)
            kinds, one = np.zeros(n, np.int32), np.ones(n)
            fill = op.density(off, nb, Wp, V, W(0.0, h, CUBIC), lam)
            # smoothing twice widens the view beyond the direct neighbours
            s1 = op.xsph(u, off, nb, Wp, V, 0.8, kinds, 0.0)
            s2 = op.xsph(s1, off, nb, Wp, V, 0.8, kinds, 0.0)
            s4 = op.xsph(op.xsph(s2, off, nb, Wp, V, 0.8, kinds, 0.0), off, nb, Wp, V, 0.8, kinds, 0.0)
            args = (off, nb, G, V, gL)
            div = op.density_rate(u, *args, bf) * self.dt
            push = op.pressure_accel(np.maximum(fill - 1.0 + div, 0.0), *args, one) * h
            crowd = op.pressure_accel(fill, *args, one) * h
        return np.concatenate([u, s1 - u, s2 - u, s4 - u, push, crowd, gL * h,
                               fill[:, None], div[:, None], lam[:, None], bf[:, None] * h], 1).astype(np.float32)

    def move(self, x, u, t, guard):
        """ advance one frame with new velocities, keep particles inside, optionally keep volume """
        s = self.spacing
        with COMPUTE_LOCK:
            cols = bd.pack_colliders(self.colliders, t + self.dt)
            new = x + self.dt * u
            v = u.copy()
            bd.collide(new, v, 0.3 * s, 0.0, 0.0, 0.0, *self.tank, cols)
            if guard:
                n = len(x)
                ir = np.ones(n)
                off, nb = find_neighbours(new, self.h)
                for _ in range(GUARD_ITERATIONS):
                    lam, gL, _bf = self.walls(new, t + self.dt)
                    l, _err = op.pbf_lambda(new, off, nb, self.h, CUBIC, self.V, lam, gL, ir, 0.05, np.zeros(n))
                    new += op.pbf_shift(new, l, off, nb, self.h, CUBIC, self.V, gL, ir, 0.0, 0.15 * s)
                    bd.collide(new, v, 0.3 * s, 0.0, 0.0, 0.0, *self.tank, cols)
        return new, (new - x) / self.dt


def _motion(cache, i, dt):
    """ position and frame-to-frame velocity at frame i """
    x = cache.get(i, "position").astype(np.float64)
    if i:
        return x, (x - cache.get(i - 1, "position")) / dt
    return x, cache.get(0, "velocity").astype(np.float64) if "velocity" in cache.attributes else x * 0


class Forecaster:
    """ a trained model together with its normalisation """

    def __init__(self, world, kind, epochs, seed=0):
        self.world, self.kind, self.epochs = world, kind, epochs
        self.rng = np.random.default_rng(seed)
        self.curve = []

    def fit(self, cache, last, progress, cancelled):
        """ train on frames 0..last. returns False when cancelled """
        w, rng = self.world, self.rng
        per = max(SAMPLES // (2 * last), 100)
        X, Y = [], []
        for i in range(last):
            if cancelled():
                return False
            x, u = _motion(cache, i, w.dt)
            after = (cache.get(i + 1, "position") - x) / w.dt
            t = cache.times[i]
            jitter = 0.04 * float(np.sqrt((u ** 2).mean())) + 1e-4
            for noisy in (False, True):
                a = u + rng.normal(0, jitter, u.shape) if noisy else u
                b = x + rng.normal(0, 0.03 * w.spacing, x.shape) if noisy else x
                pick = rng.choice(len(x), min(per, len(x)), replace=False)
                X.append(w.features(b, a, t)[pick])
                # aim at the undisturbed next state, so the model undoes the noise
                Y.append(((after - a) + (x - b) / w.dt * 0.2)[pick])
            progress("Reading frames", i / last, None)
        X, Y = np.concatenate(X), np.concatenate(Y).astype(np.float32)
        self.mx, self.sx = X.mean(0), X.std(0) + 1e-5
        self.my, self.sy = Y.mean(0), float(Y.std()) + 1e-9
        self.top = 1.5 * max(float(np.sqrt((x ** 2).sum(1).max())) for x in (X[:, :3],)) + 1e-3
        X, Y = self._norm(X), (Y - self.my) / self.sy
        order = rng.permutation(len(X))
        check, train = order[:len(X) // 10], order[len(X) // 10:]
        self.model = Model(self.kind, X.shape[1], 3, rng, width=128)
        best = None
        for e in range(self.epochs):
            if cancelled():
                return False
            rate = 0.002 * (1 + np.cos(np.pi * e / self.epochs)) + 1e-4
            batches = np.array_split(rng.permutation(train), max(len(train) // 1024, 1))
            loss = float(np.mean([self.model.train_batch(X[b], Y[b], rate) for b in batches]))
            val = float(((self.model.predict(X[check]) - Y[check]) ** 2).mean())
            if best is None or val < best[0]:
                best = val, [a.copy() for a in self.model.w]
            self.curve.append(dict(epoch=e + 1, train=round(loss, 5), check=round(val, 5)))
            progress("Training", (e + 1) / self.epochs, self.curve[-1])
        self.model.w = best[1]
        return True

    def _norm(self, X):
        return np.clip((X - self.mx) / self.sx, -8, 8).astype(np.float32)

    def step(self, x, u, t, guard):
        change = self.model.predict(self._norm(self.world.features(x, u, t))) * self.sy + self.my
        u = u + change
        speed = np.sqrt((u ** 2).sum(1))
        u *= np.minimum(1.0, self.top / np.maximum(speed, 1e-9))[:, None]
        return self.world.move(x, u, t, guard)


def forecast(cache, spacing, scene, kind="Recmoid", epochs=40, beyond=False, frames=50, guard=True, trained=None,
             progress=lambda *a: None, cancelled=lambda: False):
    """
        beyond=False  train on the first 80% and forecast the rest, scored against the simulation
        beyond=True   train on everything and forecast new frames after the end
        returns (report, FrameCache of the forecast, first frame index, trained model), or None when cancelled
    """
    total = len(cache)
    if total < 10:
        raise TrainingError("Simulate at least 10 frames before forecasting")
    start = total - 1 if beyond else int(total * 0.8) - 1
    count = frames if beyond else total - 1 - start
    world = World(scene, spacing)
    model = trained
    if model is None:
        model = Forecaster(world, kind, epochs)
        if not model.fit(cache, start, progress, cancelled):
            return None
    x, u = _motion(cache, start, world.dt)
    still, drift = x.copy(), u.copy()
    out = FrameCache(cache.count, ("position", "velocity", "density", "temperature", "phase", *(a for a in FRACTIONS if a in cache.attributes)))
    kept = {a: cache.get(start, a) if a in cache.attributes else np.zeros(cache.count) for a in out.attributes[3:]}
    rest = np.array([p["density"] for p in scene["phases"]])
    mix = fractions(cache, start)
    rho = rest[np.clip(np.round(kept["phase"]).astype(int), 0, len(rest) - 1)] if mix is None else mix @ rest[:mix.shape[1]]
    g = scene["params"]["gravity"] * (1 - scene["params"]["buoyancy"])
    rows, spent, widest = [], 0.0, 0.0
    try:
        for k in range(1, count + 1):
            if cancelled():
                out.close()
                return None
            t = cache.times[start] + (k - 1) * world.dt
            began = time.perf_counter()
            x, u = model.step(x, u, t, guard)
            spent += time.perf_counter() - began
            with COMPUTE_LOCK:
                off, nb = find_neighbours(x, world.h)
                Wp, _G = op.pairs(x, off, nb, world.h, CUBIC)
                fill = op.density(off, nb, Wp, world.V, W(0.0, world.h, CUBIC), world.walls(x, t + world.dt)[0])
            speed2 = (u ** 2).sum(1)
            stats = dict(frame=start + k, time=t + world.dt, max_speed=float(np.sqrt(speed2.max())),
                         compression=float(np.maximum(fill - 1, 0).mean() * 100))
            out.append(dict(position=x, velocity=u, density=fill * rho, **kept), t + world.dt, stats)
            if not beyond:
                # baseline: every particle flies on alone under gravity and stops at walls
                drift[:, 1] += g * world.dt
                still, drift = world.move(still, drift, t, False)
                truth = cache.get(start + k, "position")
                off_by = np.sqrt(((x - truth) ** 2).sum(1))
                widest = max(widest, float(np.percentile(off_by, 99)))
                rows.append(dict(frame=start + k, error=float(off_by.mean()),
                                 baseline=float(np.sqrt(((still - truth) ** 2).sum(1)).mean()),
                                 centre=float(np.linalg.norm(x.mean(0) - truth.mean(0)))))
            progress("Forecasting", k / count, None)
    except BaseException:
        out.close()
        raise
    solver = [s["seconds"] for s in cache.stats[1:] if s.get("seconds")]
    report = dict(model=kind, epochs=epochs, guard=guard, beyond=beyond, start=start, count=count, curve=model.curve, rows=rows,
                  spacing=spacing, seconds=spent / count, solver_seconds=float(np.mean(solver)) if solver else None)
    if rows:
        report.update(error_range=widest, error=float(np.mean([r["error"] for r in rows])), baseline=float(np.mean([r["baseline"] for r in rows])),
                      final_error=rows[-1]["error"], final_centre=rows[-1]["centre"])
    return report, out, start, model
