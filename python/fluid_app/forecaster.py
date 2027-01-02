"""
    AI forecast: a learned simulator.

    A network looks at the neighbourhood of a particle and predicts how its
    velocity changes over one whole frame. Feeding its own output back in moves
    the fluid forward for as long as wanted, without running a solver. Training
    inputs are disturbed with noise so that the model learns to correct its own
    drift (the idea behind graph network simulators, Sanchez-Gonzalez et al. 2020).

    Besides the present motion it can see how the velocity changed over several
    previous frames. In between training it practises: it forecasts short
    stretches of the training frames and learns to correct the errors it made.
    Without that, more history makes a forecast worse, as the model then trusts its
    own past errors.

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
MAX_HISTORY = 8
ROUNDS, STRETCHES, PRACTICE = 4, 12, 4       # how often a model practises, on how many stretches of how many frames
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

    def features(self, x, past, t):
        """
            what the model sees of each particle: motion, crowding and walls around it.
            past holds its velocities, latest first
        """
        u = past[0]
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
            more = [u - q for q in past[1:]]
            if more:                    # what the neighbours went through
                more.append(op.xsph(more[0], off, nb, Wp, V, 0.8, kinds, 0.0) - more[0])
        return np.concatenate([u, s1 - u, s2 - u, s4 - u, push, crowd, gL * h,
                               fill[:, None], div[:, None], lam[:, None], bf[:, None] * h, *more], 1).astype(np.float32)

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


def _past(cache, i, dt, history):
    """ position at frame i and the velocities of the latest frames, latest first """
    x, u = _motion(cache, i, dt)
    return x, [u] + [_motion(cache, max(i - k, 0), dt)[1] for k in range(1, history)]


class Forecaster:
    """ a trained model together with its normalisation """

    def __init__(self, world, kind, epochs, history=3, guard=True, practice=ROUNDS, seed=0):
        self.world, self.kind, self.epochs, self.history, self.guard, self.practice = world, kind, epochs, history, guard, practice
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
            x, past = _past(cache, i, w.dt, self.history)
            u = past[0]
            after = (cache.get(i + 1, "position") - x) / w.dt
            t = cache.times[i]
            jitter = 0.04 * float(np.sqrt((u ** 2).mean())) + 1e-4
            for noisy in (False, True):
                b, seen = x, past
                if noisy:               # errors of a forecast build up from frame to frame, and so does this noise
                    b, walk, seen = x + rng.normal(0, 0.03 * w.spacing, x.shape), 0.0, []
                    for q in reversed(past):
                        walk = walk + rng.normal(0, jitter / self.history ** 0.5, u.shape)
                        seen.insert(0, q + walk)
                pick = rng.choice(len(x), min(per, len(x)), replace=False)
                X.append(w.features(b, seen, t)[pick])
                # aim at the undisturbed next state, so the model undoes the noise
                Y.append(((after - seen[0]) + (x - b) / w.dt * 0.2)[pick])
            progress("Reading frames", i / last, None)
        X, Y = np.concatenate(X), np.concatenate(Y).astype(np.float32)
        self.mx, self.sx = X.mean(0), X.std(0) + 1e-5
        self.my, self.sy = Y.mean(0), float(Y.std()) + 1e-9
        self.top = 1.5 * max(float(np.sqrt((x ** 2).sum(1).max())) for x in (X[:, :3],)) + 1e-3
        X, Y = self._norm(X), (Y - self.my) / self.sy
        self.model = Model(self.kind, X.shape[1], 3, rng, width=128)
        rounds = min(self.practice, self.epochs - 1)
        marks = np.linspace(0, self.epochs, rounds + 2).astype(int)
        for k in range(rounds + 1):
            if k:
                more = self._practise(cache, last, cancelled)
                if more is None:
                    return False
                X, Y = np.concatenate([X, more[0]]), np.concatenate([Y, more[1]])
            if not self._train(X, Y, range(marks[k], marks[k + 1]), progress, cancelled):
                return False
        return True

    def _practise(self, cache, last, cancelled):
        """ forecast short stretches of the training frames, return what would have corrected the errors """
        dt, X, Y = self.world.dt, [], []
        per = max(SAMPLES // (2 * PRACTICE * STRETCHES), 100)
        starts = np.arange(self.rng.integers(min(PRACTICE, last - 1)), last - 1, PRACTICE)
        for start in self.rng.permutation(starts)[:STRETCHES]:
            x, past = _past(cache, start, dt, self.history)
            seen = None
            for i in range(start, min(start + PRACTICE, last - 1)):
                if cancelled():
                    return None
                x, past = self.step(x, past, cache.times[i], self.guard, seen)
                seen = self._norm(self.world.features(x, past, cache.times[i + 1]))
                truth, after = cache.get(i + 1, "position"), cache.get(i + 2, "position")
                pick = self.rng.choice(len(x), min(per, len(x)), replace=False)
                X.append(seen[pick])
                Y.append(((((after - truth) / dt - past[0]) + (truth - x) / dt * 0.2 - self.my) / self.sy)[pick])
        return np.concatenate(X), np.concatenate(Y).astype(np.float32)

    def _train(self, X, Y, epochs, progress, cancelled):
        order, best = self.rng.permutation(len(X)), None
        check, train = order[:len(X) // 10], order[len(X) // 10:]
        for e in epochs:
            if cancelled():
                return False
            rate = 0.002 * (1 + np.cos(np.pi * e / self.epochs)) + 1e-4
            batches = np.array_split(self.rng.permutation(train), max(len(train) // 1024, 1))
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

    def step(self, x, past, t, guard, seen=None):
        """ one frame on: new positions and velocities of the latest frames. seen: normalised features, if known """
        if seen is None:
            seen = self._norm(self.world.features(x, past, t))
        u = past[0] + self.model.predict(seen) * self.sy + self.my
        speed = np.sqrt((u ** 2).sum(1))
        u *= np.minimum(1.0, self.top / np.maximum(speed, 1e-9))[:, None]
        x, u = self.world.move(x, u, t, guard)
        return x, [u, *past[:-1]]


def forecast(cache, spacing, scene, kind="Recmoid", epochs=40, beyond=False, frames=50, guard=True, trained=None,
             progress=lambda *a: None, cancelled=lambda: False, history=3):
    """
        beyond=False  train on the first 80% and forecast the rest, scored against the simulation
        beyond=True   train on everything and forecast new frames after the end
        history       how many of the latest frames the model sees at once
        returns (report, FrameCache of the forecast, first frame index, trained model), or None when cancelled
    """
    total, history = len(cache), max(1, min(history, MAX_HISTORY))
    if total < 10:
        raise TrainingError("Simulate at least 10 frames before forecasting")
    start = total - 1 if beyond else int(total * 0.8) - 1
    count = frames if beyond else total - 1 - start
    attributes = ("position", "velocity", "density", "temperature", "phase", *(a for a in FRACTIONS if a in cache.attributes))
    kept = {a: cache.get(start, a) if a in cache.attributes else np.zeros(cache.count) for a in attributes[3:]}
    rest = np.array([p["density"] for p in scene["phases"]])
    mix = fractions(cache, start)
    rho = rest[np.clip(np.round(kept["phase"]).astype(int), 0, len(rest) - 1)] if mix is None else mix @ rest[:mix.shape[1]]
    world = World(scene, spacing)
    model = trained
    if model is None:
        model = Forecaster(world, kind, epochs, history, guard)
        if not model.fit(cache, start, progress, cancelled):
            return None
    x, past = _past(cache, start, world.dt, model.history)
    still, drift = x.copy(), past[0].copy()
    out = FrameCache(cache.count, attributes)
    g = scene["params"]["gravity"] * (1 - scene["params"]["buoyancy"])
    rows, spent, widest = [], 0.0, 0.0
    try:
        for k in range(1, count + 1):
            if cancelled():
                out.close()
                return None
            t = cache.times[start] + (k - 1) * world.dt
            began = time.perf_counter()
            x, past = model.step(x, past, t, guard)
            u = past[0]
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
    report = dict(model=kind, epochs=epochs, history=model.history, guard=guard, beyond=beyond, start=start, count=count, curve=model.curve, rows=rows,
                  spacing=spacing, seconds=spent / count, solver_seconds=float(np.mean(solver)) if solver else None)
    if rows:
        report.update(error_range=widest, error=float(np.mean([r["error"] for r in rows])), baseline=float(np.mean([r["baseline"] for r in rows])),
                      final_error=rows[-1]["error"], final_centre=rows[-1]["centre"])
    return report, out, start, model
