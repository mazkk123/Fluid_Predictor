"""
    Predictor: learns to advance a particle attribute by one frame from the
    state of the particle and its neighbourhood, then is scored on frames it
    never saw.

    Linear     linear regression
    Recmoid    one hidden layer with a rectified sigmoid, max(0, 2 sigmoid(x) - 1)
    Laplacian  linear regression on random features of the Laplacian kernel
"""
import numpy as np

from . import operators as op
from .engine import COMPUTE_LOCK
from .kernels import CUBIC, lattice_volume
from .neighbours import find_neighbours

MODELS = ["Linear", "Recmoid", "Laplacian"]
ATTRIBUTES = ["position", "velocity", "density", "pressure", "temperature"]
MAX_SAMPLES = 80_000


class TrainingError(ValueError):
    pass


def features(cache, i, spacing, lo, hi):
    """ local description of every particle at frame i """
    x = cache.get(i, "position").astype(np.float64)
    v = cache.get(i, "velocity").astype(np.float64)
    h = 2.0 * spacing
    V = lattice_volume(spacing, h, CUBIC)
    with COMPUTE_LOCK:
        off, nb = find_neighbours(x, h)
        Wp, G = op.pairs(x, off, nb, h, CUBIC)
        n = len(x)
        zero = np.zeros(n)
        fill = op.density(off, nb, Wp, V, 0.0, zero)
        # smoothed neighbour velocity minus own velocity, a discrete Laplacian
        lap = op.xsph(v, off, nb, Wp, V, 1.0, np.zeros(n, np.int32), 0.0) - v
        div = op.density_rate(v, off, nb, G, V, np.zeros((n, 3)), zero)
        normal = -op.pressure_accel(np.full(n, 0.5), off, nb, G, V, np.zeros((n, 3)), np.ones(n))
    walls = np.exp(-np.concatenate([x - lo, hi - x], 1) / h)
    parts = [v, lap, normal * h, walls, fill[:, None], div[:, None]]
    for a in ("density", "pressure", "temperature"):
        if a in cache.attributes:
            parts.append(cache.get(i, a)[:, None])
    return np.concatenate(parts, 1).astype(np.float32)


def _target(cache, i, attribute, dt):
    """ (baseline guess of the next frame, true change from that guess) """
    now, after = cache.get(i, attribute), cache.get(i + 1, attribute)
    guess = now + dt * cache.get(i, "velocity") if attribute == "position" else now
    guess, after = guess.reshape(len(guess), -1), after.reshape(len(after), -1)
    return guess, after - guess


class Model:
    def __init__(self, kind, inputs, outputs, rng, width=96):
        self.kind = kind
        self.fixed = None
        if kind == "Laplacian":
            # exp(-|x - y|_1 / s) has a Cauchy spectrum
            m = 4 * width
            self.fixed = (np.clip(rng.standard_cauchy((inputs, m)), -50, 50).astype(np.float32) / (2.0 * inputs),
                          rng.uniform(0, 2 * np.pi, m).astype(np.float32))
            inputs += m
        if kind == "Recmoid":
            self.w = [rng.normal(0, 1.5 / np.sqrt(inputs), (inputs, width)).astype(np.float32),
                      rng.normal(0, 0.5, width).astype(np.float32),
                      np.zeros((width + inputs, outputs), np.float32), np.zeros(outputs, np.float32)]
        else:
            self.w = [np.zeros((inputs, outputs), np.float32), np.zeros(outputs, np.float32)]
        self.m = [np.zeros_like(a) for a in self.w]
        self.s = [np.zeros_like(a) for a in self.w]
        self.t = 0

    def _lift(self, x):
        if self.fixed is None:
            return x
        W, b = self.fixed
        return np.concatenate([x, np.sqrt(2.0 / W.shape[1]) * np.cos(x @ W + b)], 1)

    def forward(self, x):
        x = self._lift(x)
        if self.kind != "Recmoid":
            return x @ self.w[0] + self.w[1], (x,)
        z = np.clip(x @ self.w[0] + self.w[1], -30, 30)
        a = np.maximum(np.tanh(0.5 * z), 0)          # 2 sigmoid(z) - 1 = tanh(z / 2)
        j = np.concatenate([a, x], 1)
        return j @ self.w[2] + self.w[3], (x, a, j)

    def predict(self, x):
        return self.forward(x)[0]

    def train_batch(self, x, y, rate):
        out, kept = self.forward(x)
        d = 2.0 * (out - y) / out.size
        if self.kind == "Recmoid":
            x, a, j = kept
            back = (d @ self.w[2][:a.shape[1]].T) * (0.5 * (1 - a * a)) * (a > 0)
            g = [x.T @ back, back.sum(0), j.T @ d, d.sum(0)]
        else:
            g = [kept[0].T @ d, d.sum(0)]
        self.t += 1
        for w, m, s, q in zip(self.w, self.m, self.s, g):      # Adam
            m += 0.1 * (q - m)
            s += 0.001 * (q * q - s)
            w -= rate * (m / (1 - 0.9 ** self.t)) / (np.sqrt(s / (1 - 0.999 ** self.t)) + 1e-8)
        return float(((out - y) ** 2).mean())


def train(cache, spacing, fps, attribute="position", kind="Linear", epochs=40, seed=0,
          progress=lambda *a: None, cancelled=lambda: False):
    """
        train on the first 80% of the frames and test on the rest.
        returns a report; predictions for test frames are stored in the cache
    """
    if kind not in MODELS:
        raise TrainingError("Unknown model")
    if attribute not in ATTRIBUTES or attribute not in cache.attributes or "velocity" not in cache.attributes:
        raise TrainingError(f"These frames do not contain what is needed to predict {attribute}")
    total = len(cache)
    if total < 10:
        raise TrainingError("Simulate at least 10 frames before training")
    rng = np.random.default_rng(seed)
    split = int(total * 0.8)
    lo, hi = cache.bounds()
    dt = 1.0 / fps
    per = max(MAX_SAMPLES // (split - 1), 50)
    X, Y = [], []
    for i in range(split - 1):
        if cancelled():
            return None
        pick = rng.choice(cache.count, min(per, cache.count), replace=False)
        X.append(features(cache, i, spacing, lo, hi)[pick])
        Y.append(_target(cache, i, attribute, dt)[1][pick])
        progress("Reading frames", i / (split - 1), None)
    X, Y = np.concatenate(X), np.concatenate(Y).astype(np.float32)
    if not np.any(Y):
        raise TrainingError(f"{attribute.capitalize()} does not change in this run, so there is nothing to learn")
    mx, sx = X.mean(0), X.std(0) + 1e-6
    my, sy = Y.mean(0), Y.std(0) + 1e-9
    norm = lambda x: np.clip((x - mx) / sx, -8, 8).astype(np.float32)
    X, Y = norm(X), (Y - my) / sy
    held = rng.permutation(len(X))
    check, held = held[:len(X) // 10], held[len(X) // 10:]
    model = Model(kind, X.shape[1], Y.shape[1], rng)
    curve, best = [], None
    for e in range(epochs):
        if cancelled():
            return None
        rate = 0.004 * 0.5 * (1 + np.cos(np.pi * e / epochs)) + 1e-4
        order = rng.permutation(held)
        losses = [model.train_batch(X[b], Y[b], rate) for b in np.array_split(order, max(len(order) // 512, 1))]
        val = float(((model.predict(X[check]) - Y[check]) ** 2).mean())
        curve.append(dict(epoch=e + 1, train=round(float(np.mean(losses)), 5), check=round(val, 5)))
        if best is None or val < best[0]:
            best = val, [w.copy() for w in model.w]
        progress("Training", (e + 1) / epochs, curve[-1])
    model.w = best[1]

    # every held-out frame is predicted from the true frame before it
    se = base = 0.0
    truth_sum = truth_sq = 0.0
    count = 0
    results, frames = {}, []
    for i in range(split, total - 1):
        if cancelled():
            return None
        guess, change = _target(cache, i, attribute, dt)
        pred = model.predict(norm(features(cache, i, spacing, lo, hi))) * sy + my
        e = np.sqrt(((pred - change) ** 2).sum(1))
        b = np.sqrt((change ** 2).sum(1))
        se += float((e ** 2).sum())
        base += float((b ** 2).sum())
        after = (guess + change).astype(np.float64)
        truth_sum = truth_sum + after.sum(0)
        truth_sq = truth_sq + (after ** 2).sum(0)
        count += len(e)
        results[i + 1] = dict(value=(guess + pred).astype(np.float32), error=e.astype(np.float32))
        frames.append(dict(frame=i + 1, rmse=float(np.sqrt((e ** 2).mean())), baseline=float(np.sqrt((b ** 2).mean()))))
        progress("Testing", (i - split + 1) / max(total - 1 - split, 1), None)
    variance = float((truth_sq - truth_sum ** 2 / count).sum())
    cache.predictions = results
    limit = max(float(np.percentile(r["error"], 99)) for r in results.values())
    cache.ranges["error"] = (0.0, limit)
    return dict(attribute=attribute, model=kind, epochs=epochs, curve=curve, frames=frames,
                first_test=split + 1, train_frames=split, samples=len(X),
                rmse=float(np.sqrt(se / count)), baseline=float(np.sqrt(base / count)),
                baseline_name="constant velocity" if attribute == "position" else "no change",
                skill=1.0 - se / base if base > 0 else 0.0,
                r2=1.0 - se / variance if variance > 0 else 0.0)
