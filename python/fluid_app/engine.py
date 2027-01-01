"""
    The simulation: builds particles from a scene and advances them frame by frame.
"""
import math
import threading
import time

import numpy as np

from . import boundaries as bd
from . import operators as op
from .config import EXPLICIT, KERNELS, check_runnable
from .kernels import CUBIC, MULLER, W, lattice_volume, wall_tables
from .neighbours import find_neighbours, memory_order

# numba's fallback thread pool cannot be entered from two threads at once, so
# everything that calls a parallel function holds this lock
COMPUTE_LOCK = threading.RLock()


# fraction of the present density error corrected per step
RELEASE = 0.4
REST_SPEED = 3.0


class SimulationError(RuntimeError):
    pass


# ----------------------------------------------------------- PARTICLE SEEDING -----------------------------------------------------------

def _fill(scene, spacing):
    """ lattice points of every body, minus walls, colliders and earlier bodies """
    tt, tc, ts = bd.pack_tank(scene["tank"])
    cols = bd.pack_colliders(scene["colliders"])
    out, owner = [], []
    for index, b in enumerate(scene["bodies"]):
        c, s = np.array(b["position"]), np.array(b["size"])
        if b["shape"] == "Sphere":
            s = np.full(3, s[0])
        elif b["shape"] in ("Cylinder", "Capsule"):
            s = np.array([s[0], s[1], s[0]])
        # rows start flush with the low faces so fluid rests on the floor without overlap
        count = np.maximum(np.floor(s / spacing + 0.05).astype(int), 1)
        axes = [c[a] - s[a] / 2 + (np.arange(count[a]) + 0.5) * spacing for a in range(3)]
        x = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
        if b["shape"] != "Box":
            x = x[bd.inside(x, bd.SHAPE_ID[b["shape"]], c, s, 0.0)]
        x = x[bd.clearance(x, tt, tc, ts, cols) > 0.35 * spacing]
        for e in scene["bodies"][:index]:
            es = np.array(e["size"])
            x = x[~bd.inside(x, bd.SHAPE_ID[e["shape"]], np.array(e["position"]), es, 0.45 * spacing)]
        out.append(x)
        owner.append(np.full(len(x), index))
    return np.concatenate(out), np.concatenate(owner)


def seed_particles(scene):
    """ choose the spacing that yields about the requested number of particles """
    with COMPUTE_LOCK:
        return _seed(scene)


def _seed(scene):
    target = scene["particles"]
    volume = 0.0
    for b in scene["bodies"]:
        s = b["size"]
        r = s[0] / 2
        volume += {"Box": s[0] * s[1] * s[2], "Sphere": 4 / 3 * math.pi * r ** 3,
                   "Cylinder": math.pi * r * r * s[1],
                   "Capsule": math.pi * r * r * max(s[1] - 2 * r, 0) + 4 / 3 * math.pi * r ** 3}[b["shape"]]
    spacing = (volume / target) ** (1 / 3)
    best = None
    for _ in range(6):
        x, owner = _fill(scene, spacing)
        n = len(x)
        if n and (best is None or abs(n - target) < abs(len(best[0]) - target)):
            best = x, owner, spacing
        if n and abs(n - target) < 0.02 * target:
            break
        spacing *= min(max((max(n, 1) / target) ** (1 / 3), 0.5), 1.5)
    if best is None:
        raise SimulationError("No fluid fits inside the tank. Move or resize the fluid bodies")
    x, owner, spacing = best
    if scene["distribution"] == "Random":
        x = x + np.random.default_rng(scene["seed"]).uniform(-0.2, 0.2, x.shape) * spacing
    return x, owner, spacing


def pack_bounds(scene):
    """ origin and extent of the box that contains the whole tank """
    c, s = np.array(scene["tank"]["position"], float), np.array(scene["tank"]["size"], float)
    if scene["tank"]["type"] == "Sphere":
        s = np.full(3, s[0])
    elif scene["tank"]["type"] in ("Cylinder", "Capsule"):
        s = np.array([s[0], max(s[1], s[0]) if scene["tank"]["type"] == "Capsule" else s[1], s[0]])
    s = s * 1.02
    return (c - s / 2).tolist(), s.tolist()


# ------------------------------------------------------------- SIMULATION --------------------------------------------------------------

STATE = ("x", "v", "T", "alpha", "pressure", "guess", "guess_div", "delta", "accel", "evolved")


class Simulation:
    """
        One run of a scene. Call `advance_frame()` repeatedly; `snapshot()`
        returns the state in the original particle order
    """

    def __init__(self, scene):
        check_runnable(scene)
        self.script = None              # see scripting.py
        with COMPUTE_LOCK:
            self._setup(scene)

    def attach(self, script):
        """ let a script steer the rest of the run """
        self.script = script
        if script:
            with COMPUTE_LOCK:
                script.bind(self)
                self._find()
                if not self.steps:
                    self.stats = self._statistics(0.0, 0)

    def contain(self):
        """ put particles that a script moved back inside the walls """
        self.cols = bd.pack_colliders(self.scene["colliders"], self.time)
        self._contain()

    def _setup(self, scene):
        self.scene = scene
        self.p = dict(scene["params"])
        self.solver = scene["solver"]
        self.explicit = self.solver in EXPLICIT
        self.x, owner, self.spacing = seed_particles(scene)
        self.n = n = len(self.x)
        self.h = 2.0 * self.spacing
        # projection solvers need the density and its gradient to agree
        self.kind = KERNELS.index(scene["kernel"])
        if self.kind == MULLER and not self.explicit:
            self.kind = CUBIC
        self.V = lattice_volume(self.spacing, self.h, self.kind)
        self.w0 = W(0.0, self.h, self.kind)
        self.share, self.slope = wall_tables(self.h, self.kind)

        bodies, phases = scene["bodies"], scene["phases"]
        self.v = np.array([b["velocity"] for b in bodies], float)[owner]
        self.kinds = np.array([b["phase"] for b in bodies], np.int32)[owner]
        self.T = np.array([b["temperature"] for b in bodies], float)[owner]
        if not scene["thermal"]:
            self.T[:] = self.p["initial_temperature"]
        self.rho = np.array([f["density"] for f in phases], float)
        self.visc = np.array([f["viscosity"] for f in phases], float) * self.p["viscosity"]
        self.alpha = np.eye(len(phases))[self.kinds]        # volume fraction of every fluid
        self.mixing = scene["mixing"] and len(phases) > 1 and self.solver != "FSISPH"
        self._mix()
        self.tt, self.tc, self.ts = bd.pack_tank(scene["tank"])

        self.ids = np.arange(n)
        self.pressure = np.zeros(n)
        self.guess = np.zeros(n)
        self.guess_div = np.zeros(n)
        self.accel = None
        self.delta = np.ones(n)
        self.evolved = None
        self.time = 0.0
        self.frame = 0
        self.steps = 0
        self.last_dt = 0.0
        self.rate_limit = 0.0
        self.iterations = []
        self.stats = {}
        self._sort()
        self._find()
        self.delta = op.density(self.off, self.nb, self.Wp, self.V, self.w0, self.lam)
        self.stats = self._statistics(0.0, 0)

    def _mix(self):
        rho = self.alpha @ self.rho
        self.ir = 1.0 / rho
        self.mu = self.alpha @ self.visc

    def state(self):
        """ everything needed to carry on later, in the original particle order """
        o = np.empty(self.n, np.int64)
        o[self.ids] = np.arange(self.n)
        out = {a: getattr(self, a)[o] for a in STATE if getattr(self, a) is not None}
        return dict(out, time=self.time, frame=self.frame, steps=self.steps, rate_limit=self.rate_limit)

    def restore(self, state):
        """ carry on from a saved state of the same scene """
        with COMPUTE_LOCK:
            back = np.argsort(self.ids)
            self.kinds, self.ids = self.kinds[back], np.arange(self.n)
            for a in STATE:
                have = getattr(self, a)
                value = np.array(state[a], float) if a in state else None
                shape = {"x": (self.n, 3), "v": (self.n, 3), "accel": (self.n, 3), "alpha": self.alpha.shape}.get(a, (self.n,))
                if value is None and have is not None or value is not None and (value.shape != shape or not np.isfinite(value).all()):
                    raise SimulationError("The saved solver state does not fit this scene")
                setattr(self, a, value)
            self.time, self.rate_limit = float(state["time"]), float(state["rate_limit"])
            self.frame, self.steps = int(state["frame"]), int(state["steps"])
            self._mix()
            self._sort()
            self._find()

    # ------------------------------------------------------------------ SHARED STEPS ------------------------------------------------------------------

    def _sort(self):
        o = memory_order(self.x, self.h)
        for name in STATE + ("kinds", "ir", "mu", "ids"):
            value = getattr(self, name)
            if value is not None:
                setattr(self, name, value[o])

    def _find(self):
        """ neighbours, kernels and wall terms at the current positions """
        if not np.isfinite(self.x).all() or np.abs(self.x).max() > 1e4:
            raise SimulationError("The simulation became unstable. Turn on adaptive time stepping, or use a smaller "
                                  "time step, a softer fluid or an implicit solver such as DFSPH")
        self.off, self.nb = find_neighbours(self.x, self.h, self.scene["search"])
        self.Wp, self.G = op.pairs(self.x, self.off, self.nb, self.h, self.kind)
        self.cols = bd.pack_colliders(self.scene["colliders"], self.time)
        self.lam, self.gL, self.bf = self._walls(self.x)

    def _walls(self, x):
        return bd.wall_terms(x, self.h, self.share, self.slope, self.tt, self.tc, self.ts, self.cols)

    def _sound(self):
        if not self.explicit:
            return 0.0
        return math.sqrt(self.p["stiffness"]) if self.solver == "SPH" else self.p["sound_speed"]

    def _step_size(self, remaining):
        """ CFL condition with viscous and acceleration limits """
        if not self.scene["adaptive"]:
            dt = self.p["delta_time"] / 1000
        else:
            speed = math.sqrt(float((self.v ** 2).sum(1).max()))
            for c in self.cols:
                speed = max(speed, float(np.linalg.norm(c[16:19])))
            g = abs(self.p["gravity"]) + 1e-6
            if self.explicit:
                dt = self.p["cfl"] * 0.5 * self.h / (self._sound() + speed)
            else:
                # the second term keeps resting fluid stable, where speed alone would allow huge steps
                dt = self.p["cfl"] * self.spacing / (speed + REST_SPEED * math.sqrt(g * self.spacing))
            dt = min(dt, 0.8 / self.rate_limit if self.rate_limit > 0 else dt)
            if self.p["surface_tension"] > 0:
                dt = min(dt, 0.25 * math.sqrt(self.spacing ** 2 / self.p["surface_tension"]) / math.sqrt(self.h * 20))
        if dt >= remaining:
            return remaining
        return remaining / math.ceil(remaining / dt - 1e-9)

    def _body_forces(self):
        """ every acceleration except pressure """
        p = self.p
        slip = p["slip"] if self.solver == "FSISPH" else 0.0
        art = p["alpha"] * self.h * self._sound() / 10.0 if self.explicit else 0.0
        a, rate = op.forces(self.x, self.v, self.off, self.nb, self.Wp, self.G, self.V, self.h, self.delta, self.ir,
                            self.mu, art, p["surface_tension"], self.gL, self.spacing, self.kinds, slip)
        a[:, 1] += p["gravity"] * (1.0 - p["buoyancy"])
        if self.scene["thermal"]:
            a[:, 1] -= p["gravity"] * p["thermal_expansion"] * (self.T - p["initial_temperature"])
            rate = max(rate, self._heat_rate)
        if self.mixing:
            rate = max(rate, self._mix_rate)
        if p["vorticity"] > 0:
            a += op.confinement(self._curl(self.v), self.off, self.nb, self.G, self.V, self.h, p["vorticity"])
        self.rate_limit = rate
        return a

    def _curl(self, v):
        return op.curl(v, self.off, self.nb, self.x, self.G, self.V, self.scene["kgc"])

    _heat_rate = _mix_rate = 0.0

    def _blend(self, accel, dt):
        """ let the fluids drift apart and into each other. accel is how the particles really move """
        rel = -accel
        rel[:, 1] += self.p["gravity"]
        self.alpha, self._mix_rate = op.mixture(self.alpha, rel, self.rho, self.off, self.nb, self.x, self.G, self.V, self.h,
                                                self.p["drift"], self.p["diffusion"], dt, 0.1 * self.spacing / dt)
        self._mix()

    def _heat(self, dt):
        """ conduction between particles, from the floor and to the air """
        p = self.p
        k = p["thermal_diffusivity"]
        dT, self._heat_rate = op.diffuse(self.T, self.x, self.off, self.nb, self.G, self.V, self.h, k)
        self.T += dt * dT
        exchange = 1.0 - math.exp(-8.0 * k * dt / (self.spacing ** 2))
        floor = self.x[:, 1] - (self.tc[1] - self.ts[1] / 2) < self.spacing
        self.T[floor] += exchange * (p["floor_temperature"] - self.T[floor])
        surface = (self.delta < 0.85) & ~floor
        self.T[surface] += 0.25 * exchange * (p["ceiling_temperature"] - self.T[surface])

    def _finish(self, dt):
        """ smoothing, walls and heat after the particles moved """
        p = self.p
        if p["xsph"] > 0:
            slip = p["slip"] if self.solver == "FSISPH" else 0.0
            self.v = op.xsph(self.v, self.off, self.nb, self.Wp, self.V, p["xsph"], self.kinds, slip)
        self.time += dt
        self.cols = bd.pack_colliders(self.scene["colliders"], self.time)
        friction = 1.0 - (1.0 - p["wall_friction"]) ** (dt / 0.005) if p["wall_friction"] < 1 else 1.0
        bd.collide(self.x, self.v, 0.25 * self.spacing, 0.75 * self.spacing, 1.0 - p["loss_of_speed"], friction,
                   self.tt, self.tc, self.ts, self.cols)
        if self.scene["thermal"]:
            self._heat(dt)

    # --------------------------------------------------------------- EXPLICIT SOLVERS -----------------------------------------------------------------

    def _state_pressure(self):
        """ equation of state, returns pressure """
        d = self.delta
        rho = 1.0 / self.ir
        if self.solver == "SPH":
            return np.maximum(self.p["stiffness"] * rho * (d - 1.0), 0.0)
        c2 = self.p["sound_speed"] ** 2
        g = 1.0 if self.solver == "FSISPH" else self.p["stiffness_n"]
        return np.maximum(c2 * rho / g * (np.maximum(d, 0.0) ** g - 1.0), 0.0)

    def _evaluate(self):
        """ acceleration at the current positions and velocities """
        self._find()
        summed = op.density(self.off, self.nb, self.Wp, self.V, self.w0, self.lam)
        extra = None
        if self.solver == "FSISPH":
            # density follows the continuity equation, pulled gently back to the sum
            if self.evolved is None:
                self.evolved = np.maximum(summed, 0.98)
            cs = self.p["sound_speed"]
            dd, extra = op.interface_terms(self.v, self.evolved, self.x, self.off, self.nb, self.G, self.V, self.h,
                                           self.ir, self.kinds, cs, self.p["density_diffusion"])
            self.evolved += self.last_dt * (dd + op.density_rate(self.v, self.off, self.nb, self.G, self.V, self.gL, self.bf))
            dense = summed > 0.9
            self.evolved[dense] += 0.02 * (summed[dense] - self.evolved[dense])
            np.clip(self.evolved, 0.98, 1.2, out=self.evolved)
            self.delta = self.evolved
        else:
            self.delta = summed
        self.pressure = self._state_pressure()
        a = self._body_forces()
        if extra is not None:
            a += extra
        a += op.pressure_accel(self.pressure / self.delta ** 2, self.off, self.nb, self.G, self.V, self.gL, self.ir)
        return a

    def _explicit_step(self, dt):
        self.last_dt = dt
        scheme = self.scene["integrator"]
        if scheme == "Leap Frog":
            if self.accel is None:
                self.accel = self._evaluate()
            self.v += 0.5 * dt * self.accel
            self.x += dt * self.v
            self._contain()
            self.accel = self._evaluate()
            self.v += 0.5 * dt * self.accel
        elif scheme == "Verlet":
            self.x += 0.5 * dt * self.v
            self._contain()
            self.accel = self._evaluate()
            self.v += dt * self.accel
            self.x += 0.5 * dt * self.v
        elif scheme == "Runge Kutta":
            x0, v0 = self.x.copy(), self.v.copy()
            a = self._evaluate()
            self.x, self.v = x0 + 0.5 * dt * v0, v0 + 0.5 * dt * a
            self._contain()
            vm = self.v.copy()
            self.accel = self._evaluate()
            self.x, self.v = x0 + dt * vm, v0 + dt * self.accel
        elif scheme == "Forward Euler":
            self.accel = self._evaluate()
            self.x += dt * self.v
            self.v += dt * self.accel
        else:
            self.accel = self._evaluate()
            self.v += dt * self.accel
            self.x += dt * self.v
        if self.mixing:
            self._blend(self.accel, dt)
        self._finish(dt)

    def _contain(self):
        bd.collide(self.x, self.v, 0.25 * self.spacing, 0.0, 1.0, 0.0, self.tt, self.tc, self.ts, self.cols)

    # --------------------------------------------------------------- IMPLICIT SOLVERS -----------------------------------------------------------------

    def _project(self, target, scale, guess, limit, tolerance, omega=None, least=2):
        """ Jacobi pressure solve. returns pressure and iterations used """
        args = (self.off, self.nb, self.G, self.V, self.gL)
        p = guess
        omega = omega or self.p["relaxation_factor"]
        for i in range(1, limit + 1):
            a = op.pressure_accel(p, *args, self.ir)
            err = op.jacobi(p, target, scale, a, *args, self.diag, omega)
            if err < tolerance and i > least:
                break
        return p, i

    def _implicit_step(self, dt):
        p = self.p
        before = self.v.copy() if self.mixing else None
        # rotation is measured before anything dissipates it
        self._find()
        self.delta = op.density(self.off, self.nb, self.Wp, self.V, self.w0, self.lam)
        self.diag = op.diagonal(self.off, self.nb, self.G, self.V, self.gL, self.ir)
        divergence_free = self.solver in ("DFSPH", "VCSPH")
        used = 0
        if self.solver == "VCSPH":
            w = op.stretch(self._curl(self.v), self.v, self.off, self.nb, self.G, self.V, dt)
        args = (self.off, self.nb, self.G, self.V, self.gL)
        if divergence_free:
            rate = op.density_rate(self.v, *args, self.bf)
            # only full neighbourhoods can be divergence free, the surface may open up
            rate[self.delta < 0.8] = np.minimum(rate[self.delta < 0.8], 0.0)
            q, k = self._project(rate, dt, self.guess_div * 0.5, p["max_iterations_div"],
                                 p["divergence_error"] / 100 / dt, least=1)
            self.guess_div = q
            self.v += dt * op.pressure_accel(q, *args, self.ir)
            used += k
        self.v += dt * self._body_forces()

        # existing compression is released gradually, removing it within one step would add energy
        excess = self.delta - 1.0
        excess = np.where(excess > 0, excess * RELEASE, excess)
        ahead = excess + dt * op.density_rate(self.v, *args, self.bf)
        tolerance = p["density_error"] / 100
        if self.solver == "PCSPH":
            pressure, k = self._pcsph(ahead, dt, tolerance)
        elif self.solver == "LPSPH":
            pressure, k = self._lpsph(ahead, dt, tolerance)
        else:
            pressure, k = self._project(ahead, dt * dt, self.guess * 0.5, p["max_iterations"], tolerance)
        used += k
        self.guess = pressure
        self.pressure = pressure
        self.v += dt * op.pressure_accel(pressure, *args, self.ir)

        if self.solver == "VCSPH" and p["alpha_vorticity"] > 0:
            lost = w - self._curl(self.v)
            lost[self.delta < 0.9] = 0.0
            dv = op.stream_velocity(lost, self.x, self.off, self.nb, self.G, self.V, self.spacing)
            size = np.sqrt((dv ** 2).sum(1))
            cap = 0.1 * np.sqrt((self.v ** 2).sum(1))
            self.v += p["alpha_vorticity"] * dv * np.minimum(1.0, cap / np.maximum(size, 1e-12))[:, None]
        if self.mixing:
            self._blend((self.v - before) / dt, dt)
        self.x += dt * self.v
        self.iterations.append(used)
        self._finish(dt)

    def _pcsph(self, ahead, dt, tolerance):
        """ predict density from the current pressure, correct with one global factor """
        # taken from the most responsive neighbourhood so that no particle overshoots
        full = float((self.diag / self.ir).max())
        factor = 1.6 * self.p["relaxation_factor"] / (dt * dt * full * self.ir)
        pressure = self.guess * 0.5
        for i in range(1, self.p["max_iterations"] + 1):
            err = self._density_ahead(ahead, pressure, dt)
            pressure = np.maximum(pressure + factor * err, 0.0)
            if self._mean_error(err, pressure) < tolerance and i > 2:
                break
        return pressure, i

    def _lpsph(self, ahead, dt, tolerance):
        """ accumulate the local Poisson solution of the remaining density error """
        pressure = self.guess * 0.5
        local = (self.x, self.off, self.nb, self.V, self.h, dt)
        # scaled by the discrete response, since the Green's function ignores the cut-off at h
        gain = op.poisson_correction(np.ones(self.n), *local)
        scale = self.p["relaxation_factor"] / (dt * dt * np.maximum(self.diag, 1e-9))
        for i in range(1, self.p["max_iterations"] + 1):
            err = self._density_ahead(ahead, pressure, dt)
            active = np.where((pressure > 0) | (err > 0), err, 0.0)
            # mostly the particle's own error, the rest from its pressure neighbourhood
            step = 0.7 * active + 0.3 * op.poisson_correction(active, *local) / gain
            pressure = np.maximum(pressure + scale * step, 0.0)
            if self._mean_error(err, pressure) < tolerance and i > 2:
                break
        return pressure, i

    def _density_ahead(self, ahead, pressure, dt):
        args = (self.off, self.nb, self.G, self.V, self.gL)
        a = op.pressure_accel(pressure, *args, self.ir)
        return ahead + dt * dt * op.density_rate(a, *args, np.zeros(self.n))

    @staticmethod
    def _mean_error(err, pressure):
        return float(np.where((pressure > 0) | (err > 0), np.abs(err), 0.0).mean())

    def _pbf_step(self, dt):
        p = self.p
        start = self.x.copy()
        before = self.v.copy() if self.mixing else None
        self._find()
        self.delta = op.density(self.off, self.nb, self.Wp, self.V, self.w0, self.lam)
        slack = (1.0 - RELEASE) * np.maximum(self.delta - 1.0, 0.0)
        self.v += dt * self._body_forces()
        self.x += dt * self.v
        self._contain()
        self.off, self.nb = find_neighbours(self.x, self.h, self.scene["search"])
        total = np.zeros(self.n)
        for _ in range(p["pbf_iterations"]):
            lam, gL, _bf = self._walls(self.x)
            l, _err = op.pbf_lambda(self.x, self.off, self.nb, self.h, self.kind, self.V, lam, gL, self.ir, p["pbf_relaxation"], slack)
            total -= l
            self.x += op.pbf_shift(self.x, l, self.off, self.nb, self.h, self.kind, self.V, gL, self.ir, p["pbf_k"],
                                   0.2 * self.spacing)
            self._contain()
        self.v = (self.x - start) / dt
        self.pressure = total / (dt * dt)
        self.Wp, self.G = op.pairs(self.x, self.off, self.nb, self.h, self.kind)
        if self.mixing:
            self._blend((self.v - before) / dt, dt)
        self.iterations.append(p["pbf_iterations"])
        self._finish(dt)

    # ------------------------------------------------------------------- FRAMES ----------------------------------------------------------------------

    def advance_frame(self, cancelled=lambda: False):
        """ advance by one output frame. returns False when cancelled """
        began = time.perf_counter()
        remaining = 1.0 / self.scene["fps"]
        self.iterations = []
        steps = 0
        step = self._explicit_step if self.explicit else self._pbf_step if self.solver == "PBF" else self._implicit_step
        while remaining > 1e-9:
            if cancelled():
                return False
            with COMPUTE_LOCK:
                if self.steps % 25 == 24:
                    self._sort()
                dt = self._step_size(remaining)
                if self.script:
                    self.script.run("step", dt)
                step(dt)
            self.steps += 1
            steps += 1
            remaining -= dt
        self.frame += 1
        with COMPUTE_LOCK:
            if not (np.isfinite(self.x).all() and np.isfinite(self.v).all()):
                raise SimulationError("The simulation became unstable. Try a smaller time step or an implicit solver")
            if self.script:
                self.script.run("frame")
            self.stats = self._statistics(time.perf_counter() - began, steps)
        return True

    def _statistics(self, seconds, steps):
        speed2 = (self.v ** 2).sum(1)
        m = self.V / self.ir
        floor = self.tc[1] - self.ts[1] / 2
        fluids = {}
        if len(self.rho) > 1:
            share = self.alpha.mean(0)
            most = float((share * (1 - share)).sum())
            # 0 while every particle holds one fluid, 1 when all hold the same mixture
            fluids["mixed"] = float((self.alpha * (1 - self.alpha)).sum(1).mean()) / most if most > 1e-9 else 1.0
            height = self.alpha.T @ (self.x[:, 1] - floor) / np.maximum(self.alpha.sum(0), 1e-12)
            fluids.update({f"level{k + 1}": float(v) for k, v in enumerate(height)})
        return dict(
            **fluids, frame=self.frame, time=round(self.time, 6), steps=steps,
            iterations=round(float(np.mean(self.iterations)), 2) if self.iterations else 0,
            seconds=round(seconds, 4),
            max_speed=float(math.sqrt(speed2.max())),
            kinetic=float(0.5 * (m * speed2).sum()),
            potential=float((m * abs(self.p["gravity"]) * (self.x[:, 1] - floor)).sum()),
            compression=float(np.maximum(self.delta - 1.0, 0.0).mean() * 100),
            neighbours=float(len(self.nb) / self.n),
        )

    def snapshot(self):
        """ dict of float32 arrays in the original particle order """
        o = np.empty(self.n, np.int64)
        o[self.ids] = np.arange(self.n)
        with COMPUTE_LOCK:
            w = op.curl(self.v, self.off, self.nb, self.x, self.G, self.V, False) if len(self.off) == self.n + 1 else self.v * 0
        main = self.alpha.argmax(1) if self.mixing else self.kinds
        fractions = {f"fraction{k + 1}": self.alpha[o, k].astype(np.float32) for k in range(len(self.rho))} if self.mixing else {}
        f = np.float32
        return dict(position=self.x[o].astype(f), velocity=self.v[o].astype(f),
                    density=(self.delta / self.ir)[o].astype(f), pressure=self.pressure[o].astype(f),
                    temperature=self.T[o].astype(f), vorticity=np.sqrt((w ** 2).sum(1))[o].astype(f),
                    phase=main[o].astype(f), **fractions)
