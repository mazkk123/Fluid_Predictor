"""
    Custom Python scripts that steer a simulation. A script defines any of

        def start(sim):      once, before the first frame (again when a run is carried on)
        def step(sim, dt):   before every solver step
        def frame(sim):      after every finished frame

    `sim` is a Fluid, described below. np, math and print are ready to use.

    A script is ordinary Python with the full rights of the person running the
    app. It only runs after being handed to Script, which the app does when its
    user presses Run with the script switched on, never because a file was opened.
"""
import builtins
import ctypes
import math
import threading
import time
import traceback

import numpy as np

from .engine import SimulationError

NAME = "<script>"
HOOKS = ("start", "step", "frame")
MAX_LINE, MAX_LINES = 400, 200


class ScriptError(SimulationError):
    pass


class _Interrupted(BaseException):
    """ raised inside a script that is still busy when the user presses Stop """


class Fluid:
    """
        What a script sees. x, v and T are live arrays: change them in place or
        assign new ones. Their rows change order between steps, ids tells which
        particle a row holds
    """

    def __init__(self, sim):
        self._sim = sim
        self.data = {}
        self.rng = np.random.default_rng(sim.scene["seed"])

    def _put(self, name, value):
        have = getattr(self._sim, name)
        value = np.array(np.broadcast_to(np.asarray(value, float), have.shape))
        setattr(self._sim, name, value)

    def _put_mix(self, value):
        if not self._sim.mixing:
            raise ValueError("switch on Fluids mix to change sim.mix")
        self._put("alpha", value)

    x = property(lambda s: s._sim.x, lambda s, v: s._put("x", v), doc="positions in m, one row for each particle")
    v = property(lambda s: s._sim.v, lambda s, v: s._put("v", v), doc="velocities in m/s")
    T = property(lambda s: s._sim.T, lambda s, v: s._put("T", v), doc="temperatures in °C")
    ids = property(lambda s: s._sim.ids.copy(), doc="particle numbers, 0 to count - 1")
    fluid = property(lambda s: s._sim.kinds.copy(), doc="number of the fluid that each particle belongs to")
    mix = property(lambda s: s._sim.alpha if s._sim.mixing else s._sim.alpha.copy(), lambda s, v: s._put_mix(v),
                   doc="share of every fluid, one row for each particle. Can be changed when the fluids mix")
    density = property(lambda s: s._sim.delta / s._sim.ir, doc="kg/m³")
    pressure = property(lambda s: s._sim.pressure.copy(), doc="Pa")
    time = property(lambda s: s._sim.time, doc="seconds simulated")
    frame = property(lambda s: s._sim.frame, doc="frames finished")
    count = property(lambda s: s._sim.n, doc="number of particles")
    spacing = property(lambda s: s._sim.spacing, doc="particle spacing in m")
    params = property(lambda s: s._sim.p, doc="solver settings by name, such as gravity. Changes apply at once")
    tank = property(lambda s: dict(s._sim.scene["tank"]), doc="type, position and size")


def _where(error):
    """ 'line 7: NameError: ...' for the last line of the script involved """
    if isinstance(error, SyntaxError) and error.filename == NAME:
        return f"line {error.lineno}: {error.msg}"
    lines = [f.lineno for f in traceback.extract_tb(error.__traceback__) if f.filename == NAME]
    text = f"{type(error).__name__}: {error}"
    return f"line {lines[-1]}: {text}" if lines else text


def check(code):
    """ find syntax errors without running anything. returns a message, or None if the script is fine """
    try:
        compiled = compile(code, NAME, "exec", dont_inherit=True)
    except (SyntaxError, ValueError, RecursionError, MemoryError) as e:
        return f"Script {_where(e)}"
    if not set(HOOKS) & set(compiled.co_names):
        return "The script defines none of start(sim), step(sim, dt) and frame(sim), so it would do nothing"
    return None


class Script:
    def __init__(self, code, output=lambda text: None):
        problem = check(code)
        if problem:
            raise ScriptError(problem)
        self.code = code
        self.output = output
        self.printed = 0
        self.busy_since = self.thread = None
        self.guard = threading.Lock()
        self.stopped = False
        self.hooks = {}

    def bind(self, sim):
        """ load the script for a simulation and run start(sim) """
        names = dict(__name__="fluid_script", __builtins__=builtins, np=np, math=math, print=self._print)
        self._call(lambda: exec(compile(self.code, NAME, "exec", dont_inherit=True), names))
        self.hooks = {k: names[k] for k in HOOKS if callable(names.get(k))}
        self.fluid = Fluid(sim)
        self.run("start")

    def run(self, hook, *args):
        fn = self.hooks.get(hook)
        if not fn:
            return
        sim = self.fluid._sim
        self._call(lambda: fn(self.fluid, *args))
        for name, label in (("x", "x"), ("v", "v"), ("T", "T")):
            if not np.isfinite(getattr(sim, name)).all():
                raise ScriptError(f"Script: after {hook}(), sim.{label} holds values that are not finite")
        if sim.mixing:
            if not np.isfinite(sim.alpha).all() or (sim.alpha < -1e-9).any() or (sim.alpha.sum(1) <= 1e-9).any():
                raise ScriptError(f"Script: after {hook}(), sim.mix holds shares that are negative, empty or not finite")
            np.maximum(sim.alpha, 0.0, out=sim.alpha)
            sim.alpha /= sim.alpha.sum(1, keepdims=True)
            sim._mix()
        for k, v in sim.p.items():
            if isinstance(v, bool) or not isinstance(v, (int, float, np.number)) or not math.isfinite(v):
                raise ScriptError(f"Script: after {hook}(), sim.params[{k!r}] is not a number")
        if hook != "frame":
            sim.contain()

    def _call(self, fn):
        with self.guard:
            self.busy_since, self.thread = time.monotonic(), threading.get_ident()
        try:
            try:
                fn()
            finally:
                with self.guard:
                    self.busy_since = None
        except _Interrupted:
            self.stopped = True
            raise ScriptError("The script was stopped while it was still busy") from None
        except SystemExit:
            raise ScriptError("The script ended the run") from None
        except Exception as e:
            raise ScriptError(f"Script {_where(e)}") from None

    def interrupt(self, patience=1.0):
        """ break out of a script that keeps a stopped run waiting, such as an endless loop """
        with self.guard:
            if self.busy_since is not None and time.monotonic() - self.busy_since >= patience:
                ctypes.pythonapi.PyThreadState_SetAsyncExc(ctypes.c_ulong(self.thread), ctypes.py_object(_Interrupted))
                self.busy_since = time.monotonic()

    def _print(self, *values, sep=" ", end="", **_):
        self.printed += 1
        if self.printed <= MAX_LINES:
            self.output((sep or " ").join(map(str, values))[:MAX_LINE])
        elif self.printed == MAX_LINES + 1:
            self.output(f"(only the first {MAX_LINES} lines are shown)")


EXAMPLES = [
    dict(name="Whirlpool", code='''# Spin the water around the middle of the tank
strength = 6.0      # m/s²

def step(sim, dt):
    centre = np.array(sim.tank["position"])
    r = sim.x - centre
    distance = np.hypot(r[:, 0], r[:, 2]) + 0.05
    sim.v[:, 0] += dt * strength * -r[:, 2] / distance
    sim.v[:, 2] += dt * strength * r[:, 0] / distance
'''),
    dict(name="Fountain", code='''# A jet in the middle of the floor pushes water up
speed, radius = 4.0, 0.12

def step(sim, dt):
    x, y, z = sim.x.T - np.array(sim.tank["position"])[:, None]
    floor = -sim.tank["size"][1] / 2
    jet = (np.hypot(x, z) < radius) & (y < floor + 0.15)
    sim.v[jet, 1] = speed
'''),
    dict(name="Tilting tank", code='''# Tip gravity from side to side, like rocking the tank
angle, period = 20, 2.0      # degrees, seconds

def start(sim):
    sim.data["g"] = -sim.params["gravity"]

def step(sim, dt):
    a = math.radians(angle) * math.sin(2 * math.pi * sim.time / period)
    sim.v[:, 0] += dt * sim.data["g"] * math.sin(a)
'''),
    dict(name="Pulse", code='''# Every second a shock throws the water away from a point
every, power = 1.0, 3.0

def step(sim, dt):
    n = int(sim.time / every)
    if n > sim.data.get("n", 0):
        sim.data["n"] = n
        r = sim.x - sim.x.mean(axis=0) + [0, 0.1, 0]
        d = np.linalg.norm(r, axis=1, keepdims=True) + 0.1
        sim.v += power * r / d * np.exp(-3 * d)
        print("pulse", n, "at", round(sim.time, 2), "s")
'''),
    dict(name="Measure", code='''# Print the height of the water and its fastest particle
def frame(sim):
    if sim.frame % 10 == 0:
        height = np.percentile(sim.x[:, 1], 99)
        fastest = np.linalg.norm(sim.v, axis=1).max()
        print(f"{sim.time:.2f} s   height {height:.2f} m   fastest {fastest:.1f} m/s")
'''),
]
