"""
    Scene description: defaults, limits, presets and validation.

    PARAM_SPECS is the single source of truth for every numeric control. The
    engine reads its defaults, `clean_scene` enforces its limits and the browser
    builds its sliders from it.
"""
import copy
import math

SOLVERS = {
    "SPH": "Smoothed particle hydrodynamics with a linear equation of state. Simple and springy.",
    "MultiSPH": "Weakly compressible SPH for fluids that mix. Every particle holds a share of each fluid.",
    "IISPH": "Implicit incompressible SPH. One relaxed Jacobi pressure solve per step.",
    "WCSPH": "Weakly compressible SPH with the stiff Tait equation of state. Small steps.",
    "PCSPH": "Predictive-corrective SPH. Repeatedly predicts density and corrects pressure.",
    "LPSPH": "Local Poisson SPH. Pressure from near and far density error in each neighbourhood.",
    "DFSPH": "Divergence-free SPH. Solves for constant density and zero divergence. Good default.",
    "VCSPH": "DFSPH plus vorticity refinement through a stream function. Keeps swirls alive.",
    "FSISPH": "Interface SPH for sharp contacts between materials, with slip and density diffusion.",
    "PBF": "Position based fluids. Density constraints on positions, very forgiving of big steps.",
}
EXPLICIT = ("SPH", "MultiSPH", "WCSPH", "FSISPH")
ITERATIVE = ("IISPH", "PCSPH", "LPSPH", "DFSPH", "VCSPH", "PBF")

SEARCHES = ["Compact Hashing", "Spatial Hashing", "Z-Sorting", "Neighbour"]
INTEGRATORS = ["Euler Cromer", "Forward Euler", "Leap Frog", "Verlet", "Runge Kutta"]
KERNELS = ["Cubic Spline", "Wendland C2", "Poly6 / Spiky"]
DISTRIBUTIONS = ["Uniform", "Random"]
BODY_SHAPES = ["Box", "Sphere", "Cylinder", "Capsule"]
TANK_TYPES = ["Cuboid", "Cylinder", "Sphere", "Capsule"]

MAX_PARTICLES = 1_000_000
MAX_FRAMES = 2000
MAX_BRUTE_FORCE = 20_000
MAX_BODIES = 8
MAX_SCRIPT = 40_000
MAX_PHASES = 6


def _p(key, label, group, default, lo, hi, step, unit="", help="", solvers=None, kind="float", needs=None):
    return dict(key=key, label=label, group=group, default=default, min=lo, max=hi, step=step,
                unit=unit, help=help, solvers=solvers, kind=kind, needs=needs)


PARAM_SPECS = [
    # forces
    _p("gravity", "Gravity", "Forces", -9.81, -25, 25, 0.01, "m/s²", "Vertical acceleration. Negative pulls down."),
    _p("buoyancy", "Buoyancy", "Forces", 0.0, 0, 2, 0.01, "×g",
       "Upward push as a multiple of gravity. 0 is a liquid, above 1 rises like a gas."),
    _p("viscosity", "Viscosity scale", "Forces", 1.0, 0, 50, 0.1, "×",
       "Multiplies the viscosity of every fluid."),
    _p("xsph", "XSPH smoothing", "Forces", 0.02, 0, 0.5, 0.005, "",
       "Blends each particle's velocity with its neighbours for coherent motion."),
    _p("surface_tension", "Surface tension", "Forces", 0.0, 0, 5, 0.05, "",
       "Pulls the surface together. Higher values make rounder blobs."),
    _p("vorticity", "Vorticity confinement", "Forces", 0.0, 0, 1, 0.01, "", "Feeds energy back into small swirls."),
    _p("wall_friction", "Wall friction", "Forces", 0.05, 0, 1, 0.01, "", "How strongly walls slow fluid sliding past."),
    _p("loss_of_speed", "Speed loss on impact", "Forces", 0.8, 0, 1, 0.01, "",
       "Fraction of normal speed lost when a particle hits a wall."),
    # solver
    _p("max_iterations", "Max density iterations", "Solver", 60, 2, 300, 1, "", "Upper limit for the pressure loop.",
       ["IISPH", "PCSPH", "LPSPH", "DFSPH", "VCSPH"], "int"),
    _p("density_error", "Density tolerance", "Solver", 0.1, 0.01, 5, 0.01, "%",
       "The pressure loop stops once mean compression is below this.",
       ["IISPH", "PCSPH", "LPSPH", "DFSPH", "VCSPH"]),
    _p("max_iterations_div", "Max divergence iterations", "Solver", 30, 1, 200, 1, "", "", ["DFSPH", "VCSPH"], "int"),
    _p("divergence_error", "Divergence tolerance", "Solver", 0.2, 0.01, 5, 0.01, "%", "", ["DFSPH", "VCSPH"]),
    _p("relaxation_factor", "Relaxation", "Solver", 0.5, 0.1, 0.8, 0.01, "",
       "Jacobi under-relaxation. Lower is safer, higher converges faster.", ["IISPH", "DFSPH", "VCSPH", "PCSPH", "LPSPH"]),
    _p("alpha_vorticity", "Vorticity refinement", "Solver", 0.5, 0, 1, 0.01, "",
       "How much lost rotation is restored each step.", ["VCSPH"]),
    _p("pbf_iterations", "Solver iterations", "Solver", 5, 1, 30, 1, "", "Constraint projections per step.", ["PBF"], "int"),
    _p("pbf_relaxation", "Constraint softness", "Solver", 0.05, 0.001, 1, 0.001, "", "", ["PBF"]),
    _p("pbf_k", "Tensile correction", "Solver", 0.002, 0, 0.02, 0.0005, "",
       "Artificial pressure that stops particles clumping.", ["PBF"]),
    _p("stiffness", "Stiffness", "Solver", 600, 50, 5000, 10, "m²/s²",
       "Pressure per unit of compression. Stiffer needs smaller steps.", ["SPH"]),
    _p("sound_speed", "Speed of sound", "Solver", 40, 10, 200, 1, "m/s",
       "Numerical sound speed. Keep it near 10× the fastest flow.", ["WCSPH", "MultiSPH", "FSISPH"]),
    _p("stiffness_n", "Tait exponent", "Solver", 7, 1, 7, 0.5, "", "", ["WCSPH", "MultiSPH"]),
    _p("alpha", "Artificial viscosity", "Solver", 0.04, 0, 0.5, 0.005, "",
       "Damps acoustic noise in the explicit solvers.", ["SPH", "WCSPH", "MultiSPH", "FSISPH"]),
    _p("drift", "Separation", "Mixing", 0.004, 0, 0.05, 0.0005, "s",
       "How quickly heavy and light fluids separate.", needs="mixing"),
    _p("diffusion", "Spreading", "Mixing", 0.0005, 0, 0.01, 0.0001, "m²/s", "How quickly fluids spread into each other.", needs="mixing"),
    _p("slip", "Interface slip", "Solver", 1.0, 0, 1, 0.01, "",
       "1 lets different materials slide freely, 0 sticks them together.", ["FSISPH"]),
    _p("density_diffusion", "Density diffusion", "Solver", 0.1, 0, 0.3, 0.01, "", "", ["FSISPH"]),
    # time
    _p("cfl", "CFL factor", "Time", 0.4, 0.05, 1, 0.01, "", "Fraction of a particle width moved per step.", needs="adaptive"),
    _p("delta_time", "Fixed time step", "Time", 1.0, 0.05, 20, 0.05, "ms", "Used when adaptive stepping is off.", needs="!adaptive"),
    # heat
    _p("initial_temperature", "Reference temperature", "Heat", 20, 0, 100, 1, "°C", "", needs="thermal"),
    _p("floor_temperature", "Floor temperature", "Heat", 80, 0, 100, 1, "°C", "", needs="thermal"),
    _p("ceiling_temperature", "Air temperature", "Heat", 20, 0, 100, 1, "°C", "Cools the fluid near its free surface.", needs="thermal"),
    _p("thermal_diffusivity", "Thermal diffusivity", "Heat", 0.002, 0, 0.02, 0.0005, "m²/s", "", needs="thermal"),
    _p("thermal_expansion", "Thermal expansion", "Heat", 0.005, 0, 0.05, 0.001, "1/°C",
       "Density drop per degree, which drives convection.", needs="thermal"),
]
PARAMS = {p["key"]: p for p in PARAM_SPECS}

PHASE_COLOURS = ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23"]


def body(shape="Box", position=(-0.5, 0.5, 0), size=(1, 1, 1), velocity=(0, 0, 0), phase=0, temperature=20):
    return dict(shape=shape, position=list(position), size=list(size), velocity=list(velocity),
                phase=phase, temperature=temperature)


def collider(shape="Box", position=(0.4, 0.2, 0), size=(0.2, 0.4, 0.2), rotation=(0, 0, 0), sway=(0, 0, 0), frequency=0.5):
    return dict(shape=shape, position=list(position), size=list(size), rotation=list(rotation),
                sway=list(sway), frequency=frequency)


def phase(name="Water", density=1000, viscosity=0.5, colour=PHASE_COLOURS[0]):
    return dict(name=name, density=density, viscosity=viscosity, colour=colour)


def default_scene():
    return dict(
        version=2, name="Dam break", solver="DFSPH", particles=20000, frames=150, fps=50,
        distribution="Uniform", seed=1, search="Compact Hashing", integrator="Euler Cromer",
        kernel="Cubic Spline", kgc=False, adaptive=True, thermal=False, mixing=False,
        params={p["key"]: p["default"] for p in PARAM_SPECS},
        phases=[phase()],
        bodies=[body(position=(-0.6, 0.5, 0), size=(0.8, 1.0, 0.8))],
        tank=dict(type="Cuboid", position=[0, 0.75, 0], size=[2, 1.5, 0.8]),
        colliders=[], script="", script_on=False,
    )


def _preset(name, blurb, **over):
    s = default_scene()
    params = over.pop("params", {})
    s.update(over)
    s["params"].update(params)
    s["name"] = name
    return dict(name=name, blurb=blurb, scene=s)


def presets():
    P = PHASE_COLOURS
    return [
        _preset("Dam break", "A column of water collapses and hits the far wall."),
        _preset("Obstacle course", "The wave wraps around a pillar and a ball.",
                colliders=[collider("Cylinder", (0.25, 0.4, 0.15), (0.2, 0.8, 0.2)),
                           collider("Sphere", (0.6, 0.15, -0.2), (0.3, 0.3, 0.3))]),
        _preset("Droplet splash", "A ball of water drops into a pool.", solver="VCSPH",
                tank=dict(type="Cuboid", position=[0, 0.75, 0], size=[1.4, 1.5, 1.4]),
                bodies=[body("Box", (0, 0.15, 0), (1.4, 0.3, 1.4)),
                        body("Sphere", (0, 0.95, 0), (0.44, 0.44, 0.44), (0, -2, 0))]),
        _preset("Double dam", "Two columns collide in the middle.", solver="PBF",
                bodies=[body("Box", (-0.8, 0.4, 0), (0.4, 0.8, 0.8)), body("Box", (0.8, 0.4, 0), (0.4, 0.8, 0.8))]),
        _preset("Oil and water", "Light oil starts under heavy water, then rises.", solver="FSISPH", particles=12000,
                phases=[phase("Oil", 700, 1.0, P[1]), phase("Water", 1000, 0.5, P[0])],
                tank=dict(type="Cuboid", position=[0, 0.5, 0], size=[0.8, 1.0, 0.8]),
                bodies=[body("Box", (0, 0.15, 0), (0.8, 0.3, 0.8), phase=0),
                        body("Box", (0, 0.45, 0), (0.8, 0.3, 0.8), phase=1)]),
        _preset("Mixing phases", "Three miscible fluids drift apart as they slosh.", solver="MultiSPH", particles=12000, mixing=True,
                phases=[phase("Heavy", 1500, 1.0, P[0]), phase("Medium", 1000, 0.5, P[1]), phase("Light", 600, 0.5, P[2])],
                bodies=[body("Box", (-0.7, 0.4, 0), (0.6, 0.8, 0.8), phase=0),
                        body("Box", (0, 0.2, 0), (0.6, 0.4, 0.8), phase=1),
                        body("Box", (0.7, 0.3, 0), (0.6, 0.6, 0.8), phase=2)]),
        _preset("Ink in water", "A drop of ink clouds the water. Try Surface with Distance field.", particles=20000, frames=200, mixing=True,
                params=dict(diffusion=0.0001, drift=0.001),
                phases=[phase("Water", 1000, 0.5, "#a9d8f5"), phase("Ink", 1120, 0.5, "#b0125e")],
                tank=dict(type="Cuboid", position=[0, 0.5, 0], size=[0.8, 1.0, 0.8]),
                bodies=[body("Box", (0, 0.3, 0), (0.8, 0.6, 0.8), phase=0),
                        body("Sphere", (0, 0.76, 0), (0.28, 0.28, 0.28), (0, -1.5, 0), phase=1)]),
        _preset("Heated tank", "Warm fluid rises from a hot floor.", solver="DFSPH", particles=12000, thermal=True, frames=300,
                params=dict(thermal_expansion=0.02, thermal_diffusivity=0.004),
                tank=dict(type="Cuboid", position=[0, 0.4, 0], size=[1.2, 0.8, 0.4]),
                bodies=[body("Box", (0, 0.3, 0), (1.2, 0.6, 0.4))]),
        _preset("Wave maker", "A paddle swings back and forth in a long tank.", frames=300,
                tank=dict(type="Cuboid", position=[0, 0.5, 0], size=[3, 1, 0.6]),
                bodies=[body("Box", (0.25, 0.2, 0), (2.5, 0.4, 0.6))],
                colliders=[collider("Box", (-1.2, 0.5, 0), (0.1, 1, 0.6), sway=(0.15, 0, 0), frequency=0.7)]),
        _preset("Honey", "A thick blob folds onto a dome.", solver="IISPH", particles=12000,
                phases=[phase("Honey", 1400, 60, P[3])],
                tank=dict(type="Cylinder", position=[0, 0.6, 0], size=[1.2, 1.2, 1.2]),
                bodies=[body("Cylinder", (0, 0.75, 0), (0.45, 0.7, 0.45))],
                colliders=[collider("Sphere", (0, 0.05, 0), (0.5, 0.5, 0.5))]),
        _preset("Zero-g blob", "Surface tension pulls a cube into a ball.", solver="DFSPH", particles=8000,
                params=dict(gravity=0, surface_tension=2.0, xsph=0.05),
                tank=dict(type="Sphere", position=[0, 0.8, 0], size=[1.6, 1.6, 1.6]),
                bodies=[body("Box", (0, 0.8, 0), (0.7, 0.7, 0.7))]),
    ]


# ------------------------------------------------------------- VALIDATION -------------------------------------------------------------

class SceneError(ValueError):
    pass


def _num(v, lo, hi, default, what="value"):
    if isinstance(v, bool) or v is None:
        return default
    try:
        v = float(v)
    except (TypeError, ValueError):
        raise SceneError(f"{what} must be a number") from None
    if not math.isfinite(v):
        raise SceneError(f"{what} must be a finite number")
    return min(max(v, lo), hi)


def _vec(v, lo, hi, default, what="vector"):
    if v is None:
        return list(default)
    if not isinstance(v, (list, tuple)) or len(v) != 3:
        raise SceneError(f"{what} must have three numbers")
    return [_num(c, lo, hi, d, what) for c, d in zip(v, default)]


def _choice(v, options, default, what):
    if v is None:
        return default
    if v not in options:
        raise SceneError(f"Unknown {what}: {str(v)[:40]}")
    return v


def _items(v, limit, what):
    if v is None:
        return []
    if not isinstance(v, list) or not all(isinstance(i, dict) for i in v):
        raise SceneError(f"{what} must be a list of objects")
    if len(v) > limit:
        raise SceneError(f"At most {limit} {what} are supported")
    return v


def _colour(v, default):
    ok = isinstance(v, str) and len(v) == 7 and v[0] == "#" and all(c in "0123456789abcdefABCDEF" for c in v[1:])
    return v.lower() if ok else default


def clean_scene(raw):
    """
        return a complete, limited copy of a user supplied scene.
        Missing values take their default, unknown keys are dropped
        and values that cannot be understood raise SceneError
    """
    if not isinstance(raw, dict):
        raise SceneError("Scene must be an object")
    d = default_scene()
    s = {}
    s["version"] = 2
    s["name"] = str(raw.get("name") or d["name"])[:80]
    s["solver"] = _choice(raw.get("solver"), SOLVERS, d["solver"], "solver")
    s["particles"] = int(_num(raw.get("particles"), 100, MAX_PARTICLES, d["particles"], "Particle count"))
    s["frames"] = int(_num(raw.get("frames"), 1, MAX_FRAMES, d["frames"], "Frame count"))
    s["fps"] = int(_num(raw.get("fps"), 10, 120, d["fps"], "Frame rate"))
    s["seed"] = int(_num(raw.get("seed"), 0, 2**31 - 1, d["seed"], "Seed"))
    s["distribution"] = _choice(raw.get("distribution"), DISTRIBUTIONS, d["distribution"], "distribution")
    s["search"] = _choice(raw.get("search"), SEARCHES, d["search"], "neighbour search")
    s["integrator"] = _choice(raw.get("integrator"), INTEGRATORS, d["integrator"], "time integrator")
    s["kernel"] = _choice(raw.get("kernel"), KERNELS, d["kernel"], "kernel")
    for flag in ("kgc", "adaptive", "thermal", "mixing"):
        s[flag] = bool(raw.get(flag, d[flag]))
    s["mixing"] |= s["solver"] == "MultiSPH"            # mixing is what that solver is for

    params = raw.get("params") or {}
    if not isinstance(params, dict):
        raise SceneError("params must be an object")
    s["params"] = {}
    for k, spec in PARAMS.items():
        v = _num(params.get(k), spec["min"], spec["max"], spec["default"], spec["label"])
        s["params"][k] = int(round(v)) if spec["kind"] == "int" else v

    s["phases"] = []
    for i, p in enumerate(_items(raw.get("phases"), MAX_PHASES, "fluids") or d["phases"]):
        s["phases"].append(dict(
            name=str(p.get("name") or f"Fluid {i + 1}")[:40],
            density=_num(p.get("density"), 50, 10000, 1000, "Density"),
            viscosity=_num(p.get("viscosity"), 0, 500, 0.5, "Viscosity"),
            colour=_colour(p.get("colour"), PHASE_COLOURS[i])))

    s["bodies"] = []
    for b in _items(raw.get("bodies", d["bodies"]), MAX_BODIES, "fluid bodies"):
        s["bodies"].append(dict(
            shape=_choice(b.get("shape"), BODY_SHAPES, "Box", "body shape"),
            position=_vec(b.get("position"), -10, 10, (0, 0.5, 0), "Position"),
            size=_vec(b.get("size"), 0.02, 20, (0.5, 0.5, 0.5), "Size"),
            velocity=_vec(b.get("velocity"), -10, 10, (0, 0, 0), "Velocity"),
            phase=int(_num(b.get("phase"), 0, len(s["phases"]) - 1, 0, "Fluid")),
            temperature=_num(b.get("temperature"), 0, 100, 20, "Temperature")))

    t = raw.get("tank") or d["tank"]
    if not isinstance(t, dict):
        raise SceneError("tank must be an object")
    s["tank"] = dict(type=_choice(t.get("type"), TANK_TYPES, "Cuboid", "tank type"),
                     position=_vec(t.get("position"), -10, 10, d["tank"]["position"], "Tank position"),
                     size=_vec(t.get("size"), 0.1, 20, d["tank"]["size"], "Tank size"))

    s["colliders"] = []
    for c in _items(raw.get("colliders"), MAX_BODIES, "colliders"):
        s["colliders"].append(dict(
            shape=_choice(c.get("shape"), BODY_SHAPES, "Box", "collider shape"),
            position=_vec(c.get("position"), -10, 10, (0, 0.2, 0), "Position"),
            size=_vec(c.get("size"), 0.02, 20, (0.2, 0.2, 0.2), "Size"),
            rotation=_vec(c.get("rotation"), -180, 180, (0, 0, 0), "Rotation"),
            sway=_vec(c.get("sway"), -2, 2, (0, 0, 0), "Sway"),
            frequency=_num(c.get("frequency"), 0, 3, 0.5, "Frequency")))
    code = raw.get("script")
    if code is not None and not isinstance(code, str):
        raise SceneError("The script must be text")
    if code and len(code) > MAX_SCRIPT:
        raise SceneError(f"A script holds at most {MAX_SCRIPT:,} characters")
    s["script"] = (code or "").replace("\r\n", "\n")
    s["script_on"] = raw.get("script_on") is True and bool(s["script"].strip())
    return s


def disarmed(scene):
    """ a scene that came from a file: its script is kept but switched off """
    return dict(scene, script_on=False)


def check_runnable(s):
    if not s["bodies"]:
        raise SceneError("Add at least one fluid body before running")
    if s["search"] == "Neighbour" and s["particles"] > MAX_BRUTE_FORCE:
        raise SceneError(f"Brute-force neighbour search is limited to {MAX_BRUTE_FORCE:,} particles. "
                         "Pick a hashing method for larger runs")


def metadata():
    return dict(solvers=SOLVERS, explicit=EXPLICIT, searches=SEARCHES, integrators=INTEGRATORS, kernels=KERNELS,
                distributions=DISTRIBUTIONS, shapes=BODY_SHAPES, tanks=TANK_TYPES, params=PARAM_SPECS,
                phase_colours=PHASE_COLOURS, max_particles=MAX_PARTICLES, max_frames=MAX_FRAMES,
                max_brute=MAX_BRUTE_FORCE, max_bodies=MAX_BODIES, max_script=MAX_SCRIPT, max_phases=MAX_PHASES,
                default=default_scene(), presets=presets())


def copy_scene(s):
    return copy.deepcopy(s)
