"""
    .aim project files: one file that holds a whole session. It is a zip with

        manifest.json           scenes, times, diagnostics, view settings
        frames/00000.npy ...    simulated frames, one column per stored value
        forecast/00000.npy ...  frames made by the AI, if there are any
        state.npz               solver state after the last frame, to simulate on

    Files come from anywhere, so everything read here is checked before use.
"""
import io
import json
import math
import zipfile

import numpy as np

from .cache import LAYOUT, FrameCache, Timeline
from .config import MAX_FRAMES, MAX_PARTICLES, SceneError, clean_scene, disarmed
from .engine import SimulationError

KIND, VERSION = "fluid-predictor-project", 1
MAX_MANIFEST = 64 * 1024 ** 2
CURVE, ROW = ("epoch", "train", "check"), ("frame", "error", "baseline", "centre")


class ProjectError(ValueError):
    pass


def _width(attributes):
    return sum(LAYOUT[a][1] - LAYOUT[a][0] for a in attributes)


def _frame(cache, i):
    """ columns one after the other, which compresses much better than rows """
    out = io.BytesIO()
    np.save(out, np.asfortranarray(np.column_stack([cache.get(i, a) for a in cache.attributes]).astype("<f4")))
    return out.getvalue()


def save(path, scene, run_scene=None, cache=None, spacing=0.0, source="simulation", box=None, sim=None, line=None, report=None,
         look=None, progress=lambda f: None, cancelled=lambda: False):
    """ write a project. Without a cache only the scene is stored. returns False when cancelled """
    data = dict(kind=KIND, version=VERSION, scene=scene, look=look or {})
    parts = []
    if cache:
        data["run"] = dict(scene=run_scene or scene, source=source, count=cache.count, spacing=spacing, attributes=cache.attributes,
                           times=cache.times, stats=cache.stats, box=box)
        parts.append(("frames", cache))
    if line:
        future = line.future
        data["forecast"] = dict(start=line.start, attributes=future.attributes, times=future.times, stats=future.stats, report=report,
                                error=line.ranges.get("error"))
        parts.append(("forecast", future))
    total, done = max(sum(len(c) for _, c in parts), 1), 0
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as z:
        z.writestr("manifest.json", json.dumps(data))
        for folder, c in parts:
            for i in range(len(c)):
                if cancelled():
                    return False
                z.writestr(f"{folder}/{i:05d}.npy", _frame(c, i))
                done += 1
                progress(done / total)
        if cache and sim:
            out = io.BytesIO()
            np.savez(out, **sim.state())
            z.writestr("state.npz", out.getvalue())
    return True


def _numbers(raw, keys):
    out = {}
    for k in keys:
        v = raw.get(k) if isinstance(raw, dict) else None
        if isinstance(v, (int, float)) and math.isfinite(v):
            out[k] = v
    return out


STATS = ("frame", "time", "steps", "iterations", "seconds", "max_speed", "kinetic", "potential", "compression", "neighbours", "mixed",
         *(f"level{k + 1}" for k in range(6)))


def _read(z, name, limit):
    try:
        info = z.getinfo(name)
    except KeyError:
        raise ProjectError(f"The project is incomplete: {name} is missing") from None
    if info.file_size > limit:
        raise ProjectError("The project is damaged: a part is larger than it should be")
    return z.read(info)


def _frames(z, folder, raw, count, tick):
    attributes, times, stats = raw.get("attributes"), raw.get("times"), raw.get("stats")
    if (not isinstance(attributes, list) or "position" not in attributes or any(a not in LAYOUT for a in attributes)
            or not isinstance(times, list) or not 0 < len(times) <= MAX_FRAMES
            or not all(isinstance(t, (int, float)) and math.isfinite(t) for t in times)):
        raise ProjectError("The project is damaged: its frame list cannot be read")
    attributes = [a for a in LAYOUT if a in attributes]
    width = _width(attributes)
    stats = stats if isinstance(stats, list) else []
    cache = FrameCache(count, attributes)
    try:
        for i, t in enumerate(times):
            block = np.load(io.BytesIO(_read(z, f"{folder}/{i:05d}.npy", 4 * width * count + 4096)), allow_pickle=False)
            if block.shape != (count, width) or block.dtype.kind != "f" or not np.isfinite(block).all():
                raise ProjectError(f"The project is damaged: frame {i} does not match")
            at, data = 0, {}
            for a in attributes:
                w = LAYOUT[a][1] - LAYOUT[a][0]
                data[a] = block[:, at:at + w]
                at += w
            cache.append(data, t, _numbers(stats[i], STATS) if i < len(stats) else {})
            tick()
        return cache
    except BaseException:
        cache.close()
        raise


def _report(raw, spacing):
    """ rebuild a forecast report from known fields only """
    if not isinstance(raw, dict):
        raise ProjectError("The project is damaged: the forecast has no report")
    rows = [_numbers(r, ROW) for r in (raw.get("rows") or [])[:MAX_FRAMES]]
    rows = [r for r in rows if len(r) == len(ROW)]
    out = dict(model=str(raw.get("model"))[:20], guard=bool(raw.get("guard")), beyond=bool(raw.get("beyond")), rows=rows, spacing=spacing,
               curve=[c for c in (_numbers(q, CURVE) for q in (raw.get("curve") or [])[:1000]) if len(c) == len(CURVE)], solver_seconds=None)
    out.update(_numbers(raw, ("epochs", "history", "start", "count", "seconds", "solver_seconds", "error", "baseline", "final_error", "final_centre")))
    if "seconds" not in out or (rows and not {"error", "baseline", "final_error"} <= set(out)):
        raise ProjectError("The project is damaged: the forecast report is incomplete")
    return out


def load(path, progress=lambda f: None, cancelled=lambda: False):
    """
        read a project. returns dict(scene, look) and, when it holds frames, run_scene, source,
        cache, spacing, box, state (or None) and optionally line and report
    """
    try:
        z = zipfile.ZipFile(path)
        data = json.loads(_read(z, "manifest.json", MAX_MANIFEST))
    except (zipfile.BadZipFile, ProjectError, UnicodeDecodeError, json.JSONDecodeError):
        raise ProjectError("This is not a Fluid Predictor project. Other programs also use the .aim ending for "
                           "unrelated files, and those cannot be opened here") from None
    if not isinstance(data, dict) or data.get("kind") != KIND:
        raise ProjectError("This .aim file does not come from Fluid Predictor")
    if data.get("version") != VERSION:
        raise ProjectError("This project was saved by a newer version of the app")
    cache = future = None
    try:
        with z:
            out = dict(scene=disarmed(clean_scene(data.get("scene"))), look=data["look"] if isinstance(data.get("look"), dict) else {})
            run, cast = data.get("run"), data.get("forecast")
            if run is None:
                return out
            count, spacing = run["count"], run["spacing"]
            if not (isinstance(count, int) and 0 < count <= MAX_PARTICLES and isinstance(spacing, (int, float)) and 1e-6 < spacing < 100):
                raise ProjectError("The project is damaged: its particle count or size is wrong")
            total = len(run["times"]) + (len(cast["times"]) if cast else 0)
            done = 0

            def tick():
                nonlocal done
                if cancelled():
                    raise InterruptedError
                done += 1
                progress(done / total)
            out["run_scene"] = disarmed(clean_scene(run["scene"]))
            out["source"] = "import" if run.get("source") == "import" else "simulation"
            cache = _frames(z, "frames", run, count, tick)
            box = np.array(run.get("box"), float)
            if box.shape != (2, 3) or not np.isfinite(box).all() or (box[1] <= 0).any():
                raise ProjectError("The project is damaged: its bounds are wrong")
            out.update(cache=cache, spacing=float(spacing), box=box.tolist(), state=None)
            if cast:
                start = cast["start"]
                if not isinstance(start, int) or not 0 <= start < len(cache):
                    raise ProjectError("The project is damaged: the forecast does not fit the simulation")
                future = _frames(z, "forecast", cast, count, tick)
                line = Timeline(cache, future, start)
                if isinstance(cast.get("error"), list) and len(cast["error"]) == 2:
                    line.ranges["error"] = 0.0, float(cast["error"][1])
                out.update(line=line, report=_report(cast.get("report"), out["spacing"]))
            if "state.npz" in z.namelist():
                raw = _read(z, "state.npz", 400 * count + 65536)
                with zipfile.ZipFile(io.BytesIO(raw)) as inner:
                    if sum(i.file_size for i in inner.infolist()) > 400 * count + 65536:
                        raise ProjectError("The project is damaged: its solver state is too large")
                with np.load(io.BytesIO(raw), allow_pickle=False) as s:
                    out["state"] = {k: s[k] for k in s.files}
            return out
    except InterruptedError:
        problem = None
    except (ProjectError, SceneError, SimulationError) as e:
        problem = e
    except (KeyError, TypeError, ValueError, IndexError, AttributeError, EOFError, OSError, RuntimeError, MemoryError, zipfile.BadZipFile, zipfile.zlib.error):
        problem = ProjectError("The project is damaged and cannot be opened")
    for c in (cache, future):
        if c:
            c.close()
    if problem:
        raise problem from None
    return None
