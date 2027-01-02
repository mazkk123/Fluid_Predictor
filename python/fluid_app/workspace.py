"""
    The running state behind the interface: one simulation, its frames, and the
    background jobs (simulate, export, train, forecast, import). Every connected browser
    sees the same workspace, so a run started on a desktop can be watched on a phone.
"""
import logging
import tempfile
import threading
import time
import uuid
from pathlib import Path

import numpy as np

from . import exporters, forecaster, importers, predictor, project, rendering
from .cache import FrameCache, Timeline
from .config import MAX_FRAMES, SceneError, check_runnable, clean_scene, default_scene
from .engine import Simulation, SimulationError, pack_bounds, seed_particles
from .scripting import Script
from .meshing import BAND, METHODS, surface, volume, tint

log = logging.getLogger("fluid_app")
MAGIC = 0x464C5531
VOLUME_CELLS = 3_000_000            # 6 MB for each frame sent to the viewer


class Busy(RuntimeError):
    pass


class Run:
    def __init__(self, scene, frames, source="simulation"):
        self.id = uuid.uuid4().hex[:10]
        self.scene = scene
        self.source = source
        self.target = frames
        self.status = "starting"
        self.message = ""
        self.cache = None
        self.sim = None
        self.spacing = 0.0
        self.origin = [0, 0, 0]
        self.extent = [1, 1, 1]
        self.stop = threading.Event()
        self.order = None
        self.meshes = {}
        self.forecast = None            # dict(id, line, report) of the latest AI forecast
        self.script = None              # the running Script
        self.code = scene["script"] if scene.get("script_on") else ""
        self.log = []                   # what the script printed
        self.learner = None             # (settings, trained model), so that forecasting again is quick

    def shape(self, time):
        """ walls that cut the fluid surface. The tank of imported particles is only a guess, so it is left out """
        return {} if self.source == "import" else dict(tank=self.scene["tank"], colliders=self.scene["colliders"], time=time)

    def frames(self, source):
        """ the simulation itself, or the timeline that continues with the AI forecast """
        if source != "ai":
            return self.cache
        forecast = self.forecast
        if not forecast:
            raise KeyError("There is no forecast for this run")
        return forecast["line"]

    def look(self, cache):
        """ the colours of the fluids, see exporters.Source """
        return exporters.Source(cache, self.spacing, self.scene["fps"], [p["colour"] for p in self.scene["phases"]])

    def drop_forecast(self):
        old, self.forecast = self.forecast, None
        self.meshes = {}
        if old:
            old["line"].close()

    def thinned(self, limit):
        """ a fixed random subset, so that thinning never flickers between frames """
        n = self.cache.count
        if limit >= n:
            return None
        if self.order is None:
            self.order = np.random.default_rng(0).permutation(n)
        return np.sort(self.order[:limit])

    def describe(self):
        c = self.cache
        return dict(id=self.id, status=self.status, message=self.message, source=self.source, scene=self.scene,
                    frames=len(c) if c else 0, target=self.target, count=c.count if c else 0, spacing=self.spacing,
                    fps=self.scene["fps"], attributes=c.scalars() if c else [], can_continue=self.sim is not None,
                    ranges=dict(c.ranges) if c else {}, stats=c.stats[-1] if c and c.stats else None,
                    velocity=bool(c and "velocity" in c.attributes),
                    predicted=sorted(c.predictions) if c else [], forecast=self.describe_forecast(), log=self.log)

    def describe_forecast(self):
        f = self.forecast
        return f and dict(id=f["id"], start=f["line"].start, frames=len(f["line"]), attributes=f["line"].scalars(),
                          ranges=f["line"].ranges, report=f["report"])


class Workspace:
    def __init__(self, notify=lambda event: None):
        self.notify = notify
        self.run = None
        self.job = None                 # export or training
        self.report = None
        self.thread = None
        self.lock = threading.RLock()
        self.folder = Path(tempfile.mkdtemp(prefix="fluid-exports-"))
        self.downloads = {}

    # ----------------------------------------------------------------- SIMULATE -----------------------------------------------------------------

    def start(self, raw):
        scene = clean_scene(raw)
        check_runnable(scene)
        with self.lock:
            self._halt()
            old, self.run = self.run, Run(scene, scene["frames"])
            self.report = None
            self._release(old)
            self._spawn(self.run)
        return self.run

    def extend(self, frames, code=""):
        """ simulate on. code is the script to use from here, which replaces the one used so far """
        with self.lock:
            run = self.run
            if not run or not run.sim or run.status in ("running", "starting"):
                raise Busy("There is no finished simulation to continue")
            self._no_job()
            frames = max(1, min(int(frames), MAX_FRAMES - len(run.cache)))
            if len(run.cache) >= MAX_FRAMES:
                raise Busy(f"A run holds at most {MAX_FRAMES} frames")
            run.target = len(run.cache) + frames
            run.stop.clear()
            if code != run.code:
                run.code, run.script = code, None
                run.sim.attach(None)
            run.cache.predictions = {}
            run.drop_forecast()
            self.report = None
            self._spawn(run)

    def stop(self):
        if self.run:
            self.run.stop.set()
            self._nudge(self.run)

    @staticmethod
    def _nudge(run):
        """ after a second, break out of a script that does not return """
        def wait():
            while run.status in ("running", "starting") and run.stop.is_set():
                if run.script:
                    run.script.interrupt()
                time.sleep(0.25)
        threading.Thread(target=wait, daemon=True, name="stop").start()

    def _spawn(self, run):
        run.status = "starting"
        run.message = "Preparing particles"
        self.thread = threading.Thread(target=self._simulate, args=(run,), daemon=True, name="simulate")
        self.thread.start()

    def _halt(self):
        """ stop everything that reads or writes the current run """
        if self.job:
            self.job["cancel"].set()
            thread = self.job["thread"]
            if thread is not threading.current_thread():
                thread.join(60)
        self.stop()
        if self.thread and self.thread.is_alive():
            self.thread.join(120)
            if self.thread.is_alive():
                raise Busy("The previous run is still stopping. Try again in a moment")

    def _release(self, run):
        if run and run.cache:
            run.drop_forecast()
            run.cache.close()

    def _simulate(self, run):
        try:
            if run.sim is None:
                self._state()
                sim = Simulation(run.scene)
                self._script(run, sim)
                run.spacing = sim.spacing
                run.origin, run.extent = pack_bounds(run.scene)
                first = sim.snapshot()
                cache = FrameCache(sim.n, first)
                cache.append(first, 0.0, sim.stats)
                run.cache = cache
                run.sim = sim
            elif run.code and not run.script:
                self._script(run, run.sim)
            run.status, run.message = "running", ""
            self._state()
            sim = run.sim
            while len(run.cache) < run.target:
                if not sim.advance_frame(run.stop.is_set):
                    break
                run.cache.append(sim.snapshot(), sim.time, sim.stats)
                self.notify(dict(type="frame", run=run.id, frames=len(run.cache), stats=sim.stats, ranges=dict(run.cache.ranges)))
            run.status = "done" if len(run.cache) >= run.target else "stopped"
        except SimulationError as e:
            run.status, run.message, run.sim = "error", str(e), None
        except Exception as e:
            log.exception("simulation failed")
            run.status, run.message, run.sim = "error", f"Unexpected error: {e}", None
        self._state()

    def _script(self, run, sim):
        if not run.code:
            return
        def output(text):
            run.log.append(text)
            self.notify(dict(type="print", run=run.id, text=text))
        run.log = []
        run.script = Script(run.code, output)
        sim.attach(run.script)

    @staticmethod
    def preview(raw):
        """ seeded particles of a scene without running it """
        scene = clean_scene(raw)
        x, owner, spacing = seed_particles(scene)
        phase = np.array([b["phase"] for b in scene["bodies"]])[owner]
        return x, phase, spacing

    # ------------------------------------------------------------------ FRAMES ------------------------------------------------------------------

    def _get(self, run_id):
        run = self.run
        if not run or run.id != run_id or not run.cache:
            raise KeyError("That run is no longer loaded")
        return run

    def frame(self, run_id, index, by="speed", limit=10 ** 9, predicted=False, source="simulation"):
        """ quantised particle positions and one scalar, ready for the GPU """
        run = self._get(run_id)
        c = run.frames(source)
        ai = source == "ai"
        guess = c.predictions.get(index) if not ai and (predicted or by == "error") else None
        if by == "error" and ai:
            s = c.error(index)
            s = np.zeros(c.count, np.float32) if s is None else s
        elif by == "error":
            s = guess["error"] if guess else np.zeros(c.count, np.float32)
        else:
            s = c.scalar(index, by)
        x = c.get(index, "position")
        colour = exporters.to_bytes(run.look(c).colour(index)) if by == "phase" and "fraction1" in c.attributes else None
        if predicted and guess is not None and guess["value"].shape[1] == 3 and self.report["attribute"] == "position":
            x = guess["value"]
        pick = run.thinned(limit)
        if pick is not None:
            x, s, colour = x[pick], s[pick], colour if colour is None else colour[pick]
        return encode(x, s, run.origin, run.extent, index, c.times[index], run.spacing, colour)

    def mesh(self, run_id, index, detail, source="simulation", method="cubes", smooth=1):
        """ the fluid surface: a mesh, or for method "sdf" the distance field itself """
        if method != "sdf" and method not in METHODS:
            raise ValueError("Unknown surface method")
        run = self._get(run_id)
        c = run.frames(source)
        if source == "ai" and index <= c.start:
            source = "simulation"
        meshes, key = run.meshes, (source, index, detail, method, smooth)
        if key not in meshes:
            x, shape = c.get(index, "position"), dict(run.shape(c.times[index]), smooth=smooth)
            if sum(map(len, meshes.values())) > 300e6:
                meshes.clear()
            paint = tint(x, run.look(c).colour(index), run.spacing) if len(run.scene["phases"]) > 1 and "phase" in c.attributes else None
            if method == "sdf":
                meshes[key] = encode_volume(*volume(x, run.spacing, detail, limit=VOLUME_CELLS, side=250, **shape), index, paint)
            else:
                v, n, f, open_ = surface(x, run.spacing, detail, method, True, **shape)
                head = np.array([MAGIC, len(v), len(f), index], np.uint32).tobytes()
                meshes[key] = head + np.hstack([v, n, open_[:, None]]).astype("<f4").tobytes() + f.astype("<u4").tobytes()
                if paint:
                    meshes[key] += encode_tint(*paint)
        return meshes[key]

    # ------------------------------------------------------------------- JOBS -------------------------------------------------------------------

    def _no_job(self):
        if self.job:
            raise Busy(f"Wait for the current {self.job['kind']} to finish, or cancel it")

    def _begin(self, kind, work):
        with self.lock:
            self._no_job()
            job = dict(id=uuid.uuid4().hex[:10], kind=kind, progress=0.0, message="", cancel=threading.Event())
            job["thread"] = threading.Thread(target=self._work, args=(job, work), daemon=True, name=kind)
            self.job = job
            job["thread"].start()
            return job

    def _work(self, job, work):
        result = dict(type="job_done", kind=job["kind"], ok=True)
        try:
            result.update(work(job) or {})
        except (exporters.ExportCancelled, _Cancelled):
            result.update(ok=False, cancelled=True, message=f"{job['kind'].capitalize()} cancelled")
        except (ValueError, KeyError, IndexError) as e:
            result.update(ok=False, message=str(e.args[0]) if e.args else "Something went wrong")
        except Exception as e:
            log.exception("%s failed", job["kind"])
            result.update(ok=False, message=f"Unexpected error: {e}")
        self.job = None
        self.notify(result)
        self._state()

    def _progress(self, job, fraction, message="", **extra):
        now = time.monotonic()
        job["progress"], job["message"] = round(float(fraction), 4), message
        if extra or now - job.get("sent", 0) > 0.15:
            job["sent"] = now
            self.notify(dict(type="job", kind=job["kind"], progress=job["progress"], message=message, **extra))

    def cancel(self):
        if self.job:
            self.job["cancel"].set()

    def export(self, run_id, fmt, first, last, every, detail=1.0, prefix="particle", source="simulation",
               method="cubes", smooth=1):
        run = self._get(run_id)
        if fmt not in exporters.FORMATS:
            raise ValueError("Unknown export format")
        if method not in METHODS:
            method = "cubes"
        cache = run.frames(source)
        frames = range(max(first, 0), min(last, len(cache) - 1) + 1, max(every, 1))
        prefix = "".join(ch for ch in prefix if ch.isalnum() or ch in "-_")[:40] or "particle"
        origin = exporters.Source(cache, run.spacing, run.scene["fps"], [p["colour"] for p in run.scene["phases"]],
                                  None if run.source == "import" else run.scene)

        def work(job):
            path = self.folder / job["id"]
            try:
                name = exporters.export(origin, fmt, frames, path, prefix, detail,
                                        lambda f: self._progress(job, f, f"Writing {fmt}"), job["cancel"].is_set, method, smooth)
            except BaseException:
                path.unlink(missing_ok=True)
                raise
            return self._offer(job, path, name)
        return self._begin("export", work)

    def render(self, fmt, count, fps, width, height, name):
        """ start collecting pictures that a browser renders. returns the id to send them to """
        render = rendering.Render(fmt, count, fps, width, height)
        name = "".join(ch for ch in name if ch.isalnum() or ch in "-_ ").strip()[:60] or "fluid"

        def work(job):
            path = self.folder / job["id"]
            try:
                if not render.write(path, name.replace(" ", "_"), lambda f: self._progress(job, f, "Rendering"), job["cancel"].is_set):
                    raise _Cancelled
            except BaseException:
                path.unlink(missing_ok=True)
                raise
            return dict(self._offer(job, path, name + (".mp4" if fmt == "mp4" else " frames.zip")), render=job["id"])
        job = self._begin("render", work)
        job["render"] = render
        return job["id"]

    def picture(self, job_id, index, data):
        job = self.job
        if not job or job["id"] != job_id or "render" not in job:
            raise KeyError("That render is no longer running")
        job["render"].put(index, data)

    def _offer(self, job, path, name):
        """ make a finished file available for download """
        for key, (p, _) in list(self.downloads.items())[:-2]:       # keep the three newest
            p.unlink(missing_ok=True)
            del self.downloads[key]
        self.downloads[job["id"]] = path, name
        return dict(download=job["id"], name=name, size=path.stat().st_size)

    def save(self, raw, look, name, frames=True):
        """ write the whole session to an .aim project, or without frames only its settings """
        scene = clean_scene(raw)
        run = self.run if frames else None
        if run and run.status in ("running", "starting"):
            raise Busy("Stop the simulation or wait until it has finished before saving the project")
        name = ("".join(ch for ch in name if ch.isalnum() or ch in "-_ ").strip()[:60] or "project") + ".aim"
        content = {}
        if run and run.cache:
            cast = run.forecast or {}
            content = dict(run_scene=run.scene, cache=run.cache, spacing=run.spacing, source=run.source, box=[run.origin, run.extent],
                           sim=run.sim, line=cast.get("line"), report=cast.get("report"))

        def work(job):
            path = self.folder / job["id"]
            try:
                if not project.save(path, scene, look=look, progress=lambda f: self._progress(job, f, "Saving project" if frames else "Saving settings"),
                                    cancelled=job["cancel"].is_set, **content):
                    raise _Cancelled
            except BaseException:
                path.unlink(missing_ok=True)
                raise
            return self._offer(job, path, name)
        return self._begin("export", work)

    def train(self, run_id, attribute, model, epochs):
        run = self._get(run_id)
        if run.status in ("running", "starting"):
            raise Busy("Wait for the simulation to finish before training")

        def work(job):
            points = []

            def progress(stage, fraction, point):
                share = {"Reading frames": (0, 0.25), "Training": (0.25, 0.55), "Testing": (0.8, 0.2)}[stage]
                if point:
                    points.append(point)
                self._progress(job, share[0] + share[1] * fraction, stage, **(dict(point=point) if point else {}))
            report = predictor.train(run.cache, run.spacing, run.scene["fps"], attribute, model, epochs,
                                     progress=progress, cancelled=job["cancel"].is_set)
            if report is None:
                raise _Cancelled
            self.report = report
            return dict(report=report)
        return self._begin("training", work)

    def forecast(self, run_id, model, epochs, beyond, frames, guard, history=3):
        """ let a trained model carry the fluid forward without the solver """
        run = self._get(run_id)
        if run.status in ("running", "starting"):
            raise Busy("Wait for the simulation to finish before forecasting")
        if model not in predictor.MODELS:
            raise ValueError("Unknown model")
        if beyond:
            frames = min(frames, MAX_FRAMES - len(run.cache))
            if frames < 1:
                raise ValueError(f"This run already has the most frames a timeline can hold ({MAX_FRAMES})")
        settings = (model, epochs, beyond, len(run.cache), history, guard)
        trained = run.learner[1] if run.learner and run.learner[0] == settings else None

        def work(job):
            shares = {"Forecasting": (0, 1)} if trained else {"Reading frames": (0, 0.2), "Training": (0.2, 0.6), "Forecasting": (0.8, 0.2)}

            def progress(stage, fraction, point):
                at, share = shares[stage]
                self._progress(job, at + share * fraction, stage, **(dict(point=point) if point else {}))
            result = forecaster.forecast(run.cache, run.spacing, run.scene, model, epochs, beyond, frames, guard, trained,
                                         progress=progress, cancelled=job["cancel"].is_set, history=history)
            if result is None:
                raise _Cancelled
            report, future, start, learner = result
            line = Timeline(run.cache, future, start)
            if not beyond:
                line.ranges["error"] = 0.0, report["error_range"]
            run.learner = settings, learner
            run.drop_forecast()
            run.forecast = dict(id=job["id"], line=line, report=report)
            return dict(run=run.id, forecast=run.describe_forecast())
        return self._begin("forecast", work)

    def load(self, files):
        """ replace the current run with imported frames """
        def work(job):
            self._progress(job, 0.1, "Reading files", force=True)
            cache, spacing = importers.import_files(files)
            scene = default_scene()
            scene["name"] = "Imported particles"
            if len(cache) > 1:
                step = cache.times[1] - cache.times[0]
                scene["fps"] = int(min(max(round(1 / step), 10), 120)) if step > 0 else 50
            run = Run(scene, len(cache), "import")
            run.cache, run.spacing, run.status = cache, spacing, "done"
            lo, hi = cache.bounds()
            pad = 0.02 * float((hi - lo).max()) + 1e-6
            run.origin, run.extent = (lo - pad).tolist(), (hi - lo + 2 * pad).tolist()
            scene["tank"] = dict(type="Cuboid", position=((lo + hi) / 2).tolist(), size=(hi - lo + spacing).tolist())
            scene["bodies"], scene["colliders"] = [], []
            self._replace(run, job)
            return dict(message=f"Imported {len(cache)} frames of {cache.count:,} particles")
        return self._begin("import", work)

    def _replace(self, run, job):
        """ show a loaded run in place of the current one """
        # a new run may hold the lock while it waits for this job to give up
        while not self.lock.acquire(timeout=0.1):
            if job["cancel"].is_set():
                self._release(run)
                raise _Cancelled
        try:
            if self.run:
                self.run.stop.set()
            if self.thread and self.thread.is_alive():
                self.thread.join(120)
            old, self.run = self.run, run
            self.report = None
            self._release(old)
        finally:
            self.lock.release()

    def open(self, path):
        """ load an .aim project. Its frames replace the current run """
        def work(job):
            data = project.load(path, lambda f: self._progress(job, f, "Opening project"), job["cancel"].is_set)
            if data is None:
                raise _Cancelled
            cache = data.get("cache")
            note = "Project opened"
            if cache:
                run = Run(data["run_scene"], len(cache), data["source"])
                run.cache, run.spacing, run.status = cache, data["spacing"], "done"
                run.origin, run.extent = data["box"]
                if "line" in data:
                    run.forecast = dict(id=job["id"], line=data["line"], report=data["report"])
                if data["state"] and run.source == "simulation":
                    try:
                        sim = Simulation(run.scene)
                        if sim.n == cache.count:
                            sim.restore(data["state"])
                            run.sim = sim
                    except (SimulationError, SceneError, KeyError, ValueError, TypeError):
                        pass
                    if run.sim is None:
                        note = "Project opened. It cannot be simulated further, but its frames are complete"
                self._replace(run, job)
            return dict(project=dict(scene=data["scene"], look=data["look"]), message=note)
        return self._begin("import", work)

    # ------------------------------------------------------------------ STATE -------------------------------------------------------------------

    def state(self):
        job = self.job
        return dict(type="state", run=self.run.describe() if self.run else None, report=self.report,
                    job=dict(kind=job["kind"], progress=job["progress"], message=job["message"]) if job else None)

    def _state(self):
        self.notify(self.state())

    def close(self):
        import shutil
        try:
            self._halt()
        except Busy:
            pass
        self._release(self.run)
        shutil.rmtree(self.folder, ignore_errors=True)


class _Cancelled(Exception):
    pass


def encode_tint(rgb, lo, step):
    """ 32 byte header (size, corner, cell size), then a grid of RGBA colours, x running fastest """
    head = np.zeros(8, np.uint32)
    head[:3] = rgb.shape[:3]
    head[3:7] = np.array([*lo, step], np.float32).view(np.uint32)
    return head.tobytes() + exporters.to_bytes(rgb.reshape(-1, 3, order="F")).tobytes()


def encode_volume(d, lo, cell, index, paint=None):
    """
        64 byte header, then half floats: distance in cells, x running fastest.
        Different fluids add their colours
    """
    head = np.zeros(16, np.uint32)
    head[:5] = MAGIC, *d.shape, index
    head[5:9] = np.array([*lo, cell], np.float32).view(np.uint32)
    body = np.clip(d / cell, -BAND, BAND).ravel(order="F").astype("<f2").tobytes()
    if paint:
        body += bytes(-len(body) % 4) + encode_tint(*paint)
    return head.tobytes() + body


def encode(x, s, origin, extent, index, time_, spacing, colour=None):
    """
        64 byte header (magic, count, frame, flags, time, scalar range, spacing,
        origin, extent) followed by four uint16 per particle. Flag 1: then
        comes an RGBA colour per particle
    """
    lo, hi = float(s.min()), float(s.max())
    head = np.zeros(16, np.uint32)
    head[:4] = MAGIC, len(x), index, colour is not None
    head[4:14] = np.array([time_, lo, hi, spacing, *origin, *extent], np.float32).view(np.uint32)
    q = np.empty((len(x), 4), "<u2")
    q[:, :3] = np.clip((x - np.asarray(origin)) / np.asarray(extent), 0, 1) * 65535 + 0.5
    q[:, 3] = (s - lo) / (hi - lo) * 65535 if hi > lo else 0
    return head.tobytes() + q.tobytes() + (b"" if colour is None else colour.tobytes())


__all__ = ["Workspace", "Busy", "SceneError", "encode"]
