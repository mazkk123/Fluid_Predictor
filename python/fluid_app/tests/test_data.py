import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from fluid_app.cache import Timeline
from fluid_app.config import SOLVERS
from fluid_app.exporters import FORMATS, Source, export
from fluid_app.forecaster import forecast
from fluid_app.importers import import_files
from fluid_app.predictor import MODELS, train

from .conftest import scene, simulate


def source(run):
    s, sim, cache = run
    return Source(cache, sim.spacing, s["fps"], [p["colour"] for p in s["phases"]])


@pytest.mark.parametrize("fmt", FORMATS)
def test_every_format_writes(run, tmp_path, fmt):
    path = tmp_path / "out"
    name = export(source(run), fmt, range(0, 6, 2), path)
    assert path.stat().st_size > 1000 and name


@pytest.mark.parametrize("fmt", ["geo", "ply", "csv", "json", "txt", "npz"])
def test_export_can_be_imported_again(run, tmp_path, fmt):
    cache = run[2]
    path = tmp_path / "out"
    name = export(source(run), fmt, range(3), path)
    back, spacing = import_files([(name, path)])
    try:
        assert len(back) == 3 and back.count == cache.count
        np.testing.assert_allclose(back.get(2, "position"), cache.get(2, "position"), atol=1e-4)
    finally:
        back.close()


def test_original_houdini_files_still_open():
    path = Path(__file__).parents[3] / "Particle" / "particle.0003.geo"
    back, _spacing = import_files([(path.name, path)])
    assert back.count == 25000
    back.close()


@pytest.mark.parametrize("kind", MODELS)
def test_forecast_beats_free_fall(run, kind):
    s, sim, cache = run
    report, future, start, model = forecast(cache, sim.spacing, s, kind, epochs=15)
    line = Timeline(cache, future, start)
    try:
        assert len(line) == len(cache) and report["error"] < 0.8 * report["baseline"]
        # nothing after `start` may come from the simulation
        assert not np.array_equal(line.get(start + 1, "position"), cache.get(start + 1, "position"))
        np.testing.assert_array_equal(line.get(start, "position"), cache.get(start, "position"))
        assert line.error(start) is None
        assert line.error(len(line) - 1).mean() == pytest.approx(report["final_error"], rel=1e-3)
    finally:
        future.close()


@pytest.mark.parametrize("solver", SOLVERS)
def test_forecast_learns_from_every_solver(solver):
    s = scene(5, particles=500, frames=30, solver=solver, mixing=True)
    sim, cache = simulate(s)
    report, future, _start, _ = forecast(cache, sim.spacing, s, "Recmoid", epochs=6)
    future.close()
    cache.close()
    assert report["error"] < 0.6 * report["baseline"]


def test_forecast_never_trains_on_the_frames_it_is_scored_on(run):
    s, sim, cache = run
    seen = []

    class Spy:
        def __getattr__(self, name):
            return getattr(cache, name)

        def __len__(self):
            return len(cache)

        def get(self, i, name):
            seen.append(i)
            return cache.get(i, name)

    from fluid_app.forecaster import Forecaster, World
    start = int(len(cache) * 0.8) - 1
    Forecaster(World(s, sim.spacing), "Linear", 1).fit(Spy(), start, lambda *a: None, lambda: False)
    assert max(seen) == start


def test_forecast_beyond_the_end(run):
    s, sim, cache = run
    report, future, start, model = forecast(cache, sim.spacing, s, "Linear", epochs=2, beyond=True, frames=5)
    assert start == len(cache) - 1 and len(future) == 5 and not report["rows"]
    future.close()
    assert forecast(cache, sim.spacing, s, "Linear", trained=model, cancelled=lambda: True) is None


def test_forecast_looks_back_several_frames(run):
    s, sim, cache = run
    errors = {}
    for history in (1, 3):
        report, future, start, model = forecast(cache, sim.spacing, s, "Recmoid", epochs=10, history=history)
        future.close()
        assert report["history"] == history and len(report["curve"]) == 10
        errors[history] = report["error"]
    from fluid_app.forecaster import World, _past
    w = World(s, sim.spacing)
    x, past = _past(cache, 5, w.dt, 3)
    for k in range(3):
        np.testing.assert_allclose(past[k] * w.dt, cache.get(5 - k, "position") - cache.get(4 - k, "position"), atol=1e-6)
    assert len(_past(cache, 0, w.dt, 3)[1]) == 3                # the run has no frames before the first
    wide = w.features(x, past, 0.0)
    assert np.array_equal(wide[:, :w.features(x, past[:1], 0.0).shape[1]], w.features(x, past[:1], 0.0))
    assert max(errors.values()) < 0.5 * report["baseline"]


def test_one_frame_predictor(run):
    s, sim, cache = run
    report = train(cache, sim.spacing, s["fps"], "position", "Linear", 5)
    assert report["rmse"] > 0 and set(cache.predictions) == set(range(report["first_test"], len(cache)))


def test_command_line(tmp_path):
    root = Path(__file__).parents[2]
    subprocess.run([sys.executable, "-m", "fluid_app", "simulate", "dam break", "--particles", "400", "--frames", "12", "--forecast", "3",
                    "--export", "ply", "xyz", "--out", str(tmp_path)], cwd=root, check=True, capture_output=True, timeout=300)
    assert len(list(tmp_path.glob("*.ply"))) == 15 and len(list(tmp_path.glob("*.xyz"))) == 1
