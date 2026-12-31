import io
import json
import zipfile

import numpy as np
import pytest

from fluid_app import project
from fluid_app.cache import Timeline
from fluid_app.config import SOLVERS
from fluid_app.engine import Simulation, pack_bounds
from fluid_app.forecaster import forecast

from .conftest import scene, simulate


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_restored_simulation_carries_on_exactly(solver):
    s = scene(5, particles=500, solver=solver)
    a = Simulation(s)
    for _ in range(5):
        a.advance_frame()
    b = Simulation(s)
    b.restore(a.state())
    for _ in range(3):
        a.advance_frame()
        b.advance_frame()
    np.testing.assert_allclose(a.snapshot()["position"], b.snapshot()["position"], atol=1e-3 * a.spacing)


@pytest.fixture(scope="module")
def saved(tmp_path_factory):
    s = scene(particles=500, frames=14)
    sim, cache = simulate(s)
    report, future, start, _ = forecast(cache, sim.spacing, s, "Linear", epochs=2)
    line = Timeline(cache, future, start)
    line.ranges["error"] = 0.0, report["error_range"]
    path = tmp_path_factory.mktemp("p") / "a.aim"
    assert project.save(path, s, s, cache, sim.spacing, box=pack_bounds(s), sim=sim, line=line, report=report, look=dict(material="Metal"))
    yield path, s, cache, line
    cache.close()
    future.close()


def test_project_round_trip(saved):
    path, s, cache, line = saved
    out = project.load(path)
    back = out["cache"]
    try:
        assert out["scene"] == s and out["look"] == dict(material="Metal")
        assert len(back) == len(cache) and back.times == cache.times and back.stats == cache.stats and back.ranges == cache.ranges
        for a in cache.attributes:
            np.testing.assert_array_equal(back.get(9, a), cache.get(9, a))
        assert out["line"].start == line.start
        np.testing.assert_array_equal(out["line"].get(13, "position"), line.get(13, "position"))
        assert out["report"]["rows"] and out["state"]["x"].shape == (cache.count, 3)
    finally:
        back.close()
        out["line"].close()


def test_scene_only_project(tmp_path):
    s = scene(2)
    project.save(tmp_path / "s.aim", s)
    assert project.load(tmp_path / "s.aim") == dict(scene=s, look={})


def altered(source, target, change):
    """ copy a project, passing every part through change(name, data), which may return None to drop it """
    with zipfile.ZipFile(source) as a, zipfile.ZipFile(target, "w") as b:
        for name in a.namelist():
            data = change(name, a.read(name))
            if data is not None:
                b.writestr(name, data)
    return target


def manifest(**new):
    def change(name, data):
        if name != "manifest.json":
            return data
        raw = json.loads(data)
        for key, value in new.items():
            at = raw
            *path, last = key.split("__")
            for p in path:
                at = at[p]
            at[last] = value
        return json.dumps(raw)
    return change


def array(name, value):
    out = io.BytesIO()
    np.save(out, value, allow_pickle=True)
    return lambda n, d: out.getvalue() if n == name else d


@pytest.mark.parametrize("change", [
    manifest(kind="other"), manifest(version=9), manifest(run__count=10 ** 9), manifest(run__count="x"), manifest(run__times=[]),
    manifest(run__times=["a"]), manifest(run__attributes=["nope"]), manifest(run__box=[1]), manifest(run=5), manifest(scene=[]),
    manifest(forecast__start=99), manifest(forecast__report=None), manifest(forecast=3),
    lambda n, d: None if n == "frames/00003.npy" else d, lambda n, d: d[:50] if n == "frames/00003.npy" else d,
    array("frames/00002.npy", np.zeros((3, 3))), array("frames/00002.npy", np.array([{}], object)),
    lambda n, d: b"junk" if n == "state.npz" else d,
], ids=range(18))
def test_damaged_projects_are_refused(saved, tmp_path, change):
    with pytest.raises(ValueError):
        project.load(altered(saved[0], tmp_path / "bad.aim", change))


def test_other_aim_files_are_explained(tmp_path):
    (tmp_path / "ct.aim").write_bytes(b"AIMDATA_V030   " + bytes(200))
    with pytest.raises(project.ProjectError, match="not a Fluid Predictor project"):
        project.load(tmp_path / "ct.aim")
