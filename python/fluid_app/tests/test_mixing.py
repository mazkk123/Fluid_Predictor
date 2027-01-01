"""
    Several fluids in one tank: how they mix, and what is stored, shown and exported.
"""
import numpy as np
import pytest

from fluid_app import exporters, forecaster, project
from fluid_app.cache import FrameCache, fractions
from fluid_app.config import SOLVERS, clean_scene, presets
from fluid_app.engine import Simulation, pack_bounds
from fluid_app.meshing import tint, tint_at
from fluid_app.scripting import Script, ScriptError
from fluid_app.workspace import encode, encode_tint, encode_volume

from .conftest import simulate

SCENES = {p["name"]: p["scene"] for p in presets()}


def mixing(name="Mixing phases", solver="DFSPH", particles=900, frames=12, params=(), **more):
    s = SCENES[name]
    return clean_scene(dict(s, solver=solver, mixing=True, particles=particles, frames=frames, **more,
                            params=dict(s["params"], **dict(params))))


@pytest.fixture(scope="module")
def mixed():
    s = mixing()
    sim, cache = simulate(s)
    yield s, sim, cache
    cache.close()


@pytest.mark.parametrize("solver", [s for s in SOLVERS if s != "FSISPH"])
def test_every_fluid_keeps_its_amount(solver):
    sim = Simulation(mixing(solver=solver, particles=500))
    before = sim.alpha.sum(0)
    for _ in range(12):
        sim.advance_frame()
    assert sim.alpha.sum(0) == pytest.approx(before, rel=1e-10)
    assert sim.alpha.min() >= 0 and np.allclose(sim.alpha.sum(1), 1, atol=1e-10)
    assert (sim.alpha.max(1) < 0.999).any()


def test_strong_settings_stay_within_bounds():
    sim = Simulation(mixing(params=dict(drift=0.05, diffusion=0.01), particles=500))
    before = sim.alpha.sum(0)
    for _ in range(10):
        sim.advance_frame()
    assert sim.alpha.sum(0) == pytest.approx(before, rel=1e-10) and sim.alpha.min() >= 0


def test_spreading_mixes_and_separation_sorts():
    def last(**params):
        sim = Simulation(mixing(params=params, particles=700))
        for _ in range(40):
            sim.advance_frame()
        return sim.stats
    still, spread, sort = last(drift=0, diffusion=0), last(drift=0, diffusion=0.01), last(drift=0.02, diffusion=0)
    assert still["mixed"] < 1e-9 < 0.1 < spread["mixed"] < 1
    assert sort["level1"] < sort["level2"] < sort["level3"]


def test_fluids_stay_apart_unless_asked():
    sim, cache = simulate(clean_scene(dict(SCENES["Mixing phases"], solver="DFSPH", mixing=False, particles=500)), 4)
    assert "fraction1" not in cache.attributes and set(np.unique(cache.get(3, "phase"))) == {0, 1, 2}
    assert clean_scene(dict(SCENES["Oil and water"], solver="MultiSPH"))["mixing"]
    assert Simulation(dict(SCENES["Oil and water"], mixing=True)).mixing is False        # FSISPH never mixes
    cache.close()


def test_heavy_and_light_do_not_look_medium():
    cache = FrameCache(2, ("position", "phase", "fraction1", "fraction2", "fraction3"))
    cache.append(dict(position=np.zeros((2, 3)), phase=[0, 1], fraction1=[0.5, 0], fraction2=[0, 1], fraction3=[0.5, 0]), 0.0)
    look = exporters.Source(cache, 0.1, 30, ["#ff0000", "#00ff00", "#0000ff"])
    assert look.colour(0) == pytest.approx(np.array([[0.5, 0, 0.5], [0, 1, 0]]))
    cache.close()


def test_fractions_are_stored(mixed):
    s, sim, cache = mixed
    a = fractions(cache, len(cache) - 1)
    assert a.shape == (sim.n, 3) and np.allclose(a.sum(1), 1, atol=1e-5)
    assert np.allclose(cache.get(len(cache) - 1, "phase"), a.argmax(1))
    assert cache.stats[-1]["mixed"] > cache.stats[0]["mixed"] == 0


def test_colours_on_the_wire():
    x = np.random.default_rng(1).random((50, 3))
    rgb = np.tile([1.0, 0.5, 0.0], (50, 1))
    data = encode(x, np.zeros(50), np.zeros(3), np.ones(3), 0, 0.0, 0.1, exporters.to_bytes(rgb))
    assert np.frombuffer(data, np.uint32, 4)[3] == 1 and len(data) == 64 + 50 * 12
    assert list(data[-4:]) == [255, 128, 0, 255]
    grid = tint(x, rgb, 0.1)
    assert tint_at(x, *grid) == pytest.approx(rgb, abs=1e-5)
    coded = encode_tint(*grid)
    assert list(np.frombuffer(coded, np.uint32, 3)) == list(grid[0].shape[:3]) and len(coded) == 32 + 4 * grid[0][..., 0].size
    for n in (3, 4):                                            # the colours always start at a multiple of four bytes
        plain, painted = (encode_volume(np.ones((n, 3, 3)), np.zeros(3), 0.1, 0, *more) for more in ((), (grid,)))
        assert painted[:len(plain)] == plain and painted[64 + (n * 9 + 1) // 2 * 4:] == coded


def test_exports_carry_the_mixture(mixed):
    s, sim, cache = mixed
    look = exporters.Source(cache, sim.spacing, 30, [p["colour"] for p in s["phases"]])
    assert "fraction3" in look.extras()
    obj = exporters.WRITERS["obj"](look, 5)
    lines = (obj if isinstance(obj, str) else obj.decode()).splitlines()
    points = np.array([line.split()[1:] for line in lines if line.startswith("v ")], float)
    assert points.shape[1] == 6 and 0 <= points[:, 3:].min() and points[:, 3:].max() <= 1
    assert len(np.unique(points[:, 3:].round(2), axis=0)) > 3


def test_project_and_forecast_keep_the_mixture(mixed, tmp_path):
    s, sim, cache = mixed
    report, future, start, _ = forecaster.forecast(cache, sim.spacing, s, "Linear", epochs=2, beyond=True, frames=3)
    assert np.allclose(fractions(future, 1), fractions(cache, len(cache) - 1))
    future.close()
    assert project.save(tmp_path / "a.aim", s, s, cache, sim.spacing, box=pack_bounds(s), sim=sim)
    back = project.load(tmp_path / "a.aim")
    assert np.array_equal(fractions(back["cache"], 9), fractions(cache, 9)) and back["cache"].stats == cache.stats
    back["cache"].close()
    twin = Simulation(back["scene"])
    twin.restore(back["state"])
    assert twin.alpha.sum(0) == pytest.approx(sim.alpha.sum(0), rel=1e-6)
    twin.advance_frame()
    assert twin.alpha.sum(0) == pytest.approx(sim.alpha.sum(0), rel=1e-6)


def test_scripts_can_change_the_mixture():
    code = "def start(sim):\n    sim.mix = [0.2, 0.3, 0.5]\n"
    sim = Simulation(mixing(particles=400, params=dict(drift=0)))
    sim.attach(Script(code))
    sim.advance_frame()
    assert sim.alpha == pytest.approx(np.tile([0.2, 0.3, 0.5], (sim.n, 1)), abs=1e-9)
    for bad, more in (("sim.mix = -1", {}), ("sim.mix = 0.5", dict(mixing=False))):
        other = Simulation(clean_scene(dict(mixing(particles=300), **more)))
        with pytest.raises(ScriptError):
            other.attach(Script(f"def start(sim):\n    {bad}\n"))
            other.advance_frame()
