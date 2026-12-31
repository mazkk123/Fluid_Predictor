import numpy as np
import pytest

from fluid_app.config import SOLVERS, SceneError, clean_scene, presets
from fluid_app.meshing import surface
from fluid_app.neighbours import find_neighbours

from .conftest import scene, simulate


@pytest.mark.parametrize("solver", SOLVERS)
def test_solver_keeps_the_fluid_physical(solver):
    s = scene(solver=solver)
    sim, cache = simulate(s, 25)
    try:
        x = cache.get(24, "position")
        tank = s["tank"]
        half = np.array(tank["size"]) / 2 + 1e-4
        assert np.isfinite(x).all()
        assert (np.abs(x - tank["position"]) <= half).all(), "a particle left the tank"
        assert x[:, 1].mean() < cache.get(0, "position")[:, 1].mean(), "the column should fall"
        energy = [q["kinetic"] + q["potential"] for q in cache.stats]
        assert max(energy) < 1.08 * energy[0], "energy was created"
        assert sim.stats["compression"] < 3
    finally:
        cache.close()


@pytest.mark.parametrize("index", range(len(presets())))
def test_preset_runs(index):
    s = scene(index)
    _sim, cache = simulate(s, 6)
    assert np.isfinite(cache.get(5, "velocity")).all()
    cache.close()


def test_still_water_stays_still():
    s = scene(particles=1000)
    size = s["tank"]["size"]
    y = s["tank"]["position"][1]
    s["bodies"] = [dict(s["bodies"][0], shape="Box", size=[size[0], size[1] / 2, size[2]], velocity=[0, 0, 0],
                        position=[s["tank"]["position"][0], y - size[1] / 4, s["tank"]["position"][2]])]
    _sim, cache = simulate(clean_scene(s), 40)
    assert cache.stats[-1]["max_speed"] < 0.5
    assert cache.stats[-1]["compression"] < 1
    cache.close()


def test_neighbour_searches_agree():
    x = np.random.default_rng(1).random((600, 3))
    h = 0.17
    truth = np.sqrt(((x[:, None] - x[None]) ** 2).sum(2)) < h
    np.fill_diagonal(truth, False)
    for method in ("Neighbour", "Spatial Hashing", "Compact Hashing", "Z-Sorting"):
        off, nb = find_neighbours(x, h, method)
        for i in range(len(x)):
            assert set(nb[off[i]:off[i + 1]].tolist()) - {i} == set(np.flatnonzero(truth[i]).tolist()), method


def test_surface_volume_matches_the_fluid(run):
    _s, sim, cache = run
    v, _n, f = surface(cache.get(0, "position"), sim.spacing)
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    volume = abs((a * np.cross(b, c)).sum() / 6)
    assert volume == pytest.approx(sim.n * sim.spacing ** 3, rel=0.15)


@pytest.mark.parametrize("bad", [dict(particles="many"), dict(solver="Magic"), dict(bodies=7), dict(fps=float("nan"))])
def test_bad_scenes_are_refused(bad):
    raw = dict(presets()[0]["scene"], **bad)
    with pytest.raises(SceneError):
        clean_scene(raw)
