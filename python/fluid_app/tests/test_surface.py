from collections import Counter

import numpy as np
import pytest

from fluid_app import meshing
from fluid_app.config import clean_scene, presets
from fluid_app.engine import Simulation
from fluid_app.exporters import Source, export

from .conftest import scene


def volume_of(v, f):
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return (a * np.cross(b, c)).sum() / 6


def directed(f):
    return Counter(map(tuple, np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).tolist()))


def closed(f):
    """ every edge is used as often in one direction as in the other """
    edges = directed(f)
    return all(edges[b, a] == n for (a, b), n in edges.items())


def test_marching_cubes_has_no_holes_in_any_case():
    d = np.random.default_rng(0).normal(size=(24, 24, 24)).astype(np.float32)
    for axis in range(3):
        g = np.moveaxis(d, axis, 0)
        g[0] = g[-1] = 1
    v, f = meshing._cubes(d, np.zeros(3), 1.0, meshing.TRIANGLES, meshing.EDGES)
    assert closed(f) and f.min() == 0 and f.max() == len(v) - 1


def test_marching_cubes_sphere():
    g = np.stack(np.meshgrid(*[np.linspace(-1.3, 1.3, 48)] * 3, indexing="ij"))
    d = (np.sqrt((g ** 2).sum(0)) - 1).astype(np.float32)
    v, f = meshing._cubes(d, np.full(3, -1.3), 2.6 / 47, meshing.TRIANGLES, meshing.EDGES)
    assert volume_of(v, f) == pytest.approx(4 / 3 * np.pi, rel=0.01)
    np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1, atol=2e-3)


@pytest.mark.parametrize("method", meshing.METHODS)
def test_fluid_surface(method):
    s = scene(1, particles=3000)
    sim = Simulation(s)
    for _ in range(8):
        sim.advance_frame()
    shape = dict(tank=s["tank"], colliders=s["colliders"], time=sim.time)
    v, n, f, light = meshing.surface(sim.x, sim.spacing, 1, method, True, **shape)
    assert closed(f)
    assert volume_of(v, f) == pytest.approx(sim.n * sim.spacing ** 3, rel=0.06)
    half = np.array(s["tank"]["size"]) / 2 + 1e-3
    assert (np.abs(v - s["tank"]["position"]) <= half).all(), "the surface left the tank"
    np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1, atol=1e-3)
    assert 0 <= light.min() < light.max() <= 1

    d, _lo, cell = meshing.volume(sim.x, sim.spacing, 1, **shape)
    slope = np.sqrt(sum(g ** 2 for g in np.gradient(d, cell)))[np.abs(d) < 4 * cell]
    assert np.median(slope) == pytest.approx(1, abs=0.03), "not a distance"


def test_volume_fits_the_viewer():
    x = np.random.default_rng(0).random((3000, 3)) * [8, 0.3, 0.3]
    d, _lo, _cell = meshing.volume(x, 0.02, 1.4, limit=3_000_000, side=250)
    assert max(d.shape) <= 256 and d.size < 4_000_000


def test_mesh_and_field_files(run, tmp_path):
    s, sim, cache = run
    source = Source(cache, sim.spacing, s["fps"], ["#257de0"], s)
    path = tmp_path / "out"
    assert export(source, "stl", [5], path).endswith(".stl")
    raw = path.read_bytes()
    count = int(np.frombuffer(raw[80:84], "<u4")[0])
    assert count > 100 and len(raw) == 84 + 50 * count
    assert export(source, "sdf", [5], path).endswith(".vtk")
    head, body = path.read_bytes().split(b"LOOKUP_TABLE default\n", 1)
    size = [int(q) for q in head.split(b"DIMENSIONS ")[1].split(b"\n")[0].split()]
    field = np.frombuffer(body[:-1], ">f4").reshape(size, order="F")
    assert field.min() < 0 < field.max()
    np.testing.assert_allclose(field, meshing.volume(cache.get(5, "position"), sim.spacing, 1, **source.shape(5, 1))[0], rtol=1e-6)
