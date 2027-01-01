import copy

import pytest

from fluid_app.cache import FrameCache
from fluid_app.config import clean_scene, presets
from fluid_app.engine import Simulation


def scene(preset=0, particles=800, frames=20, **more):
    raw = copy.deepcopy(presets()[preset]["scene"])
    raw.update(particles=particles, frames=frames, **more)
    return clean_scene(raw)


def simulate(s, frames=None):
    sim = Simulation(s)
    first = sim.snapshot()
    cache = FrameCache(sim.n, first)
    cache.append(first, 0.0, sim.stats)
    for _ in range((frames or s["frames"]) - 1):
        sim.advance_frame()
        cache.append(sim.snapshot(), sim.time, sim.stats)
    return sim, cache


@pytest.fixture(scope="session")
def run():
    s = scene(particles=1000, frames=40)
    sim, cache = simulate(s)
    yield s, sim, cache
    cache.close()
