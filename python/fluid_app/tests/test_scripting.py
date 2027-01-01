import threading
import time

import numpy as np
import pytest

from fluid_app import project, scripting
from fluid_app.config import SOLVERS, SceneError, clean_scene
from fluid_app.engine import Simulation
from fluid_app.scripting import Script, ScriptError
from fluid_app.workspace import Workspace

from .conftest import scene


def play(code, frames=3, out=None, **more):
    sim = Simulation(scene(**{"particles": 400, **more}))
    sim.attach(Script(code, out.append if out is not None else lambda t: None) if code else None)
    for _ in range(frames):
        sim.advance_frame()
    return sim


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_script_steers_every_solver(solver):
    code = "def step(sim, dt):\n    sim.v[:, 2] += 5 * dt"
    a, b = play("", solver=solver), play(code, solver=solver)
    assert b.v[:, 2].mean() > a.v[:, 2].mean() + 0.02


def test_an_idle_script_changes_nothing():
    a, b = play(""), play("def step(sim, dt):\n    pass")
    np.testing.assert_allclose(a.snapshot()["position"], b.snapshot()["position"], atol=1e-6)


@pytest.mark.parametrize("example", scripting.EXAMPLES, ids=lambda e: e["name"])
def test_examples(example):
    out = []
    sim = play(example["code"], 55, out, preset=2)
    half = np.array(sim.scene["tank"]["size"]) / 2
    assert np.isfinite(sim.x).all() and (np.abs(sim.x - sim.scene["tank"]["position"]) <= half).all()
    assert bool(out) == (example["name"] in ("Pulse", "Measure"))


def test_what_a_script_can_see_and_set():
    out = []
    sim = play("""
def start(sim):
    sim.data["n"] = 0
    sim.params["gravity"] = 0
    sim.v = 0
    sim.x += [0, 0.1, 0]
    sim.T = sim.ids * 1.0
def step(sim, dt):
    sim.data["n"] += 1
def frame(sim):
    assert sim.x.shape == sim.v.shape == (sim.count, 3) and sim.density.shape == sim.pressure.shape == sim.fluid.shape == (sim.count,)
    print(sim.frame, sim.data["n"] > 0, sim.tank["type"], sim.spacing > 0, sim.rng.random() < 1)
""", 2, out)
    assert out == ["1 True Cuboid True True", "2 True Cuboid True True"]
    assert sim.scene["params"]["gravity"] == -9.81, "a script must not change the saved scene"
    np.testing.assert_allclose(sim.snapshot()["temperature"], np.arange(sim.n))


@pytest.mark.parametrize("code, message", [
    ("def step(sim, dt):\n    x = (", "line 2"), ("x = 1", "defines none"), ("def step(sim, dt):\n\n    nope()", "line 3: NameError"),
    ("def step(sim):\n    pass", "TypeError"), ("def step(sim, dt):\n    sim.v[:] = np.nan", "not finite"), ("1 / 0\ndef step(sim, dt): pass", "line 1: Zero"),
    ("def step(sim, dt):\n    sim.x = np.zeros((3, 3))", "line 2: ValueError"), ("def start(sim):\n    sim.params['gravity'] = 'x'", "not a number"),
    ("def step(sim, dt):\n    raise SystemExit", "ended"),
])
def test_mistakes_are_explained(code, message):
    with pytest.raises(ScriptError, match=message):
        play(code, 1)


def wait(work, seconds=20):
    end = time.monotonic() + seconds
    while work.run.status in ("starting", "running"):
        assert time.monotonic() < end, "timed out"
        time.sleep(0.02)


def test_stop_reaches_an_endless_loop():
    work = Workspace()
    try:
        work.start(scene(particles=300, script="def step(sim, dt):\n    while True: pass", script_on=True))
        time.sleep(0.5)
        began = time.monotonic()
        work.stop()
        wait(work)
        assert time.monotonic() - began < 5 and work.run.status == "error" and "stopped while it was still busy" in work.run.message
    finally:
        work.close()


def test_script_in_the_workspace(tmp_path):
    events = []
    work = Workspace(events.append)
    code = "def frame(sim):\n    print('frame', sim.frame)"
    try:
        s = scene(particles=300, frames=4, script=code, script_on=True)
        work.start(s)
        wait(work)
        assert work.run.log == ["frame 1", "frame 2", "frame 3"] and work.state()["run"]["log"] == work.run.log
        assert [e["text"] for e in events if e["type"] == "print"] == work.run.log
        work.extend(2, code)
        wait(work)
        assert work.run.log[-1] == "frame 5"
        work.extend(2, code.replace("'frame'", "'new'"))
        wait(work)
        assert work.run.log == ["new 6", "new 7"]
        work.extend(1)
        wait(work)
        assert work.run.script is None and work.run.sim.script is None

        project.save(tmp_path / "a.aim", s, s, work.run.cache, work.run.spacing, box=[work.run.origin, work.run.extent], sim=work.run.sim)
        out = project.load(tmp_path / "a.aim")
        out["cache"].close()
        for got in (out["scene"], out["run_scene"]):
            assert got["script"] == code and got["script_on"] is False, "a script from a file must start switched off"
        work.start(dict(s, script_on=False))
        wait(work)
        assert work.run.log == []
    finally:
        work.close()


def test_scene_checks_scripts():
    assert clean_scene(dict(script="a\r\nb", script_on=True))["script"] == "a\nb"
    assert clean_scene(dict(script="  ", script_on=True))["script_on"] is False
    assert clean_scene(dict(script="x", script_on="yes"))["script_on"] is False
    for bad in (5, "x" * 50000):
        with pytest.raises(SceneError):
            clean_scene(dict(script=bad))


def test_printing_is_limited():
    out = []
    play("def start(sim):\n    for i in range(1000): print(i)\n    print('x' * 9999)\ndef step(sim, dt): pass", 1, out)
    assert len(out) == scripting.MAX_LINES + 1 and threading.active_count() < 50
