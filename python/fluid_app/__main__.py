"""
    python -m fluid_app                     open the interface
    python -m fluid_app --lan               also allow phones on the same Wi-Fi
    python -m fluid_app simulate --help     run without an interface and export
"""
import argparse
import json
import sys
from pathlib import Path


def simulate(a):
    from .cache import FrameCache, Timeline
    from .config import clean_scene, disarmed, presets
    from .scripting import Script
    from . import project
    from .engine import Simulation, pack_bounds
    from .exporters import Source, export_folder

    named = {p["name"].lower(): p["scene"] for p in presets()}
    if a.scene.lower() in named:
        raw = named[a.scene.lower()]
    elif Path(a.scene).is_file():
        raw = json.loads(Path(a.scene).read_text())
    else:
        sys.exit(f"No scene called {a.scene!r}. Use a scene file or one of: {', '.join(p['name'] for p in presets())}")
    for k in ("particles", "frames", "solver"):
        if getattr(a, k):
            raw[k] = getattr(a, k)
    if a.script:
        raw.update(script=Path(a.script).read_text(), script_on=True)
    elif a.run_script:
        raw["script_on"] = True
    scene = clean_scene(raw)
    if scene["script"] and not scene["script_on"] or scene["script_on"] and not (a.script or a.run_script):
        print("This scene holds a script, which is skipped. Read it first, then add --run-script to use it")
        scene = disarmed(scene)
    sim = Simulation(scene)
    if scene["script_on"]:
        sim.attach(Script(scene["script"], print))
    print(f"{scene['name']}: {sim.n:,} particles, {scene['solver']}, {scene['frames']} frames")
    first = sim.snapshot()
    cache, line = FrameCache(sim.n, first), None
    try:
        cache.append(first, 0.0, sim.stats)
        for i in range(1, scene["frames"]):
            sim.advance_frame()
            cache.append(sim.snapshot(), sim.time, sim.stats)
            s = sim.stats
            print(f"\rframe {i + 1}/{scene['frames']}  {s['seconds']:.2f} s  {s['steps']} steps  "
                  f"compression {s['compression']:.3f}%   ", end="", flush=True)
        print()
        if a.forecast:
            from .forecaster import forecast
            show = lambda stage, f, _: print(f"\r{stage} {f:4.0%}      ", end="", flush=True)
            report, future, start, _ = forecast(cache, sim.spacing, scene, beyond=True, frames=a.forecast, progress=show)
            line = Timeline(cache, future, start)
            print(f"\n{a.forecast} more frames by the AI forecast, {report['seconds']:.3f} s each")
        frames = line or cache
        source = Source(frames, sim.spacing, scene["fps"], [p["colour"] for p in scene["phases"]], scene)
        for fmt in a.export:
            if fmt == "aim":
                Path(a.out).mkdir(parents=True, exist_ok=True)
                project.save(Path(a.out) / f"{a.prefix}.aim", scene, scene, cache, sim.spacing, box=pack_bounds(scene), sim=sim,
                             line=line, report=report if line else None)
                print(f"wrote {a.prefix}.aim to {a.out}")
                continue
            export_folder(source, fmt, range(0, len(frames), a.every), Path(a.out), a.prefix)
            print(f"wrote {fmt} to {a.out}")
    finally:
        if line:
            line.close()
        cache.close()


def main():
    from .config import SOLVERS, SceneError
    from .engine import SimulationError
    from .exporters import FORMATS

    parser = argparse.ArgumentParser(prog="fluid_app", description="Particle fluid simulation")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--lan", action="store_true", help="allow phones and tablets on the same network")
    parser.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    parser.add_argument("--scripts", action="store_true", help="with --lan: let the other devices run Python scripts on this computer")
    sub = parser.add_subparsers(dest="command")
    run = sub.add_parser("simulate", help="simulate a scene and export it without an interface")
    run.add_argument("scene", help="preset name or path of a saved scene")
    run.add_argument("--particles", type=int)
    run.add_argument("--frames", type=int)
    run.add_argument("--solver", choices=SOLVERS)
    run.add_argument("--script", metavar="FILE", help="Python file that steers the simulation")
    run.add_argument("--run-script", action="store_true", help="run the script inside the scene file")
    run.add_argument("--forecast", type=int, metavar="N", help="train on the run, then let the AI add N more frames")
    run.add_argument("--export", nargs="+", choices=[*FORMATS, "aim"], default=["geo"],
                     help="aim is a whole project that the app can open")
    run.add_argument("--every", type=int, default=1, help="export every n-th frame")
    run.add_argument("--out", default="Particle")
    run.add_argument("--prefix", default="particle")
    a = parser.parse_args()
    if a.command == "simulate":
        try:
            simulate(a)
        except (SceneError, SimulationError, ValueError, OSError) as e:
            sys.exit(str(e))
    else:
        from .server import serve
        try:
            serve(port=a.port, lan=a.lan, open_browser=not a.no_browser, scripts=a.scripts)
        except OSError as e:
            sys.exit(f"Could not start on port {a.port}: {e.strerror or e}. Try --port {a.port + 1}")


if __name__ == "__main__":
    main()
