"""
    Tries out a packaged app: python standalone/check.py "dist/Fluid Predictor/Fluid Predictor.exe"
    Runs a scene with a script, exports it, renders a video, then opens the window and closes it again.
"""
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from fluid_app.desktop import data_folder, find_browser

PORT = 47999
LOG = data_folder() / "log.txt"


def call(path, body=None, raw=False):
    data = body if raw or body is None else json.dumps(body).encode()
    request = urllib.request.Request(f"http://127.0.0.1:{PORT}{path}", data)
    try:
        with urllib.request.urlopen(request, timeout=60) as r:
            got = r.read()
    except urllib.error.HTTPError as e:
        raise SystemExit(f"{path}: {e.code} {e.read().decode(errors='replace')}")
    return got if path.startswith(("/api/download", "/static")) else json.loads(got)


def until(test, what, seconds=150):
    end = time.monotonic() + seconds
    while True:
        try:
            if got := test():
                return got
        except (OSError, FileNotFoundError):
            pass
        if time.monotonic() > end:
            raise SystemExit(f"timed out: {what}\n" + (LOG.read_text() if LOG.exists() else "no log"))
        time.sleep(0.2)


def png(w, h):
    chunk = lambda kind, data: len(data).to_bytes(4, "big") + kind + data + zlib.crc32(kind + data).to_bytes(4, "big")
    return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", w.to_bytes(4, "big") + h.to_bytes(4, "big") + bytes([8, 2, 0, 0, 0])) + \
        chunk(b"IDAT", zlib.compress((b"\0" + bytes([90] * 3 * w)) * h)) + chunk(b"IEND", b"")


def finished(run):
    r = call("/api/state")["run"]
    if r["status"] == "error":
        raise SystemExit(r["message"])
    return r["status"] == "done" and r


def job_done():
    return not call("/api/state").get("job")


def main(program):
    began = time.monotonic()
    app = subprocess.Popen([program, "--no-window", "--port", str(PORT)])
    try:
        meta = until(lambda: call("/api/meta"), "start")
        print(f"started in {time.monotonic() - began:.1f} s")
        assert meta["video"], "ffmpeg is missing"
        assert b"WebGL2" in call("/static/view.js")
        scene = meta["default"]
        code = "import random, json, statistics\ndef step(sim, dt):\n    sim.v[:, 2] += dt * np.linalg.norm(sim.v, axis=1)\ndef frame(sim):\n    print(sim.frame)"
        for i in range(2):
            began = time.monotonic()
            scene.update(particles=20000, frames=14, script=code, script_on=True)
            call("/api/run", scene)
            time.sleep(0.3)
            run = until(lambda: finished(1), "simulation")
            print(f"run {i + 1}: {run['frames']} frames in {time.monotonic() - began:.1f} s")
            assert run["log"][0] == "1"
        call("/api/forecast", dict(run=run["id"], model="Linear", epochs=2, frames=3, beyond=True))
        until(job_done, "forecast")
        assert call("/api/state")["run"]["forecast"], "no forecast"
        for path, body in (("/api/export", dict(run=run["id"], format="ply", first=0, last=3, every=1, prefix="a")), ("/api/render", dict(format="mp4", count=5, fps=25, width=64, height=48, name="a"))):
            job = call(path, body)
            for i in range(5 if path.endswith("render") else 0):
                call(f"/api/render/{job['id']}/{i}", png(64, 48), raw=True)
            time.sleep(0.2)
            until(job_done, path)
            if "id" in job:
                video = call(f"/api/download/{job['id']}")
                assert video[4:8] == b"ftyp" and len(video) > 800, "no video"
            print(path, "ok")
    finally:
        app.kill()
        app.wait()
    assert "Traceback" not in LOG.read_text(), LOG.read_text()
    LOG.unlink(missing_ok=True)
    app = subprocess.Popen([program, "--port", str(PORT)])
    try:
        began = time.monotonic()
        try:
            until(lambda: "window connected" in LOG.read_text(), "window", 120)
        except SystemExit:
            page = subprocess.run([str(find_browser()), "--headless", "--dump-dom", "--virtual-time-budget=8000", f"--user-data-dir={data_folder() / 'look'}",
                                   *os.environ.get("FLUID_BROWSER_OPTIONS", "").split(), f"http://localhost:{PORT}/"], capture_output=True, text=True, timeout=90).stdout
            print("the page says:", re.findall(r'id="notice"[^>]*>([^<]*)', page), len(page), flush=True)
            raise
        print(f"window opened after {time.monotonic() - began:.1f} s")
        time.sleep(4)
        if sys.platform == "win32":
            subprocess.run(["taskkill", "/F", "/IM", "msedge.exe"], stdout=subprocess.DEVNULL)
        else:
            subprocess.run(["pkill", "-f", f"user-data-dir={data_folder() / 'window'}"])
            time.sleep(5)
            subprocess.run(["pkill", "-9", "-f", f"user-data-dir={data_folder() / 'window'}"])
        try:
            code = app.wait(60)
        except subprocess.TimeoutExpired:
            code = "nothing, it is still running"
        if code != 0:
            raise SystemExit(f"closing the window should end the app with 0, got {code}\n{LOG.read_text()}")
        print("closing the window quits the app")
    finally:
        if app.poll() is None:
            app.kill()


if __name__ == "__main__":
    main(os.path.abspath(sys.argv[1]))
