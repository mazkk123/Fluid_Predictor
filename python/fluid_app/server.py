"""
    HTTP and WebSocket front of the workspace.
"""
import asyncio
import contextlib
import ipaddress
import json
import logging
import secrets
import shutil
import socket
import tempfile
from pathlib import Path

import numpy as np
from aiohttp import WSMsgType, web

from . import __version__
from .config import MAX_FRAMES, SceneError, clean_scene, metadata
from .engine import SimulationError, pack_bounds
from .exporters import FORMATS, SHAPED
from .forecaster import MAX_HISTORY
from . import rendering, scripting
from .meshing import METHODS
from .predictor import ATTRIBUTES, MODELS
from .workspace import Busy, Workspace, encode

STATIC = Path(__file__).parent / "static"
MAX_UPLOAD = 2 * 1024 ** 3
MAX_JSON = 1024 * 1024
COOKIE = "fluid_key"
log = logging.getLogger("fluid_app")


def lan_addresses():
    """ addresses of this computer that a phone on the same network can reach """
    found = set()
    with contextlib.suppress(OSError):
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            s.connect(("192.0.2.1", 9))         # no packet is sent, this only picks an interface
            found.add(s.getsockname()[0])
    with contextlib.suppress(OSError):
        for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            found.add(info[4][0])
    return sorted(a for a in found if not a.startswith("127."))


def _is_loopback(host):
    host = host.rsplit(":", 1)[0].strip("[]") if not host.endswith("]") else host.strip("[]")
    if host == "localhost":
        return True
    with contextlib.suppress(ValueError):
        return ipaddress.ip_address(host).is_loopback
    return False


@web.middleware
async def guard(request, handler):
    """
        Without a key only loopback host names are served, which defeats DNS
        rebinding. With a key every request needs it. Writes and sockets must
        come from our own page
    """
    key = request.app["key"]
    if key:
        given = request.query.get("key")
        if given and secrets.compare_digest(given.encode(), key.encode()) and request.path == "/":
            out = web.HTTPFound("/")
            out.set_cookie(COOKIE, key, httponly=True, samesite="Strict", max_age=30 * 86400)
            raise out
        have = request.cookies.get(COOKIE, "")
        if not secrets.compare_digest(have.encode(), key.encode()):
            open_paths = ("/static/manifest.webmanifest", "/static/icon-180.png", "/static/icon-512.png")
            if request.path not in open_paths:
                return web.Response(status=401, text="Open the link printed in the terminal. It contains the access key.")
    elif not _is_loopback(request.host):
        return web.Response(status=403, text="Start with --lan to use this from another device.")
    origin = request.headers.get("Origin")
    if origin and (request.method != "GET" or request.path == "/ws") and origin.split("://")[-1] != request.host:
        return web.Response(status=403, text="Cross-origin request refused")
    try:
        response = await handler(request)
    except (SceneError, SimulationError, ValueError) as e:
        return web.json_response(dict(error=str(e)), status=400)
    except Busy as e:
        return web.json_response(dict(error=str(e)), status=409)
    except FileNotFoundError:
        return web.json_response(dict(error="That run is no longer loaded"), status=404)
    except (KeyError, IndexError) as e:
        return web.json_response(dict(error=str(e.args[0]) if e.args else "Not found"), status=404)
    if not response.prepared:
        response.headers.setdefault("Cache-Control", "no-cache")
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["Content-Security-Policy"] = ("default-src 'self'; img-src 'self' blob: data:; media-src blob:; connect-src 'self' ws: wss:; "
                                                       "style-src 'self' 'unsafe-inline'; frame-ancestors 'none'")
    return response


async def _json(request):
    if (request.content_length or 0) > MAX_JSON:
        raise ValueError("Request is too large")
    raw = await request.content.read(MAX_JSON + 1)
    while not request.content.at_eof() and len(raw) <= MAX_JSON:
        raw += await request.content.read(MAX_JSON)
    if len(raw) > MAX_JSON:
        raise ValueError("Request is too large")
    try:
        data = json.loads(raw)
    except (ValueError, UnicodeDecodeError):
        raise ValueError("Request is not valid JSON") from None
    if not isinstance(data, dict):
        raise ValueError("Request must be an object")
    return data


def _int(value, default, lo, hi):
    if value is None:
        return default
    try:
        return min(max(int(value), lo), hi)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("Expected a whole number") from None


def _own_computer(request):
    """ whether a request comes from the computer that runs the app, which a proxy or tunnel does not count as """
    with contextlib.suppress(ValueError, TypeError):
        return ipaddress.ip_address(request.remote).is_loopback and _is_loopback(request.host)
    return False


def make_app(key=None, scripts=False, standalone=False):
    app = web.Application(middlewares=[guard], client_max_size=MAX_UPLOAD)
    app["key"] = key

    def may_script(request):
        """ scripts can do anything that the person running the app can, so other devices need --scripts """
        return scripts or _own_computer(request)

    def check_scripts(request):
        if not may_script(request):
            raise ValueError("Scripts only run from the computer that runs the app. To allow them from this device, "
                             "restart with --lan --scripts, or switch the script off")
    sockets = app["sockets"] = {}
    routes = web.RouteTableDef()

    async def blocking(fn, *args):
        return await asyncio.get_running_loop().run_in_executor(None, fn, *args)

    @routes.get("/")
    async def index(_):
        return web.FileResponse(STATIC / "index.html")

    @routes.get("/api/meta")
    async def meta(request):
        return web.json_response(dict(metadata(), version=__version__, formats=FORMATS, shaped=SHAPED, methods=METHODS, models=MODELS,
                                      predict=ATTRIBUTES, scripts=may_script(request), app="fluid_predictor", standalone=standalone, examples=scripting.EXAMPLES,
                                      renders=rendering.FORMATS, video=bool(rendering.ffmpeg()), max_side=rendering.MAX_SIDE, links=[
                                          f"http://{a}:{request.url.port}/?key={key}" for a in lan_addresses()] if key else []))

    @routes.get("/api/state")
    async def state(request):
        return web.json_response(app["work"].state())

    @routes.get("/api/stats/{run}")
    async def stats(request):
        return web.json_response(app["work"]._get(request.match_info["run"]).cache.stats)

    @routes.post("/api/check")
    async def check(request):
        return web.json_response(clean_scene(await _json(request)))

    @routes.post("/api/preview")
    async def preview(request):
        scene = clean_scene(await _json(request))
        limit = _int(request.query.get("max"), 10 ** 9, 100, 10 ** 9)

        def build():
            x, phase, spacing = Workspace.preview(scene)
            total = len(x)
            if total > limit:
                pick = np.sort(np.random.default_rng(0).permutation(total)[:limit])
                x, phase = x[pick], phase[pick]
            return encode(x, phase, *pack_bounds(scene), 0, 0.0, spacing), total
        body, total = await blocking(build)
        return web.Response(body=body, content_type="application/octet-stream", headers={"X-Particles": str(total)})

    @routes.post("/api/run")
    async def run(request):
        scene = clean_scene(await _json(request))
        if scene["script_on"]:
            check_scripts(request)
        r = await blocking(app["work"].start, scene)
        return web.json_response(dict(id=r.id))

    @routes.post("/api/continue")
    async def extend(request):
        d = await _json(request)
        code = clean_scene(dict(script=d.get("script"), script_on=True))
        code = code["script"] if code["script_on"] else ""
        if code:
            check_scripts(request)
        await blocking(app["work"].extend, _int(d.get("frames"), 100, 1, 2000), code)
        return web.json_response({})

    @routes.post("/api/stop")
    async def stop(request):
        app["work"].stop()
        return web.json_response({})

    @routes.post("/api/cancel")
    async def cancel(request):
        app["work"].cancel()
        return web.json_response({})

    @routes.get("/api/frame/{run}/{index}")
    async def frame(request):
        q = request.query
        body = await blocking(app["work"].frame, request.match_info["run"], _int(request.match_info["index"], 0, 0, 10 ** 6),
                              q.get("by", "speed"), _int(q.get("max"), 10 ** 9, 100, 10 ** 9), q.get("predicted") == "1",
                              q.get("source", "simulation"))
        return web.Response(body=body, content_type="application/octet-stream")

    @routes.get("/api/mesh/{run}/{index}")
    async def mesh(request):
        detail = {"low": 0.6, "high": 1.4}.get(request.query.get("detail"), 1.0)
        body = await blocking(app["work"].mesh, request.match_info["run"], _int(request.match_info["index"], 0, 0, 10 ** 6), detail,
                              request.query.get("source", "simulation"), request.query.get("method", "cubes"),
                              _int(request.query.get("smooth"), 1, 0, 6))
        return web.Response(body=body, content_type="application/octet-stream")

    @routes.post("/api/export")
    async def export(request):
        d = await _json(request)
        app["work"].export(str(d.get("run")), str(d.get("format")), _int(d.get("first"), 0, 0, 10 ** 6),
                           _int(d.get("last"), 10 ** 6, 0, 10 ** 6), _int(d.get("every"), 1, 1, 10 ** 4),
                           {"low": 0.6, "high": 1.4}.get(d.get("detail"), 1.0), str(d.get("prefix") or "particle"),
                           str(d.get("source", "simulation")),
                           str(d.get("method")), _int(d.get("smooth"), 1, 0, 6))
        return web.json_response({})

    @routes.post("/api/script")
    async def script(request):
        """ look for mistakes without running the script """
        code = (await _json(request)).get("script")
        return web.json_response(dict(problem=scripting.check(code) if isinstance(code, str) and code.strip() else None))

    @routes.post("/api/render")
    async def render(request):
        d = await _json(request)
        fps = d.get("fps")
        if isinstance(fps, bool) or not isinstance(fps, (int, float)) or not 0.1 <= fps <= 240:
            raise ValueError("The frame rate must be between 0.1 and 240")
        return web.json_response(dict(id=app["work"].render(str(d.get("format")), _int(d.get("count"), 1, 1, 20000), fps,
                                                            _int(d.get("width"), 1920, 1, 10 ** 6), _int(d.get("height"), 1080, 1, 10 ** 6),
                                                            str(d.get("name") or ""))))

    @routes.post("/api/render/{id}/{index}")
    async def picture(request):
        data = bytearray()
        async for chunk in request.content.iter_chunked(1 << 20):
            data += chunk
            if len(data) > rendering.MAX_PICTURE:
                raise ValueError("The picture is too large")
        await blocking(app["work"].picture, request.match_info["id"], _int(request.match_info["index"], 0, 0, 10 ** 6), bytes(data))
        return web.json_response({})

    @routes.post("/api/save")
    async def save(request):
        d = await _json(request)
        look = d.get("look") if isinstance(d.get("look"), dict) else {}
        app["work"].save(d.get("scene"), look, str(d.get("name") or ""), d.get("frames") is not False)
        return web.json_response({})

    @routes.get("/api/download/{id}")
    async def download(request):
        path, name = app["work"].downloads[request.match_info["id"]]
        return web.FileResponse(path, headers={"Content-Disposition": f'attachment; filename="{name}"',
                                               "Content-Type": "application/octet-stream"})

    @routes.post("/api/train")
    async def train(request):
        d = await _json(request)
        app["work"].train(str(d.get("run")), str(d.get("attribute")), str(d.get("model")), _int(d.get("epochs"), 40, 1, 300))
        return web.json_response({})

    @routes.post("/api/forecast")
    async def forecast(request):
        d = await _json(request)
        app["work"].forecast(str(d.get("run")), str(d.get("model")), _int(d.get("epochs"), 40, 1, 300), d.get("beyond") is True,
                             _int(d.get("frames"), 50, 1, MAX_FRAMES), d.get("guard") is not False, _int(d.get("history"), 3, 1, MAX_HISTORY))
        return web.json_response({})

    @routes.post("/api/import")
    async def load(request):
        app["work"]._no_job()
        folder = Path(tempfile.mkdtemp(prefix="fluid-import-"))
        files = []
        try:
            size = 0
            async for part in await request.multipart():
                if not part.filename:
                    continue
                path = folder / str(len(files))         # the client's name never touches the disk
                with open(path, "wb") as f:
                    while chunk := await part.read_chunk(1 << 20):
                        size += len(chunk)
                        if size > MAX_UPLOAD:
                            raise ValueError("The upload is larger than 2 GB")
                        f.write(chunk)
                files.append((part.filename, path))
            if not files:
                raise ValueError("Choose at least one file")
            projects = [f for f in files if f[0].lower().endswith(".aim")]
            if projects and len(files) > 1:
                raise ValueError("Open one project at a time")
            job = app["work"].open(projects[0][1]) if projects else app["work"].load(files)
        except BaseException:
            shutil.rmtree(folder, ignore_errors=True)
            raise

        def tidy():
            job["thread"].join()
            shutil.rmtree(folder, ignore_errors=True)
        asyncio.get_running_loop().run_in_executor(None, tidy)
        return web.json_response({})

    @routes.get("/ws")
    async def ws(request):
        sock = web.WebSocketResponse(heartbeat=25, max_msg_size=4096)
        await sock.prepare(request)
        queue = asyncio.Queue(maxsize=500)
        sockets[sock] = queue
        queue.put_nowait(json.dumps(app["work"].state()))

        async def pump():
            while True:
                await sock.send_str(await queue.get())
        task = asyncio.create_task(pump())
        try:
            async for msg in sock:
                if msg.type == WSMsgType.ERROR:
                    break
        finally:
            sockets.pop(sock, None)
            task.cancel()
        return sock

    def broadcast(text):
        for sock, queue in list(sockets.items()):
            try:
                queue.put_nowait(text)
            except asyncio.QueueFull:           # a stalled client reconnects and gets fresh state
                sockets.pop(sock, None)
                asyncio.ensure_future(sock.close())

    async def lifespan(app):
        loop = asyncio.get_running_loop()

        def notify(event):
            with contextlib.suppress(RuntimeError):
                loop.call_soon_threadsafe(broadcast, json.dumps(event))
        app["work"] = Workspace(notify)
        yield
        for sock in list(sockets):
            await sock.close()
        await blocking(app["work"].close)

    app.cleanup_ctx.append(lifespan)
    app.add_routes(routes)
    app.router.add_static("/static", STATIC)
    return app


def serve(host="127.0.0.1", port=8000, lan=False, open_browser=True, scripts=False):
    key = secrets.token_urlsafe(9) if lan else None
    app = make_app(key, scripts)
    if lan:
        host = "0.0.0.0"
    suffix = f"/?key={key}" if key else "/"
    local = f"http://localhost:{port}{suffix}"
    print(f"\n  Fluid Predictor {__version__}\n\n  This computer   {local}")
    if lan:
        for a in lan_addresses():
            print(f"  iPhone or iPad  http://{a}:{port}{suffix}")
        if scripts:
            print("\n  Scripts are on: everyone with the link can run any program on this computer.")
        print("\n  Devices must be on the same Wi-Fi. The key in the link keeps other people out.")
    else:
        print("  For your phone  restart with --lan")
    print("\n  Press Ctrl+C to quit\n", flush=True)
    if open_browser:
        import threading
        import webbrowser
        threading.Timer(1.0, webbrowser.open, (local,)).start()
    web.run_app(app, host=host, port=port, print=None)
