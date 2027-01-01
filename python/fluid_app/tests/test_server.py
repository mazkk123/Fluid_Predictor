import asyncio

import numpy as np
import pytest
import pytest_asyncio
from aiohttp import FormData
from aiohttp.test_utils import TestClient, TestServer

from fluid_app.server import make_app

from .conftest import scene


@pytest_asyncio.fixture
async def client():
    async with TestClient(TestServer(make_app())) as c:
        yield c


async def settled(c, limit=120):
    """ wait until neither a run nor a job is active """
    for _ in range(limit * 20):
        s = await (await c.get("/api/state")).json()
        if not s["job"] and (not s["run"] or s["run"]["status"] not in ("starting", "running")):
            return s
        await asyncio.sleep(0.05)
    raise AssertionError("timed out")


async def post(c, path, body, status=200):
    r = await c.post("/api/" + path, json=body)
    assert r.status == status, await r.text()
    return await r.json()


def count(body):
    return int(np.frombuffer(body[:64], "<u4")[1])


@pytest.mark.asyncio
async def test_run_forecast_export_and_import(client):
    await post(client, "run", scene(particles=500, frames=20))
    run = (await settled(client))["run"]
    assert run["status"] == "done" and run["frames"] == 20
    body = await (await client.get(f"/api/frame/{run['id']}/19?by=speed")).read()
    assert count(body) == run["count"] and len(body) == 64 + 8 * run["count"]
    assert (await client.get(f"/api/frame/{run['id']}/19?source=ai")).status == 404

    await post(client, "forecast", dict(run=run["id"], model="Linear", epochs=2, beyond=True, frames=4))
    cast = (await settled(client))["run"]["forecast"]
    assert cast["frames"] == 24 and cast["start"] == 19
    for path in ("frame/{}/23?source=ai&by=error", "mesh/{}/23?source=ai", "frame/{}/0?source=ai"):
        assert (await client.get("/api/" + path.format(run["id"]))).status == 200
    assert (await client.get(f"/api/frame/{run['id']}/24?source=ai")).status == 404

    done = []
    async with client.ws_connect("/ws") as ws:
        await post(client, "export", dict(run=run["id"], format="npz", source="ai"))
        async for m in ws:
            m = m.json()
            if m["type"] == "job_done":
                done = m
                break
    data = await (await client.get("/api/download/" + done["download"])).read()

    await post(client, "continue", dict(frames=5))
    state = await settled(client)
    assert state["run"]["frames"] == 25 and state["run"]["forecast"] is None

    form = FormData()
    form.add_field("files", data, filename=done["name"])
    assert (await client.post("/api/import", data=form)).status == 200
    state = await settled(client)
    assert state["run"]["source"] == "import" and state["run"]["frames"] == 24


@pytest.mark.asyncio
async def test_project_saves_opens_and_carries_on(client):
    async def finished(ws):
        async for m in ws:
            if (m := m.json())["type"] == "job_done":
                return m

    s = scene(1, particles=500, frames=12)
    await post(client, "run", s)
    run = (await settled(client))["run"]
    for method in ("cubes", "nets", "sdf"):
        r = await client.get(f"/api/mesh/{run['id']}/11?method={method}&smooth=2")
        assert r.status == 200 and len(await r.read()) > 1000
    assert (await client.get(f"/api/mesh/{run['id']}/11?method=magic")).status == 400
    await post(client, "forecast", dict(run=run["id"], model="Linear", epochs=2, beyond=True, frames=3))
    await settled(client)
    async with client.ws_connect("/ws") as ws:
        await post(client, "save", dict(scene=s, look=dict(material="Metal"), name="My run/../x"))
        done = await finished(ws)
        assert done["name"] == "My runx.aim"
        data = await (await client.get("/api/download/" + done["download"])).read()
        form = FormData()
        form.add_field("files", data, filename="a.aim")
        await post(client, "save", dict(scene=s, look=dict(material="Metal"), name="s", frames=False))
        small = await finished(ws)
        assert small["name"] == "s.aim" and small["size"] < 5000 < len(data)
        assert (await client.post("/api/import", data=form)).status == 200
        opened = await finished(ws)
        assert opened["ok"] and opened["project"]["look"] == dict(material="Metal")
    new = (await settled(client))["run"]
    assert new["id"] != run["id"] and new["frames"] == 12 and new["forecast"]["frames"] == 15 and new["can_continue"]
    await post(client, "continue", dict(frames=4))
    assert (await settled(client))["run"]["frames"] == 16


@pytest.mark.asyncio
async def test_bad_requests_are_explained(client):
    assert "error" in await post(client, "run", dict(particles="x"), 400)
    assert "error" in await post(client, "forecast", dict(run="gone", model="Linear"), 404)
    r = await client.post("/api/stop", json={}, headers={"Origin": "http://evil.example"})
    assert r.status == 403
    r = await client.get("/", headers={"Host": "evil.example"})
    assert r.status == 403


@pytest.mark.asyncio
async def test_lan_needs_the_key():
    async with TestClient(TestServer(make_app("secret-key"))) as c:
        assert (await c.get("/api/state")).status == 401
        assert (await c.get("/?key=wrong")).status == 401
        # the test client only sends cookies to host names, so carry this one by hand
        r = await c.get("/?key=secret-key", allow_redirects=False)
        assert r.status == 302
        cookie = {"Cookie": f"fluid_key={r.cookies['fluid_key'].value}"}
        assert (await c.get("/api/state", headers=cookie)).status == 200


@pytest.mark.asyncio
async def test_scripts_need_the_own_computer(client, monkeypatch):
    s = scene(particles=300, frames=3, script="def frame(sim):\n    print(sim.frame)", script_on=True)
    await post(client, "run", s)
    assert (await settled(client))["run"]["log"] == ["1", "2"]
    assert (await post(client, "script", dict(script="def step(")))["problem"].startswith("Script line 1")
    monkeypatch.setattr("fluid_app.server._own_computer", lambda request: False)
    assert "--scripts" in (await post(client, "run", s, 400))["error"]
    await post(client, "continue", dict(frames=2, script=s["script"]), 400)
    await post(client, "run", dict(s, script_on=False))
    await settled(client)
    assert (await (await client.get("/api/meta")).json())["scripts"] is False


@pytest.mark.asyncio
async def test_render(client):
    from .test_rendering import png
    job = (await post(client, "render", dict(format="png", count=2, fps=25, width=32, height=20, name="a/b")))["id"]
    await post(client, "render", dict(format="png", count=2, fps=25, width=32, height=20), 409)
    async with client.ws_connect("/ws") as ws:
        for i in range(2):
            assert (await client.post(f"/api/render/{job}/{i}", data=png(32, 20))).status == 200
        async for m in ws:
            if (m := m.json())["type"] == "job_done":
                break
    assert m["name"] == "ab frames.zip" and m["render"] == job and m["size"] > 100
    assert (await client.post(f"/api/render/{job}/2", data=png(32, 20))).status == 404
    await post(client, "render", dict(format="png", fps="x"), 400)
