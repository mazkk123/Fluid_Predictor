""" the browser edition: static/web.html with its own solver in sim.js """
import json
import shutil
import subprocess

import pytest

from fluid_app import project
from fluid_app.config import presets
from fluid_app.server import STATIC

node = pytest.mark.skipif(not shutil.which("node"), reason="needs Node.js")


def script(source, *args):
    return subprocess.run(["node", "--input-type=module", "-e", source, *args], capture_output=True, text=True, check=True, timeout=60).stdout


def test_scenes_match_the_presets():
    want = [p["scene"] for p in presets() if not p["scene"]["thermal"]]
    assert json.loads((STATIC / "scenes.json").read_text()) == json.loads(json.dumps(want))


@node
def test_settings_written_in_the_browser_open_here(tmp_path):
    s = presets()[1]["scene"]
    script("""import fs from 'fs'; const [aim, scene, out] = process.argv.slice(1), { writeSettings, readProject } = await import(aim);
        const file = writeSettings(JSON.parse(scene), { material: 'Metal' }); if ((await readProject(file)).look.material !== 'Metal') throw 1;
        fs.writeFileSync(out, Buffer.from(await file.arrayBuffer()));""", (STATIC / "aim.js").as_uri(), json.dumps(s), str(tmp_path / "a.aim"))
    out = project.load(tmp_path / "a.aim")
    assert out["scene"] == s and out["look"] == {"material": "Metal"}


@node
@pytest.mark.parametrize("index", [0, 1])
def test_browser_solver(index):
    """ water falls, stays in the tank and keeps its volume """
    out = json.loads(script("""import fs from 'fs'; globalThis.self = {}; const [file, scene] = process.argv.slice(1);
        const T = new Function(fs.readFileSync(file, 'utf8') + ';return { start, advance, volume, mesh, get S() { return S; } }')(), s = { ...JSON.parse(scene) }, half = s.tank.size.map(v => v / 2);
        s.fluids = s.phases; T.start(s, 2000); const height = () => { let y = 0; for (let i = 0; i < T.S.n; i++) y += T.S.x[3 * i + 1] / T.S.n; return y; }, before = height();
        for (let f = 0; f < 90; f++) T.advance({ gravity: -9.81, thickness: [0], tension: 0 });
        let outside = 0; for (let o = 0; o < 3 * T.S.n; o++) if (Math.abs(T.S.x[o] - s.tank.position[o % 3]) > half[o % 3]) outside++;
        const { vertices: v, faces: f } = T.mesh(T.volume(1)); let volume = 0;
        for (let i = 0; i < f.length; i += 3) { const [a, b, c] = [0, 1, 2].map(k => v.subarray(7 * f[i + k])); volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6; }
        console.log(JSON.stringify({ before, after: height(), outside, share: volume / (T.S.n * T.S.spacing ** 3) }));""", str(STATIC / "sim.js"), json.dumps(presets()[index]["scene"])))
    assert out["outside"] == 0 and out["after"] < 0.7 * out["before"]
    assert out["share"] == pytest.approx(1, abs=0.08)


@node
@pytest.mark.parametrize("mixing", [True, False])
def test_browser_solver_mixes_fluids(mixing):
    """ the amount of every fluid is kept and heavy ones end up below light ones """
    s = next(p["scene"] for p in presets() if p["name"] == "Oil and water")
    out = json.loads(script("""import fs from 'fs'; globalThis.self = {}; const [file, scene, mixing] = process.argv.slice(1);
        const T = new Function(fs.readFileSync(file, 'utf8') + ';return { start, advance, picture, get S() { return S; } }')(), s = JSON.parse(scene); s.fluids = s.phases; s.mixing = mixing === 'true'; T.start(s, 2000);
        const look = () => { const { n, x, mix } = T.S, sum = [0, 0], y = [0, 0]; let worst = 0, least = 1, pure = 0; for (let i = 0; i < n; i++) { for (const k of [0, 1]) { sum[k] += mix[2 * i + k]; y[k] += mix[2 * i + k] * x[3 * i + 1]; least = Math.min(least, mix[2 * i + k]); } worst = Math.max(worst, Math.abs(mix[2 * i] + mix[2 * i + 1] - 1)); pure += Math.max(mix[2 * i], mix[2 * i + 1]) > 0.999; } return { sum, y: y.map((v, k) => v / sum[k]), worst, least, pure: pure / n }; };
        const before = look(); for (let f = 0; f < 240; f++) T.advance({ gravity: -9.81, thickness: [0, 0], tension: 0, drift: 0.004, spreading: 0.0005 });
        const sizes = ['Spheres', 'Surface', 'Clear'].map(style => { const [m] = T.picture(style), t = (m.mesh || m.field)?.tint; return [m.cloud.colour.length, t && t.data.length === 4 * t.size[0] * t.size[1] * t.size[2]]; });
        console.log(JSON.stringify({ before, after: look(), sizes, n: T.S.n }));""", str(STATIC / "sim.js"), json.dumps(s), str(mixing).lower()))
    a, b = out["before"], out["after"]
    assert b["sum"] == pytest.approx(a["sum"], rel=1e-9) and b["worst"] < 1e-9 and b["least"] >= 0
    assert a["y"][0] < a["y"][1] and b["y"][0] > b["y"][1]           # oil started below the water
    assert b["pure"] < 0.9 if mixing else b["pure"] == 1
    assert out["sizes"] == [[4 * out["n"], None], [4 * out["n"], True], [4 * out["n"], True]]
