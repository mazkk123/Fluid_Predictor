import io
import subprocess
import threading
import zipfile
import zlib

import pytest

from fluid_app import rendering
from fluid_app.rendering import Render, RenderError


def png(width, height, shade=0):
    chunk = lambda kind, data: len(data).to_bytes(4, "big") + kind + data + zlib.crc32(kind + data).to_bytes(4, "big")
    head = width.to_bytes(4, "big") + height.to_bytes(4, "big") + bytes([8, 2, 0, 0, 0])
    return rendering.PNG + chunk(b"IHDR", head) + chunk(b"IDAT", zlib.compress((b"\0" + bytes([shade] * 3 * width)) * height)) + chunk(b"IEND", b"")


def feed(render, pictures):
    threading.Thread(target=lambda: [render.put(i, p) for i, p in enumerate(pictures)], daemon=True).start()


def test_png_sequence(tmp_path):
    r, pictures = Render("png", 3, 25, 32, 20), [png(32, 20, s) for s in (0, 90, 200)]
    feed(r, pictures)
    assert r.write(tmp_path / "a", "dam")
    with zipfile.ZipFile(tmp_path / "a") as z:
        assert z.namelist() == ["dam.00000.png", "dam.00001.png", "dam.00002.png"] and z.read("dam.00001.png") == pictures[1]


@pytest.mark.skipif(not rendering.ffmpeg(), reason="needs ffmpeg")
def test_video_has_every_frame(tmp_path):
    r = Render("mp4", 20, 25, 64, 48)
    feed(r, [png(64, 48, 10 * i) for i in range(20)])
    done = []
    assert r.write(tmp_path / "a.mp4", "x", done.append) and done[-1] == 1
    raw = subprocess.run([rendering.ffmpeg(), "-v", "error", "-i", str(tmp_path / "a.mp4"), "-f", "rawvideo", "-pix_fmt", "rgb24", "-"],
                         capture_output=True, check=True).stdout
    assert len(raw) == 20 * 64 * 48 * 3
    shades = [raw[i * 64 * 48 * 3 + 3000] for i in range(20)]
    assert all(abs(s - 10 * i) <= 4 for i, s in enumerate(shades)), "colours or order changed"


def test_bad_pictures_and_settings(tmp_path):
    for bad in (("gif", 1, 25, 64, 64), ("png", 1, 25, 9000, 64), ("mp4", 1, 25, 65, 64)):
        with pytest.raises(RenderError):
            Render(*bad)
    r = Render("png", 2, 25, 32, 20)
    for index, data in ((1, png(32, 20)), (0, png(20, 20)), (0, b"no picture")):
        with pytest.raises(RenderError):
            r.put(index, data)
    with pytest.raises(RenderError, match="no more pictures"):
        r.write(tmp_path / "a", "x", silence=0.5)
    assert r.write(tmp_path / "a", "x", cancelled=lambda: True) is False
