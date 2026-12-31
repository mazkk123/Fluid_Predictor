"""
    Import of particle caches: Houdini .geo (including the files written by the
    original version of this project), PLY, JSON, CSV, TXT, NPZ, or a zip of them.
"""
import io
import json
import re
import zipfile

import numpy as np

from .cache import LAYOUT, FrameCache
from .config import MAX_FRAMES, MAX_PARTICLES

READABLE = ("geo", "ply", "json", "csv", "txt", "npz")
MAX_UNPACKED = 8 * 1024 ** 3


class ImportFailed(ValueError):
    pass


def _from_columns(names, table):
    col = {n: table[:, k] for k, n in enumerate(names)}
    if not all(a in col for a in "xyz"):
        raise ImportFailed("The table needs x, y and z columns")
    out = dict(position=np.column_stack([col["x"], col["y"], col["z"]]))
    if all(a in col for a in ("vx", "vy", "vz")):
        out["velocity"] = np.column_stack([col["vx"], col["vy"], col["vz"]])
    for a, (i, j) in LAYOUT.items():
        if j - i == 1 and a in col:
            out[a] = col[a]
    return out


def _read_table(data, sep):
    lines = data.decode("utf-8", "replace").splitlines()
    meta = {}
    while lines and (lines[0].startswith("#") or not lines[0].strip()):
        m = re.search(r"time (\S+) spacing (\S+)", lines[0])
        if m:
            meta = dict(time=float(m[1]), spacing=float(m[2]))
        lines.pop(0)
    if not lines:
        raise ImportFailed("The file is empty")
    names = [n.strip().lower() for n in lines[0].split(sep)]
    values = np.array(" ".join(lines[1:]).replace(",", " ").split(), np.float64)
    if len(values) % len(names):
        raise ImportFailed("Rows have different numbers of columns")
    return {**_from_columns(names, values.reshape(-1, len(names))), **meta}


def _read_geo(data):
    lines = data.decode("ascii", "replace").splitlines()
    if not lines or not lines[0].startswith("PGEOMETRY"):
        raise ImportFailed("Only classic ASCII .geo files (PGEOMETRY) can be read")
    n = int(re.search(r"NPoints (\d+)", data[:4000].decode("ascii", "replace"))[1])
    k = 1
    while k < len(lines) and lines[k].split()[:1] and lines[k].split()[0] in ("NPoints", "NPointGroups", "NPointAttrib"):
        k += 1
    fields = []
    if k < len(lines) and lines[k].strip() == "PointAttrib":
        k += 1
        while not re.match(r"\s*[-+.\d]", lines[k]):
            name, size, *_ = lines[k].split()
            fields.append((name, int(size)))
            k += 1
    width = 4 + sum(s for _, s in fields)
    values = np.array(" ".join(lines[k:k + n]).replace("(", " ").replace(")", " ").split(), np.float64)
    if len(values) != n * width:
        raise ImportFailed("The point list does not match the header")
    table = values.reshape(n, width)
    out = dict(position=table[:, :3])
    at = 4
    for name, size in fields:
        name = "velocity" if name == "v" else name
        if name in LAYOUT and LAYOUT[name][1] - LAYOUT[name][0] == size:
            out[name] = table[:, at:at + size] if size > 1 else table[:, at]
        elif name == "pscale" and size == 1:
            out["spacing"] = 2 * float(np.median(table[:, at]))
        at += size
    return out


def _read_ply(data):
    end = data.find(b"end_header")
    if not data.startswith(b"ply") or end < 0:
        raise ImportFailed("Not a PLY file")
    head = data[:end].decode("ascii", "replace").splitlines()
    body = data[data.index(b"\n", end) + 1:]
    kinds = dict(float="f4", float32="f4", double="f8", float64="f8", uchar="u1", uint8="u1", char="i1", int8="i1",
                 short="i2", int16="i2", ushort="u2", uint16="u2", int="i4", int32="i4", uint="u4", uint32="u4")
    fields, n, element, order, meta = [], 0, None, "<", {}
    for line in head:
        w = line.split()
        if line.startswith("format"):
            order = {"binary_little_endian": "<", "binary_big_endian": ">", "ascii": "a"}[w[1]]
        elif line.startswith("comment") and len(w) == 3 and w[1] in ("time", "spacing"):
            meta[w[1]] = float(w[2])
        elif line.startswith("element"):
            if element is None and w[1] != "vertex":
                raise ImportFailed("Vertices must come first in the PLY file")
            element = w[1]
            if element == "vertex":
                n = int(w[2])
        elif line.startswith("property") and element == "vertex":
            if w[1] == "list":
                raise ImportFailed("List properties on vertices are not supported")
            fields.append((w[2], kinds[w[1]]))
    names = [f[0] for f in fields]
    if order == "a":
        table = np.array(body.split()[:n * len(fields)], np.float64).reshape(n, len(fields))
    else:
        rec = np.frombuffer(body, [(a, order + t) for a, t in fields], n)
        table = np.column_stack([rec[a].astype(np.float64) for a in names])
    return {**_from_columns(names, table), **meta}


def _read_json(data):
    raw = json.loads(data)
    if isinstance(raw, dict) and "position" not in raw:
        # the original project wrote {frame: {attribute: [...]}}
        frames = [raw[k] for k in sorted((k for k in raw if str(k).isdigit()), key=int)]
        if not frames:
            raise ImportFailed("This JSON file holds no particle positions. Scenes are opened with Open scene")
        return [_json_frame(f) for f in frames]
    if not isinstance(raw, dict):
        raise ImportFailed("Expected a JSON object with a position list")
    return _json_frame(raw)


def _json_frame(raw):
    if not isinstance(raw, dict) or "position" not in raw:
        raise ImportFailed("A frame has no position list")
    out = {a: np.asarray(raw[a], np.float64) for a in LAYOUT if a in raw}
    for k in ("time", "spacing"):
        if isinstance(raw.get(k), (int, float)):
            out[k] = float(raw[k])
    return out


def _read_npz(data):
    with np.load(io.BytesIO(data), allow_pickle=False) as z:
        out = {a: z[a] for a in LAYOUT if a in z}
        for k in ("time", "spacing"):
            if k in z:
                out[k] = float(z[k])
    if "position" not in out:
        raise ImportFailed("The archive has no position array")
    return out


READERS = dict(geo=_read_geo, ply=_read_ply, json=_read_json, npz=_read_npz,
               csv=lambda d: _read_table(d, ","), txt=lambda d: _read_table(d, None))


def read_frame(name, data):
    ext = name.rsplit(".", 1)[-1].lower()
    if ext not in READERS:
        raise ImportFailed(f"Cannot read .{ext[:10]} files. Use {', '.join(READABLE)} or a zip of them")
    try:
        out = READERS[ext](data)
    except ImportFailed as e:
        raise ImportFailed(f"{name}: {e}") from None
    except (ValueError, KeyError, IndexError, TypeError, zipfile.BadZipFile, EOFError, OSError) as e:
        raise ImportFailed(f"{name} could not be read ({type(e).__name__})") from None
    return out if isinstance(out, list) else [out]


def _natural(name):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name.lower())]


def import_files(files, fps=50):
    """
        files is a list of (name, path). returns (FrameCache, spacing)
    """
    sources = []
    unpacked = 0
    for name, path in files:
        if name.lower().endswith(".zip"):
            try:
                z = zipfile.ZipFile(path)
            except zipfile.BadZipFile:
                raise ImportFailed(f"{name} is not a valid zip file") from None
            for info in z.infolist():
                if info.filename.rsplit(".", 1)[-1].lower() in READABLE and "__MACOSX" not in info.filename:
                    unpacked += info.file_size
                    sources.append((info.filename, z, info))
        else:
            sources.append((name, None, path))
    if unpacked > MAX_UNPACKED:
        raise ImportFailed("The zip file is too large when unpacked")
    if not sources:
        raise ImportFailed(f"Nothing to import. Use {', '.join(READABLE)} or a zip of them")
    sources.sort(key=lambda s: _natural(s[0]))

    cache, spacing = None, None
    try:
        for name, z, ref in sources:
            if z is not None:
                data = z.read(ref)
            else:
                with open(ref, "rb") as f:
                    data = f.read()
            for frame in read_frame(name, data):
                x = np.asarray(frame["position"], np.float64)
                if x.ndim != 2 or x.shape[1] != 3 or not len(x):
                    raise ImportFailed(f"{name}: positions must be a list of x, y, z")
                if len(x) > MAX_PARTICLES:
                    raise ImportFailed(f"{name} has more than {MAX_PARTICLES:,} particles")
                have = [a for a in LAYOUT if a in frame]
                for a in have:
                    if len(frame[a]) != len(x) or not np.isfinite(np.asarray(frame[a], np.float64)).all():
                        raise ImportFailed(f"{name}: {a} is incomplete or not finite")
                if cache is None:
                    cache = FrameCache(len(x), have)
                    spacing = frame.get("spacing")
                elif len(x) != cache.count or set(have) != set(cache.attributes):
                    raise ImportFailed(f"{name} has {len(x):,} particles or different attributes than the first frame. "
                                       "Every frame must match")
                if len(cache) >= MAX_FRAMES:
                    raise ImportFailed(f"At most {MAX_FRAMES} frames can be imported")
                cache.append(frame, frame.get("time", len(cache) / fps))
        size = np.maximum(cache.get(0, "position").max(0) - cache.get(0, "position").min(0), 1e-6)
        guess = float((np.prod(size) / cache.count) ** (1 / 3))
        # a recorded size that cannot match the cloud is ignored, the old exporter wrote a fixed one
        if not spacing or not 0.2 * guess < spacing < 5 * guess:
            spacing = guess
        return cache, spacing
    except BaseException:
        if cache is not None:
            cache.close()
        raise
