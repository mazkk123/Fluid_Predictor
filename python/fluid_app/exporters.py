"""
    Export of cached frames. Sequence formats give one file per frame, the
    others one file for the whole range.
"""
import io
import json
import zipfile

import numpy as np

from .cache import FRACTIONS, fractions
from .meshing import surface, volume, tint, tint_at

FORMATS = {
    "geo": dict(label="Houdini", ext="geo", note="Classic ASCII point cloud with colour, size, velocity and id"),
    "ply": dict(label="PLY", ext="ply", note="Binary points for Blender, MeshLab and CloudCompare"),
    "vtk": dict(label="ParaView", ext="vtk", note="Binary VTK polydata plus a .vtk.series time index"),
    "usda": dict(label="USD", ext="usda", note="Animated points in one file for Houdini, Maya, Blender and Omniverse"),
    "xyz": dict(label="Extended XYZ", ext="xyz", note="One trajectory file for OVITO and ASE"),
    "csv": dict(label="CSV", ext="csv", note="Spreadsheet table per frame"),
    "json": dict(label="JSON", ext="json", note="Arrays per frame, can be imported again"),
    "txt": dict(label="Text", ext="txt", note="Space separated columns, can be imported again"),
    "npz": dict(label="NumPy", ext="npz", note="Compact arrays for Python analysis"),
    "obj": dict(label="Surface mesh", ext="obj", note="Fluid surface as a triangle mesh with normals"),
    "stl": dict(label="Surface for CAD", ext="stl", note="The same surface as binary STL, for 3D printing and CAD"),
    "sdf": dict(label="Distance field", ext="vtk", note="Signed distance volume on a grid, for ParaView and level set tools"),
}
SINGLE = ("usda", "xyz")
SHAPED = ("obj", "stl", "sdf")          # built from the reconstructed surface


class ExportCancelled(Exception):
    pass


def _rows(fmt, table):
    """ format a 2D array quickly by building one large format string """
    out = []
    for part in np.array_split(table, max(len(table) // 20000, 1)):
        out.append((fmt * len(part)) % tuple(part.ravel().tolist()))
    return "".join(out)


def to_bytes(colour):
    """ RGB from 0 to 1 as RGBA bytes """
    out = np.full((len(colour), 4), 255, np.uint8)
    out[:, :3] = np.round(np.clip(colour, 0, 1) * 255)
    return out


class Source:
    """ everything an exporter needs to know about a run """

    def __init__(self, cache, spacing, fps, colours, scene=None):
        self.cache, self.spacing, self.fps = cache, spacing, fps
        self.colours = np.array([[int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)] for c in colours] or [[1, 1, 1]])
        self.scene = scene              # tank and colliders that cut the surface, None when unknown

    def colour(self, i):
        """ fluid colour per particle, blended for mixtures """
        if "phase" not in self.cache.attributes:
            return np.repeat(self.colours[:1], self.cache.count, 0)
        mix = fractions(self.cache, i)
        if mix is not None and mix.shape[1] <= len(self.colours):
            return np.clip(mix @ self.colours[:mix.shape[1]], 0, 1)
        p = np.clip(self.cache.get(i, "phase"), 0, len(self.colours) - 1)
        a = np.floor(p).astype(int)
        b = np.minimum(a + 1, len(self.colours) - 1)
        t = (p - a)[:, None]
        return self.colours[a] * (1 - t) + self.colours[b] * t

    def shape(self, i, smooth):
        """ options of the surface reconstruction for frame i """
        if not self.scene:
            return dict(smooth=smooth)
        return dict(smooth=smooth, tank=self.scene["tank"], colliders=self.scene["colliders"], time=self.cache.times[i])

    def extras(self):
        return [a for a in ("density", "pressure", "temperature", "vorticity", "phase") + FRACTIONS if a in self.cache.attributes]

    def columns(self, i):
        """ (names, table) of every stored attribute """
        c = self.cache
        names, parts = ["x", "y", "z"], [c.get(i, "position")]
        if "velocity" in c.attributes:
            names += ["vx", "vy", "vz"]
            parts.append(c.get(i, "velocity"))
        for a in self.extras():
            names.append(a)
            parts.append(c.get(i, a)[:, None])
        return names, np.hstack(parts)


# ------------------------------------------------------------- PER FRAME WRITERS ------------------------------------------------------------

def _geo(s, i):
    n = s.cache.count
    x, cd = s.cache.get(i, "position"), s.colour(i)
    names = ["Cd 3 float 1 1 1", "pscale 1 float 1"]
    parts = [cd, np.full((n, 1), s.spacing / 2)]
    if "velocity" in s.cache.attributes:
        names.append("v 3 vector 0 0 0")
        parts.append(s.cache.get(i, "velocity"))
    for a in s.extras():
        names.append(f"{a} 1 float 0")
        parts.append(s.cache.get(i, a)[:, None])
    names.append("id 1 int 0")
    parts.append(np.arange(n)[:, None])
    values = np.hstack(parts)
    head = (f"PGEOMETRY V5\nNPoints {n} NPrims 1\nNPointGroups 0 NPrimGroups 0\n"
            f"NPointAttrib {len(names)} NVertexAttrib 0 NPrimAttrib 1 NAttrib 0\nPointAttrib\n" + "\n".join(names) + "\n")
    row = "%.6g %.6g %.6g 1 (" + " ".join(["%.6g"] * (values.shape[1] - 1)) + " %d)\n"
    body = _rows(row, np.hstack([x, values]))
    tail = f"PrimitiveAttrib\ngenerator 1 index 1 papi\nPart {n} " + " ".join(map(str, range(n))) + " [0]\nbeginExtra\nendExtra\n"
    return (head + body + tail).encode()


def _ply(s, i):
    n = s.cache.count
    names, table = s.columns(i)
    fields = [(a, "<f4") for a in names]
    fields[3:3] = [("red", "u1"), ("green", "u1"), ("blue", "u1")]
    rec = np.empty(n, fields)
    for k, a in enumerate(names):
        rec[a] = table[:, k]
    cd = np.round(s.colour(i) * 255)
    for k, a in enumerate(("red", "green", "blue")):
        rec[a] = cd[:, k]
    kinds = {"<f4": "float", "u1": "uchar"}
    head = ["ply", "format binary_little_endian 1.0", f"comment time {s.cache.times[i]:.6f}",
            f"comment spacing {s.spacing:.8g}", f"element vertex {n}"]
    head += [f"property {kinds[t]} {a}" for a, t in fields] + ["end_header\n"]
    return "\n".join(head).encode() + rec.tobytes()


def _vtk(s, i):
    n = s.cache.count
    out = io.BytesIO()
    out.write(f"# vtk DataFile Version 3.0\nfluid t={s.cache.times[i]:.6f}\nBINARY\nDATASET POLYDATA\nPOINTS {n} float\n".encode())
    out.write(s.cache.get(i, "position").astype(">f4").tobytes())
    out.write(f"\nVERTICES {n} {2 * n}\n".encode())
    out.write(np.column_stack([np.ones(n, ">i4"), np.arange(n, dtype=">i4")]).astype(">i4").tobytes())
    out.write(f"\nPOINT_DATA {n}\n".encode())
    if "velocity" in s.cache.attributes:
        out.write(b"VECTORS velocity float\n")
        out.write(s.cache.get(i, "velocity").astype(">f4").tobytes())
        out.write(b"\n")
    for a in s.extras():
        out.write(f"SCALARS {a} float 1\nLOOKUP_TABLE default\n".encode())
        out.write(s.cache.get(i, a).astype(">f4").tobytes())
        out.write(b"\n")
    return out.getvalue()


def _table(s, i, sep, comment):
    names, table = s.columns(i)
    row = "%d" + sep + sep.join(["%.7g"] * table.shape[1]) + "\n"
    ids = np.arange(len(table))[:, None]
    head = f"# frame {i} time {s.cache.times[i]:.6f} spacing {s.spacing:.8g}\n" if comment else ""
    return (head + sep.join(["id"] + names) + "\n" + _rows(row, np.hstack([ids, table]))).encode()


def _json(s, i):
    c = s.cache
    data = dict(frame=i, time=c.times[i], spacing=s.spacing, count=c.count)
    for a in c.attributes:
        data[a] = np.round(c.get(i, a).astype(float), 6).tolist()
    return json.dumps(data, separators=(",", ":")).encode()


def _npz(s, i):
    out = io.BytesIO()
    np.savez(out, time=s.cache.times[i], spacing=s.spacing, **{a: s.cache.get(i, a) for a in s.cache.attributes})
    return out.getvalue()


def _obj(s, i, detail=1.0, method="cubes", smooth=1):
    x = s.cache.get(i, "position")
    v, n, f = surface(x, s.spacing, detail, method, **s.shape(i, smooth))
    f = f + 1
    if len(s.colours) > 1:          # colours after the position, which most programs read
        points = _rows("v %.6g %.6g %.6g %.3f %.3f %.3f\n", np.hstack([v, tint_at(v, *tint(x, s.colour(i), s.spacing))]))
    else:
        points = _rows("v %.6g %.6g %.6g\n", v)
    return ("# fluid surface\n" + points + _rows("vn %.4f %.4f %.4f\n", n)
            + _rows("f %d//%d %d//%d %d//%d\n", np.repeat(f, 2, axis=1))).encode()


def _stl(s, i, detail=1.0, method="cubes", smooth=1):
    v, _n, f = surface(s.cache.get(i, "position"), s.spacing, detail, method, **s.shape(i, smooth))
    out = np.zeros(len(f), [("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("pad", "<u2")])
    out["corners"] = v[f]
    n = np.cross(out["corners"][:, 1] - out["corners"][:, 0], out["corners"][:, 2] - out["corners"][:, 0])
    out["normal"] = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-20)
    return b"fluid surface".ljust(80) + np.uint32(len(f)).tobytes() + out.tobytes()


def _sdf(s, i, detail=1.0, method="cubes", smooth=1):
    d, lo, cell = volume(s.cache.get(i, "position"), s.spacing, detail, **s.shape(i, smooth))
    size, corner = " ".join(map(str, d.shape)), " ".join(f"{v:.8g}" for v in lo)
    head = (f"# vtk DataFile Version 3.0\nsigned distance t={s.cache.times[i]:.6f}\nBINARY\nDATASET STRUCTURED_POINTS\n"
            f"DIMENSIONS {size}\nORIGIN {corner}\nSPACING {cell:.8g} {cell:.8g} {cell:.8g}\n"
            f"POINT_DATA {d.size}\nSCALARS distance float 1\nLOOKUP_TABLE default\n")
    return head.encode() + d.ravel(order="F").astype(">f4").tobytes() + b"\n"


WRITERS = dict(geo=_geo, ply=_ply, vtk=_vtk, json=_json, npz=_npz, obj=_obj, stl=_stl, sdf=_sdf,
               csv=lambda s, i: _table(s, i, ",", False), txt=lambda s, i: _table(s, i, " ", True))


# ------------------------------------------------------------ WHOLE RANGE WRITERS -----------------------------------------------------------

def _xyz(s, frames):
    names, _ = s.columns(frames[0])
    props = "pos:R:3" + (":velo:R:3" if "vx" in names else "") + "".join(f":{a}:R:1" for a in s.extras())
    for i in frames:
        table = s.columns(i)[1]
        yield (f"{len(table)}\nProperties=species:S:1:{props}:radius:R:1 Time={s.cache.times[i]:.6f}\n"
               + _rows("F " + " ".join(["%.6g"] * table.shape[1]) + f" {s.spacing / 2:.6g}\n", table)).encode()


def _usda(s, frames):
    """ points with time samples, one attribute after the other """
    c, n = s.cache, s.cache.count
    yield (f'#usda 1.0\n(\n    defaultPrim = "Fluid"\n    metersPerUnit = 1\n    upAxis = "Y"\n'
           f'    startTimeCode = {frames[0]}\n    endTimeCode = {frames[-1]}\n    timeCodesPerSecond = {s.fps}\n)\n\n'
           f'def Points "Fluid"\n{{\n').encode()

    def vectors(i, values):
        return f"        {i}: [" + _rows("(%.5g, %.5g, %.5g), ", values).rstrip(", ") + "],\n"

    yield b"    point3f[] points.timeSamples = {\n"
    for i in frames:
        yield vectors(i, c.get(i, "position")).encode()
    yield b"    }\n"
    if "velocity" in c.attributes:
        yield b"    vector3f[] velocities.timeSamples = {\n"
        for i in frames:
            yield vectors(i, c.get(i, "velocity")).encode()
        yield b"    }\n"
    yield ('    color3f[] primvars:displayColor = ['
           + _rows("(%.3f, %.3f, %.3f), ", s.colour(frames[0])).rstrip(", ")
           + '] (\n        interpolation = "vertex"\n    )\n').encode()
    yield f'    float[] widths = [{s.spacing:.6g}] (\n        interpolation = "constant"\n    )\n'.encode()
    yield ("    int64[] ids = [" + ", ".join(map(str, range(n))) + "]\n}\n").encode()


def export(source, fmt, frames, path, prefix="particle", detail=1.0, progress=lambda f: None, cancelled=lambda: False,
           method="cubes", smooth=1):
    """
        write frames to path. A single file is written directly, a sequence
        becomes a zip. returns the suggested download name
    """
    if fmt not in FORMATS:
        raise ValueError(f"Unknown export format {fmt}")
    frames = list(frames)
    if not frames:
        raise ValueError("There are no frames in that range")

    if fmt in SINGLE:
        writer = _usda if fmt == "usda" else _xyz
        with open(path, "wb") as f:
            passes = (2 if fmt == "usda" and "velocity" in source.cache.attributes else 1) * len(frames)
            for k, chunk in enumerate(writer(source, frames)):
                if cancelled():
                    raise ExportCancelled
                f.write(chunk)
                progress(min(k / passes, 1.0))
        return f"{prefix}.{fmt}"

    write, ext = WRITERS[fmt], FORMATS[fmt]["ext"]
    if fmt in SHAPED:
        write = lambda s, i: WRITERS[fmt](s, i, detail, method, smooth)
    if len(frames) == 1:
        with open(path, "wb") as f:
            f.write(write(source, frames[0]))
        progress(1.0)
        return f"{prefix}.{frames[0]:04d}.{ext}"

    packed = zipfile.ZIP_STORED if fmt in ("ply", "vtk", "npz") else zipfile.ZIP_DEFLATED
    with zipfile.ZipFile(path, "w", packed, compresslevel=1) as z:
        for k, i in enumerate(frames):
            if cancelled():
                raise ExportCancelled
            z.writestr(f"{prefix}.{i:04d}.{ext}", write(source, i))
            progress((k + 1) / len(frames))
        if fmt == "vtk":
            series = {"file-series-version": "1.0",
                      "files": [dict(name=f"{prefix}.{i:04d}.vtk", time=source.cache.times[i]) for i in frames]}
            z.writestr(f"{prefix}.vtk.series", json.dumps(series, indent=1))
    return f"{prefix}_{fmt}.zip"


def export_folder(source, fmt, frames, folder, prefix="particle", detail=1.0, progress=lambda f: None):
    """ the same export as loose files, for the command line """
    folder.mkdir(parents=True, exist_ok=True)
    if fmt in SINGLE:
        export(source, fmt, frames, folder / f"{prefix}.{fmt}", prefix, detail, progress)
        return
    for k, i in enumerate(frames):
        export(source, fmt, [i], folder / f"{prefix}.{i:04d}.{FORMATS[fmt]['ext']}", prefix, detail)
        progress((k + 1) / len(frames))
