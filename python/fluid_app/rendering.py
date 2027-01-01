"""
    Turns rendered pictures into one file. The viewer draws every frame at full
    quality and sends it here as PNG, so a slow computer makes the render take
    longer but never skips a frame.
"""
import queue
import shutil
import subprocess
import sys
import tempfile
import zipfile

MAX_SIDE = 8192
MAX_PICTURE = 400 * 1024 ** 2
PNG = b"\x89PNG\r\n\x1a\n"
FORMATS = {"mp4": "MP4 video", "png": "PNG pictures (zip)"}
SILENCE = 120                   # seconds without a picture after which the browser is taken to be gone


class RenderError(ValueError):
    pass


def ffmpeg():
    """ path of a video encoder: the one installed with the app, else the system's, else None """
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except (ImportError, RuntimeError):
        return shutil.which("ffmpeg")


def size_of(picture):
    """ width and height of a PNG, or RenderError """
    if picture[:8] != PNG or picture[12:16] != b"IHDR":
        raise RenderError("A rendered picture is damaged")
    return int.from_bytes(picture[16:20], "big"), int.from_bytes(picture[20:24], "big")


class _Zip:
    def __init__(self, path, prefix):
        self.zip, self.prefix, self.count = zipfile.ZipFile(path, "w", zipfile.ZIP_STORED), prefix, 0

    def add(self, picture):
        self.zip.writestr(f"{self.prefix}.{self.count:05d}.png", picture)
        self.count += 1

    def finish(self):
        self.zip.close()

    abort = finish


class _Video:
    def __init__(self, path, fps):
        exe = ffmpeg()
        if not exe:
            raise RenderError("Video needs ffmpeg. Run: pip install imageio-ffmpeg. PNG pictures work without it")
        self.errors = tempfile.TemporaryFile()
        self.process = subprocess.Popen(
            [exe, "-hide_banner", "-loglevel", "error", "-y", "-f", "image2pipe", "-framerate", f"{fps:g}", "-c:v", "png", "-i", "-",
             "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p", "-c:v", "libx264", "-preset", "medium", "-crf", "16",
             "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709", "-movflags", "+faststart", "-f", "mp4", str(path)],
            stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=self.errors,
            creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0)

    def _fail(self):
        self.abort()
        self.errors.seek(0)
        text = self.errors.read().decode(errors="replace").strip().splitlines()
        raise RenderError("The video could not be written" + (f": {text[-1][:200]}" if text else ""))

    def add(self, picture):
        try:
            self.process.stdin.write(picture)
        except OSError:
            self._fail()

    def finish(self):
        try:
            self.process.stdin.close()
        except OSError:
            pass
        if self.process.wait(600):
            self._fail()

    def abort(self):
        self.process.kill()
        self.process.wait()


class Render:
    """ collects `count` pictures, handed over by other threads, into one file """

    def __init__(self, fmt, count, fps, width, height):
        if fmt not in FORMATS:
            raise RenderError("Unknown render format")
        if not (16 <= width <= MAX_SIDE and 16 <= height <= MAX_SIDE):
            raise RenderError(f"Pictures can be 16 to {MAX_SIDE} pixels wide and high")
        if fmt == "mp4" and (width % 2 or height % 2):
            raise RenderError("A video needs an even width and height")
        if fmt == "mp4" and not ffmpeg():
            raise RenderError("Video needs ffmpeg. Run: pip install imageio-ffmpeg. PNG pictures work without it")
        self.format, self.count, self.fps, self.size = fmt, count, fps, (width, height)
        self.next = 0
        self.pictures = queue.Queue(maxsize=3)      # a slow encoder holds the browser back

    def put(self, index, picture, timeout=60):
        if index != self.next:
            raise RenderError("Rendered pictures arrived in the wrong order")
        if size_of(picture) != self.size:
            raise RenderError("A rendered picture has the wrong size")
        try:
            self.pictures.put(picture, timeout=timeout)
        except queue.Full:
            raise RenderError("The render is no longer running") from None
        self.next += 1

    def write(self, path, prefix, progress=lambda f: None, cancelled=lambda: False, silence=SILENCE):
        """ returns False when cancelled """
        out = _Video(path, self.fps) if self.format == "mp4" else _Zip(path, prefix)
        try:
            for i in range(self.count):
                waited = 0.0
                while True:
                    if cancelled():
                        out.abort()
                        return False
                    try:
                        picture = self.pictures.get(timeout=0.25)
                        break
                    except queue.Empty:
                        waited += 0.25
                        if waited >= silence:
                            raise RenderError("The render stopped because the browser sent no more pictures") from None
                out.add(picture)
                progress((i + 1) / self.count)
            out.finish()
            return True
        except BaseException:
            out.abort()
            raise
