"""
    The standalone app: starts the server, shows it in a window of its own and
    quits when that window is closed. The window is Edge or Chrome without tabs
    or address bar. Without either it is a tab of the usual browser.

    Options: --lan and --scripts as for python -m fluid_app, --port, --no-window.
    FLUID_BROWSER_OPTIONS holds extra options for the browser, which the tests use.
"""
import argparse
import asyncio
import json
import os
import shutil
import socket
import subprocess
import sys
import traceback
import urllib.request
import webbrowser
from pathlib import Path

NAME = "Fluid Predictor"
PORT = 47613                # kept the same, because browsers store the last scene and view for each address
GRACE = 6                   # seconds without a page before the app quits, so that a reload does not end it
GRACE_TAB = 45              # the same for a browser tab, which may also be asleep for a while


def data_folder():
    home = Path.home()
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or home / "AppData/Local")
    elif sys.platform == "darwin":
        base = home / "Library/Application Support"
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or home / ".local/share")
    return base / NAME


def find_browser():
    """ a browser that can show a page as a window of its own, or None """
    if sys.platform == "win32":
        roots = [os.environ.get(k) for k in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA")]
        tails = ["Microsoft/Edge/Application/msedge.exe", "Google/Chrome/Application/chrome.exe"]
        places = [Path(r) / t for t in tails for r in roots if r]
    elif sys.platform == "darwin":
        names = ["Google Chrome", "Microsoft Edge", "Brave Browser", "Chromium"]
        places = [root / f"{n}.app/Contents/MacOS/{n}" for n in names for root in (Path("/Applications"), Path.home() / "Applications")]
    else:
        places = [Path(p) for n in ("google-chrome", "chromium", "chromium-browser", "microsoft-edge") if (p := shutil.which(n))]
    return next((p for p in places if p.is_file()), None)


def open_window(url, folder):
    """ returns the process of the window, or None when it is a tab of the usual browser """
    browser = find_browser()
    if browser:
        env = dict(os.environ)
        if getattr(sys, "frozen", False) and env.pop("LD_LIBRARY_PATH", None) and "LD_LIBRARY_PATH_ORIG" in env:
            env["LD_LIBRARY_PATH"] = env.pop("LD_LIBRARY_PATH_ORIG")       # the browser must not load the libraries packed with the app
        try:
            return subprocess.Popen([str(browser), f"--app={url}", f"--user-data-dir={folder / 'window'}", "--window-size=1280,860",
                                     "--no-first-run", "--no-default-browser-check", "--disable-sync",
                                     *os.environ.get("FLUID_BROWSER_OPTIONS", "").split()],
                                    stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env)
        except OSError:
            traceback.print_exc()
    webbrowser.open(url)
    return None


def already_running(port):
    """ whether this app, rather than something else, answers on a port """
    try:
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(f"http://127.0.0.1:{port}/api/meta", timeout=3) as r:
            return json.load(r).get("app") == "fluid_predictor"
    except (OSError, ValueError, AttributeError):
        return False


def listen(host, port):
    s = socket.socket()
    try:
        if sys.platform == "win32":
            s.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        else:
            s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        s.bind((host, port))
        return s
    except OSError:
        s.close()
        raise


def run(options, folder):
    import secrets
    from aiohttp import web
    from .server import make_app

    key = secrets.token_urlsafe(9) if options.lan else None
    host = "0.0.0.0" if options.lan else "127.0.0.1"
    try:
        sock = listen(host, options.port)
    except OSError:
        if already_running(options.port):
            print("already running, opening another window", flush=True)
            if not options.no_window:
                open_window(f"http://localhost:{options.port}/", folder)
            return
        sock = listen(host, 0)
    url = f"http://localhost:{sock.getsockname()[1]}/" + (f"?key={key}" if key else "")
    app = make_app(key, options.scripts, standalone=True)
    window = None

    def leave():
        raise web.GracefulExit

    async def watch():
        nonlocal window
        window = open_window(url, folder)
        seen, empty = False, 0
        while True:
            # counted in turns of this loop, so that time the computer spends asleep does not add up
            await asyncio.sleep(1)
            if app["sockets"]:
                if not seen:
                    print("window connected", flush=True)
                seen, empty = True, 0
            else:
                empty += 1
                if not seen and empty == 15 and window and window.poll() is not None:
                    print("the window did not open, using the usual browser", flush=True)
                    window = None
                    webbrowser.open(url)
            if seen and empty >= (GRACE if window else GRACE_TAB) or empty >= 300:
                print("window closed", flush=True)
                asyncio.get_running_loop().call_soon(leave)
                return

    async def started(_):
        print(f"{NAME} at http://localhost:{sock.getsockname()[1]}/", flush=True)
        if not options.no_window:
            app["watch"] = asyncio.create_task(watch())

    app.on_startup.append(started)
    try:
        web.run_app(app, sock=sock, print=None, shutdown_timeout=2)
    finally:
        if window and window.poll() is None:
            window.terminate()                      # Chrome on a Mac stays open without windows


def complain(text):
    """ there is no terminal to print to """
    if sys.platform == "win32":
        import ctypes
        ctypes.windll.user32.MessageBoxW(None, text, NAME, 0x10)
    elif sys.platform == "darwin":
        subprocess.run(["osascript", "-e", "on run a", "-e", "display alert (item 1 of a) message (item 2 of a)", "-e", "end run", NAME, text], check=False)


def main():
    parser = argparse.ArgumentParser(prog=NAME)
    parser.add_argument("--port", type=int, default=PORT)
    parser.add_argument("--lan", action="store_true", help="allow phones and tablets on the same network")
    parser.add_argument("--scripts", action="store_true", help="with --lan: let the other devices run Python scripts on this computer")
    parser.add_argument("--no-window", action="store_true", help="only run the server")
    options, _ = parser.parse_known_args()          # macOS may add arguments of its own
    folder = data_folder()
    folder.mkdir(parents=True, exist_ok=True)
    if getattr(sys, "frozen", False):
        sys.stdout = sys.stderr = open(folder / "log.txt", "w", encoding="utf-8", errors="replace", buffering=1)
    try:
        run(options, folder)
    except Exception as e:
        traceback.print_exc()
        complain(f"The app could not start.\n\n{type(e).__name__}: {e}\n\nDetails are in {folder / 'log.txt'}")
        sys.exit(1)


if __name__ == "__main__":
    main()
