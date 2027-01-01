import json
import threading
from types import SimpleNamespace

import pytest

from fluid_app import desktop


def test_a_second_start_reuses_the_first(tmp_path, monkeypatch, unused_tcp_port):
    opened = []
    monkeypatch.setattr(desktop, "open_window", lambda url, folder: opened.append(url))
    from aiohttp import web
    monkeypatch.setattr(web, "run_app", lambda app, sock, print: pytest.fail("started twice"))
    options = SimpleNamespace(port=unused_tcp_port, lan=False, scripts=False, no_window=False)

    import http.server

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200)
            self.end_headers()
            self.wfile.write(json.dumps(dict(app="fluid_predictor")).encode())

        def log_message(self, *_):
            pass
    server = http.server.HTTPServer(("127.0.0.1", unused_tcp_port), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        desktop.run(options, tmp_path)
        assert opened == [f"http://localhost:{unused_tcp_port}/"]
    finally:
        server.shutdown()
        server.server_close()
    assert not desktop.already_running(unused_tcp_port)


def test_a_taken_port_is_avoided(unused_tcp_port):
    first = desktop.listen("127.0.0.1", unused_tcp_port)
    first.listen()
    with pytest.raises(OSError):
        desktop.listen("127.0.0.1", unused_tcp_port)
    first.close()
