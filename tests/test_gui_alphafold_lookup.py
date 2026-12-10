"""The request to AlphaFold DB, against a server on this computer: no test goes online."""

from __future__ import annotations

import re
import socket
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from threading import Thread

import pytest

from gui import alphafold_lookup
from gui.alphafold_lookup import AlphaFoldLookup
from tests.conftest import wait_for


@pytest.fixture
def server(reference_dir):
    """Answers like AlphaFold DB, which refuses a program that does not say its version."""
    hit = (reference_dir / "alphafold_gfp_summary.json").read_bytes()
    answers = {"/hit": (200, hit), "/broken": (200, b"not json"), "/down": (503, b"")}

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            code, body = answers.get(self.path, (404, b'{"message": "No results found"}'))
            if not re.fullmatch(r"Klados/\d[\w.]*", self.headers.get("User-Agent", "")):
                code, body = 403, b"Forbidden"
            self.send_response(code)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args):
            pass

    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    Thread(target=httpd.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()
    httpd.server_close()


def _answer(monkeypatch, server, checksum):
    """What the search for ``checksum`` gives, which is also the path on the server."""
    monkeypatch.setattr(alphafold_lookup, "summary_url", lambda checksum: f"{server}/{checksum}")
    lookup = AlphaFoldLookup()
    results = []
    lookup.found.connect(results.append)
    lookup.failed.connect(results.append)
    lookup.start(checksum)
    assert wait_for(lambda: results)
    return results[0]


def test_lookup_reads_hit_and_miss(qapp, server, monkeypatch):
    hit = _answer(monkeypatch, server, "hit")
    assert [entry.identifier for entry in hit] == ["AF-P42212-F1", "AF-Q71RY9-F1"]
    assert _answer(monkeypatch, server, "miss") == ()


def test_lookup_reports_answers_it_cannot_use(qapp, server, monkeypatch):
    assert "HTTP 200" in _answer(monkeypatch, server, "broken")
    assert "HTTP 503" in _answer(monkeypatch, server, "down")


def test_lookup_reports_an_unreachable_server(qapp, monkeypatch):
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    reason = _answer(monkeypatch, f"http://127.0.0.1:{port}", "hit")
    assert isinstance(reason, str) and reason


def test_lookup_gives_up_on_a_server_that_does_not_answer(qapp, monkeypatch):
    monkeypatch.setattr(alphafold_lookup, "TIMEOUT_MS", 200)
    with socket.socket() as silent:
        silent.bind(("127.0.0.1", 0))
        silent.listen()
        port = silent.getsockname()[1]
        reason = _answer(monkeypatch, f"http://127.0.0.1:{port}", "hit")
    assert reason == "no answer in time"


def test_abort_drops_the_answer(qapp, server, monkeypatch):
    monkeypatch.setattr(alphafold_lookup, "summary_url", lambda checksum: server + "/hit")
    lookup = AlphaFoldLookup()
    results = []
    lookup.found.connect(results.append)
    lookup.failed.connect(results.append)
    lookup.start("x")
    lookup.abort()
    # Not one long qWait: that would keep the server's thread from answering at all.
    assert not wait_for(lambda: results, 1000)
