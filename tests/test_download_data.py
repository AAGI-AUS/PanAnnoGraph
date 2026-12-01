"""Tests for data/download_data.py against a local mock of the Dataverse native API.

These prove the script's logic (listing, globbing, resume, checksums, guards). They do NOT prove
the JSON layout matches dataverse.ird.fr; that is checked by running `--list` on the real server.
"""
import hashlib
import importlib.util
import json
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "data" / "download_data.py"
spec = importlib.util.spec_from_file_location("download_data", SCRIPT)
dd = importlib.util.module_from_spec(spec)
sys.modules["download_data"] = dd  # dataclasses needs this
spec.loader.exec_module(dd)

FILES = {
    1: ("RiceGraph_MGC.gfa", "rice", b"H\tVN:Z:1.1\n" + b"S\t1\tACGT\n" * 5000),
    2: ("nb_allFeatures.gff3", "rice/annotation_files", b"##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n"),
    3: ("SmallGraph.gfa", "extra", b"H\tVN:Z:1.1\nS\t1\tAC\n"),
}


def md5(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


class Mock(BaseHTTPRequestHandler):
    corrupt_ids: set = set()
    drop_after: dict = {}  # id -> bytes to send before cutting the connection (once)
    list_style = "dataset"

    def log_message(self, *a):  # silence
        pass

    def do_GET(self):
        if self.path.startswith("/api/datasets/:persistentId/versions/"):
            return self._json({"status": "OK", "data": [self._entry(i) for i in FILES]})
        if self.path.startswith("/api/datasets/:persistentId/"):
            if Mock.list_style == "versions-only":
                self.send_response(404)
                self.end_headers()
                return
            return self._json({"status": "OK", "data": {"latestVersion": {"files": [self._entry(i) for i in FILES]}}})
        if self.path.startswith("/api/access/datafile/"):
            return self._file(int(self.path.rsplit("/", 1)[1]))
        self.send_response(404)
        self.end_headers()

    def _entry(self, i):
        name, d, body = FILES[i]
        e = {"label": name, "dataFile": {"id": i, "filename": name, "filesize": len(body),
                                          "checksum": {"type": "MD5", "value": md5(body)}}}
        if d:
            e["directoryLabel"] = d
        return e

    def _json(self, obj):
        raw = json.dumps(obj).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def _file(self, i):
        body = FILES[i][2]
        if i in Mock.corrupt_ids:
            body = b"X" * len(body)
        start = 0
        rng = self.headers.get("Range")
        if rng:
            start = int(rng.split("=")[1].split("-")[0])
        data = body[start:]
        self.send_response(206 if rng else 200)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        cut = Mock.drop_after.pop(i, None)
        if cut is not None:
            self.wfile.write(data[:cut])
            self.wfile.flush()
            self.connection.close()  # simulate a dropped connection
            return
        self.wfile.write(data)


@pytest.fixture()
def server():
    Mock.corrupt_ids, Mock.drop_after, Mock.list_style = set(), {}, "dataset"
    srv = ThreadingHTTPServer(("127.0.0.1", 0), Mock)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{srv.server_address[1]}"
    srv.shutdown()


def run(server, tmp_path, *extra):
    return dd.main(["--base-url", server, "--outdir", str(tmp_path / "out"), *extra])


def test_list_parses_files(server):
    files = dd.list_files(server, dd.DEFAULT_DOI)
    assert {f.name for f in files} == {"RiceGraph_MGC.gfa", "nb_allFeatures.gff3", "SmallGraph.gfa"}
    gff = next(f for f in files if f.name.endswith("gff3"))
    assert gff.directory == "rice/annotation_files" and gff.path == "rice/annotation_files/nb_allFeatures.gff3" and gff.checksum_type == "MD5"


def test_listing_falls_back_to_versions_endpoint(server):
    Mock.list_style = "versions-only"
    assert len(dd.list_files(server, dd.DEFAULT_DOI)) == 3


def test_download_profile_and_manifest(server, tmp_path, capsys):
    # the mock has no IRGSP_nipponbare.fasta: it must be reported, the rest still downloaded
    assert run(server, tmp_path, "--profile", "rice") == 0
    assert "NOT FOUND: IRGSP_nipponbare.fasta" in capsys.readouterr().err
    out = tmp_path / "out"
    assert (out / "RiceGraph_MGC.gfa").read_bytes() == FILES[1][2]
    assert (out / "nb_allFeatures.gff3").read_bytes() == FILES[2][2]  # saved flat by default
    rows = (out / "MANIFEST.tsv").read_text().splitlines()
    assert rows[0].startswith("file\tbytes") and len(rows) == 3
    assert not list(out.glob("*.part"))


def test_missing_name_reports_closest(server, tmp_path, capsys):
    rc = run(server, tmp_path, "--files", "RiceGraph_MGC.gff")
    assert rc == 1
    err = capsys.readouterr().err
    assert "NOT FOUND: RiceGraph_MGC.gff" in err and "RiceGraph_MGC.gfa" in err


def test_glob_on_folder(server, tmp_path):
    assert run(server, tmp_path, "--files", "extra/*") == 0
    assert [p.name for p in (tmp_path / "out").glob("*.gfa")] == ["SmallGraph.gfa"]


def test_resume_after_dropped_connection(server, tmp_path, monkeypatch):
    monkeypatch.setattr(dd, "BACKOFF_BASE", 0)
    Mock.drop_after[1] = 1000  # cut after 1000 bytes
    assert run(server, tmp_path, "--files", "RiceGraph_MGC.gfa") == 0
    assert (tmp_path / "out" / "RiceGraph_MGC.gfa").read_bytes() == FILES[1][2]


def test_checksum_mismatch_deletes_partial(server, tmp_path):
    Mock.corrupt_ids.add(3)
    with pytest.raises(SystemExit, match="checksum mismatch"):
        run(server, tmp_path, "--files", "SmallGraph.gfa")
    out = tmp_path / "out"
    assert not (out / "SmallGraph.gfa").exists() and not list(out.glob("*.part"))


def test_second_run_skips_existing(server, tmp_path, capsys):
    run(server, tmp_path, "--files", "SmallGraph.gfa")
    run(server, tmp_path, "--files", "SmallGraph.gfa")
    assert "already present" in capsys.readouterr().out


def test_dry_run_downloads_nothing(server, tmp_path):
    assert run(server, tmp_path, "--files", "*.gfa", "--dry-run") == 0
    assert not (tmp_path / "out").exists()


def test_disk_guard(server, tmp_path, monkeypatch):
    import collections
    usage = collections.namedtuple("usage", "total used free")
    monkeypatch.setattr(dd.shutil, "disk_usage", lambda p: usage(10, 10, 10))
    with pytest.raises(SystemExit, match="Not enough disk space"):
        run(server, tmp_path, "--files", "RiceGraph_MGC.gfa")


def test_large_download_needs_yes(server, tmp_path, monkeypatch):
    monkeypatch.setattr(dd, "LARGE_BYTES", 100)
    monkeypatch.setattr(dd.sys.stdin, "isatty", lambda: False)
    with pytest.raises(SystemExit, match="--yes"):
        run(server, tmp_path, "--files", "RiceGraph_MGC.gfa")
    assert run(server, tmp_path, "--files", "RiceGraph_MGC.gfa", "--yes") == 0


def test_name_collision_needs_keep_dirs(server, tmp_path, monkeypatch):
    monkeypatch.setitem(FILES, 4, ("nb_allFeatures.gff3", "other", b"x"))
    with pytest.raises(SystemExit, match="--keep-dirs"):
        run(server, tmp_path, "--files", "nb_allFeatures.gff3")
    assert run(server, tmp_path, "--files", "nb_allFeatures.gff3", "--keep-dirs") == 0
    assert (tmp_path / "out" / "rice" / "annotation_files" / "nb_allFeatures.gff3").exists()
