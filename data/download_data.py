#!/usr/bin/env python3
"""Download files from a Dataverse dataset (default: the GrAnnoT rice data on DataSuds).

Standard library only (Python 3.8+). Features:
  * lists the dataset's files (name, size, checksum) before downloading anything
  * resumes interrupted downloads (HTTP Range) and verifies the checksum
  * refuses to start if the disk is too small, or if the total is large and --yes is missing
  * writes MANIFEST.tsv next to the data (name, bytes, checksum, remote id, date)

Examples
  python3 data/download_data.py --list
  python3 data/download_data.py --profile rice --dry-run
  python3 data/download_data.py --profile rice --yes
  python3 data/download_data.py --files nb_allFeatures.gff3 --outdir data/raw/rice

STATUS: `--list` has been run against dataverse.ird.fr (the file list parsed correctly). Downloads
are tested against a local mock server; the first real download is still to be confirmed.
"""
from __future__ import annotations

import argparse
import difflib
import fnmatch
import hashlib
import http.client
import json
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

DEFAULT_BASE = "https://dataverse.ird.fr"
DEFAULT_DOI = "doi:10.23708/DO1RTF"
LARGE_BYTES = 1 << 30  # ask for --yes above 1 GiB
BACKOFF_BASE = 2  # seconds ** attempt between retries (tests set 0)

# Profiles name files by basename or glob (matched on name or on folder/name). Names come from the real
# `--list` output of doi:10.23708/DO1RTF. Anything not found is reported with close matches.
PROFILES: dict[str, dict] = {
    "rice": {
        "help": "Rice graph with walks, GFF3 annotation, Nipponbare FASTA, small reference-path files (about 4.5 GiB)",
        "patterns": ["RiceGraph_MGC.gfa", "nb_allFeatures.gff3", "IRGSP_nipponbare.fasta", "IRGSP_nipponbare.genome",
                     "refpath_odgi", "refpath_vg", "ReadMe.txt", "readme_data.txt"],
    },
    "rice-paths": {
        "help": "Same graph with P lines instead of W lines (4.3 GiB)",
        "patterns": ["RiceGraph_MGC_paths.gfa"],
    },
    "azucena": {
        "help": "Azucena genome FASTA (368 MiB), to check genes transferred to Azucena",
        "patterns": ["AzucenaRS1.fna"],
    },
}


@dataclass
class RemoteFile:
    id: int
    name: str
    directory: str
    size: int
    checksum_type: str
    checksum: str

    @property
    def path(self) -> str:
        return f"{self.directory}/{self.name}" if self.directory else self.name


# ----------------------------------------------------------------------------- API


def _get_json(url: str, timeout: int = 60) -> dict:
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def parse_file_entries(payload: dict) -> list[RemoteFile]:
    """Accept both layouts the native API can return."""
    data = payload.get("data", payload)
    if isinstance(data, dict):
        entries = data.get("latestVersion", {}).get("files", data.get("files", []))
    else:
        entries = data  # /versions/:latest/files returns a plain list
    out = []
    for e in entries:
        df = e.get("dataFile", e)
        name = df.get("filename") or e.get("label")
        if not name or "id" not in df:
            continue
        cs = df.get("checksum") or {}
        ctype = (cs.get("type") or ("MD5" if df.get("md5") else "")).upper()
        cval = cs.get("value") or df.get("md5") or ""
        size = df.get("filesize", df.get("fileSize", 0)) or 0
        out.append(RemoteFile(int(df["id"]), name, e.get("directoryLabel", "") or "", int(size), ctype, cval))
    return out


def list_files(base: str, doi: str) -> list[RemoteFile]:
    q = urllib.parse.quote(doi, safe=":/")
    urls = [
        f"{base}/api/datasets/:persistentId/?persistentId={q}",
        f"{base}/api/datasets/:persistentId/versions/:latest/files?persistentId={q}&limit=1000",
    ]
    last_err: Exception | None = None
    for url in urls:
        try:
            files = parse_file_entries(_get_json(url))
            if files:
                return files
        except (urllib.error.URLError, json.JSONDecodeError, KeyError, ValueError) as e:
            last_err = e
    raise SystemExit(
        f"Could not list files for {doi} at {base}: {last_err or 'empty file list'}\n"
        "Check the DOI, your network, and that the dataset is public."
    )


# ------------------------------------------------------------------------ selecting


def select(files: list[RemoteFile], patterns: list[str]) -> tuple[list[RemoteFile], list[str]]:
    chosen: dict[int, RemoteFile] = {}
    missing = []
    for pat in patterns:
        hits = [f for f in files if fnmatch.fnmatchcase(f.name, pat) or fnmatch.fnmatchcase(f.path, pat)]
        if not hits:
            missing.append(pat)
        for f in hits:
            chosen[f.id] = f
    return list(chosen.values()), missing


def suggest(pattern: str, files: list[RemoteFile]) -> list[str]:
    return difflib.get_close_matches(pattern, [f.name for f in files], n=3, cutoff=0.5)


def human(n: int) -> str:
    x = float(n)
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if x < 1024 or unit == "TiB":
            return f"{x:.1f} {unit}" if unit != "B" else f"{int(x)} B"
        x /= 1024
    return str(n)


# ---------------------------------------------------------------------- downloading


def file_hash(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_ALGOS = {"MD5": "md5", "SHA-1": "sha1", "SHA1": "sha1", "SHA-256": "sha256", "SHA256": "sha256"}


def checksum_ok(path: Path, rf: RemoteFile) -> bool | None:
    """True/False, or None if the server gave no usable checksum."""
    algo = _ALGOS.get(rf.checksum_type)
    if not algo or not rf.checksum:
        return None
    return file_hash(path, algo).lower() == rf.checksum.lower()


def download_one(base: str, rf: RemoteFile, dest: Path, retries: int = 5, quiet: bool = False) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.exists() and (rf.size == 0 or dest.stat().st_size == rf.size):
        ok = checksum_ok(dest, rf)
        if ok is not False:
            print(f"  already present: {dest.name}" + ("" if ok else " (no checksum to verify)"))
            return
        print(f"  {dest.name}: checksum differs from the server; downloading again")
        dest.unlink()

    part = dest.with_name(dest.name + ".part")
    url = f"{base}/api/access/datafile/{rf.id}"
    last_err: Exception | None = None

    for attempt in range(1, retries + 1):
        have = part.stat().st_size if part.exists() else 0
        if rf.size and have == rf.size:
            break
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as r:
                if have and r.status == 200:  # server ignored Range; start over
                    have = 0
                mode = "ab" if have else "wb"
                t0, got = time.time(), have
                with open(part, mode) as out:
                    for chunk in iter(lambda: r.read(1 << 20), b""):
                        out.write(chunk)
                        got += len(chunk)
                        if not quiet and rf.size and sys.stderr.isatty():
                            rate = (got - have) / max(time.time() - t0, 1e-6)
                            sys.stderr.write(f"\r  {dest.name}: {got / rf.size:6.1%}  {human(int(rate))}/s ")
                if not quiet and sys.stderr.isatty():
                    sys.stderr.write("\n")
            # A dropped connection can end the stream quietly, so check the size ourselves.
            if rf.size and part.stat().st_size < rf.size:
                raise ConnectionError(f"stream ended early at {part.stat().st_size} of {rf.size} bytes")
            last_err = None
            break
        except (urllib.error.URLError, ConnectionError, TimeoutError, http.client.HTTPException) as e:
            last_err = e
            wait = min(BACKOFF_BASE ** attempt, 30)
            print(f"  attempt {attempt}/{retries} failed ({e}); retrying in {wait}s", file=sys.stderr)
            time.sleep(wait)

    if last_err is not None:
        raise SystemExit(f"Giving up on {rf.name}: {last_err}. Re-run the same command to resume.")

    size = part.stat().st_size
    if rf.size and size != rf.size:
        raise SystemExit(f"{rf.name}: got {size} bytes, expected {rf.size}. Re-run to resume (the .part file is kept).")
    ok = checksum_ok(part, rf)
    if ok is False:
        part.unlink()
        raise SystemExit(f"{rf.name}: checksum mismatch; the partial file was deleted. Re-run to start again.")
    part.replace(dest)
    print(f"  downloaded: {dest.name} ({human(size)}) checksum " + ("OK" if ok else "not checked"))


def write_manifest(outdir: Path, rows: list[tuple[RemoteFile, Path]]) -> None:
    manifest = outdir / "MANIFEST.tsv"
    existing: dict[str, str] = {}
    if manifest.exists():
        for line in manifest.read_text().splitlines()[1:]:
            existing[line.split("\t", 1)[0]] = line
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for rf, dest in rows:
        rel = str(dest.relative_to(outdir))
        existing[rel] = "\t".join(
            [rel, str(dest.stat().st_size), rf.checksum_type or "-", rf.checksum or "-", str(rf.id), now]
        )
    header = "file\tbytes\tchecksum_type\tchecksum\tremote_id\tdownloaded_utc"
    manifest.write_text(header + "\n" + "\n".join(existing[k] for k in sorted(existing)) + "\n")


# ------------------------------------------------------------------------------ CLI


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--base-url", default=DEFAULT_BASE)
    p.add_argument("--doi", default=DEFAULT_DOI, help=f"default {DEFAULT_DOI}")
    p.add_argument("--list", action="store_true", help="list the dataset's files and exit")
    p.add_argument("--profile", action="append", default=[], choices=sorted(PROFILES), help="named file set (repeatable)")
    p.add_argument("--files", nargs="*", default=[], metavar="NAME_OR_GLOB", help="exact names or globs")
    p.add_argument("--outdir", default="data/raw/rice", help="default data/raw/rice")
    p.add_argument("--keep-dirs", action="store_true", help="keep the dataset's folder structure")
    p.add_argument("--dry-run", action="store_true", help="show the plan, download nothing")
    p.add_argument("--yes", action="store_true", help="do not ask before large downloads")
    return p


def print_table(files: list[RemoteFile]) -> None:
    w = max((len(f.path) for f in files), default=10)
    print(f"{'file'.ljust(w)}  {'size':>10}  {'bytes':>14}  checksum")
    for f in sorted(files, key=lambda x: x.path):
        cs = f"{f.checksum_type}:{f.checksum[:12]}…" if f.checksum else "-"
        print(f"{f.path.ljust(w)}  {human(f.size):>10}  {f.size:>14}  {cs}")


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    base = args.base_url.rstrip("/")
    files = list_files(base, args.doi)

    if args.list and not (args.profile or args.files):
        print_table(files)
        print(f"\n{len(files)} files, {human(sum(f.size for f in files))} total")
        return 0

    patterns = list(args.files)
    for prof in args.profile:
        patterns += PROFILES[prof]["patterns"]
    if not patterns:
        print("Nothing selected. Use --list, --profile or --files.", file=sys.stderr)
        return 2

    chosen, missing = select(files, patterns)
    for m in missing:
        hint = suggest(m, files)
        print(f"NOT FOUND: {m}" + (f"   (closest: {', '.join(hint)})" if hint else ""), file=sys.stderr)
    if not chosen:
        return 1

    outdir = Path(args.outdir)
    dests: dict[str, tuple[RemoteFile, Path]] = {}
    for rf in chosen:
        rel = rf.path if args.keep_dirs else rf.name
        if rel in dests:
            raise SystemExit(f"Two files would be saved as '{rel}'. Re-run with --keep-dirs.")
        dests[rel] = (rf, outdir / rel)

    todo = [(rf, d) for rf, d in dests.values() if not d.exists() or (rf.size and d.stat().st_size != rf.size)]
    need = sum(rf.size for rf, _ in todo)
    print(f"Plan: {len(chosen)} file(s), {human(sum(r.size for r, _ in dests.values()))} total, "
          f"{human(need)} still to download -> {outdir}")
    print_table(chosen)
    if args.dry_run:
        return 0

    outdir.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(outdir).free
    if need * 1.05 > free:
        raise SystemExit(f"Not enough disk space in {outdir}: need about {human(int(need * 1.05))}, free {human(free)}.")
    if need > LARGE_BYTES and not args.yes:
        if sys.stdin.isatty():
            if input(f"Download {human(need)}? [y/N] ").strip().lower() != "y":
                return 1
        else:
            raise SystemExit(f"{human(need)} to download. Re-run with --yes to confirm.")

    for rf, dest in dests.values():
        print(f"{rf.path}")
        download_one(base, rf, dest)
    write_manifest(outdir, list(dests.values()))
    print(f"Done. Manifest: {outdir / 'MANIFEST.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
