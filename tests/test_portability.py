"""No local paths, user or host names, or credentials in the tracked text files.

Everything the project needs must be relative to the repository root, given on the command line, or read from an environment variable
whose name starts with a project prefix. This test keeps it that way: it fails on an absolute path into a home directory or a mounted disk,
a Windows drive path, a `~/` path, a `user@host` login or a hard-coded secret.

A line that has to contain one on purpose can end with `portability: ok`.
"""
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SELF = Path(__file__).resolve()

TEXT_SUFFIXES = {".py", ".sh", ".md", ".toml", ".ps1", ".yml", ".yaml", ".txt", ".cfg", ".ini"}
SKIP_DIRS = {".git", ".venv", "venv", "__pycache__", ".pytest_cache", "data", "results", "node_modules"}

PATTERNS = {
    "absolute path into a home directory": r"(?<![\w$.{}-])/(?:home|Users)/[A-Za-z0-9_.-]+",
    "absolute path on a mounted or shared disk": r"(?<![\w$.{}/-])/(?:mnt|scratch|media|srv)/[A-Za-z0-9_.-]",
    "fixed file in the shared temporary directory": r"(?<![\w$.{}/-])/tmp/[A-Za-z0-9_.-]",
    "Windows drive path": r"\b[A-Za-z]:\\[A-Za-z0-9_.-]",
    "path under ~": r"(?<![\w.])~/[A-Za-z0-9_.-]",
    "login on a host": r"\b(?:ubuntu|root|admin)@[A-Za-z0-9_.-]+",
    "hard-coded secret": r"(?i)\b(?:password|passwd|secret|api[_-]?key|access[_-]?token)\b\s*[:=]\s*['\"]?[A-Za-z0-9/+_.-]{8,}",
}
COMPILED = {k: re.compile(v) for k, v in PATTERNS.items()}


def tracked_text_files():
    try:
        out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True).stdout.decode().split("\0")
        files = [ROOT / f for f in out if f]
    except (OSError, subprocess.CalledProcessError):                      # not a git checkout (an unpacked archive): walk the tree
        files = [p for p in ROOT.rglob("*") if p.is_file() and not (set(p.relative_to(ROOT).parts) & SKIP_DIRS)]
    return [p for p in files if p.suffix in TEXT_SUFFIXES and p.exists() and p.resolve() != SELF]


def findings():
    found = []
    for path in tracked_text_files():
        try:
            lines = path.read_text(encoding="utf-8").splitlines()
        except (UnicodeDecodeError, OSError):
            continue
        for n, line in enumerate(lines, 1):
            if "portability: ok" in line:
                continue
            for label, rx in COMPILED.items():
                m = rx.search(line)
                if m:
                    found.append(f"{path.relative_to(ROOT)}:{n}: {label}: {line.strip()[:90]}")
    return found


def test_no_local_paths_hosts_or_credentials_in_tracked_files():
    found = findings()
    assert not found, "local or private details found:\n  " + "\n  ".join(found)


def test_the_patterns_catch_what_they_are_meant_to_catch():
    bad = {
        "absolute path into a home directory": "cd /home/alice/project",
        "absolute path on a mounted or shared disk": "export DIR=/mnt/shared/data",
        "fixed file in the shared temporary directory": "python x.py > /tmp/out.txt",
        "Windows drive path": r"cd C:\Work\project",
        "path under ~": "cp file ~/bin/",
        "login on a host": "ssh ubuntu@10.0.0.1",
        "hard-coded secret": "API_KEY = 'abcd1234efgh5678'",
    }
    for label, line in bad.items():
        assert COMPILED[label].search(line), (label, line)
    fine = ["data/raw/rice/file.gfa", "${TMPDIR:-/tmp}", '"$HOME/.local/bin"', "http://127.0.0.1:8000/x", "/dev/shm", "results/genome/x.tsv",
            "see docs/GFAIDX.md", "password = prompt()", "token = get_token()"]
    for line in fine:
        assert not any(rx.search(line) for rx in COMPILED.values()), line
