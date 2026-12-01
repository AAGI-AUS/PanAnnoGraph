"""Minimal FASTA reader: one named sequence, streamed."""
from __future__ import annotations


def read_fasta_sequence(path: str, seqid: str) -> str | None:
    """Sequence whose header's first word equals `seqid`, or None if absent."""
    chunks: list[str] = []
    on = False
    with open(path, "r", buffering=1 << 20) as fh:
        for line in fh:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == seqid if len(line) > 1 and line[1:].split() else False
            elif on:
                chunks.append(line.strip())
    return "".join(chunks) if (on or chunks) else None


def fasta_names(path: str, limit: int = 100) -> list[str]:
    out = []
    with open(path, "r", buffering=1 << 20) as fh:
        for line in fh:
            if line.startswith(">"):
                w = line[1:].split()
                out.append(w[0] if w else "")
                if len(out) >= limit:
                    break
    return out
