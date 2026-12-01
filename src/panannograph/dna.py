"""Small DNA helpers."""
from __future__ import annotations

_COMP = str.maketrans("ACGTacgtNnRYKMBDHVrykmbdhv", "TGCAtgcaNnYRMKVHDByrmkvhdb")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]
