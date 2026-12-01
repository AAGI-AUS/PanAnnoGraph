import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
TOY = ROOT / "tests" / "fixtures" / "toy"


def _load_generator():
    spec = importlib.util.spec_from_file_location("make_toy_fixture", ROOT / "scripts" / "make_toy_fixture.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["make_toy_fixture"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def gen():
    return _load_generator()


@pytest.fixture(scope="session")
def toy():
    return {"gfa": str(TOY / "toy.gfa"), "gff3": str(TOY / "toy.gff3"), "fa": str(TOY / "toy_ref.fa"), "dir": TOY}
