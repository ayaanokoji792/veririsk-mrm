import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import pytest

from mrm.contract import Data, load_json
from mrm.reprice import Book

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="session")
def root():
    return ROOT


@pytest.fixture(scope="session")
def golden():
    return ROOT / "docs/contract/golden"


@pytest.fixture(scope="session")
def data():
    return Data(ROOT / "data/v1")


@pytest.fixture(scope="session")
def book(data):
    return Book(data.market, data.portfolio)


@pytest.fixture(scope="session")
def vectors(golden):
    return load_json(golden / "vectors.json")
