"""Shared fixtures for MaveDB component tests."""

from pathlib import Path

import pytest

from data_sources.mavedb.tests.fixtures.source_references import make_source_inputs


@pytest.fixture
def inputs(tmp_path: Path) -> dict[str, Path]:
    return make_source_inputs(tmp_path)
