"""Shared reference output publication is transactional across managed files."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from data_sources.mavedb.analysis import _reference_io as io


def test_managed_publication_removes_stale_files_and_preserves_unrelated(tmp_path):
    staged, output = tmp_path / "staged", tmp_path / "out"
    staged.mkdir()
    output.mkdir()
    (staged / "data.tsv").write_text("new")
    (staged / "manifest.json").write_text("{}")
    (output / "stale.tsv").write_text("old")
    (output / "notes.txt").write_text("keep")
    io.publish_tables(
        staged,
        output,
        manifest="manifest.json",
        managed={Path("data.tsv"), Path("stale.tsv")},
    )
    assert (output / "data.tsv").read_text() == "new"
    assert not (output / "stale.tsv").exists()
    assert (output / "notes.txt").read_text() == "keep"


def test_publication_error_restores_nested_files_and_manifest(tmp_path, monkeypatch):
    staged, output = tmp_path / "staged", tmp_path / "out"
    for root in (staged, output):
        (root / "figures").mkdir(parents=True)
        (root / "figures/plot.png").write_bytes(b"new" if root == staged else b"old")
        (root / "manifest.json").write_text("new" if root == staged else "old")
    replace = io.os.replace

    def fail_manifest(source, destination):
        if Path(source) == staged / "manifest.json":
            raise OSError("injected")
        replace(source, destination)

    monkeypatch.setattr(io.os, "replace", fail_manifest)
    with pytest.raises(OSError, match="injected"):
        io.publish_tables(staged, output, manifest="manifest.json")
    assert (output / "figures/plot.png").read_bytes() == b"old"
    assert (output / "manifest.json").read_text() == "old"


def test_invalid_json_write_leaves_previous_file(tmp_path):
    path = tmp_path / "manifest.json"
    path.write_text("previous")
    with pytest.raises(ValueError):
        io.write_json(path, {"bad": float("nan")})
    assert path.read_text() == "previous"
    assert list(tmp_path.iterdir()) == [path]


def test_streaming_file_record(tmp_path):
    path = tmp_path / "input"
    content = b"source" * 200000
    path.write_bytes(content)
    record = io.file_record(path)
    assert record == {
        "path": str(path.resolve()),
        "bytes": len(content),
        "sha256": hashlib.sha256(content).hexdigest(),
    }


def test_source_identity_rejects_same_size_drift(tmp_path):
    path = tmp_path / "source"
    path.write_bytes(b"original")
    record = io.file_record(path)
    assert io.verify_file(record) == path
    path.write_bytes(b"modified")
    with pytest.raises(ValueError, match="Source file changed"):
        io.verify_file(record)


def test_missing_source_identity_reports_its_path(tmp_path):
    path = tmp_path / "source"
    path.write_bytes(b"original")
    record = io.file_record(path)
    path.unlink()
    with pytest.raises(FileNotFoundError, match="source"):
        io.verify_file(record)
