"""Regression tests for bounded concurrent Ensembl reference acquisition."""

from __future__ import annotations

import io
import json
import logging
import threading
import time
from concurrent.futures import CancelledError
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlsplit

import pandas as pd
import pytest

from data_sources.mavedb.analysis import _reference_downloads as downloads
from data_sources.mavedb.analysis import _ensembl_homology as references
from data_sources.mavedb.analysis._reference_io import write_json


def _payload(gene: str) -> dict:
    return {
        "data": [
            {
                "homologies": [
                    {
                        "taxonomy_level": "Euteleostomi",
                        "target_species": "mus_musculus",
                        "source_species": "homo_sapiens",
                        "type": "ortholog_one2one",
                        "source": {
                            "id": gene,
                            "align_seq": "AA",
                            "perc_pos": 90.0,
                            "perc_id": 80.0,
                        },
                        "target": {
                            "id": f"target-{gene}",
                            "align_seq": "AA",
                            "perc_pos": 90.0,
                            "perc_id": 80.0,
                        },
                    }
                ]
            }
        ]
    }


def _inputs(tmp_path: Path, count: int) -> tuple[Path, pd.DataFrame]:
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "dataset_id\texperiment_id\texperiment_set_id\tidentifier_uniprot\t"
        "organism\tmeta_study\tprimary_analysis\n"
        + "".join(
            f"score-{index}\texperiment-{index}\texperiment-set-{index}\t"
            f"P{index}\tHomo sapiens\tfalse\tmaves\n"
            for index in range(count)
        )
    )
    mapping = pd.DataFrame(
        {
            "From": [f"P{index}" for index in range(count)],
            "To": [f"ENSG{index:011d}" for index in range(count)],
        }
    )
    return metadata, mapping


def test_slow_first_query_keeps_workers_busy_and_preserves_query_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    metadata, mapping = _inputs(tmp_path, 8)
    active = 0
    peak = 0
    later_finished = 0
    mode = "serial"
    started: list[str] = []
    lock = threading.Lock()
    first_started = threading.Event()
    later_requests_finished = threading.Event()
    release_first = threading.Event()

    def slow_cached_json(url: str, cache: Path, **kwargs: object) -> dict:
        nonlocal active, peak, later_finished
        gene = urlsplit(url).path.rsplit("/", 1)[-1]
        with lock:
            active += 1
            peak = max(peak, active)
            started.append(gene)
        try:
            if mode == "parallel" and int(gene[-1]) == 0:
                first_started.set()
                if not release_first.wait(timeout=2):
                    raise TimeoutError("test did not release the first response")
            elif mode == "parallel":
                with lock:
                    later_finished += 1
                    if later_finished == 7:
                        later_requests_finished.set()
            return _payload(gene)
        finally:
            with lock:
                active -= 1

    monkeypatch.setattr(references, "cached_json", slow_cached_json)
    serial_destination = tmp_path / "serial.tsv"
    parallel_destination = tmp_path / "parallel.tsv"
    references.generate_homology(
        metadata,
        mapping,
        tmp_path / "cache",
        serial_destination,
        interval=0,
        workers=1,
    )
    with lock:
        started.clear()
    mode = "parallel"
    errors: list[Exception] = []

    def generate_parallel() -> None:
        try:
            references.generate_homology(
                metadata,
                mapping,
                tmp_path / "cache",
                parallel_destination,
                interval=0,
                workers=4,
            )
        except Exception as exc:
            errors.append(exc)

    thread = threading.Thread(target=generate_parallel)
    thread.start()
    try:
        assert first_started.wait(timeout=1)
        assert later_requests_finished.wait(timeout=1)
        time.sleep(0.05)
        with lock:
            assert (
                len(started) == 8
            ), "a slow early query must not prevent later queries starting"
    finally:
        release_first.set()
        thread.join(timeout=2)

    assert 1 < peak <= 4, "uncached homology requests should overlap within the bound"
    assert not thread.is_alive()
    assert not errors
    assert parallel_destination.read_bytes() == serial_destination.read_bytes()
    rows = pd.read_csv(parallel_destination, sep="\t")
    assert rows["source_id"].tolist() == [f"ENSG{index:011d}" for index in range(8)]


def test_fatal_query_cancels_waiting_workers_and_preserves_cached_response(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    metadata, mapping = _inputs(tmp_path, 3)
    cache = tmp_path / "cache"
    response_cached = threading.Event()
    first_worker_started = threading.Event()
    cancellation_seen = threading.Event()

    def cached_json(url: str, cache_dir: Path, **kwargs: object) -> dict:
        gene = urlsplit(url).path.rsplit("/", 1)[-1]
        cancel_event = kwargs["cancellation_event"]
        if gene.endswith("00000000000"):
            first_worker_started.set()
            if cancel_event.wait(timeout=1):
                cancellation_seen.set()
                raise CancelledError()
            raise TimeoutError("fatal query did not cancel the first worker")
        if gene.endswith("00000000001"):
            write_json(
                downloads.json_cache_path(cache_dir, url),
                {"url": url, "payload": _payload(gene)},
            )
            response_cached.set()
            return _payload(gene)
        assert first_worker_started.wait(timeout=1)
        assert response_cached.wait(timeout=1)
        raise ValueError("fatal query failure")

    monkeypatch.setattr(references, "cached_json", cached_json)

    with pytest.raises(ValueError, match="fatal query failure"):
        references.generate_homology(
            metadata,
            mapping,
            cache,
            tmp_path / "failed.tsv",
            interval=0,
            workers=3,
        )

    cached_url = references._ensembl_url(
        "https://rest.ensembl.org", "homo_sapiens", "ENSG00000000001"
    )
    assert downloads.json_cache_path(cache, cached_url).is_file()
    assert cancellation_seen.is_set()


def test_generate_homology_logs_heartbeat_while_requests_wait(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    metadata, mapping = _inputs(tmp_path, 1)
    monkeypatch.setattr(references, "PROGRESS_INTERVAL_SECONDS", 0.01)
    request_started = threading.Event()
    release_request = threading.Event()
    heartbeat_seen = threading.Event()
    errors: list[Exception] = []

    class HeartbeatHandler(logging.Handler):
        def emit(self, record: logging.LogRecord) -> None:
            if "0/1 complete (0 cache hits, 1 in flight" in record.getMessage():
                heartbeat_seen.set()

    handler = HeartbeatHandler()
    logger = references.LOGGER
    old_level = logger.level
    logger.setLevel(logging.INFO)
    logger.addHandler(handler)

    def slow_cached_json(url: str, cache: Path, **kwargs: object) -> dict:
        request_started.set()
        if not release_request.wait(timeout=1):
            raise TimeoutError("test did not release the request")
        return _payload(urlsplit(url).path.rsplit("/", 1)[-1])

    monkeypatch.setattr(references, "cached_json", slow_cached_json)

    def generate() -> None:
        try:
            references.generate_homology(
                metadata,
                mapping,
                tmp_path / "cache",
                tmp_path / "homology.tsv",
                interval=0,
                workers=1,
            )
        except Exception as exc:
            errors.append(exc)

    thread = threading.Thread(target=generate)
    try:
        thread.start()
        assert request_started.wait(timeout=1)
        assert heartbeat_seen.wait(timeout=1)
    finally:
        release_request.set()
        thread.join(timeout=2)
        logger.removeHandler(handler)
        logger.setLevel(old_level)

    assert not thread.is_alive()
    assert not errors


@pytest.mark.parametrize("allow_partial", [False, True])
@pytest.mark.parametrize("failure_kind", ["server", "timeout"])
def test_exhausted_server_error_finishes_other_genes_and_resumes_only_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    allow_partial: bool,
    failure_kind: str,
) -> None:
    metadata, mapping = _inputs(tmp_path, 8)
    cache = tmp_path / "cache"
    output = tmp_path / "homology.tsv"
    failing_gene = "ENSG00000000001"
    unhealthy = True
    requested: list[str] = []
    lock = threading.Lock()

    def response(request, timeout):
        gene = urlsplit(request.full_url).path.rsplit("/", 1)[-1]
        with lock:
            requested.append(gene)
        if unhealthy and gene == failing_gene:
            if failure_kind == "timeout":
                raise TimeoutError("The read operation timed out")
            raise HTTPError(request.full_url, 500, "provider failure", {}, None)
        return io.BytesIO(json.dumps(_payload(gene)).encode())

    monkeypatch.setattr(downloads, "urlopen", response)
    options = dict(interval=0, retries=0, workers=3)
    if allow_partial:
        initial_result = references.generate_homology(
            metadata,
            mapping,
            cache,
            output,
            allow_incomplete=True,
            **options,
        )
        assert initial_result["complete"] is False
        assert initial_result["rows"] == 7
    else:
        with pytest.raises(references.HomologyFetchError):
            references.generate_homology(metadata, mapping, cache, output, **options)
    assert len(requested) == 8
    assert len(list((cache / "ensembl").glob("*.json"))) == 7
    report = json.loads((cache / "homology_failures.json").read_text())
    assert len(report["failed"]) == 1
    assert report["failed"][0]["gene"] == failing_gene
    assert report["failed"][0]["http_status"] == (
        500 if failure_kind == "server" else None
    )
    assert failing_gene in report["failed"][0]["url"]
    unhealthy = False
    requested.clear()
    resumed = references.generate_homology(metadata, mapping, cache, output, **options)
    assert requested == [failing_gene]
    assert resumed["complete"] is True
    table = pd.read_csv(output, sep="\t")
    assert table.source_id.tolist() == [f"ENSG{index:011d}" for index in range(8)]
    assert json.loads((cache / "homology_failures.json").read_text())["failed"] == []


def test_incomplete_option_rejects_when_every_request_failed(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    metadata, mapping = _inputs(tmp_path, 3)

    def unavailable(request, timeout):
        raise HTTPError(request.full_url, 500, "provider unavailable", {}, None)

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    output, cache = tmp_path / "homology.tsv", tmp_path / "cache"
    with pytest.raises(ValueError, match="Every Ensembl query was unavailable"):
        references.generate_homology(
            metadata,
            mapping,
            cache,
            output,
            interval=0,
            retries=0,
            allow_incomplete=True,
        )
    assert (
        len(json.loads((cache / "homology_failures.json").read_text())["failed"]) == 3
    )
