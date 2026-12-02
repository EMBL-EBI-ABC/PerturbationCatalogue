"""Independently exercise HTTP scheduling without real network waits."""

from __future__ import annotations

import io
from concurrent.futures import CancelledError
from datetime import datetime, timezone
from pathlib import Path
from threading import Event
from urllib.error import HTTPError, URLError

import pytest

from data_sources.mavedb.analysis import _reference_downloads as downloads
from data_sources.mavedb.analysis._reference_io import write_json


class Clock:
    def __init__(self) -> None:
        self.now = 100.0

    def monotonic(self) -> float:
        return self.now

    def sleep(self, seconds: float) -> None:
        self.now += seconds


@pytest.fixture
def clock(monkeypatch: pytest.MonkeyPatch) -> Clock:
    instance = Clock()
    monkeypatch.setattr(downloads.time, "monotonic", instance.monotonic)
    monkeypatch.setattr(downloads.time, "sleep", instance.sleep)
    return instance


@pytest.mark.parametrize("interval", [-1, float("nan"), float("inf")])
def test_limiter_rejects_invalid_intervals(interval: float) -> None:
    with pytest.raises(ValueError, match="finite and nonnegative"):
        downloads.RequestRateLimiter(interval)


@pytest.mark.parametrize(
    "value,expected",
    [("40.25", 40.25), ("0.375", 0.375), ("nan", 8), ("inf", 8), ("invalid", 8)],
)
def test_retry_after_is_uncapped_and_invalid_values_use_backoff(
    value: str, expected: float
) -> None:
    error = HTTPError(
        "https://example.test/", 429, "slow down", {"Retry-After": value}, None
    )
    assert downloads._retry_delay(error, 3) == expected


def test_retry_after_accepts_http_date(monkeypatch: pytest.MonkeyPatch) -> None:
    class FixedDatetime(datetime):
        @classmethod
        def now(cls, tz=None):
            return datetime(2026, 10, 30, 12, 0, 0, tzinfo=timezone.utc)

    monkeypatch.setattr(downloads, "datetime", FixedDatetime)
    error = HTTPError(
        "https://example.test/",
        429,
        "slow down",
        {"Retry-After": "Fri, 30 Oct 2026 12:00:40 GMT"},
        None,
    )
    assert downloads._retry_delay(error, 0) == 40


def test_http_attempts_share_spacing_and_uncapped_cooldown(
    clock: Clock, monkeypatch: pytest.MonkeyPatch
) -> None:
    limiter = downloads.RequestRateLimiter(0.2)
    calls = []

    def response(request, timeout):
        calls.append(clock.now)
        if len(calls) == 1:
            raise HTTPError(
                request.full_url, 429, "slow down", {"Retry-After": "40.25"}, None
            )
        return io.BytesIO(b"ok")

    monkeypatch.setattr(downloads, "urlopen", response)
    assert (
        downloads.request_bytes("https://example.test/a", 1, 1, rate_limiter=limiter)
        == b"ok"
    )
    assert calls == pytest.approx([100, 140.25])
    # A separate caller shares the same gate rather than receiving a fresh budget.
    assert (
        downloads.request_bytes("https://example.test/b", 1, 0, rate_limiter=limiter)
        == b"ok"
    )
    assert calls[-1] == pytest.approx(140.45)


def test_waiting_caller_rechecks_new_shared_cooldown(
    clock: Clock, monkeypatch: pytest.MonkeyPatch
) -> None:
    limiter = downloads.RequestRateLimiter(0.2)
    limiter.acquire()
    extended = False

    def other_worker_reports_429(seconds: float) -> None:
        nonlocal extended
        clock.sleep(seconds)
        if not extended:
            extended = True
            limiter.defer(2)

    monkeypatch.setattr(downloads.time, "sleep", other_worker_reports_429)
    limiter.acquire()
    assert clock.now == pytest.approx(102.2)


def test_final_failed_attempt_still_defers_other_callers(
    clock: Clock, monkeypatch: pytest.MonkeyPatch
) -> None:
    limiter = downloads.RequestRateLimiter(0)

    def unavailable(request, timeout):
        raise HTTPError(
            request.full_url, 429, "slow down", {"Retry-After": "45.5"}, None
        )

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    with pytest.raises(HTTPError):
        downloads.request_bytes("https://example.test/", 1, 0, rate_limiter=limiter)
    limiter.acquire()
    assert clock.now == pytest.approx(145.5)


def test_server_error_without_retry_after_does_not_pause_other_callers(
    clock: Clock,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    limiter = downloads.RequestRateLimiter(0.2)

    def unavailable(request, timeout):
        raise HTTPError(request.full_url, 500, "server failure", {}, None)

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    with pytest.raises(HTTPError):
        downloads.request_bytes("https://example.test/", 1, 0, rate_limiter=limiter)
    limiter.acquire()
    assert clock.now == pytest.approx(100.2)


def test_server_error_backoff_is_local_unless_retry_after_is_explicit(
    clock: Clock,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    limiter = downloads.RequestRateLimiter(0)
    local_delays = []
    monkeypatch.setattr(
        downloads,
        "_interruptible_sleep",
        lambda delay, event: local_delays.append(delay),
    )
    error = HTTPError("https://example.test/", 500, "server failure", {}, None)
    downloads._pause(error, 2, rate_limiter=limiter)
    assert local_delays == [4]
    limiter.acquire()
    assert clock.now == 100
    explicit = HTTPError(
        "https://example.test/", 503, "busy", {"Retry-After": "40.25"}, None
    )
    downloads._pause(explicit, 0, rate_limiter=limiter)
    assert limiter._cooldown_until == pytest.approx(140.25)
    assert local_delays == [4]


def test_cancellation_stops_retry_without_waiting(
    clock: Clock, monkeypatch: pytest.MonkeyPatch
) -> None:
    event = Event()
    calls = []

    def unavailable(request, timeout):
        calls.append(request.full_url)
        event.set()
        raise URLError("Connection failed while another worker cancelled the run")

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    with pytest.raises(CancelledError):
        downloads.request_bytes("https://example.test/", 1, 3, cancellation_event=event)
    assert len(calls) == 1
    assert clock.now == 100


def test_cache_and_offline_paths_do_not_consume_request_slots(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    url = "https://example.test/cached"
    limiter = downloads.RequestRateLimiter(1)
    hits = []

    def forbidden(*args, **kwargs):
        raise AssertionError("Cached/offline lookup attempted network scheduling")

    monkeypatch.setattr(limiter, "acquire", forbidden)
    monkeypatch.setattr(downloads, "urlopen", forbidden)
    options = dict(
        offline=True,
        refresh=False,
        timeout=1,
        retries=0,
        interval=1,
        rate_limiter=limiter,
        on_cache_hit=lambda: hits.append(True),
    )
    write_json(
        downloads.json_cache_path(tmp_path, url), {"url": url, "payload": {"data": []}}
    )
    assert downloads.cached_json(url, tmp_path, **options) == {"data": []}
    assert hits == [True]
    with pytest.raises(FileNotFoundError):
        downloads.cached_json(url + "/absent", tmp_path, **options)
    write_json(
        downloads.json_cache_path(tmp_path, url),
        {"url": url, "http_status": 404, "reason": "Missing gene"},
    )
    with pytest.raises(HTTPError):
        downloads.cached_json(url, tmp_path, **options)
    assert hits == [True, True]
