"""Retries of timegraft.webapi.request_json: server errors and rate limits are waited out, client errors not."""
import io
import json
import urllib.error

import pytest

from timegraft import webapi


class _Resp(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _http_error(code, retry_after=None):
    headers = {"Retry-After": retry_after} if retry_after else {}
    return urllib.error.HTTPError("http://x", code, "err", headers, io.BytesIO(b"<html>Backend fetch failed</html>"))


def _fake(monkeypatch, outcomes):
    calls = []

    def urlopen(req, timeout):
        calls.append(req.full_url)
        out = outcomes.pop(0)
        if isinstance(out, Exception):
            raise out
        return _Resp(json.dumps(out).encode())

    monkeypatch.setattr(webapi.urllib.request, "urlopen", urlopen)
    return calls


def test_a_503_outage_is_waited_out(monkeypatch):
    waits = []
    _fake(monkeypatch, [_http_error(503)] * 6 + [{"ok": 1}])
    assert webapi.request_json("http://x", sleep=waits.append) == {"ok": 1}
    assert waits == [5, 10, 20, 40, 80, 160]


def test_retry_after_is_honoured_and_capped(monkeypatch):
    waits = []
    _fake(monkeypatch, [_http_error(429, "30"), _http_error(503, "99999"), {"ok": 1}])
    assert webapi.request_json("http://x", sleep=waits.append) == {"ok": 1}
    assert waits == [30, webapi.MAX_WAIT]


def test_client_errors_are_not_retried_and_a_long_outage_still_fails(monkeypatch):
    calls = _fake(monkeypatch, [_http_error(404)])
    with pytest.raises(webapi.ApiError) as err:
        webapi.request_json("http://x", sleep=lambda s: None)
    assert err.value.status == 404 and len(calls) == 1
    _fake(monkeypatch, [_http_error(503)] * 9)
    with pytest.raises(webapi.ApiError) as err:
        webapi.request_json("http://x", sleep=lambda s: None)
    assert err.value.status == 503


def test_retry_after_as_an_http_date():
    now = 1_800_000_000.0  # 2027-01-15T08:00:00Z
    assert webapi._wait(0, "Fri, 15 Jan 2027 08:01:00 GMT", now=now) == 60
    assert webapi._wait(0, "Fri, 15 Jan 2027 09:00:00 GMT", now=now) == webapi.MAX_WAIT
    assert webapi._wait(0, "Fri, 15 Jan 2027 07:00:00 GMT", now=now) == 0
    assert webapi._wait(2, "not a date", now=now) == 20
