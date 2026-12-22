"""Small HTTP helpers with an on-disk JSON cache, so each query is made only once."""

from __future__ import annotations

import http.client
import json
import os
import time
import urllib.error
from email.utils import parsedate_to_datetime
import urllib.request
from pathlib import Path

USER_AGENT = "timegraft (https://github.com/naturalis/timegraft)"


class ApiError(RuntimeError):
    def __init__(self, status: int, body: str):
        super().__init__(f"HTTP {status}: {body[:300]}")
        self.status = status
        self.body = body


def _retry_after_seconds(value: str | None, now: float | None = None) -> float | None:
    """Retry-After as seconds from now: either decimal seconds or an HTTP-date (RFC 9110); None if absent
    or unreadable. A date in the past gives 0."""
    if not value:
        return None
    value = value.strip()
    if value.isdigit():
        return float(value)
    try:
        when = parsedate_to_datetime(value)
    except (TypeError, ValueError, IndexError):
        return None
    if when is None or when.tzinfo is None:
        return None
    return max(0.0, when.timestamp() - (time.time() if now is None else now))


def _wait(attempt: int, retry_after: str | None = None, now: float | None = None) -> float:
    """Seconds to wait before attempt ``attempt + 1``: the server's Retry-After where it gives one (seconds or
    an HTTP-date, capped), otherwise 5 s doubling to at most 5 minutes, so an outage of a service of up to
    about 15 minutes is waited out rather than failing a run that has been going for hours (#150)."""
    seconds = _retry_after_seconds(retry_after, now)
    if seconds is not None:
        return min(seconds, MAX_WAIT)
    return min(5.0 * 2 ** attempt, MAX_WAIT)


MAX_WAIT = 300.0


# set (to anything but 0 or empty) for a build that may only use what its cache holds (#204 review)
CACHE_ONLY = "TIMEGRAFT_CACHE_ONLY"


class CacheMiss(BaseException):
    """A request made where only the cache may be used (``TIMEGRAFT_CACHE_ONLY``). A BaseException, so that no
    handler of failed requests (which would read it as a passing failure and carry on) can swallow it."""


def request_json(url: str, payload: dict | None = None, retries: int = 9, timeout: int = 120, sleep=time.sleep):
    """GET (or POST ``payload``) and parse JSON. Server errors (5xx), rate limits (429) and dropped connections
    are retried with backoff (``_wait``); other client errors raise ``ApiError`` at once. With
    ``TIMEGRAFT_CACHE_ONLY`` set, any request raises :class:`CacheMiss`."""
    if os.environ.get(CACHE_ONLY, "") not in ("", "0"):
        raise CacheMiss(url)
    data = json.dumps(payload).encode() if payload is not None else None
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data is not None else "GET")
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode())
        except urllib.error.HTTPError as err:
            body = err.read().decode(errors="replace")
            if (err.code >= 500 or err.code == 429) and attempt < retries - 1:
                sleep(_wait(attempt, err.headers.get("Retry-After") if err.headers else None))
                continue
            raise ApiError(err.code, body) from None
        except (urllib.error.URLError, http.client.HTTPException, OSError):
            # connection resets and dropped tunnels surface as several exception types
            if attempt < retries - 1:
                sleep(_wait(attempt))
                continue
            raise


class JsonCache:
    """A dict persisted as one JSON file."""

    def __init__(self, path: str | Path | None):
        self.path = Path(path) if path else None
        self.data: dict = {}
        if self.path and self.path.exists():
            self.data = json.loads(self.path.read_text())

    def get(self, key: str):
        return self.data.get(key)

    def __contains__(self, key: str) -> bool:
        return key in self.data

    def set(self, key: str, value) -> None:
        self.data[key] = value

    def save(self) -> None:
        if self.path:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self.data, indent=1, sort_keys=True))
