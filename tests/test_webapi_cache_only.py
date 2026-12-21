"""A build that may only use its cache fails on the first request (#204 review)."""

import pytest

from timegraft import webapi
from timegraft.timetree import TimeTree


def test_cache_only_raises_past_every_handler(monkeypatch):
    monkeypatch.setenv(webapi.CACHE_ONLY, "1")
    with pytest.raises(webapi.CacheMiss):
        webapi.request_json("https://api.timetree.org/mrca/id/1/json")
    # TimeTree.resolve reads a network failure as passing (unresolved) and carries on; a miss is not one
    with pytest.raises(webapi.CacheMiss):
        TimeTree().resolve(9606)
    # what the cache holds is still served
    tt = TimeTree()
    tt.cache.set("taxon:9606", {"status": "self", "taxon": 9606})
    assert tt.resolve(9606)["status"] == "self"
    monkeypatch.setenv(webapi.CACHE_ONLY, "0")
    monkeypatch.setattr(webapi.urllib.request, "urlopen", lambda *a, **k: (_ for _ in ()).throw(OSError("x")))
    assert TimeTree().resolve(9607)["status"] == "unresolved"
