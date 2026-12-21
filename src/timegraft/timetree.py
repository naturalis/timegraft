"""Node ages from the TimeTree REST API (api.timetree.org), keyed by NCBI taxon id.

Cache format
------------
Each MRCA query is cached under ``mrca:<id>+<id>+...``. Version 1 entries
hold only what the dating rules use, ``{"found": [...], "age": ...}``.
Version 2 entries (``"v": 2``) keep the rest of TimeTree's answer as
evidence for later weighting and diagnostics (#47): the individual time
estimates, the confidence interval, the studies behind them, and the NCBI
id of the MRCA TimeTree dated. ``found`` and ``age`` mean the same in both
versions, and the dating rules read only those two.

One id asked on its own (#210) is cached under ``taxon:<id>`` as ``{"status": ..., "taxon": ...}``: whether
TimeTree holds the taxon (``self``), replaces it by an ancestor it holds (``remapped``, with that ancestor), knows
nothing of it (``missing``, with TimeTree's evidence) or fails on it (``unqueryable``: a client error, or a rank in
``KNOWN_UNQUERYABLE``); server errors and answers that do not name the id are not cached. MRCA entries keep
TimeTree's replacements under ``remapped`` (original id to the id TimeTree used).

A version 1 entry can be upgraded in place (``upgrade_legacy``): TimeTree is
asked again for the evidence, but the cached ``found`` and ``age`` are kept,
so that ages do not change with the cache format. If the fresh answer
differs, it is recorded in ``fresh_found`` and ``fresh_age``.
"""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from typing import Callable, Iterable, Sequence

from .webapi import ApiError, JsonCache, request_json

BASE = "https://api.timetree.org"
CACHE_VERSION = 2

# Columns of :meth:`TimeTree.evidence`, in the order they are written to the outputs.
EVIDENCE_COLUMNS = (
    "evidence", "found_ids", "mrca_ncbi", "n_estimates", "n_studies", "estimate_min", "estimate_max",
    "ci_low", "ci_high", "api_version",
)

log = logging.getLogger(__name__)


def _float(value) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _int(value) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _estimates(value) -> list[float]:
    """TimeTree's ``time_estimates``: a Postgres array literal such as ``"{86,91,94.5}"``."""
    if isinstance(value, (list, tuple)):
        items = value
    elif isinstance(value, str):
        items = value.strip().strip("{}").split(",")
    else:
        return []
    return [f for f in (_float(v) for v in items) if f is not None]


def parse_response(result) -> dict:
    """A cache entry (version 2) from one answer of ``/mrca/id/.../json``.

    ``found`` and ``age`` follow the version 1 rules exactly: ``age`` is
    ``precomputed_age`` unless that is missing or zero.
    """
    entry: dict = {"v": CACHE_VERSION, "found": [], "age": None}
    if not isinstance(result, dict):
        entry["error"] = "no answer"
        return entry
    entry["found"] = [int(i) for i in result.get("found_ids") or []]
    value = result.get("precomputed_age")
    entry["age"] = float(value) if value not in (None, "", 0) else None
    entry["missing"] = [int(i) for i in result.get("missing_ids") or []]
    # ids TimeTree does not hold itself and replaced by an ancestor it holds (#210): listed neither as found nor
    # as missing
    entry["remapped"] = {str(int(r["original_id"])): int(r["remapped_id"])
                         for r in result.get("remapped_ids") or []
                         if isinstance(r, dict) and _int(r.get("original_id")) and _int(r.get("remapped_id"))}
    entry["mrca_ncbi"] = _int(result.get("taxon_id"))
    entry["mrca_ttid"] = _int(result.get("mrca_ttid"))
    entry["estimates"] = _estimates(result.get("time_estimates"))
    low, high = _float(result.get("precomputed_ci_low")), _float(result.get("precomputed_ci_high"))
    # TimeTree reports 0, 0 when it has no interval (a single estimate)
    entry["ci_low"], entry["ci_high"] = (low, high) if (low or high) else (None, None)
    entry["adjusted_age"] = _float(result.get("adjusted_age")) or None
    entry["studies"] = [
        {
            "author": s.get("first_author"),
            "year": _int(s.get("pub_year")),
            "trees": _int(s.get("tree_count")),
            "age": _float(s.get("age_estimate")),
        }
        for s in result.get("study_data") or []
        if isinstance(s, dict)
    ]
    if result.get("error"):
        entry["error"] = str(result["error"])
    if result.get("version") is not None:
        entry["api_version"] = str(result["version"])
    return entry


# NCBI ids for which TimeTree answers HTTP 500 every time (checked 20 and 21 December 2026): its highest ranks.
# They are not asked; any other HTTP 500 is taken as passing (#210 review).
KNOWN_UNQUERYABLE = {
    2759: "known: HTTP 500 for Eukaryota",
    33208: "known: HTTP 500 for Metazoa",
    6072: "known: HTTP 500 for Eumetazoa",
    33213: "known: HTTP 500 for Bilateria",
}


def _failed(entry) -> bool:
    """A cached answer that was a passing HTTP error (429, a server error, or no status) rather than TimeTree's
    answer: asked again in a later run, not kept for good. Other errors (a 404, say) stay as they are."""
    if not (isinstance(entry, dict) and str(entry.get("error") or "").startswith("HTTP")):
        return False
    code = str(entry["error"])[5:].strip()
    return not code.isdigit() or code == "429" or code.startswith("5")


def is_legacy(entry) -> bool:
    return isinstance(entry, dict) and entry.get("v", 1) < CACHE_VERSION


class TimeTree:
    def __init__(self, cache: JsonCache | None = None, fetch: Callable = request_json, upgrade_legacy: bool = False,
                 fetch_single: Callable | None = None):
        self.cache = cache or JsonCache(None)
        self.fetch = fetch
        # a single id is asked with few retries: TimeTree answers HTTP 500 for its highest ranks every time, and
        # request_json's nine retries would spend over half an hour on each such id
        self.fetch_single = fetch_single or (partial(request_json, retries=2) if fetch is request_json else fetch)
        self.upgrade_legacy = upgrade_legacy
        self._unresolved: dict[int, dict] = {}  # ids that failed in this run, not cached (#210 review)

    @staticmethod
    def _key(ids: list[int]) -> str:
        return "mrca:" + "+".join(map(str, ids))

    def _fetch_one(self, ids: list[int]) -> dict:
        try:
            result = self.fetch(f"{BASE}/mrca/id/{'+'.join(map(str, ids))}/json")
        except ApiError as err:
            entry = parse_response(None)
            entry["error"] = f"HTTP {err.status}"
            return entry
        return parse_response(result)

    def _upgrade(self, old: dict, ids: list[int]) -> dict:
        """A version 2 entry for a version 1 one, keeping its ``found`` and ``age``."""
        try:
            new = self._fetch_one(ids)
        except Exception as err:  # network trouble: keep the old entry, try again next run
            log.warning("could not upgrade the TimeTree cache entry for %s: %s", self._key(ids), err)
            return old
        if new.get("error"):  # an HTTP error comes back as an entry, not an exception: keep the old one too
            log.warning("could not upgrade the TimeTree cache entry for %s: %s", self._key(ids), new["error"])
            return old
        fresh_found, fresh_age = new["found"], new["age"]
        new["found"], new["age"] = list(old.get("found") or []), old.get("age")
        new["upgraded_from"] = old.get("v", 1)
        if sorted(fresh_found) != sorted(new["found"]):
            new["fresh_found"] = fresh_found
        if fresh_age != new["age"]:
            new["fresh_age"] = fresh_age
        return new

    def _needs_fetch(self, key: str) -> bool:
        return (key not in self.cache or _failed(self.cache.get(key))
                or (self.upgrade_legacy and is_legacy(self.cache.get(key))))

    def _query(self, ids: list[int]) -> dict:
        ids = sorted({int(i) for i in ids})
        key = self._key(ids)
        if key not in self.cache or _failed(self.cache.get(key)):  # an HTTP error is asked again in a later run
            self.cache.set(key, self._fetch_one(ids))
        elif self.upgrade_legacy and is_legacy(self.cache.get(key)):
            self.cache.set(key, self._upgrade(self.cache.get(key), ids))
        return self.cache.get(key)

    def prefetch(self, id_sets: Iterable[Iterable[int]], workers: int = 4) -> None:
        """Fetch many MRCA queries concurrently into the cache (a few at a time, to be polite)."""
        todo = {}
        for ids in id_sets:
            ids = sorted({int(i) for i in ids})
            if len(ids) >= 2 and self._needs_fetch(self._key(ids)):
                todo[self._key(ids)] = ids
        if not todo:
            return

        def one(ids: list[int]) -> dict:
            old = self.cache.get(self._key(ids))
            return self._upgrade(old, ids) if old is not None and not _failed(old) else self._fetch_one(ids)

        with ThreadPoolExecutor(max_workers=workers) as pool:
            for key, result in zip(todo, pool.map(one, todo.values())):
                self.cache.set(key, result)

    def _resolve_cached(self, ncbi_id: int) -> dict | None:
        """A ``taxon:<id>`` entry that may be used as it is, or None where TimeTree has to be asked (again).

        Kept: ``self`` and ``remapped``, ``missing`` backed by TimeTree's own list of ids it does not know
        (``evidence``), and ``unqueryable`` from a client error or for an id of :data:`KNOWN_UNQUERYABLE`. An
        entry of an earlier cache that made a server error or an answer that did not name the id into a fact
        (``unqueryable`` from HTTP 5xx, ``missing`` without evidence) is asked again (#210 review)."""
        cached = self.cache.get(f"taxon:{int(ncbi_id)}")
        if cached is None:
            return None
        status = cached.get("status")
        if status in ("self", "remapped"):
            return cached
        if status == "missing" and cached.get("evidence"):
            return cached
        if status == "unqueryable" and (int(ncbi_id) in KNOWN_UNQUERYABLE
                                        or not str(cached.get("error", "")).startswith("HTTP 5")):
            return cached
        return None

    def resolve(self, ncbi_id: int) -> dict:
        """What TimeTree makes of one NCBI id asked on its own (#210), cached under ``taxon:<id>``.

        An answer for a single id does not depend on the other ids of a query. ``status`` is ``self`` (TimeTree
        holds the taxon), ``remapped`` (it does not, and answers with an ancestor it holds: ``taxon``),
        ``missing`` (TimeTree lists the id as unrecognised or missing: ``evidence``), ``unqueryable`` (a client
        error, or an id of :data:`KNOWN_UNQUERYABLE`, for which TimeTree fails every time and which is not
        asked) or ``unresolved``. ``taxon`` is the TimeTree taxon to send in its place.

        Only what TimeTree answered about the id is kept as knowledge of it (#210 review). A server error, a rate
        limit, trouble on the network, or an answer that does not name the id is ``unresolved``: not cached,
        asked once in a run (``fetch_single`` retries it twice), and again in the next run, so that a passing
        failure never changes which taxa date the backbone.
        """
        ncbi_id = int(ncbi_id)
        key = f"taxon:{ncbi_id}"
        cached = self._resolve_cached(ncbi_id)
        if cached is not None:
            return cached
        if ncbi_id in KNOWN_UNQUERYABLE:
            answer = {"status": "unqueryable", "taxon": None, "error": KNOWN_UNQUERYABLE[ncbi_id]}
            self.cache.set(key, answer)
            return answer
        if ncbi_id in self._unresolved:  # failed earlier in this run: not asked again until the next one
            return self._unresolved[ncbi_id]
        try:
            result = self.fetch_single(f"{BASE}/mrca/id/{ncbi_id}/json")
        except ApiError as err:
            if err.status == 429 or err.status >= 500:  # passing, or not known to be the taxon's
                return self._unresolve(ncbi_id, f"HTTP {err.status}")
            answer = {"status": "unqueryable", "taxon": None, "error": f"HTTP {err.status}"}
            self.cache.set(key, answer)
            return answer
        except Exception as err:  # network trouble
            return self._unresolve(ncbi_id, str(err))
        if not isinstance(result, dict):
            return self._unresolve(ncbi_id, "no answer")
        entry = parse_response(result)
        unrecognised = {_int(i) for i in result.get("unrecognized_ids") or []}
        if ncbi_id in entry["found"]:
            answer = {"status": "self", "taxon": ncbi_id}
        elif str(ncbi_id) in entry.get("remapped", {}):
            answer = {"status": "remapped", "taxon": entry["remapped"][str(ncbi_id)]}
        elif ncbi_id in unrecognised or ncbi_id in entry.get("missing", []):
            answer = {"status": "missing", "taxon": None,
                      "evidence": "unrecognized_ids" if ncbi_id in unrecognised else "missing_ids"}
        else:  # an answer that does not say what became of the id
            return self._unresolve(ncbi_id, f"answer does not name the id: {entry.get('error') or 'no error'}")
        self.cache.set(key, answer)
        return answer

    def _unresolve(self, ncbi_id: int, why: str) -> dict:
        log.warning("TimeTree: could not resolve %s: %s", ncbi_id, why)
        answer = {"status": "unresolved", "taxon": None, "error": why}
        self._unresolved[ncbi_id] = answer
        return answer

    def resolve_many(self, ids: Iterable[int], workers: int = 4) -> None:
        """Resolve many ids concurrently into the cache (a few at a time, to be polite), by the rules of
        :meth:`resolve`: ids with a usable entry are not asked again, the others are."""
        todo = sorted({int(i) for i in ids
                       if self._resolve_cached(int(i)) is None and int(i) not in self._unresolved})
        if todo:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(self.resolve, todo))

    def split_ids(self, sides: Sequence[Sequence[int]]) -> list[int]:
        return sorted({int(i) for side in sides for i in side})

    def split(self, sides: Sequence[Sequence[int]]) -> dict:
        """The answer for the node that joins ``sides``, checked against what TimeTree actually used (#210 review).

        ``age`` is TimeTree's age only where its answer found distinct taxa of at least two sides
        (``witness_sides``); a taxon on two sides witnesses neither. ``unfound`` lists the ids sent that the
        answer did not find (dropped, or replaced by another), so that a node dated on fewer taxa than were
        sent is visible.
        """
        sides = [sorted({int(i) for i in side}) for side in sides]
        count: dict[int, int] = {}
        for side in sides:
            for i in side:
                count[i] = count.get(i, 0) + 1
        sides = [[i for i in side if count[i] == 1] for side in sides]
        ids = sorted({i for side in sides for i in side})
        if len(ids) < 2:
            return {"age": None, "witness_sides": 0, "unfound": []}
        result = self._query(ids)
        found = set(result["found"])
        witnesses = sum(1 for side in sides if found & set(side))
        return {"age": result["age"] if witnesses >= 2 else None, "witness_sides": witnesses,
                "unfound": sorted(set(ids) - found)}

    def split_age(self, sides: Sequence[Sequence[int]]) -> float | None:
        """Age in Ma of the node that joins the given sides (e.g. two child clades).

        Only accepted when TimeTree found taxa from at least two sides;
        otherwise the MRCA it reports would be a shallower node.
        """
        return self.split(sides)["age"]

    def evidence(self, ids: Iterable[int]) -> dict[str, str]:
        """What TimeTree said about a query already made, as strings for a table (see EVIDENCE_COLUMNS).

        Reads the cache only. ``evidence`` is ``full`` for a version 2 entry,
        ``legacy_cache`` for a version 1 entry (only ``found_ids`` is known),
        and ``none`` when the query is not in the cache.
        """
        ids = sorted({int(i) for i in ids})
        entry = self.cache.get(self._key(ids)) if len(ids) >= 2 else None
        out = {c: "" for c in EVIDENCE_COLUMNS}
        if not isinstance(entry, dict):
            out["evidence"] = "none"
            return out
        out["found_ids"] = "+".join(map(str, sorted(entry.get("found") or [])))
        if is_legacy(entry):
            out["evidence"] = "legacy_cache"
            return out
        out["evidence"] = "full"
        estimates = entry.get("estimates") or []

        def fmt(value) -> str:
            return "" if value is None else f"{value:.4f}"

        out.update(
            mrca_ncbi="" if entry.get("mrca_ncbi") is None else str(entry["mrca_ncbi"]),
            n_estimates=str(len(estimates)),
            n_studies=str(len(entry.get("studies") or [])),
            estimate_min=fmt(min(estimates)) if estimates else "",
            estimate_max=fmt(max(estimates)) if estimates else "",
            ci_low=fmt(entry.get("ci_low")),
            ci_high=fmt(entry.get("ci_high")),
            api_version=entry.get("api_version", ""),
        )
        return out
