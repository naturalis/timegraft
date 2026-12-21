"""The backbone's TimeTree queries of #210, against answers TimeTree gave on 20 December 2026.

``tests/data/timetree_root_210.json`` holds every answer the root of the #150 slice needs (animals, ctenophores,
Plasmodium and Sarcocystis), recorded from api.timetree.org. TimeTree replaces ids it does not hold by an
ancestor it holds (``remapped_ids``) and lists those neither as found nor as missing; it answers HTTP 500 for its
highest ranks (Eukaryota 2759, Metazoa 33208, Eumetazoa 6072, Bilateria 33213).
"""

import json
from pathlib import Path

import dendropy
import pytest

from timegraft.backbone_build import _Picker, _spread, date_topology
from timegraft.dating import root_age
from timegraft.timetree import TimeTree
from timegraft.webapi import ApiError, JsonCache

ANSWERS = json.loads((Path(__file__).parent / "data" / "timetree_root_210.json").read_text())
FAILING = {2759, 33208, 6072, 33213}


def replay(asked=None):
    def fetch(url, payload=None):
        key = url.split("/mrca/id/")[1].split("/")[0]
        if asked is not None:
            asked.append(key)
        if {int(i) for i in key.split("+")} & FAILING:
            raise ApiError(500, "internal server error")
        assert key in ANSWERS, f"no recorded answer for {key}"
        return ANSWERS[key]["body"]

    return fetch


def test_one_id_on_its_own_is_held_replaced_or_unqueryable():
    tt = TimeTree(JsonCache(None), fetch=replay())
    assert tt.resolve(9606) == {"status": "self", "taxon": 9606}
    assert tt.resolve(34498) == {"status": "remapped", "taxon": 140457}  # a ctenophore, held as an ancestor
    assert tt.resolve(9605) == {"status": "remapped", "taxon": 9593}  # the genus Homo
    assert tt.resolve(33208)["status"] == "unqueryable"
    assert tt.cache.get("taxon:9606") == {"status": "self", "taxon": 9606}  # cached for good


def _sequence(*answers):
    """A fetch that gives ``answers`` in turn: an exception is raised, anything else returned."""
    asked = []

    def fetch(url, payload=None):
        asked.append(url.split("/mrca/id/")[1].split("/")[0])
        answer = answers[min(len(asked), len(answers)) - 1]
        if isinstance(answer, Exception):
            raise answer
        return answer

    return fetch, asked


HOMO = ANSWERS["9606"]["body"]


def test_a_server_error_on_an_ordinary_taxon_is_not_taken_as_knowledge():
    fetch, asked = _sequence(ApiError(500, "internal server error"), HOMO)
    cache = JsonCache(None)
    tt = TimeTree(cache, fetch=fetch)
    assert tt.resolve(9606)["status"] == "unresolved" and "taxon:9606" not in cache
    assert tt.resolve(9606)["status"] == "unresolved" and asked == ["9606"]  # not asked again in this run
    assert TimeTree(cache, fetch=fetch).resolve(9606) == {"status": "self", "taxon": 9606}  # the next run asks
    assert asked == ["9606", "9606"]


def test_an_answer_that_does_not_name_the_id_is_not_taken_as_missing():
    for bad in (None, "oops", {"error": "Internal error", "found_ids": [], "missing_ids": []}):
        fetch, _ = _sequence(bad, HOMO)
        cache = JsonCache(None)
        assert TimeTree(cache, fetch=fetch).resolve(9606)["status"] == "unresolved" and "taxon:9606" not in cache
        assert TimeTree(cache, fetch=fetch).resolve(9606)["status"] == "self"


def test_an_id_timetree_does_not_recognise_is_missing_with_its_evidence():
    # TimeTree's answer of 21 December 2026 for an id it does not know
    fetch, _ = _sequence({"found_ids": [], "missing_ids": [], "mrca_ttid": -1, "taxon_id": -1,
                          "unrecognized_ids": [999999999], "error": "MRCA node not found"})
    tt = TimeTree(JsonCache(None), fetch=fetch)
    assert tt.resolve(999999999) == {"status": "missing", "taxon": None, "evidence": "unrecognized_ids"}
    assert tt.cache.get("taxon:999999999")["evidence"] == "unrecognized_ids"


def test_the_highest_ranks_are_not_asked_and_other_client_errors_are_kept():
    fetch, asked = _sequence(ApiError(400, "bad request"))
    tt = TimeTree(JsonCache(None), fetch=fetch)
    for rank in FAILING:
        assert tt.resolve(rank)["status"] == "unqueryable" and tt.resolve(rank)["error"].startswith("known")
    assert asked == []  # no retry storm on Metazoa and the like
    assert tt.resolve(12345) == {"status": "unqueryable", "taxon": None, "error": "HTTP 400"}
    assert tt.cache.get("taxon:12345")["error"] == "HTTP 400"


def test_suspect_negatives_of_an_older_cache_are_asked_again_also_by_resolve_many():
    cache = JsonCache(None)
    cache.set("taxon:9606", {"status": "unqueryable", "taxon": None, "error": "HTTP 500"})  # a passing 500
    cache.set("taxon:5809", {"status": "missing", "taxon": None})  # missing without TimeTree's evidence
    cache.set("taxon:33208", {"status": "unqueryable", "taxon": None, "error": "HTTP 500"})  # Metazoa: kept
    cache.set("taxon:12345", {"status": "unqueryable", "taxon": None, "error": "HTTP 404"})  # kept
    asked = []
    tt = TimeTree(cache, fetch=replay(asked))
    tt.resolve_many([9606, 5809, 33208, 12345])
    assert sorted(asked) == ["5809", "9606"]
    assert cache.get("taxon:9606") == {"status": "self", "taxon": 9606}
    assert cache.get("taxon:5809") == {"status": "self", "taxon": 5809}
    assert cache.get("taxon:33208")["status"] == "unqueryable" and cache.get("taxon:12345")["error"] == "HTTP 404"


def test_a_rate_limit_is_not_cached():
    def fetch(url, payload=None):
        raise ApiError(429, "slow down")

    tt = TimeTree(JsonCache(None), fetch=fetch)
    assert tt.resolve(9606)["status"] == "unresolved" and "taxon:9606" not in tt.cache


SLICE_ROOT = "(((Homo,Liurana),(Pleurobrachia,Beroe)),Plasmodium,Sarcocystis);"
NCBI = {"Homo": [9605, 9606], "Liurana": [1795274, 1795276], "Pleurobrachia": [10199, 34498], "Beroe": [10216],
        "Plasmodium": None, "Sarcocystis": None}  # the apicomplexans had no NCBI id in the slice's backbone
HIGHER = {"Plasmodium": [(1, 1639119), (2, 5819), (3, 422676), (10, 5794), (11, 33630), (12, 2759)],
          "Sarcocystis": [(4, 5809), (5, 75739), (6, 5796), (7, 1280412), (10, 5794), (11, 33630), (12, 2759)],
          "Homo": [(20, 9604), (21, 7742), (30, 33208), (12, 2759)],
          "Liurana": [(22, 8342), (21, 7742), (30, 33208), (12, 2759)],
          "Pleurobrachia": [(40, 10197), (30, 33208), (12, 2759)], "Beroe": [(40, 10197), (30, 33208), (12, 2759)]}


def test_the_root_of_the_slice_is_dated_eukaryota_from_taxa_timetree_holds():
    asked = []
    tree = dendropy.Tree.get(data=SLICE_ROOT, schema="newick", rooting="force-rooted")
    tree, report = date_topology(tree, NCBI, TimeTree(JsonCache(None), fetch=replay(asked)), higher=HIGHER)
    assert root_age(tree) == pytest.approx(1455.26, abs=0.01)
    root = next(r for r in report if not r["parent"])
    # animals by two species TimeTree holds, Plasmodium and Sarcocystis by Haemosporida and Sarcocystidae; the
    # genus Homo (replaced by an ancestor) is not sent, and no failing rank is ever asked
    assert root["query_ids"] == "5809+5819+9606+1795276" and root["timetree_attempt"] == "higher_taxa"
    assert not any({int(i) for i in key.split("+")} & FAILING for key in asked)
    # every pick is recorded with what was asked, what TimeTree holds and whether it stands for its side alone
    assert root["timetree_picks"].split(" | ")[1:] == ["Plasmodium>5819=5819(self,safe)",
                                                       "Sarcocystis>5809=5809(self,safe)"]
    assert root["timetree_correspondence"] == "safe" and root["timetree_unfound"] == ""
    # each node is asked once: the root's query is the only one with ids of more than one clade
    assert sum(1 for key in asked if "+" in key) == 2  # the root and (Homo, Liurana)
    # the ctenophores: every id is replaced by an ancestor, and without NCBI lineages none can be checked
    animals = next(r for r in report if str(r["n_genera"]) == "4")
    assert animals["timetree_attempt"] == "no_sides" and animals["source"] == "interpolated"


def _known():
    # NCBI lineages: 140457 lies above Pleurobrachia only; 6148, which TimeTree gives for 10199, is not in it
    return {"Pleurobrachia": {"1", "6072", "10197", "140457", "10199"}, "Beroe": {"1", "6072", "10197", "10216"},
            "Homo": {"1", "6072", "33213", "9605"}, "Liurana": {"1", "6072", "33213", "1795274"},
            "Plasmodium": {"1", "2759", "5794", "5819"}, "Sarcocystis": {"1", "2759", "5794", "5809"}}


def test_a_replacement_stands_in_only_where_no_genus_outside_its_side_lies_in_it():
    tt = TimeTree(JsonCache(None), fetch=replay())
    picker = _Picker(NCBI, tt, per_side=2, per_genus=3, max_genera=25, known=_known(), higher=None)
    picks, how = picker.side(["Pleurobrachia", "Beroe"])
    assert [p["taxon"] for p in picks] == [140457] and how == "genera_remapped"
    assert picks[0] == {"genus": "Pleurobrachia", "asked": 34498, "taxon": 140457, "resolved": "remapped",
                        "membership": "safe", "via": "genus"}  # every genus of the tree has a lineage
    # a replacement that also holds a sibling genus would move the query above the node
    known = _known()
    known["Homo"].add("140457")
    picker = _Picker(NCBI, tt, per_side=2, per_genus=3, max_genera=25, known=known, higher=None)
    assert picker.side(["Pleurobrachia", "Beroe"])[0] == []
    # ... and so would one that holds a genus outside the node altogether
    known = _known()
    known["Sarcocystis"].add("140457")
    picker = _Picker(NCBI, tt, per_side=2, per_genus=3, max_genera=25, known=known, higher=None)
    assert picker.side(["Pleurobrachia", "Beroe"])[0] == []
    assert picker.membership(140457, "Pleurobrachia", {"Pleurobrachia", "Beroe"}) == "unsafe"


def test_a_replacement_is_indeterminate_where_some_genus_has_no_lineage():
    tt = TimeTree(JsonCache(None), fetch=replay())
    known = _known()
    del known["Sarcocystis"]
    picker = _Picker(NCBI, tt, per_side=2, per_genus=3, max_genera=25, known=known, higher=None)
    picks, how = picker.side(["Pleurobrachia", "Beroe"])
    assert [p["taxon"] for p in picks] == [140457] and picks[0]["membership"] == "indeterminate"
    assert picker.membership(140457, "Beroe", {"Pleurobrachia", "Beroe"}) == "unknown"  # not above Beroe


def test_a_taxon_on_two_sides_witnesses_neither_and_the_answer_is_checked():
    sent = []

    def fetch(url, payload=None):
        key = url.split("/mrca/id/")[1].split("/")[0]
        sent.append(key)
        if "+" not in key:
            return {"found_ids": [int(key)], "missing_ids": []}
        # TimeTree replaces 3 by 1, which it lists neither as found nor as missing
        return {"found_ids": [1, 2], "missing_ids": [], "remapped_ids": [{"original_id": 3, "remapped_id": 1}],
                "precomputed_age": 50.0}

    tt = TimeTree(JsonCache(None), fetch=fetch)
    # 7 on both sides is left out of both
    answer = tt.split([[1, 7], [2, 7], [3]])
    assert sent[-1] == "1+2+3" and answer == {"age": 50.0, "witness_sides": 2, "unfound": [3]}
    # only one side has a taxon found in the answer: no age
    assert tt.split([[1, 2], [3]]) == {"age": None, "witness_sides": 1, "unfound": [3]}
    assert tt.split([[5], [5]]) == {"age": None, "witness_sides": 0, "unfound": []}


def test_the_order_of_genera_keeps_the_first_picks_and_does_not_depend_on_the_run():
    genera = [f"G{i:02d}" for i in range(10)]
    order = _spread(genera, 2)
    assert order[:2] == ["G00", "G05"] and sorted(order) == genera
    assert _spread(list(reversed(genera)), 2) == order
