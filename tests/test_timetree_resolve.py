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
    # each node is asked once: the root's query is the only one with ids of more than one clade
    assert sum(1 for key in asked if "+" in key) == 2  # the root and (Homo, Liurana)
    # the ctenophores: every id is replaced by an ancestor, and without NCBI lineages none can be checked
    animals = next(r for r in report if str(r["n_genera"]) == "4")
    assert animals["timetree_attempt"] == "no_sides" and animals["source"] == "interpolated"


def test_a_replacement_stands_in_only_inside_its_own_side():
    tt = TimeTree(JsonCache(None), fetch=replay())
    # NCBI lineages: 140457 lies above Pleurobrachia only; 6148, which TimeTree gives for 10199, is not in it
    known = {"Pleurobrachia": {"1", "6072", "10197", "140457", "10199"}, "Beroe": {"1", "6072", "10197", "10216"},
             "Homo": {"1", "6072", "33213", "9605"}, "Liurana": {"1", "6072", "33213", "1795274"}}
    picker = _Picker(NCBI, tt, per_side=2, per_genus=3, max_genera=25, known=known, higher=None)
    picks, how = picker.side(["Pleurobrachia", "Beroe"], ["Homo", "Liurana"])
    assert (picks, how) == ([140457], "genera")
    # a replacement that also holds a genus of the other side would move the query above the node
    known["Homo"].add("140457")
    assert picker.side(["Pleurobrachia", "Beroe"], ["Homo", "Liurana"])[0] == []


def test_the_order_of_genera_keeps_the_first_picks_and_does_not_depend_on_the_run():
    genera = [f"G{i:02d}" for i in range(10)]
    order = _spread(genera, 2)
    assert order[:2] == ["G00", "G05"] and sorted(order) == genera
    assert _spread(list(reversed(genera)), 2) == order
