"""#208 on the query path of #210: a genus id TimeTree lacks no longer takes species of the query with it.

``tests/data/timetree_mrca_208.json`` holds the answers #208 recorded (15 and 16 December 2026): with the genus id
of Pomatomus (75033) in a query, TimeTree dropped its species (94948) or the other side's ids, and only
13675+94948 (Scomber with P. saltatrix) gave the 49.5 Ma split. ``tests/data/timetree_resolve_208.json`` holds
what TimeTree answered for each id on its own, and for the query the new path assembles (21 December 2026).
"""

import json
from pathlib import Path

import dendropy
import pytest

from timegraft.backbone_build import _candidates, date_topology
from timegraft.timetree import TimeTree
from timegraft.webapi import JsonCache

DATA = Path(__file__).parent / "data"
RECORDED_208 = json.loads((DATA / "timetree_mrca_208.json").read_text())["answers"]
RESOLVED = json.loads((DATA / "timetree_resolve_208.json").read_text())["answers"]
ANSWERS = {**RECORDED_208, **RESOLVED}


def replay(asked):
    def fetch(url, payload=None):
        key = url.split("/mrca/id/")[1].split("/")[0]
        asked.append(key)
        assert key in ANSWERS, f"no recorded answer for {key}"
        return ANSWERS[key]

    return fetch


def _date(newick, ncbi):
    asked = []
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
    tree, report = date_topology(tree, ncbi, TimeTree(JsonCache(None), fetch=replay(asked)))
    return asked, {r["n_genera"]: r for r in report}


def test_pomatomus_is_sent_by_its_species_and_keeps_the_split_with_scomber():
    asked, rows = _date("(Scomber,Pomatomus);", {"Scomber": [13675, 13676, 13677], "Pomatomus": [75033, 94948]})
    root = rows[2]
    # species first: the genus id 75033, which TimeTree replaces by an ancestor, is never sent in a query
    assert root["query_ids"] == "13676+94948" and root["timetree_attempt"] == "genera"
    assert root["timetree_age"] == "49.4982" and root["timetree_unfound"] == ""
    assert root["timetree_picks"] == "Scomber>13676=13676(self,own) | Pomatomus>94948=94948(self,own)"
    assert not any("75033" in key.split("+") for key in asked if "+" in key)


def test_a_genus_without_species_ids_is_sent_by_its_genus_id_and_gives_the_recorded_answer():
    # Scomber by its genus id alone, as in the 13675+94948 query of #208, which gave 49.5 Ma
    asked, rows = _date("(Scomber,Pomatomus);", {"Scomber": [13675], "Pomatomus": [75033, 94948]})
    assert rows[2]["query_ids"] == "13675+94948" and float(rows[2]["timetree_age"]) == pytest.approx(49.5, abs=0.01)
    assert _candidates([13675], 3) == [13675] and _candidates([75033, 94948], 3) == [94948, 75033]


def test_a_genus_id_timetree_replaces_does_not_stand_for_its_genus_without_a_lineage():
    # Centrolophus 316129 is replaced by 163124; with no lineage to check it against, the side has no taxon,
    # and the node goes to interpolation rather than to a query with an id TimeTree would replace (#208)
    asked, rows = _date("((Scomber,Centrolophus),Pomatomus);",
                        {"Scomber": [13675, 13676, 13677], "Pomatomus": [75033, 94948], "Centrolophus": [316129]})
    assert rows[2]["timetree_attempt"] == "no_sides" and rows[2]["source"] == "interpolated"
    assert rows[3]["query_ids"] == "13676+94948" and rows[3]["timetree_age"] == "49.4982"
    assert not any("316129" in key.split("+") for key in asked if "+" in key)
    # with its species, Centrolophus is sent by that
    _, rows = _date("((Scomber,Centrolophus),Pomatomus);",
                    {"Scomber": [13675, 13676, 13677], "Pomatomus": [75033, 94948],
                     "Centrolophus": [316129, 316130]})
    assert rows[2]["timetree_picks"].endswith("Centrolophus>316130=316130(self,own)")


def test_the_recorded_answers_of_208_still_show_the_drops():
    # what the old composition sent, for the record: the genus id took the species with it
    assert RECORDED_208["75033+94948"]["missing_ids"] == [94948]
    assert RECORDED_208["13675+75033"]["found_ids"] == []
    assert RECORDED_208["13675+94948"]["precomputed_age"] == 49.5


def test_species_per_genus_zero_sends_the_genus_id_alone():
    # the counterpart of #219's per_genus 0 case: no species are taken, so the genus stands for itself
    assert _candidates([75033, 94948], 0) == [75033]
    assert _candidates([13675, 13676, 13677], 1) == [13676, 13675]
