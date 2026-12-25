"""The known-answer test of #151 for Gate 1b (data/gates/gate-1b/runs) on made-up data."""

import json
import random
import shutil
import sys
from pathlib import Path

import pytest

from timegraft.seqio import read_tsv, write_tsv
from timegraft.timetree import TimeTree

REPO = Path(__file__).parents[1]
sys.path.insert(0, str(REPO / "data/gates/gate-1b/runs"))
import known_151 as known  # noqa: E402

# Family Xidae: Pa beside Ra and Qa beside Sa, both published: Pa and Qa are a positive pair. Ta and Ua are sisters,
# and Va and Wa are separated by Za on the taxonomy's word only. Yidae holds Za.
FAMILY = dict(Pa="X", Qa="X", Ra="X", Sa="X", Ta="X", Ua="X", Va="X", Wa="X", Za="Y")
SYNTH = ("(((({Pa},{Ra})pr,({Qa},{Sa})qs)pqrs,({Ta},{Ua})tu)xx,(({Va},{Za})vz,{Wa})vwz)ott3;")
SUPPORTED = ("pr", "qs", "pqrs", "tu")
UID = {g: 100 + i for i, g in enumerate(FAMILY)}
TAXID = {"Metazoa": 2, "Order": 3, "Xidae": 11, "Yidae": 12}
SPECIES = {f"{g} {s}": u * 10 + i for g, u in UID.items() for i, s in enumerate(("one", "two", "new"))}


@pytest.fixture
def data(tmp_path):
    rows = [(1, "", "life", "no rank"), (2, 1, "Metazoa", "kingdom"), (3, 2, "Ordera", "order"),
            (11, 3, "Xidae", "family"), (12, 3, "Yidae", "family"),
            *((u, 11 if FAMILY[g] == "X" else 12, g, "genus") for g, u in UID.items()),
            *((i, i // 10, n, "species") for n, i in SPECIES.items())]
    otol = tmp_path / "otol"
    (otol / "opentree16.1").mkdir(parents=True)
    (otol / "ott3.7.3").mkdir()
    (otol / "ott3.7.3/taxonomy.tsv").write_text(
        "uid\t|\tparent_uid\t|\tname\t|\trank\t|\tsourceinfo\t|\tuniqname\t|\tflags\t|\t\n"
        + "".join(f"{u}\t|\t{p}\t|\t{n}\t|\t{r}\t|\tncbi:{u}\t|\t\t|\t\t|\t\n" for u, p, n, r in rows))
    # the species "new" is not in the synthesis, so its BIN is placed by its nearest neighbour
    clade = {g: f"(ott{u}0,ott{u}1)ott{u}" for g, u in UID.items()}
    (otol / "opentree16.1/labelled_supertree.tre").write_text(SYNTH.format(**clade))
    (otol / "opentree16.1/annotations.json").write_text(
        json.dumps({"nodes": {n: {"supported_by": {"s": "x"}} for n in SUPPORTED}}))
    rng = random.Random(1)
    records = []
    for g in UID:
        base = rng.choices("ACGT", k=600)
        for s in ("one", "two", "new"):
            seq = base.copy()
            for i in rng.sample(range(600), 30):
                seq[i] = rng.choice("ACGT")
            records.append({"record_id": f"r{g}{s}", "unit_id": f"{g}-{s}", "genus": g, "species": f"{g} {s}",
                            "sequence": "".join(seq)})
    units = tmp_path / "A0/units"
    write_tsv(units / "filtered.tsv", records, list(records[0]))
    write_tsv(units / "representatives.tsv", records, ["unit_id", "genus", "record_id", "sequence"])
    write_tsv(units / "screened.tsv", [], ["unit_id", "genus", "best_other_genus"])
    write_tsv(tmp_path / "A0/backbone/genera.tsv", [
        {"genus": g, "status": "in_synthesis", "ott_family": f"{f}idae", "ott_order": "Ordera"}
        for g, f in FAMILY.items()], ["genus", "status", "ott_family", "ott_order"])
    return tmp_path


def call(monkeypatch, module, *args):
    monkeypatch.setattr(sys, "argv", ["x", *map(str, args)])
    return module.main()


def make(data, monkeypatch, seeds=1):
    return call(monkeypatch, known, "make", "--units", data / "A0/units", "--backbone", data / "A0/backbone", "--otol",
                data / "otol", "--out", data / "w", "--seeds", seeds)


def test_which_pairs_are_positives_and_which_controls(data, monkeypatch, capsys):
    seen = {}
    monkeypatch.setattr(known, "draw", lambda found, rng: seen.update(found) or [])
    make(data, monkeypatch)
    pairs = {k: {frozenset(p[:2]) for p in v} for k, v in seen.items()}
    assert frozenset(("Pa", "Qa")) in pairs["family"] and frozenset(("Pa", "Sa")) in pairs["family"]
    assert {frozenset(("Ta", "Ua")), frozenset(("Pa", "Ra")), frozenset(("Qa", "Sa"))} <= pairs["control"]
    assert frozenset(("Va", "Wa")) not in pairs["family"] | pairs["control"]  # apart on the taxonomy's word only
    assert frozenset(("Pa", "Za")) in pairs["order"] and frozenset(("Pa", "Za")) not in pairs["family"]
    assert "9 genera can be paired" in capsys.readouterr().out


def test_pairs_share_no_genus_and_one_kind_fills_up_for_the_other():
    pairs = {"family": [("a", "b", ""), ("a", "c", "")], "control": [("x", "y", "")],
             "order": [(f"g{i}", f"h{i}", "") for i in range(20)]}
    drawn = known.draw(pairs, random.Random(1), n=10)
    genera = [g for p in drawn for g in (p["genus_a"], p["genus_b"])]
    assert len(set(genera)) == len(genera)
    assert sorted(p["kind"] for p in drawn) == ["control", "family", *["order"] * 9]
    assert len({p["name"] for p in drawn}) == 11


def test_the_names_of_the_two_genera_are_nowhere_but_in_the_truth(data, monkeypatch):
    make(data, monkeypatch)
    folder = data / "w/seed_01"
    pairs = read_tsv(folder / "pairs.tsv")
    hidden = {g for p in pairs for g in (p["genus_a"], p["genus_b"])}
    assert pairs and hidden
    for record in read_tsv(folder / "merged/filtered.tsv"):
        assert record["genus"] not in hidden and record["species"].split(" ")[0] not in hidden
    text = (folder / "taxonomy.tsv").read_text()
    assert not any(f"\t|\t{g}\t|\t" in text or f"\t|\t{g} " in text for g in hidden)
    assert {r["genus"] for r in read_tsv(folder / "truth.tsv")} == hidden
    species = {c[2]: c[0] for c in (line.split("\t|\t") for line in text.splitlines()) if c[3] == "species"}
    assert set(species.values()) == {str(u) for u in SPECIES.values()}  # the identifiers are those of OTT
    assert {r["species"] for r in read_tsv(folder / "merged/filtered.tsv")} == set(species)


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_the_whole_test_on_one_pair_and_one_control(data, monkeypatch):
    found = {"family": [("Pa", "Qa", "pr")], "order": [], "control": [("Ta", "Ua", "")]}
    monkeypatch.setattr(known.Pool, "pairs", lambda self: found)
    make(data, monkeypatch)
    call(monkeypatch, known, "split", "--work", data / "w", "--seed", 1, "--otol", data / "otol", "--threads", 1)
    height = {"pr": 40.0, "qs": 60.0, "pqrs": 90.0}
    sides = {"pr": {"Pa", "Ra"}, "qs": {"Qa", "Sa"}, "pqrs": {"Pa", "Ra", "Qa", "Sa"}}
    genus = {i: n.split()[0] for n, i in SPECIES.items()} | {u: g for g, u in UID.items()}

    def request(url, payload=None, **_):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        asked = {genus[i] for i in ids if i in genus}
        age = next((height[n] for n in ("pr", "qs", "pqrs") if asked and asked <= sides[n]), 300.0)
        return {"found_ids": sorted(ids), "precomputed_age": age}

    monkeypatch.setattr(TimeTree.__init__, "__defaults__", (None, request, False, None))
    import backbone

    seed = data / "w/seed_01"
    common = ("--repo", REPO, "--otol", data / "otol", "--set", "backbone_build.col.enabled=false", "--set",
              "backbone_build.concordance.enabled=false", "--set", "backbone_build.reanchor.mode=off", "--set",
              "backbone_build.context=Metazoa", "--set", "backbone_build.ages.node_check.mode=off")
    for out, units, extra in ((data / "w/true", data / "A0/units", ()),
                              (seed / "off", seed / "merged", ("--taxonomy", seed / "taxonomy.tsv")),
                              (seed / "on", seed / "split", ("--taxonomy", seed / "taxonomy.tsv", "--graft-units",
                                                             seed / "split/graft_units.tsv"))):
        call(monkeypatch, backbone, *common, "--units", units, "--out", out, "--cache", out / "cache.json", *extra)
    assert call(monkeypatch, known, "score", "--work", data / "w", "--seeds", 1) == 1  # one pair is too few to judge
    verdict = json.loads((data / "w/known_151.json").read_text())
    assert verdict["verdict"] == "inconclusive" and all(verdict["checks"].values())
    row, = read_tsv(data / "w/known_151_seeds.tsv")
    assert (row["units"], row["recovered"], row["missing"]) == ("6", "6", "0")
    assert (row["units_by_species"], row["recovered_by_neighbour"]) == ("4", "2")
    assert row["controls_divided"] == row["clades_divided"] == "0"
    assert float(row["error_on"]) < 0.01 < 0.4 < float(row["error_off"])


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_merging_two_genera_decides_no_bin_that_was_undecided(data, monkeypatch):
    """A BIN with records of both genera of a pair has no genus in either run, and one of another genus keeps it."""
    path = data / "A0/units/filtered.tsv"
    records = read_tsv(path)
    like = {r["genus"]: r for r in records}
    more = [("torn", "Pa", 3), ("torn", "Qa", 2), ("Ra-one", "Pa", 1), ("Ra-one", "Ra", 8)]
    for unit, genus, n in more:
        records += [{**like[genus], "record_id": f"{unit}{genus}{i}", "unit_id": unit} for i in range(n)]
    write_tsv(path, records, list(records[0]))
    monkeypatch.setattr(known.Pool, "pairs", lambda self: {"family": [("Pa", "Qa", "pr")], "order": [], "control": []})
    make(data, monkeypatch)
    call(monkeypatch, known, "split", "--work", data / "w", "--seed", 1, "--otol", data / "otol", "--threads", 1)
    split = data / "w/seed_01/split"
    reps = {r["unit_id"]: r["genus"] for r in read_tsv(split / "representatives.tsv")}
    assert "torn" not in reps and reps["Ra-one"] == "Ra"
    members = {r["unit_id"]: r["graft_unit"] for r in read_tsv(split / "graft_unit_members.tsv")}
    assert len(members) == 6 and members == {u: reps[u] for u in members}


def test_neither_too_many_units_nor_a_mixed_one_counts_as_recovered():
    genus_of = {**{f"a{i}": "A" for i in range(10)}, **{f"b{i}": "B" for i in range(10)}}
    whole = {u: "P" if g == "A" else "P~2" for u, g in genus_of.items()}
    assert known.recovered(whole, genus_of) == set(genus_of)
    assert known.recovered(dict.fromkeys(genus_of, "P"), genus_of) == set()  # not divided
    each = {u: f"P~{i}" for i, u in enumerate(genus_of)}
    assert len(known.recovered(each, genus_of)) == 2  # every BIN a unit of its own
    stray = {**whole, "b0": "P"}  # 10 of A with 1 of B is 91% pure
    assert known.recovered(stray, genus_of) == {f"b{i}" for i in range(1, 10)}
    lost = {u: n for u, n in whole.items() if u != "a0"}
    assert known.recovered(lost, genus_of) == set(genus_of) - {"a0"}


def test_the_verdict():
    good = {"recovered": 96, "units": 100, "controls_divided": 0, "clades_divided": 0, "better": 1, "pairs": 50}
    assert known.judge([good, good])["verdict"] == "pass"
    for change in ({"recovered": 90}, {"controls_divided": 1}, {"clades_divided": 1}, {"better": 0}):
        assert known.judge([good, {**good, **change}])["verdict"] == "fail"
    assert known.judge([good, {**good, "pairs": 29}])["verdict"] == "inconclusive"
