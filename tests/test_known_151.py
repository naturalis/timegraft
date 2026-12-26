"""The known-answer test of #151 for Gate 1b (data/gates/gate-1b/runs) on made-up data."""

import json
import random
import shutil
import sys
from pathlib import Path

import pytest

from timegraft.seqio import read_tsv, write_tsv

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


def make(data, seeds=1):
    return known.make(data / "A0", data / "otol", data / "w", seeds)


def test_which_pairs_are_positives_and_which_controls(data, monkeypatch):
    seen = {}
    monkeypatch.setattr(known, "draw", lambda found, rng: seen.update(found) or [])
    assert make(data)["genera"] == 9
    pairs = {k: {frozenset(p[:2]) for p in v} for k, v in seen.items()}
    assert frozenset(("Pa", "Qa")) in pairs["family"] and frozenset(("Pa", "Sa")) in pairs["family"]
    assert {frozenset(("Ta", "Ua")), frozenset(("Pa", "Ra")), frozenset(("Qa", "Sa"))} <= pairs["control"]
    assert frozenset(("Va", "Wa")) not in pairs["family"] | pairs["control"]  # apart on the taxonomy's word only
    assert frozenset(("Pa", "Za")) in pairs["order"] and frozenset(("Pa", "Za")) not in pairs["family"]


def eligible(data, monkeypatch, newick, supported):
    """The pairs by kind where the synthesis is ``newick``; {Pa} and so on stand for a genus with two species."""
    clade = {g: f"(ott{u}0,ott{u}1)ott{u}" for g, u in UID.items()}
    species = {f"{g}{i}": f"ott{u}{i}" for g, u in UID.items() for i in range(3)}
    (data / "otol/opentree16.1/labelled_supertree.tre").write_text(newick.format(**clade, **species))
    (data / "otol/opentree16.1/annotations.json").write_text(
        json.dumps({"nodes": {n: {"supported_by": {"s": "x"}} for n in supported}}))
    seen = {}
    monkeypatch.setattr(known, "draw", lambda found, rng: seen.update(found) or [])
    make(data)
    return {k: {frozenset(p[:2]): p[2] for p in v} for k, v in seen.items()}


def test_a_stray_species_of_the_other_genus_makes_a_node_no_evidence(data, monkeypatch):
    """Qa two lies among the species of Pa: no supported node has all of one genus and none of the other."""
    rest = "{Sa},{Ta},{Ua},{Va},{Wa},{Za}"
    stray = "((({Pa},{Qa1},{Ra})evidence,{Qa0})ott" + str(UID["Qa"]) + "," + rest + ")ott3;"
    found = eligible(data, monkeypatch, stray, ("evidence",))
    assert frozenset(("Pa", "Sa")) in found["family"]  # evidence for others
    assert not any(frozenset(("Pa", "Qa")) in pairs for pairs in found.values())
    clean = "((({Pa},{Ra})evidence,{Qa})qa," + rest + ")ott3;"
    assert eligible(data, monkeypatch, clean, ("evidence", "qa"))["family"][frozenset(("Pa", "Qa"))] == "evidence"
    # with the stray, a further supported node that holds all of Pa and none of Qa is what separates them
    other = "(((({Pa},{Ra})inner,{Qa1})evidence,{Qa0})ott" + str(UID["Qa"]) + "," + rest + ")ott3;"
    assert eligible(data, monkeypatch, other, ("inner", "evidence"))["family"][frozenset(("Pa", "Qa"))] == "inner"


def test_a_third_genus_counts_only_with_a_species(data, monkeypatch):
    """Ra is a tip of its own, without species: it separates no pair, but the pair is no control either."""
    bare = "((({Pa},ott" + str(UID["Ra"]) + ")evidence,{Qa})qa,{Sa},{Ta},{Ua},{Va},{Wa},{Za})ott3;"
    found = eligible(data, monkeypatch, bare, ("evidence", "qa"))
    assert not any(frozenset(("Pa", "Qa")) in pairs for pairs in found.values())


def test_pairs_share_no_genus_and_one_kind_fills_up_for_the_other():
    pairs = {"family": [("a", "b", ""), ("a", "c", "")], "control": [("x", "y", "")],
             "order": [(f"g{i}", f"h{i}", "") for i in range(20)]}
    drawn = known.draw(pairs, random.Random(1), n=10)
    genera = [g for p in drawn for g in (p["genus_a"], p["genus_b"])]
    assert len(set(genera)) == len(genera)
    assert sorted(p["kind"] for p in drawn) == ["control", "family", *["order"] * 9]
    assert len({p["name"] for p in drawn}) == 11


def test_the_names_of_the_two_genera_are_nowhere_but_in_the_truth(data):
    make(data)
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
    make(data)
    split = data / "split"
    known.split(data / "w/seed_01", split, data / "otol", 1)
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
    assert known.judge([good] * 5)["verdict"] == "pass"
    for change in ({"recovered": 70}, {"controls_divided": 1}, {"clades_divided": 1}, {"better": 0}):
        assert known.judge([good] * 4 + [{**good, **change}])["verdict"] == "fail"
    assert known.judge([good] * 4 + [{**good, "pairs": 29}])["verdict"] == "inconclusive"
    for n in (0, 1, 4):  # part of the seeds is no result, however good
        assert known.judge([good] * n)["verdict"] == "inconclusive"


@pytest.fixture
def seed(tmp_path):
    """One pair of A (a0, a1) and B (b0, b1), divided as it should be; returns a function that scores it."""
    folder, built = tmp_path / "seed", tmp_path / "built"
    genus = {"a0": "A", "a1": "A", "b0": "B", "b1": "B"}
    unit = {u: "P" if g == "A" else "P~2" for u, g in genus.items()}
    tables = {
        folder / "pairs.tsv": [dict(name="P", kind="family", genus_a="A", genus_b="B", units_a=2, units_b=2)],
        folder / "truth.tsv": [dict(unit_id=u, name="P", genus=g, kind="family") for u, g in genus.items()],
        folder / "merged/representatives.tsv": [dict(unit_id=u, genus="P") for u in genus],
        built / "split/representatives.tsv": [dict(unit_id=u, genus=g) for u, g in unit.items()],
        built / "split/graft_unit_members.tsv": [dict(unit_id=u, genus="P", graft_unit=g, assigned_by="species")
                                                 for u, g in unit.items()],
        built / "split/graft_units.tsv": [dict(genus="P", graft_unit=g, n_units=2) for g in ("P", "P~2")]}
    trees = {"off": "(P:90,Z:90);", "on": "(P:40,P~2:60,Z:90);"}

    def score():
        for path, rows in tables.items():
            write_tsv(path, rows, list(rows[0]))
        for arm, newick in trees.items():
            (built / arm).mkdir(exist_ok=True)
            (built / arm / "backbone.tre").write_text(newick)
        return known.score_seed(folder, built, {"A": 40.0, "B": 60.0}, {"Z"})

    return {p.name if p.parent != folder / "merged" else "merged": rows for p, rows in tables.items()}, trees, score


def test_a_unit_without_a_place_in_the_backbone_is_not_recovered(seed):
    tables, trees, score = seed
    assert (score()["recovered"], score()["better"]) == (4, 1)
    trees["on"] = "(P:40,Z:90);"
    row = score()
    assert (row["recovered"], row["not_in_backbone"], row["units"], row["better"]) == (2, 2, 4, 0)
    assert row["error_on"] == float("inf")


@pytest.mark.parametrize("age", ["0", "nan"])
def test_an_age_that_is_no_age_stops_the_scoring(seed, age):
    _, trees, score = seed
    trees["on"] = f"(P:{age},P~2:60,Z:90);"
    with pytest.raises(SystemExit, match="stem of A has an age of"):
        score()


@pytest.mark.parametrize("table, change, message", [
    ("truth.tsv", lambda rows: rows.pop(), "than in pairs.tsv"),
    ("truth.tsv", lambda rows: rows.append(rows[0]), "once"),
    ("merged", lambda rows: rows.pop(), "merged representatives"),
    ("representatives.tsv", lambda rows: rows[0].update(genus="Q"), "another genus"),
    ("graft_unit_members.tsv", lambda rows: rows[0].update(graft_unit="P~2"), "members"),
    ("graft_unit_members.tsv", lambda rows: rows.pop(), "members"),
    ("graft_unit_members.tsv", lambda rows: rows.append({**rows[0], "unit_id": "c0"}), "members"),
    ("graft_units.tsv", lambda rows: rows.pop(), "not of the same run"),
])
def test_tables_that_do_not_belong_together_are_refused(seed, table, change, message):
    tables, _, score = seed
    change(tables[table])
    with pytest.raises(SystemExit, match=message):
        score()
