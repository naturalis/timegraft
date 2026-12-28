"""Step 2 of the preview criteria (#265), on made-up samples only."""

import hashlib
import math
import random
import statistics

import dendropy
import numpy as np
import pytest

from timegraft import robustness, treeset
from timegraft.genera_check import GENUS_COLUMNS
from timegraft.genera_check import INPUT_COLUMNS as CHECKED_COLUMNS
from timegraft.placement import PLACEMENT_COLUMNS
from timegraft.replicates import write_rows
from timegraft.robustness import MEASURES, Case, Tree, contrast, exists, is_enough, judge, main, random_sets, spearman
from timegraft.sample_pd import INPUT_COLUMNS, RUN_COLUMNS, rooted
from timegraft.seqio import read_tsv

GENERA = [f"G{i:02d}" for i in range(20)]
POSITIONS = (-500, 0, 100, 500, 2000)
TIPS = [f"{g}_{k}" for g in GENERA for k in range(3)]


def newick(rng, names):
    """A random dated tree of the genera, each a clade of its tips, with a root edge."""
    def join(parts, low, high):
        ages = sorted(rng.uniform(low, high) for _ in parts[1:])
        for age in ages:
            (a, x), (b, y) = (parts.pop(rng.randrange(len(parts))) for _ in "ab")
            parts.append((f"({a}:{age - x!r},{b}:{age - y!r})", age))
        return parts[0]
    text, age = join([join([(n, 0.0) for n in names if n.startswith(g)], 1, 9) for g in GENERA], 10, 60)
    return f"{text}:{70 - age!r};"


def made_up(seed=1, chance=0.5):
    rng = random.Random(seed)
    names = [f"p{p}_{r}" for p in POSITIONS for r in (1, 2, 3)]
    reads = np.array([[rng.randint(1, 500) if rng.random() < chance else 0 for _ in names] for _ in TIPS], dtype=float)
    return Case(names, [[n] for n in names], np.array([float(p) for p in POSITIONS for _ in range(3)]),
                [f"asv_{t}" for t in TIPS], list(TIPS), [frozenset([t[:3]]) for t in TIPS], reads)


def trees(n, case, seed=2):
    rng = random.Random(seed)
    return [Tree(newick(rng, TIPS), case.tip) for _ in range(n)]


def test_the_measures_are_those_of_sample_pd():
    case = made_up()
    case.tip[1] = case.tip[0]                                       # two ASVs that match one unit
    names = sorted(set(case.tip))
    text = newick(random.Random(3), names)
    for removed in ((), ("G00", "G07"), GENERA[1:]):
        keep = case.without(removed)
        samples = {}
        for i in np.flatnonzero(keep):
            for s, name in enumerate(case.samples):
                if case.reads[i, s]:
                    of = samples.setdefault(name, {})
                    of[case.tip[i]] = of.get(case.tip[i], 0) + case.reads[i, s]
        tree = dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, rooting="force-rooted")
        alpha, beta, _ = treeset.metrics(rooted(tree), samples)
        got, there = Tree(text, case.tip).measure(case.reads, keep), exists(case, keep)
        at = {name: s for s, name in enumerate(case.samples)}
        assert {case.samples[s] for s in np.flatnonzero(there["faith_pd"])} == samples.keys()
        for row in alpha:
            for m in ("mpd", "faith_pd"):
                assert got[m][at[row["sample"]]] == pytest.approx(row[m], nan_ok=True)
                assert there[m][at[row["sample"]]] == (not math.isnan(row[m]))
        for row in beta:
            for m in ("unifrac_unweighted", "unifrac_weighted"):
                assert got[m][at[row["sample_a"]], at[row["sample_b"]]] == pytest.approx(row[m], abs=1e-12)
        gone = [s for s, name in enumerate(case.samples) if name not in samples]
        assert np.isnan(got["faith_pd"][gone]).all() and np.isnan(got["unifrac_weighted"][gone]).all()


def test_ranks_with_ties():
    assert spearman(np.array([1.0, 2, 2, 4]), np.array([1.0, 3, 3, 9])) == pytest.approx(1)
    assert spearman(np.array([1.0, 2, 3]), np.array([3.0, 2, 1])) == pytest.approx(-1)
    assert spearman(np.array([1.0, 2, 3, 4]), np.array([1.0, 1 + 1e-13, 2, 3])) == pytest.approx(0.9486833)
    assert math.isnan(spearman(np.array([1.0, 2]), np.array([5.0, 5]))) and math.isnan(spearman(*[np.array([1.0])] * 2))


def test_the_contrast():
    position, every = np.array([-5.0, -1, 0, 1, 2]), np.ones(5, dtype=bool)
    values = np.array([4.0, 6, 99, 1, 2])
    assert contrast("mpd", values, every, position) == 1.5 - 5
    assert contrast("mpd", np.array([1.0, 2, 99, 2, 1]), every, position) == 0
    assert math.isnan(contrast("mpd", values, position >= 0, position))
    pairs = np.abs(values[:, None] - values[None, :])
    # across: 3, 2, 5, 4; on one side: 2 and 1
    assert contrast("unifrac_weighted", pairs, every, position) == pytest.approx(3.5 - 1.5)
    one_each = np.array([True, False, True, True, False])
    assert math.isnan(contrast("unifrac_weighted", pairs, one_each, position))
    assert not robustness.same_sign(0, 0) and not robustness.same_sign(math.nan, 1) and robustness.same_sign(-1, -2)


def test_enough_left_needs_both_sides_of_the_farm():
    case, every = made_up(), np.ones(15, dtype=bool)
    assert is_enough(case, every, every) == (True, sorted(POSITIONS))
    assert is_enough(case, every, case.position != 500)[0]
    assert not is_enough(case, every, case.position != -500)[0]          # four positions, none upstream
    few = every.copy()
    few[[3, 6]] = False
    assert not is_enough(case, few, every)[0]


def test_the_random_sets(monkeypatch):
    case = made_up()
    affected = frozenset(GENERA[:3])
    first = [s for s, _ in zip(random_sets(case, affected), range(50))]
    assert first == [s for s, _ in zip(random_sets(case, affected), range(50))]
    assert len(set(first)) == 50 and affected not in first and {len(s) for s in first} == {3}
    assert any(s & affected for s in first)
    # where there are few sets the search ends once all have been seen: 19 others of one genus
    assert len(list(random_sets(case, frozenset(["G05"])))) == 19
    big = made_up()
    big.genera[10:40] = [frozenset(["G00"])] * 30                        # no other genus has nearly as many ASVs
    assert not list(random_sets(big, frozenset(["G00"])))
    monkeypatch.setattr(robustness, "ATTEMPTS", 5)
    assert len(list(random_sets(case, affected))) <= 5


def outcome(found):
    return {(r["measure"], r["test"].split(":")[-1].strip()): r for r in found["outcome.tsv"]}


def test_a_minor_share_is_a_go_and_no_affected_genus_needs_no_test():
    case = made_up()
    found = outcome(judge(case, trees(3, case), frozenset()))
    assert len(found) == 4 and all(r["result"] == "GO" for r in found.values())
    case.reads[:, :] = 100
    case.reads[1:3] = 0                                                  # G00 is one ASV of 58
    found = outcome(judge(case, trees(3, case), frozenset(["G00"])))
    assert found["mpd", "outcome"]["result"] == "GO"
    assert found["mpd", "highest median share of a position"]["result"] == "pass"
    assert found["mpd", "largest difference between positions"]["value"] == pytest.approx(0)
    # every sample is the same, so no correlation is defined: that alone would be no GO
    assert found["mpd", "rank correlation against random removals"]["result"] == "fail"


def test_robust_against_chance_and_too_little_left(monkeypatch):
    monkeypatch.setattr(robustness, "DRAWS", 20)
    case = made_up(chance=0.6)
    found = judge(case, trees(4, case), frozenset(GENERA[:5]))
    got = outcome(found)
    for m in MEASURES:
        counted = [float(r["correlation"]) for r in found["draws.tsv"] if r["measure"] == m and r["counts"]]
        row = got[m, "rank correlation against random removals"]
        assert len(counted) == 20 and row["limit"] == sorted(counted)[0]          # the 5th percentile of 20
        assert row["result"] == ("pass" if row["value"] >= row["limit"] else "fail")
        signs = [r["same_sign"] for r in found["contrasts.tsv"] if r["measure"] == m]
        sign = got[m, "contrast has the same sign"]
        assert len(signs) == 4 == sign["limit"] and sign["value"] == sum(signs)
        both = row["result"] == sign["result"] == "pass"
        assert got[m, "outcome"]["result"] == ("GO" if both else "conditional GO")
    got = outcome(judge(case, trees(4, case), frozenset(GENERA[:15])))
    for m in MEASURES:
        assert got[m, "outcome"]["result"] == "NO-GO"
        assert got[m, "contrast has the same sign"]["result"] == "does not count"


def test_a_sample_that_loses_everything():
    case = made_up()
    case.reads[:, 0] = 0
    case.reads[0, 0] = 10                                                # only G00
    case.reads[:, 1] = 0                                                 # nothing in the tree
    found = judge(case, trees(3, case), frozenset(["G00"]))
    rows = {r["sample"]: r for r in found["samples.tsv"]}
    first, second = (rows[n] for n in case.samples[:2])
    assert [first[f"affected_{s}"] for s in ("asvs", "reads", "pd")] == [1, 1, 1]
    assert first["faith_pd_before"] and not first["faith_pd_after"] and not first["mpd_before"]
    assert second["affected_asvs"] == "" and not second["faith_pd_before"]
    at = found["positions.tsv"][0]
    assert (at["samples"], at["in_tree"], at["faith_pd_before"], at["faith_pd_eligible"]) == (3, 2, 2, 1)
    assert case.samples[0] in outcome(found)["faith_pd", "outcome"]["detail"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def files(tmp_path):
    """A case with two libraries of one sample, the results of sample_pd for it, a build, and genera_check on it."""
    case, out, pd, checked = (tmp_path / n for n in ("case", "run", "pd", "checked"))
    made = made_up()
    names = [f"asv_{t}" for t in TIPS] + ["asv_away"]
    case.mkdir()
    (case / "asvs.fasta").write_text("".join(f">{n}\nACGT\n" for n in names))
    table = [(s, a, int(made.reads[i, j])) for j, s in enumerate(made.samples) for i, a in enumerate(names[:-1])
             if made.reads[i, j]]
    table += [("p0_1", "asv_away", 7), ("again", names[0], 5)]
    write_rows(case / "asv_table.tsv", [dict(zip(("sample", "asv_id", "reads"), r)) for r in table],
               ("sample", "asv_id", "reads"))
    columns = ("sample", "site", "position", "replicate", "date", "marker", "primers", "batch")
    samples = [(n, "stream", n[1:].split("_")[0], n[-1]) for n in made.samples] + [("again", "stream", "100.0", "1")]
    write_rows(case / "samples.tsv", [dict(zip(columns, (*s, "2027-01-18", "COI", "x", "b"))) for s in samples],
               columns)
    # G01_0 was itself placed near G02, and has no genus of its own; G03_0 is an ASV equally near to two genera
    write_rows(out / "units/representatives.tsv",
               [{"unit_id": t, "genus": "" if t == "G01_0" else t[:3]} for t in TIPS], ("unit_id", "genus"))
    write_rows(out / "units_placed.tsv", [{"unit_id": "G01_0", "genus": "G02"}], ("unit_id", "genus"))
    write_rows(out / "backbone/genera.tsv", [{"genus": g} for g in GENERA], ("genus",))
    (out / "backbone/backbone.tre").write_text("(A,B);")
    (out / "manifest.json").write_text("{}")
    placed = [{"asv_id": f"asv_{t}", "status": "matched", "tip": t, "unit_id": t,
               "genus": "" if t == "G01_0" else t[:3]} for t in TIPS]
    placed[TIPS.index("G03_0")] |= {"status": "matched_ambiguous", "genus": "G03;G04"}
    write_rows(pd / "placements.tsv", [*placed, {"asv_id": "asv_away", "status": "unplaced"}], PLACEMENT_COLUMNS)
    write_rows(pd / "inputs.tsv", [{"input": "asvs", "sha256": sha(case / "asvs.fasta")},
                                   {"input": "asv_table", "sha256": sha(case / "asv_table.tsv")}], INPUT_COLUMNS)
    write_rows(pd / "run.tsv", [{"what": "settings", "value": "manifest"},
                                {"what": "manifest_sha256", "value": sha(out / "manifest.json")}], RUN_COLUMNS)
    rng = random.Random(5)
    (pd / "replicates.tre").write_text("".join(newick(rng, TIPS) + "\n" for _ in range(3)))
    write_rows(checked / "genera.tsv",
               [{"genus": g, "status": "subtree", "on_polytomy": g in ("G04", "G05"), "not_one_clade": g == "G02",
                 "would_group": "family X" if g == "G04" else ""} for g in GENERA], GENUS_COLUMNS)
    write_rows(checked / "inputs.tsv", [{"path": out / n, "sha256": sha(out / n)} for n in (
        "units_placed.tsv", "backbone/backbone.tre", "backbone/genera.tsv")], CHECKED_COLUMNS)
    return tmp_path


def call(files, *extra, command="test", out="found"):
    more = ["--genera-check", str(files / "checked")] if command == "test" else []
    return main([command, *(str(files / n) for n in ("case", "pd", "run")), "--out", str(files / out), *more, *extra])


def test_from_the_files_of_a_case(files, monkeypatch, capsys):
    monkeypatch.setattr(robustness, "DRAWS", 5)
    assert call(files, command="genera", out="genera.txt") == 0
    assert (files / "genera.txt").read_text().split() == GENERA
    case = robustness.read_case(files / "case", files / "pd", files / "run")
    assert len(case.samples) == 15 and "p100_1+again" in case.samples and "asv_away" not in case.asvs
    genera = dict(zip(case.asvs, case.genera))
    assert genera["asv_G01_0"] == {"G02"} and genera["asv_G03_0"] == {"G03", "G04"}
    assert call(files) == 2 and "the criteria are for 100" in capsys.readouterr().err
    assert not (files / "found/outcome.tsv").exists()
    assert call(files, "--try-out") == 0
    results = {r["result"] for r in read_tsv(files / "found/outcome.tsv") if r["test"] == "outcome"}
    assert results and all(r.startswith("try-out, no outcome") for r in results)
    # G02 and G04 are affected: their six ASVs, the one placed near G02, and the one near G03 and G04 alike
    gone = {f"asv_{t}" for t in TIPS if t[:3] in ("G02", "G04")} | {"asv_G01_0", "asv_G03_0"}
    row = {r["sample"]: r for r in read_tsv(files / "found/samples.tsv")}["p0_1"]
    reads = {r["asv_id"]: int(r["reads"]) for r in read_tsv(files / "case/asv_table.tsv")
             if r["sample"] == "p0_1" and r["asv_id"] != "asv_away"}
    assert float(row["affected_asvs"]) == pytest.approx(len(gone & reads.keys()) / len(reads), abs=1e-5)
    assert float(row["affected_reads"]) == pytest.approx(
        sum(n for a, n in reads.items() if a in gone) / sum(reads.values()), abs=1e-5)
    every, less = ([(r["sample"], r["asv_id"], r["reads"]) for r in read_tsv(files / "found" / name)]
                   for name in robustness.TABLES)
    assert set(less) == {r for r in every if r[1] not in gone} and ("p0_1", "asv_away", "7") in less
    given = read_tsv(files / "case/asv_table.tsv")
    assert sum(int(n) for *_, n in every) == sum(int(r["reads"]) for r in given)
    first = sum(int(r["reads"]) for r in given if r["asv_id"] == "asv_G00_0" and r["sample"] in ("p100_1", "again"))
    assert ("p100_1+again", "asv_G00_0", str(first)) in every
    with_100 = (files / "pd/replicates.tre").read_text().splitlines(keepends=True) * 34
    (files / "pd/replicates.tre").write_text("".join(with_100[:100]))
    assert call(files, out="hundred") == 0
    assert statistics.mode(r["limit"] for r in read_tsv(files / "hundred/outcome.tsv") if "sign" in r["test"]) == "95"


@pytest.mark.parametrize("file, old, new, says", [
    ("case/asv_table.tsv", "asv_away\t7", "asv_away\t8", "as it is now"),
    ("run/units_placed.tsv", "G02", "G03", "is not of the build"),
    ("run/manifest.json", "{}", "{ }", "was not made with the manifest"),
    ("pd/run.tsv", "settings\tmanifest", "settings\tmanifest_unverified", "is not known to be of"),
    ("checked/genera.tsv", "G07\tsubtree", "G07\tnot_in_build", "lacks 1 genera of the samples"),
    ("checked/genera.tsv", "False", "no", "not True or False"),
    ("case/samples.tsv", "again\tstream\t100.0\t1", "again\tstream\t100.0\t", "no replicate for again"),
    ("case/samples.tsv", "\t-500\t", "\tupstream\t", "is no distance from the farm"),
    ("pd/replicates.tre", "G07_1", "G07_9", "other tips than the samples")])
def test_data_that_do_not_belong_together_are_refused(files, capsys, file, old, new, says):
    text = (files / file).read_text()
    assert old in text
    (files / file).write_text(text.replace(old, new))
    assert call(files, *(() if "known" in says else ("--try-out",))) == 2
    assert says in capsys.readouterr().err and not (files / "found/outcome.tsv").exists()
