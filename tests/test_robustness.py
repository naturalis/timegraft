"""Step 2 of the preview criteria (#265), on made-up samples only."""

import hashlib
import json
import math
import random
import statistics

import dendropy
import numpy as np
import pytest

from timegraft import robustness, treeset
from timegraft.genera_check import BUILD_FILES, GENUS_COLUMNS, OF_MANIFEST, OTOL_FILES, SETTING_COLUMNS
from timegraft.genera_check import INPUT_COLUMNS as CHECKED_COLUMNS
from timegraft.placement import PLACEMENT_COLUMNS
from timegraft.replicates import write_rows
from timegraft.robustness import MEASURES, Case, Tree, contrast, exists, is_enough, judge, main, random_sets, spearman
from timegraft.sample_pd import INPUT_COLUMNS, RUN_COLUMNS, rooted
from timegraft.seqio import read_tsv
from timegraft.subtree import record_outputs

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


def seal(files):
    """As the two tools end: the checksums of what is in their folders now."""
    for folder in ("pd", "checked"):
        (files / folder / "outputs.tsv").unlink(missing_ok=True)
        record_outputs(files / folder)


def hundred(files):
    """100 replicates, which is what a real outcome needs."""
    path, about = files / "pd/replicates.tre", files / "pd/run.tsv"
    path.write_text("".join((path.read_text().splitlines(keepends=True) * 34)[:100]))
    about.write_text(about.read_text().replace("1,2,3", ",".join(map(str, range(1, 101)))))
    seal(files)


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
    for n in BUILD_FILES:
        if not (out / n).exists():
            write_rows(out / n, [{"unit_id": "x"}], ("unit_id",))
    write_rows(out / "replicates/seeds.tsv", [{"replicate": 1, "seed": 7}], ("replicate", "seed"))
    pins = {f"otol/{n}": str(i) * 64 for i, n in enumerate(OTOL_FILES)}
    (out / "manifest.json").write_text(json.dumps({
        "inputs": {"records": {"sha256": "r"}, "backbone": {"otol": {"files": pins}}},
        "configuration": {"effective": {"replicates": {"n": 100}, "backbone_build": {
            "enabled": True, "context": "Metazoa"}},
            "seeds": {"seeds_tsv_sha256": sha(out / "replicates/seeds.tsv")}}}))
    placed = [{"asv_id": f"asv_{t}", "status": "matched", "tip": t, "unit_id": t,
               "genus": "" if t == "G01_0" else t[:3]} for t in TIPS]
    placed[TIPS.index("G03_0")] |= {"status": "matched_ambiguous", "genus": "G03;G04"}
    write_rows(pd / "placements.tsv", [*placed, {"asv_id": "asv_away", "status": "unplaced"}], PLACEMENT_COLUMNS)
    write_rows(pd / "inputs.tsv", [{"input": "asvs", "sha256": sha(case / "asvs.fasta")},
                                   {"input": "asv_table", "sha256": sha(case / "asv_table.tsv")}], INPUT_COLUMNS)
    write_rows(pd / "run.tsv", [{"what": "settings", "value": "manifest"},
                                {"what": "manifest_sha256", "value": sha(out / "manifest.json")},
                                {"what": "replicates", "value": "1,2,3"}], RUN_COLUMNS)
    rng = random.Random(5)
    (pd / "replicates.tre").write_text("".join(newick(rng, TIPS) + "\n" for _ in range(3)))
    write_rows(checked / "genera.tsv",
               [{"genus": g, "status": "subtree", "on_polytomy": g in ("G04", "G05"), "not_one_clade": g == "G02",
                 "would_group": "family X" if g == "G04" else ""} for g in GENERA], GENUS_COLUMNS)
    write_rows(checked / "inputs.tsv", [
        *({"path": n, "sha256": digest, "checked_against": OF_MANIFEST} for n, digest in pins.items()),
        *({"path": out / n, "sha256": sha(out / n)} for n in (*BUILD_FILES, "replicates/seeds.tsv", "manifest.json"))],
        CHECKED_COLUMNS)
    settings = {"context": "Metazoa", "polytomies.taxonomy": "off", "graft_units.mode": "off"}
    write_rows(checked / "settings.tsv", [{"setting": f"backbone_build.{n}", "value": v, "from": OF_MANIFEST}
                                          for n, v in settings.items()], SETTING_COLUMNS)
    seal(tmp_path)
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
    hundred(files)
    assert call(files, out="hundred") == 0
    assert statistics.mode(r["limit"] for r in read_tsv(files / "hundred/outcome.tsv") if "sign" in r["test"]) == "95"
    read = {r["input"]: r["sha256"] for r in read_tsv(files / "hundred/inputs.tsv")}
    assert {str(files / "run" / n) for n in (*BUILD_FILES, "manifest.json", "replicates/seeds.tsv")} <= read.keys()
    assert all(sha(files / n) == digest for n, digest in read.items())


@pytest.mark.parametrize("file, old, new, says", [
    ("case/asv_table.tsv", "asv_away\t7", "asv_away\t8", "as it is now"),
    ("run/units_placed.tsv", "G02", "G03", "is not of the build"),
    ("run/units/filtered.tsv", "x", "y", "units/filtered.tsv differs"),
    ("run/provenance.tsv", "x", "y", "provenance.tsv differs"),
    ("run/replicates/seeds.tsv", "7", "8", "is not the run of"),
    ("run/manifest.json", "Metazoa", "Animalia", "pd was not made with the manifest"),
    ("checked/inputs.tsv", "0" * 64, "9" * 64, "other Open Tree files"),
    ("checked/settings.tsv", "Metazoa", "Animalia", "other settings"),
    ("pd/run.tsv", "1,2,3", "1,2", "has 3 trees, and run.tsv names 2"),
    ("case/samples.tsv", "p0_1", "p100_1+again", "lacks samples"),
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
    seal(files)
    assert call(files, *(() if "known" in says else ("--try-out",))) == 2
    assert says in capsys.readouterr().err and not (files / "found/outcome.tsv").exists()


@pytest.mark.parametrize("file", ["pd/placements.tsv", "pd/run.tsv", "pd/inputs.tsv", "pd/replicates.tre",
                                  "checked/genera.tsv", "checked/inputs.tsv", "checked/settings.tsv"])
def test_a_file_that_its_tool_did_not_write_is_refused(files, capsys, file):
    with open(files / file, "a") as handle:
        handle.write("\n")
    assert call(files, "--try-out") == 2 and "is not the file that was written there" in capsys.readouterr().err


def test_other_trees_of_the_same_tips_are_refused(files, capsys):
    hundred(files)
    path, rng = files / "pd/replicates.tre", random.Random(6)
    path.write_text("".join(newick(rng, TIPS) + "\n" for _ in range(100)))
    assert call(files) == 2 and "is not the file that was written there" in capsys.readouterr().err
    (files / "pd/outputs.tsv").unlink()
    assert call(files) == 2 and "has no outputs.tsv" in capsys.readouterr().err


def test_a_real_outcome_needs_the_manifest_of_the_build(files, capsys):
    hundred(files)
    (files / "run/manifest.json").unlink()
    assert call(files) == 2 and "no manifest.json in" in capsys.readouterr().err
    assert not (files / "found/outcome.tsv").exists()


def test_a_genera_check_with_another_manifest_is_refused(files, capsys):
    """The build files and the seeds are the same, as in a run that differs in its settings only."""
    hundred(files)
    path = files / "checked/inputs.tsv"
    path.write_text(path.read_text().replace(sha(files / "run/manifest.json"), "f" * 64))
    seal(files)
    assert call(files) == 2 and "checked was not made with the manifest" in capsys.readouterr().err


def test_a_hundred_replicates_are_those_numbered_1_to_100(files, capsys):
    hundred(files)
    path = files / "pd/run.tsv"
    path.write_text(path.read_text().replace("99,100", "99,101"))
    seal(files)
    assert call(files) == 2 and "numbered from 1" in capsys.readouterr().err


def test_a_case_without_any_known_genus_cannot_be_assessed(files, capsys):
    for name in ("run/units/representatives.tsv", "run/units_placed.tsv", "pd/placements.tsv"):
        rows = read_tsv(files / name)
        write_rows(files / name, [{**r, "genus": ""} for r in rows], tuple(rows[0]))
    seal(files)
    assert call(files, command="genera", out="genera.txt") == 2 and "cannot be assessed" in capsys.readouterr().err
    assert not (files / "genera.txt").exists()


def test_pooled_samples_keep_names_of_their_own(files, capsys):
    """The libraries p100_1 and again are one sample, and here another sample is already called that."""
    for name in ("case/samples.tsv", "case/asv_table.tsv"):
        path = files / name
        path.write_text(path.read_text().replace("p0_1\t", "p100_1+again\t"))
    table = read_tsv(files / "pd/inputs.tsv")
    table[1]["sha256"] = sha(files / "case/asv_table.tsv")
    write_rows(files / "pd/inputs.tsv", table, INPUT_COLUMNS)
    seal(files)
    assert call(files, "--try-out") == 2 and "would be called p100_1+again" in capsys.readouterr().err


@pytest.mark.parametrize("length", ["nan", "inf", "-1", None])
def test_a_tree_with_a_bad_length_is_refused(length):
    tip = ":1" if length is None else f":{length}"
    text = f"((a{tip},b{'' if length is None else ':1'}):1,c:2);"
    with pytest.raises(ValueError, match="branch of length"):
        Tree(text, ["a", "b", "c"])
    Tree("((a:0,b:0):0,c:0);", ["a", "b", "c"])


def test_what_is_undefined_agrees_with_nothing():
    nan = math.nan
    assert math.isnan(spearman(np.array([1, nan, 2]), np.array([1, nan, 2])))
    assert math.isnan(spearman(np.array([1, 2, 3.0]), np.array([1, math.inf, 2])))
    position, every = np.array([-2.0, -1, 1, 2]), np.ones(4, dtype=bool)
    for bad in (nan, math.inf):
        assert math.isnan(contrast("mpd", np.array([1, bad, 2, bad]), every, position))
        pairs = np.ones((4, 4))
        pairs[0, 2] = pairs[2, 0] = bad
        assert math.isnan(contrast("unifrac_weighted", pairs, every, position))
        assert not robustness.same_sign(bad, 1)
    assert math.isnan(robustness.largest([(0.1, "a"), (nan, "b"), (0.3, "c")])[0])


def test_trees_without_lengths_give_no_go(monkeypatch):
    """On one replicate no branch has a length: UniFrac, and the share of PD, are undefined there."""
    monkeypatch.setattr(robustness, "DRAWS", 5)
    monkeypatch.setattr(robustness, "ATTEMPTS", 50)
    case = made_up()
    case.reads[:, :] = 100
    case.reads[1:3] = 0                                                  # G00 is one ASV of 58: minor, but for the PD
    flat = Tree(f"({','.join(f'{t}:0' for t in TIPS)});", case.tip)
    found = judge(case, [*trees(2, case), flat], frozenset(["G00"]))
    got = outcome(found)
    for m in MEASURES:
        row = got[m, "highest median share of a position"]
        assert (row["result"], row["value"]) == ("fail", "") and "pd at" in row["detail"]
        assert got[m, "outcome"]["result"] == ("NO-GO" if m in robustness.OF_PAIRS else "conditional GO")
    assert {r["affected_pd"] for r in found["samples.tsv"]} == {""}
    # a pair of samples without any length between them, among others that are fine
    case = made_up()
    case.reads[:, :2] = 0
    case.reads[:2, 0] = case.reads[:2, 1] = 10
    text = newick(random.Random(4), TIPS)
    tree = Tree(text, case.tip)
    at = [tree.row[0], tree.row[1]]
    tree.length[[i for i, (a, b) in enumerate(zip(tree.start, tree.end)) if any(a <= x < b for x in at)]] = 0
    values = tree.measure(case.reads, np.ones(len(TIPS), dtype=bool))
    assert values["faith_pd"][0] == 0 and np.isnan(values["unifrac_unweighted"][0, 1])
    found = judge(case, [tree] * 3, frozenset(["G05"]))
    got = outcome(found)
    for m in ("unifrac_unweighted", "unifrac_weighted"):
        row = got[m, "pairs without a defined value"]
        assert (row["value"], row["limit"], row["result"]) == (1, 0, "fail")
        assert got[m, "rank correlation against random removals"]["result"] == "does not count"
        assert got[m, "outcome"]["result"] == "NO-GO"
    # nor does a random removal count that leaves such a pair
    every = np.ones(len(TIPS), dtype=bool)
    before = exists(case, every)
    full = robustness.medians([tree] * 3, case, every)[1]
    _, table = robustness.draw(case, [tree] * 3, frozenset(["G05"]), full, before, before, ["unifrac_unweighted"])
    tried = [r for r in table if "G00" not in r["genera"]]
    assert tried and not any(r["counts"] for r in tried)
    assert "the correlation is undefined" in {r["reason"] for r in tried}


@pytest.mark.parametrize("affected", [GENERA[:1], GENERA[:5]])
def test_a_measure_that_is_nowhere_defined_is_a_no_go(affected):
    """More than half of every sample stays, and still no pair of samples has a UniFrac to interpret."""
    case = made_up()
    case.reads[:, :] = 100
    flat = Tree(f"({','.join(f'{t}:0' for t in TIPS)});", case.tip)
    found = judge(case, [flat] * 3, frozenset(affected))
    got = outcome(found)
    for m in robustness.OF_PAIRS:
        assert got[m, "positions with enough samples"]["result"] == "pass"
        row = got[m, "pairs without a defined value"]
        assert (row["value"], row["result"]) == (math.comb(15, 2), "fail")
        assert "105 without the affected" in row["detail"]
        assert got[m, "outcome"]["result"] == "NO-GO"
    # without an affected genus the outcome is about the genera, and says that there is no value
    got = outcome(judge(case, [flat] * 3, frozenset()))
    assert "undefined for 105 pairs" in got["unifrac_weighted", "outcome"]["detail"]
    assert "undefined" not in got["mpd", "outcome"]["detail"]
