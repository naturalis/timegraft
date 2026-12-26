"""Scoring a run against dated trees (#157 to #159), on made-up runs and trees only."""

import csv
import hashlib
import itertools
import json
import math
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import dendropy
import numpy as np
import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "data/validation/scripts"))
import score_trees as st  # noqa: E402
import bin_names  # noqa: E402
import run_files  # noqa: E402
import scoring_inventory  # noqa: E402

from timegraft.replicates import DRAW_COLUMNS, Settings, derive_seed, rate_factor, write_rows  # noqa: E402

GENERA = [f"G{i:02d}" for i in range(14)]
REPLICATES = {"n": 20, "seed": 3, "sources": {"genus_crowns": True}}


def read(text):
    return dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, rooting="force-rooted")


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ------------------------------------------------------------------------------------------ the measures


def test_quartets_against_the_definition():
    """A quartet's split is the pair whose path does not meet that of the other two; here read off the clades."""
    def state(tree, four):
        sides = [s & set(four) for s in st.clades(tree)]
        for k, pair in enumerate(((0, 1), (0, 2), (0, 3))):
            one = {four[i] for i in pair}
            if any(s in (one, set(four) - one) for s in sides):
                return k
        return 3

    rng = random.Random(1)
    labels = list("abcdefg")
    for _ in range(40):
        def clade(names):
            if len(names) == 1:
                return names[0]
            rng.shuffle(names)
            cuts = sorted(rng.sample(range(1, len(names)), rng.choice([1, 1, min(2, len(names) - 1)])))
            parts = [names[i:j] for i, j in zip([0, *cuts], [*cuts, len(names)])]
            return "(" + ",".join(f"{clade(p)}:{rng.choice([0, 1, 1, 1])}" for p in parts) + ")"
        tree = read(clade(labels[:]) + ";")
        want = [state(tree, four) for four in itertools.combinations(labels, 4)]
        assert st.quartet_states(st.levels(tree, labels)).tolist() == want


def test_distances_of_small_trees():
    one, other = read("(((a:1,b:1):1,c:2):1,(d:1,e:1):2);"), read("(((a:1,c:1):1,b:2):1,(d:1,e:1):2);")
    assert st.clade_distance(one, one) == 0
    assert st.clade_distance(one, other) == pytest.approx(2 / 6)
    assert math.isnan(st.clade_distance(read("(a:1,b:1);"), read("(a:1,b:1);")))
    assert st.patristic(one, list("abcde")).tolist() == [2, 4, 6, 6, 4, 6, 6, 6, 6, 2]
    star = read("(a:1,b:1,c:1,d:1,e:1);")
    assert (st.quartet_states(st.levels(star, list("abcde"))) == 3).all()


def test_quartets_that_are_not_resolved():
    """Another split costs 1 and no split 2/3; what the dated tree leaves open does not count."""
    truth = np.array([0, 1, 2, 3, 3])
    assert st.quartet_distance(np.array([0, 1, 2, 0, 3]), truth) == 0
    assert st.quartet_distance(np.array([1, 1, 2, 0, 3]), truth) == pytest.approx(1 / 3)
    assert st.quartet_distance(np.array([3, 1, 2, 0, 3]), truth) == pytest.approx(2 / 9)
    assert st.quartet_distance(np.array([3, 3, 3, 3, 3]), truth) == pytest.approx(2 / 3)
    assert math.isnan(st.quartet_distance(np.array([0, 1]), np.array([3, 3])))
    guesses = np.random.default_rng(1).integers(0, 3, 20000)    # a guess costs as much as no split
    assert st.quartet_distance(guesses, np.zeros(20000, int)) == pytest.approx(st.GUESS, abs=0.01)


def test_genera_that_a_tree_contradicts():
    genera = {"A": {"a1", "a2"}, "B": {"b1", "b2"}}
    for text, want in (("((a1:1,a2:1):1,(b1:1,b2:1):1);", set()), ("((a1:1,b1:1):1,(a2:1,b2:1):1);", {"A", "B"}),
                       ("(((a1:1,b1:1):1,b2:1):1,a2:1);", {"A", "B"}), ("(((b1:1,b2:1):1,a1:1):1,a2:1);", {"A"}),
                       ("(a1:1,b1:1,a2:1,b2:1);", set()), ("((a1:1,b1:1):0,a2:1,b2:1);", set())):
        assert st.not_clades(read(text), genera) == want


def test_the_sign_test():
    assert st.sign_test(9, 1) == pytest.approx(11 / 1024)
    assert st.sign_test(0, 0) == 1
    assert st.sign_test(5, 5) > 0.5


# -------------------------------------------------------------------------------------- a run and its trees


def random_clade(names, age, rng):
    """A random tree of ``names`` with its root at ``age``."""
    if len(names) == 1:
        return names[0], 0.0
    names = names[:]
    rng.shuffle(names)
    cut = rng.randrange(1, len(names))
    sides = []
    for part in (names[:cut], names[cut:]):
        text, own = random_clade(part, age * rng.uniform(0.5, 0.9), rng)
        sides.append(f"{text}:{age - own}")
    return f"({','.join(sides)})", age


def grafted(backbone, subtrees):
    for genus, (text, age) in subtrees.items():
        backbone = backbone.replace(f"{genus}:", f"{text}:-{age}+")
    # the stem of a genus is shortened by the age of its crown
    out, i = "", 0
    while (j := backbone.find(":-", i)) >= 0:
        k = backbone.index("+", j)
        end = min(x for x in (backbone.find(c, k) for c in ",)") if x >= 0)
        out += backbone[i:j] + f":{float(backbone[k + 1:end]) - float(backbone[j + 2:k])!r}"
        i = end
    return out + backbone[i:]


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    """A run of 14 genera with six units each, and replicates whose genus crowns vary around those of the point run."""
    folder = tmp_path_factory.mktemp("score")
    rng = random.Random(157)
    out = folder / "run"
    backbone = random_clade(GENERA, 100.0, rng)[0]
    units = {g: [f"{g}u{i}" for i in range(6)] for g in GENERA}
    stem = {leaf.taxon.label: leaf.edge.length for leaf in read(backbone + ";").leaf_node_iter()}
    subtrees = {g: random_clade(us, stem[g] * 0.5, rng) for g, us in units.items()}
    point = grafted(backbone, subtrees)
    (folder / "backbone.tre").write_text(backbone + ";")
    write_rows(out / "backbone/node_ages.tsv",
               [{"node": f"n{i}", "source": "timetree_fit" if i % 2 else "interpolated"} for i in range(60)],
               ("node", "source"))
    (out / "grafted.tre").write_text(point + ";")
    table = [{"unit_id": u, "genus": g} for g, us in units.items() for u in us]
    write_rows(out / "units/representatives.tsv", table, ("unit_id", "genus"))
    write_rows(out / "units/screened_representatives.tsv", table, ("unit_id", "genus"))
    write_rows(out / "genera/singles.tsv", [], ("genus", "unit_id"))
    write_rows(out / "units_placed.tsv", [], ("unit_id", "reason", "status", "nearest_units", "genus", "identity"))
    write_rows(out / "provenance.tsv",
               [{"genus": g, "crown_age": subtrees[g][1], "crown_source": "timetree" if i % 2 else "midpoint"}
                for i, g in enumerate(GENERA)], ("genus", "crown_age", "crown_source"))
    settings = Settings.from_config(REPLICATES)
    (out / "replicates/backbone").mkdir(parents=True)
    parts = []
    for r in settings.replicates():
        (out / f"replicates/backbone/{r:03d}.tre").write_text(backbone + ";")
        for g, (text, age) in subtrees.items():
            scale = rng.uniform(0.6, 1.4)
            tree = read(text + ";")
            tree.scale_edges(scale)
            parts.append({"replicate": r, "genus": g, "seed": 0, "crown_age": age * scale,
                          "newick": tree.as_string("newick", suppress_rooting=True).strip()})
    write_rows(out / "replicates/genus/shard_0.tsv.gz", parts, ("replicate", "genus", "seed", "crown_age", "newick"))
    write_rows(out / "replicates/seeds.tsv",
               [{"replicate": r, "seed": derive_seed(3, r)} for r in settings.replicates()], ("replicate", "seed"))
    write_rows(out / "replicates/draws/backbone.tsv",
               [row for r in settings.replicates() for row in rate_factor(settings, r)[1]], DRAW_COLUMNS)
    (folder / "config.yaml").write_text(yaml.safe_dump({
        "marker": "coi", "backbone": str(folder / "backbone.tre"), "prune_empty": True, "replicates": REPLICATES,
        "markers": {"coi": {"placement": {"height": "rate"}, "crown_age": {"rate": 0.0115}}}}))
    return folder, point, units


def dated(folder, text, units, *, unit_ma=1.0, chosen="calibration", extra=(), change=lambda row: row):
    """A folder of dated trees with the one in ``text``, whose tips are the units' names in lower case."""
    names = [u for us in units.values() for u in us]
    for u in names:
        text = text.replace(f"{u}:", f"{u.lower()}:")
    (folder / "mappings").mkdir(parents=True, exist_ok=True)
    (folder / "tree.nwk").write_text(text + ";")
    columns = ("tip", "name", "col_id", "units", "mapped", "ingroup")
    table = [dict(zip(columns, (u.lower(), u, f"c{u}", f"{u}(3)", "yes", "yes"))) for u in names]
    write_rows(folder / "mappings/x1.tsv", [change(r) for r in table] + list(extra), columns)
    write_rows(folder / "scoring.tsv", [{"id": "x1", "part": "", "set": chosen, "phylum": "P", "file": "tree.nwk",
                                         "schema": "newick", "unit_ma": unit_ma}],
               ("id", "part", "set", "phylum", "file", "schema", "unit_ma"))
    return folder / "scoring.tsv"


def score(case, trees, out, *extra):
    folder = case[0]
    code = st.main([str(folder / "run"), "--configfile", str(folder / "config.yaml"), "--trees", str(trees),
                    "--out", str(out), *extra])
    return code


def verdict(out):
    return {r["metric"]: r["verdict"] for r in rows(out / "verdict.tsv")}


def test_a_tree_equal_to_the_run(case, tmp_path):
    folder, point, units = case
    assert score(case, dated(tmp_path, point, units), tmp_path / "out") == 0
    nodes = rows(tmp_path / "out/nodes.tsv")
    assert len(nodes) == 14 * 6 - 1
    assert all(n["matches"] == "yes" and float(n["error_factor"]) == pytest.approx(1, abs=1e-6) for n in nodes)
    assert {n["source"] for n in nodes} == set(st.SOURCES)
    # the source follows the crown of the genus, and above the genera the row of the node in node_ages.tsv
    assert {n["source"] for n in nodes if n["genus"] == "G00"} == {"barcode_crown"}
    assert {n["source"] for n in nodes if n["genus"] == "G01"} == {"timetree_crown"}
    assert next(n for n in nodes if n["n_species"] == "84")["source"] == "interpolated"
    # the crowns vary around the point, so their ages are inside the intervals
    assert all(n["covered"] == "yes" and float(n["lower"]) < float(n["age"]) < float(n["upper"])
               for n in nodes if n["genus"])
    genera = rows(tmp_path / "out/genera.tsv")
    assert len(genera) == 14 and all(float(g["quartet_distance"]) == 0 and g["counts"] == "yes" for g in genera)
    assert all(0.4 < float(g["b2_median"]) < 0.9 and float(g["b1"]) == pytest.approx(2 / 3) for g in genera)
    tree, = rows(tmp_path / "out/trees.tsv")
    assert float(tree["clade_distance"]) == float(tree["genus_clade_distance"]) == 0
    assert float(tree["patristic"]) == pytest.approx(1)
    found = verdict(tmp_path / "out")
    assert found["G2.1"] == "fail" and found["G2.3"] == "pass"     # 100% covered is above 98%
    assert found["G2.2 timetree"] == "not compared"


def another_run(case, folder, *, scale=1.0, without=(), replicates=True):
    """The run of ``case`` with every age times ``scale`` and without the units ``without``."""
    source, point, _ = case
    shutil.copytree(source / "run", folder / "run")
    for name in ("backbone.tre", "config.yaml"):
        shutil.copy(source / name, folder / name)
    tree = read(point + ";")
    tree.scale_edges(scale)
    if without:
        tree = st.prune(tree, st.tips(tree) - set(without))
    (folder / "run/grafted.tre").write_text(tree.as_string("newick", suppress_rooting=True, unquoted_underscores=True))
    config = yaml.safe_load((folder / "config.yaml").read_text())
    config["backbone"] = str(folder / "backbone.tre")
    (folder / "config.yaml").write_text(yaml.safe_dump(config))
    return (folder,)


def test_ages_that_are_off_by_a_factor(case, tmp_path):
    folder, point, units = case
    # the same tree in another unit of time, with every age three times as large
    assert score(case, dated(tmp_path / "b", point, units, unit_ma=3), tmp_path / "three") == 0
    for n in rows(tmp_path / "three/nodes.tsv"):
        assert float(n["error_factor"]) == pytest.approx(3, rel=1e-6) and n["covered"] == "no"
    total = next(r for r in rows(tmp_path / "three/summary.tsv") if r["nodes"] == "matching" and r["group"] == "all")
    assert float(total["median_ratio"]) == pytest.approx(1 / 3) and float(total["coverage"]) == 0


def test_against_the_legacy_run(case, tmp_path, capsys):
    """The run's ages change, never those of the reference."""
    folder, point, units = case
    trees = dated(tmp_path / "trees", point, units)
    older = another_run(case, tmp_path / "older", scale=3)
    plain = ("--replicates", "none")
    assert score(case, trees, tmp_path / "exact", *plain) == 0
    assert score(older, trees, tmp_path / "three", *plain) == 0
    assert score(case, trees, tmp_path / "better", *plain, "--legacy", str(tmp_path / "three")) == 0
    assert score(older, trees, tmp_path / "worse", *plain, "--legacy", str(tmp_path / "exact")) == 0
    for name, want in (("better", "pass"), ("worse", "fail")):
        assert {verdict(tmp_path / name)[f"G2.2 {s}"] for s in st.SOURCES} == {want}
        assert all(p["paired"] == p["matching"] != "0" for p in rows(tmp_path / name / "pairs.tsv"))
    # the same node numbers and species, but another reference: refused, not compared
    capsys.readouterr()
    for name, change in (("unit", {"unit_ma": 3}), ("mapping", {"change": lambda r: dict(r, units=r["units"][:-3]
                                                                                        + "(4)")})):
        other = dated(tmp_path / name, point, units, **change)
        assert score(case, other, tmp_path / f"{name}_out", *plain, "--legacy", str(tmp_path / "three")) == 1
        assert "other dated trees, mappings" in capsys.readouterr().err
        assert not (tmp_path / f"{name}_out/verdict.tsv").exists()
    assert score(case, trees, tmp_path / "self", *plain, "--legacy", str(tmp_path / "exact")) == 1
    assert "this same run" in capsys.readouterr().err
    (tmp_path / "exact/scoring.json").unlink()
    assert score(older, trees, tmp_path / "old", *plain, "--legacy", str(tmp_path / "exact")) == 1


def test_runs_that_have_other_species(case, tmp_path):
    folder, point, units = case
    trees = dated(tmp_path, point, units)
    other = another_run(case, tmp_path / "other", scale=2, without=["G01u0", "G02u3"])
    here = another_run(case, tmp_path / "here", without=["G01u1"])
    plain = ("--replicates", "none")
    assert score(other, trees, tmp_path / "legacy", *plain) == 0
    assert score(here, trees, tmp_path / "out", *plain, "--legacy", str(tmp_path / "legacy")) == 0
    pairs = rows(tmp_path / "out/pairs.tsv")
    assert sum(int(p["other_species"]) for p in pairs) > 0       # the root has other species in the two runs
    for p in pairs:
        assert int(p["matching"]) == sum(int(p[c]) for c in ("not_in_legacy", "other_species", "not_matching_in_legacy",
                                                             "paired"))
    ours, theirs = ({n["node"]: n["species"] for n in rows(tmp_path / f"{f}/nodes.tsv")} for f in ("out", "legacy"))
    assert sum(int(p["paired"]) for p in pairs) == sum(ours[n] == theirs.get(n) for n in ours)
    # over the units both have, every node is compared
    assert score(other, trees, tmp_path / "legacy2", *plain, "--shared-with", str(here[0] / "run")) == 0
    assert score(here, trees, tmp_path / "out2", *plain, "--shared-with", str(other[0] / "run"),
                 "--legacy", str(tmp_path / "legacy2")) == 0
    pairs = rows(tmp_path / "out2/pairs.tsv")
    assert sum(int(p["paired"]) for p in pairs) == 84 - 3 - 1 == sum(int(p["matching"]) for p in pairs)
    assert not {"cG01u0", "cG01u1", "cG02u3"} & {r["species"] for r in rows(tmp_path / "out2/species.tsv")}
    assert {verdict(tmp_path / "out2")[f"G2.2 {s}"] for s in st.SOURCES} == {"pass"}


def test_pairs_need_the_same_units():
    """One species, represented by another BIN in the other run, is not the same node."""
    node = {"tree": "x", "part": "", "node": 1, "species": "a;b", "units": "A;B", "age": 5.0, "matches": True,
            "source": "timetree", "error_factor": 2.0}
    old = {**node, "node": "1", "age": "5.0", "matches": "yes", "error_factor": "inf"}
    assert st.pair_up([node], [old])["timetree"]["paired"] == 1
    assert st.pair_up([node], [{**old, "units": "A;C"}])["timetree"]["other_species"] == 1
    assert st.pair_up([node], [{**old, "matches": "no"}])["timetree"]["not_matching_in_legacy"] == 1
    assert st.pair_up([{**node, "matches": False}], [{**old, "node": "2"}])["timetree"]["matching_in_legacy_only"] == 1
    with pytest.raises(ValueError, match="5.0 Ma here"):
        st.pair_up([node], [{**old, "age": "6"}])


def test_medians_with_infinite_errors():
    inf = math.inf
    assert st.median([1, inf, 2]) == 2 and st.median([inf, 1, inf]) == inf
    assert st.median([1, 2, inf, inf]) == inf and st.median([inf, inf]) == inf and st.median([1, 2, 4, inf]) == 3
    assert math.isnan(st.median([]))
    base = {"tree": "x", "part": "", "phylum": "P", "species": "a;b", "units": "A;B", "age": 5.0, "matches": True,
            "source": "timetree", "pinned": False, "ages": []}
    nodes = [{**base, "node": i, "run_age": age, "error_factor": st.error_factor(age, 5.0)}
             for i, age in enumerate((0.0, 0.0, 10.0, 10.0))]
    old = [{**n, "node": str(n["node"]), "matches": "yes", "error_factor": e} for n, e in zip(nodes, "3333")]
    found = next(v for v in st.verdicts(nodes, [], st.pair_up(nodes, old)) if v["metric"] == "G2.2 timetree")
    assert found["verdict"] == "fail" and "inf against 3 on the 4 nodes" in found["value"]
    found = next(v for v in st.verdicts(nodes[1:], [], st.pair_up(nodes[1:], old)) if v["metric"] == "G2.2 timetree")
    assert found["verdict"] == "pass" and "2 against 3 on the 3 nodes" in found["value"]
    assert {r["median_error_factor"] for r in st.summarise(nodes)} == {inf}


def test_random_trees_have_the_age_of_the_crown(case, tmp_path, monkeypatch):
    """B2 is made at the crown of the genus in grafted.tre: with edges too short to resolve anything it is a star."""
    folder, point, units = case
    trees = dated(tmp_path, point, units)
    heights = {}
    plain = st.local_yule

    def seen(names, height, rng):
        heights[names[0][:3]] = height
        return plain(names, height, rng)

    monkeypatch.setattr(st, "local_yule", seen)
    assert score(case, trees, tmp_path / "out", "--replicates", "none") == 0
    crowns = {r["genus"]: float(r["crown_age"]) for r in rows(folder / "run/provenance.tsv")}
    assert heights == pytest.approx(crowns, abs=1e-5)
    usual = {g["genus"]: float(g["b2_median"]) for g in rows(tmp_path / "out/genera.tsv")}
    # a run whose crowns are at 0, or so low that no edge is longer than ZERO
    for name, scale in (("zero", 0.0), ("low", 1e-9)):
        run = another_run(case, tmp_path / name, scale=scale)
        assert score(run, trees, tmp_path / f"{name}_out", "--replicates", "none") == 0
        genera = rows(tmp_path / f"{name}_out/genera.tsv")
        assert len(genera) == 14 and all(float(g["b2_median"]) == float(g["b1"]) == float(g["quartet_distance"])
                                         == pytest.approx(2 / 3) and g["closer_than_random"] == "tie" for g in genera)
    assert all(v < 1 for v in usual.values())


def test_what_counts_for_gate_2(case, tmp_path, monkeypatch, capsys):
    folder, point, units = case
    # a repository of its own with the reference set in it, as the real one is not to be changed
    repo = tmp_path / "repo"
    base = repo / "data/validation"
    monkeypatch.setattr(st, "REPO", repo)

    def git(*args):
        subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
                       check=True, capture_output=True)

    trees = dated(base, point, units, chosen="test")
    write_rows(base / "split.tsv", [{"id": i, "set": "test", "phylum": "P", "marker_test": "COI", "status": s}
                                        for i, s in (("x1", "in hand"), ("x2", "pending"), ("x3", "dropped"))],
               ("id", "set", "phylum", "marker_test", "status"))
    legacy = another_run(case, tmp_path / "legacy", scale=2)
    overlay = yaml.safe_load(st.LEGACY.read_text())

    def manifest(run, extra, inputs=None):
        cfg = yaml.safe_load((run[0] / "config.yaml").read_text())
        cfg["backbone_build"] = extra.get("backbone_build", {})
        for key, value in extra.get("markers", {}).get("coi", {}).items():
            cfg["markers"]["coi"][key] = {**cfg["markers"]["coi"].get(key, {}), **value}
        path = run[0] / "manifest.json"
        seeds = hashlib.sha256((run[0] / "run/replicates/seeds.tsv").read_bytes()).hexdigest()
        path.write_text(json.dumps({"build": run[0].name, "code": {"commit": "b0"},
                                    "inputs": inputs or {"bold_package": {"sha256": "p0"}, "records": {"sha256": "r0"}},
                                    "configuration": {"effective": cfg, "seeds": {"seeds_tsv_sha256": seeds}}}))
        (repo / f"{run[0].name}.json").write_text(json.dumps(run_files.run_files(
            run[0] / "run", path, run_files.backbone_of(run[0] / "run", path))))
        return path

    ours = another_run(case, tmp_path / "ours")
    manifests = {ours[0]: manifest(ours, {}), legacy[0]: manifest(legacy, overlay)}

    def run(which, out, *extra):
        assert st.main([str(which[0] / "run"), "--manifest", str(manifests[which[0]]), "--trees", str(trees), "--set",
                        "test", "--run-files", str(repo / f"{which[0].name}.json"), "--out", str(tmp_path / out),
                        *extra]) == 0
        return {r["metric"]: r["standing"] for r in rows(tmp_path / out / "verdict.tsv")}

    write_rows(base / "bin_names.tsv", [{"unit": u, "name": u, "records": 3, "exact": 3} for us in units.values()
                                        for u in us], bin_names.COLUMNS)
    (base / "bin_names.json").write_text(json.dumps({
        "package_sha256": "p0", "bin_names_sha256": scoring_inventory.sha256(base / "bin_names.tsv")}))
    summary = {"id": "x1", "marker": "COI", "unit_source_sha256": "p0",
               "mapping_sha256": scoring_inventory.sha256(base / "mappings/x1.tsv")}
    write_rows(base / "mappings/summary.tsv", [summary], tuple(summary))
    listed = scoring_inventory.inventory(base)
    assert [(r["id"], r["scored"]) for r in listed] == [("x1", "yes"), ("x2", "no")]
    write_rows(base / "inventory.tsv", listed, scoring_inventory.COLUMNS)
    git("init", "-q")
    git("add", "data/validation/scoring.tsv")
    git("commit", "-qm", "start")
    found = run(ours, "uncommitted", "--replicates", "none")["G2.3"]     # all there and consistent, but not committed
    assert all(f"{name} is not committed" in found for name in ("inventory.tsv", "split.tsv", "bin_names.tsv",
                                                                "mappings/summary.tsv", "ours.json"))
    git("add", "-A")
    git("commit", "-qm", "all")
    capsys.readouterr()
    found = run(ours, "whole")
    assert found["G2.1"] == found["G2.3"] == "official" and found["G2.2 timetree"] == "diagnostic: no legacy scores"
    assert "without a dated tree to score: x2" in capsys.readouterr().out
    about = json.loads((tmp_path / "whole/scoring.json").read_text())
    assert about["replicates"] == {"scored": list(range(1, 21)), "in_run": 20}
    assert about["declared_but_not_scored"] == ["x2"] and about["run"]["commit"] == "b0"
    # the same set somewhere else, whatever it has next to it
    shutil.copytree(base, tmp_path / "elsewhere")
    assert st.main([str(ours[0] / "run"), "--manifest", str(manifests[ours[0]]), "--run-files", str(repo / "ours.json"),
                    "--trees", str(tmp_path / "elsewhere/scoring.tsv"), "--set", "test", "--replicates", "none",
                    "--out", str(tmp_path / "custom")]) == 0
    assert all("not the dated trees of this repository" in r["standing"]
               for r in rows(tmp_path / "custom/verdict.tsv"))
    assert set(run(ours, "some", "--replicates", "1-5").values()) == {
        "diagnostic: not all replicates", "diagnostic: not all replicates; no legacy scores"}
    assert run(ours, "apart", "--replicates", "none")["G2.3"] == "diagnostic: not all replicates"
    # G2.2: over the units both runs have, and only against the legacy settings
    run(legacy, "legacy_scores", "--replicates", "none", "--shared-with", str(ours[0] / "run"))
    pair = ("--shared-with", str(legacy[0] / "run"), "--legacy", str(tmp_path / "legacy_scores"))
    found = run(ours, "pair", *pair)
    assert found["G2.2 timetree"] == "official" and found["G2.1"] == "diagnostic: only units shared with another run"
    run(legacy, "legacy_apart", "--replicates", "none")
    assert "not scored over the units" in run(ours, "apart2", "--legacy", str(tmp_path / "legacy_apart"))[
        "G2.2 timetree"]
    # the files of the run are checked, not only its seeds: here it is given the results of the other run
    assert st.main([str(legacy[0] / "run"), "--manifest", str(manifests[ours[0]]), "--trees", str(trees), "--set",
                    "test", "--run-files", str(repo / "ours.json"), "--out", str(tmp_path / "swapped")]) == 1
    assert "is of another run" in capsys.readouterr().err
    assert st.main([str(ours[0] / "run"), "--manifest", str(manifests[ours[0]]), "--trees", str(trees), "--set",
                    "test", "--replicates", "none", "--out", str(tmp_path / "untied")]) == 0
    assert "nothing ties the files" in rows(tmp_path / "untied/verdict.tsv")[0]["standing"]
    # nor its backbone, which is outside the folder of this run
    plain = (ours[0] / "backbone.tre").read_text()
    (ours[0] / "backbone.tre").write_text(plain + "\n")
    assert st.main([str(ours[0] / "run"), "--manifest", str(manifests[ours[0]]), "--trees", str(trees), "--set",
                    "test", "--run-files", str(repo / "ours.json"), "--out", str(tmp_path / "other_backbone")]) == 1
    assert "configured backbone" in capsys.readouterr().err
    (ours[0] / "backbone.tre").write_text(plain)
    # two builds that gave the same tree can be compared, and a build not with itself
    same = another_run(case, tmp_path / "same")
    manifests[same[0]] = manifest(same, overlay)
    git("add", "-A")
    git("commit", "-qm", "same")
    run(same, "same_scores", "--replicates", "none", "--shared-with", str(ours[0] / "run"))
    found = run(ours, "pair3", "--shared-with", str(same[0] / "run"), "--legacy", str(tmp_path / "same_scores"))
    assert found["G2.2 timetree"] == "official" and verdict(tmp_path / "pair3")["G2.2 timetree"] == "pass"
    assert st.main([str(same[0] / "run"), "--manifest", str(manifests[same[0]]), "--trees", str(trees), "--set", "test",
                    "--replicates", "none", "--shared-with", str(ours[0] / "run"), "--legacy",
                    str(tmp_path / "same_scores"), "--out", str(tmp_path / "itself")]) == 1
    assert "this same run" in capsys.readouterr().err
    manifest(legacy, {})
    git("commit", "-qam", "other settings")
    run(legacy, "not_legacy", "--replicates", "none", "--shared-with", str(ours[0] / "run"))
    found = run(ours, "pair2", *pair[:3], str(tmp_path / "not_legacy"))
    assert found["G2.2 timetree"] == "diagnostic: the other run is not known to have the settings of legacy.yaml"
    # the records and the package, also in the manifests of build 1, which pin the records next to those left out
    def pinned(records, package="p0"):
        return {"bold_package": {"sha256": package}, "records": {
            "records": {"path": "r", "sha256": records, "bytes": 1}, "dropped_records": {"sha256": "d", "count": 3},
            "counts": {"retained": 5}}}

    def compared(ours_in, theirs_in, name):
        manifest(ours, {}, ours_in)
        manifest(legacy, overlay, theirs_in)
        git("commit", "-qam", name)
        run(legacy, f"{name}_legacy", "--replicates", "none", "--shared-with", str(ours[0] / "run"))
        found = run(ours, name, *pair[:3], str(tmp_path / f"{name}_legacy"))["G2.2 timetree"]
        return found, json.loads((tmp_path / name / "scoring.json").read_text())["run"]["records_sha256"]

    assert compared(pinned("r1"), pinned("r1"), "new_shape") == ("official", "r1")
    assert compared(pinned("r1"), {"bold_package": {"sha256": "p0"}, "records": {"sha256": "r1"}}, "both_shapes") == (
        "official", "r1")
    assert compared(pinned("r1"), pinned("r2"), "other_records") == (
        "diagnostic: the two runs have other records", "r1")
    of_package = "the run is not known to be of the BOLD package that the BINs were taken from"
    assert compared(pinned("r1", "p1"), pinned("r1"), "other_package")[0] == f"diagnostic: {of_package}"
    assert compared({"records": {"sha256": "r1"}}, pinned("r1"), "no_package")[0] == f"diagnostic: {of_package}"
    assert compared(pinned("r1"), pinned("r1", ""), "legacy_package")[0] == f"diagnostic: legacy scores: {of_package}"
    about = json.loads((tmp_path / "new_shape/scoring.json").read_text())
    about["run"]["records_sha256"] = ""                        # two that are both not known are not the same
    (tmp_path / "unknown").mkdir()
    shutil.copy(tmp_path / "new_shape_legacy/nodes.tsv", tmp_path / "unknown")
    theirs = json.loads((tmp_path / "new_shape_legacy/scoring.json").read_text())
    theirs["run"]["records_sha256"] = ""
    (tmp_path / "unknown/scoring.json").write_text(json.dumps(theirs))
    assert st.read_legacy(tmp_path / "unknown", about)[1] == ["the records of the two runs are not both known"]
    # mappings that the committed summary does not tie to the package
    manifest(ours, {}, pinned("r1"))
    for n, (rows_of, why) in enumerate((
            ([], "x1 has 0 rows"), ([summary, summary], "x1 has 2 rows"),
            ([{**summary, "unit_source_sha256": "p1"}], "not made with this BOLD package"),
            ([{**summary, "unit_source_sha256": ""}], "not made with this BOLD package"),
            ([{**summary, "mapping_sha256": "m0"}], "not the mapping that"),
            ([{**summary, "mapping_sha256": ""}], "not the mapping that"),
            ([summary, {**summary, "id": "x2"}], "x2 is in mappings/summary.tsv and has no mapping"))):
        write_rows(base / "mappings/summary.tsv", rows_of, tuple(summary))
        assert "mappings/summary.tsv is not committed" in run(ours, f"s{n}a", "--replicates", "none")["G2.1"]
        git("commit", "-qam", f"summary {n}")
        found = run(ours, f"s{n}b", "--replicates", "none")
        assert why in found["G2.1"] and all(s.startswith("diagnostic") for s in found.values())
    write_rows(base / "mappings/summary.tsv", [summary], tuple(summary))
    git("commit", "-qam", "summary back")
    assert run(ours, "back")["G2.1"] == "official"
    # inputs that are not the committed ones
    with open(base / "mappings/x1.tsv", "a") as handle:
        handle.write("\n")
    assert score(case, trees, tmp_path / "changed", "--set", "test") == 1
    assert "not those of" in capsys.readouterr().err


def test_genus_trees_that_have_nothing_to_do_with_the_run(case, tmp_path):
    folder, point, units = case
    rng = random.Random(9)
    text = point
    for us in units.values():
        mixed = us[:]
        rng.shuffle(mixed)
        for a, b in zip(us, mixed):
            text = text.replace(f"{a}:", f"{b}!:")
        text = text.replace("!", "")
    assert score(case, dated(tmp_path, text, units), tmp_path / "out", "--replicates", "none") == 0
    assert verdict(tmp_path / "out")["G2.3"] == "fail"
    assert verdict(tmp_path / "out")["G2.1"] == "not computed"
    nodes = rows(tmp_path / "out/nodes.tsv")
    assert any(n["matches"] == "no" for n in nodes)
    # above the genera nothing changed
    assert all(n["matches"] == "yes" for n in nodes if not n["genus"])


def test_a_divided_genus_is_one_genus(case, tmp_path):
    """G2.3 by the mapping of Gate 1b: the same final tree gives the same scores, whether a genus is divided or not."""
    folder, point, units = case
    run = tmp_path / "divided/run"
    shutil.copytree(folder / "run", run)
    shutil.copy(folder / "config.yaml", run.parent)
    tree = read(point + ";")
    ours = [n for n in tree.leaf_node_iter() if n.taxon.label.startswith("G05u")]
    crown = tree.mrca(taxa=[n.taxon for n in ours])
    second = {n.taxon.label for n in crown.child_nodes()[1].leaf_iter()}
    age = {r["genus"]: float(r["crown_age"]) for r in rows(run / "provenance.tsv")}["G05"]
    # the parts are sisters whose stems meet at the old crown, so grafted.tre is the same
    backbone = read((folder / "backbone.tre").read_text())
    leaf = backbone.find_node_with_taxon_label("G05")
    text = (folder / "backbone.tre").read_text()
    length = re.search(r"G05:([0-9.e-]+)", text)
    text = text.replace(length.group(), f"(G05:{age},'G05~2':{age}):{leaf.edge.length - age}")
    (run.parent / "backbone.tre").write_text(text)
    config = yaml.safe_load((run.parent / "config.yaml").read_text())
    config["backbone"] = str(run.parent / "backbone.tre")
    (run.parent / "config.yaml").write_text(yaml.safe_dump(config))
    table = [dict(r, genus="G05~2") if r["unit_id"] in second else r for r in rows(run / "units/representatives.tsv")]
    write_rows(run / "units/representatives.tsv", table, ("unit_id", "genus"))
    crowns = rows(run / "provenance.tsv")
    write_rows(run / "provenance.tsv", [*crowns, dict(crowns[5], genus="G05~2", crown_age=1)], tuple(crowns[0]))

    mixed = point  # a dated tree with other genus trees, so that the distances are not all 0
    for us in units.values():
        for a, b in zip(us, us[2:] + us[:2]):
            mixed = mixed.replace(f"{a}:", f"{b}!:")
        mixed = mixed.replace("!", "")
    trees = dated(tmp_path, mixed, units)
    assert score(case, trees, tmp_path / "whole", "--replicates", "none") == 0
    assert score((run.parent,), trees, tmp_path / "parts", "--replicates", "none") == 0
    whole, parts = ({g["genus"]: g for g in rows(tmp_path / f"{name}/genera.tsv")} for name in ("whole", "parts"))
    assert set(parts) == set(whole) and parts["G05"]["n_species"] == "6"
    assert parts["G05"].pop("crown_source") == "common_ancestor" and whole["G05"].pop("crown_source")
    assert float(parts["G05"].pop("crown_age")) == pytest.approx(float(whole["G05"].pop("crown_age")))
    assert parts == whole
    assert verdict(tmp_path / "whole")["G2.3"] == verdict(tmp_path / "parts")["G2.3"]
    assert rows(tmp_path / "whole/trees.tsv") == rows(tmp_path / "parts/trees.tsv")


def test_the_species_that_count(case, tmp_path):
    folder, point, units = case

    def change(row):
        row = dict(row)
        if row["name"] == "G00u0":
            row["units"] = "Gone1(9)"                        # not in the run
        elif row["name"] in ("G00u1", "G00u2"):
            row["units"] = "G00u1(5)"                         # one unit for two species
        elif row["name"] == "G01u0":
            row["units"] = "Gone2(9);G01u0(2);G00u3(1)"       # one of them in the run and its own; G00u3 is shared
        elif row["name"] == "G02u0":
            row["ingroup"] = "no"
        elif row["name"] in ("G03u0", "G04u0"):
            row["col_id"] = "same"                            # tips of one species in two genera
        elif row["name"] == "G05u0":
            row["mapped"] = "no"
        return row

    assert score(case, dated(tmp_path, point, units, change=change), tmp_path / "out", "--replicates", "none") == 0
    tree, = rows(tmp_path / "out/trees.tsv")
    assert [int(tree[c]) for c in ("tips", "mapped", "not_in_run", "shared_unit", "not_a_clade", "shared_species")] == [
        84, 81, 1, 3, 1, 76]
    used = set(";".join(n["units"] for n in rows(tmp_path / "out/nodes.tsv")).split(";"))
    assert {"G00u0", "G00u1", "G00u2", "G00u3", "G02u0", "G03u0", "G04u0", "G05u0"}.isdisjoint(used)
    assert "G01u0" in used
    # G00 has two species left; the others of five or six are eligible
    assert "G00" not in {g["genus"] for g in rows(tmp_path / "out/genera.tsv")}
    assert len(rows(tmp_path / "out/genera.tsv")) == 13


def test_a_unit_of_mostly_another_species_does_not_count(case, tmp_path):
    folder, point, units = case

    def change(row):
        if row["name"] == "G00u0":
            return dict(row, units="G00u0(9);G00u1(2)")
        return dict(row, mapped="no") if row["name"] == "G00u1" else row

    trees = dated(tmp_path, point, units, change=change)
    others = {"G00u0": 9, "G01u0": 3, "G02u0": 2}
    table = [{"unit": u, "name": u, "records": 3, "exact": 3} for us in units.values() for u in us
             if u not in ("G00u0", "G00u1")]
    table += [{"unit": u, "name": "G00u0", "records": n, "exact": n} for u, n in (("G00u0", 9), ("G00u1", 2))]
    table += [{"unit": u, "name": "Aus io", "records": n, "exact": n} for u, n in others.items()]
    write_rows(tmp_path / "bin_names.tsv", table, bin_names.COLUMNS)
    assert score(case, trees, tmp_path / "out", "--replicates", "none") == 0
    found = {r["species"]: r["unit"] for r in rows(tmp_path / "out/species.tsv")}
    assert found["cG00u0"] == "G00u1"        # half of the records in the unit it has most in, so its next unit
    assert "cG01u0" not in found             # 3 of 6 is not more than half, and it has no other
    assert found["cG02u0"] == "G02u0"        # 3 of 5
    tree, = rows(tmp_path / "out/trees.tsv")
    assert tree["mixed_unit"] == "1" and tree["shared_unit"] == "0"
    # of several units, the one with most records by the count of the majority rule: with those of subspecies
    more = [dict(r) for r in table if r["unit"] not in ("G00u0", "G00u1")] + [
        {"unit": "G00u0", "name": "G00u0", "records": 9, "exact": 9},
        {"unit": "G00u1", "name": "G00u0", "records": 12, "exact": 2}]
    write_rows(tmp_path / "bin_names.tsv", more, bin_names.COLUMNS)
    assert score(case, trees, tmp_path / "ranked", "--replicates", "none") == 0
    assert {r["species"]: r["unit"] for r in rows(tmp_path / "ranked/species.tsv")}["cG00u0"] == "G00u1"
    # counts of another package
    for i, wrong in enumerate(({"records": 5, "exact": 4}, {"records": 2, "exact": 3})):
        write_rows(tmp_path / "bin_names.tsv", [*table[:-4], *(dict(r, **wrong) for r in table[-4:-3]), *table[-3:]],
                   bin_names.COLUMNS)
        assert score(case, trees, tmp_path / f"wrong{i}", "--replicates", "none") == 1


def test_with_the_placed_units(case, tmp_path):
    """Two units that were set aside and placed in another genus: out of the verdicts, but counted and reported."""
    folder, point, units = case
    run = another_run(case, tmp_path / "run", without=["G01u0", "G01u1"])
    out = run[0] / "run"
    tree = read(point.replace("G01u0:", "x:").replace("G01u1:", "y:").replace("G02u0:", "G01u0:")
                .replace("G02u1:", "G01u1:").replace("x:", "G02u0:").replace("y:", "G02u1:") + ";")
    (out / "timegraft.tre").write_text(tree.as_string("newick", suppress_rooting=True, unquoted_underscores=True))
    write_rows(out / "units_placed.tsv", [{"unit_id": u, "reason": "screen_other_genus", "status": "placed"}
                                          for u in ("G01u0", "G01u1")], ("unit_id", "reason", "status"))
    change = lambda r: dict(r, name=f"{r['name'][:3]} {r['name']}")  # noqa: E731
    trees = dated(tmp_path, point, units, change=change)
    assert score(run, trees, tmp_path / "plain", "--replicates", "none") == 0
    assert score(run, trees, tmp_path / "placed", "--replicates", "none", "--placed") == 0
    plain, placed = (rows(tmp_path / f"{name}/trees.tsv")[0] for name in ("plain", "placed"))
    assert (plain["only_placed"], plain["shared_species"], plain["not_clades_in_run"]) == ("2", "82", "0")
    assert (placed["only_placed"], placed["shared_species"]) == ("0", "84")
    assert (placed["genera_with_two"], placed["not_clades_in_dated"], placed["not_clades_in_run"]) == ("14", "0", "2")
    assert float(plain["clade_distance"]) == 0 < float(placed["clade_distance"])
    nodes = rows(tmp_path / "placed/nodes.tsv")
    assert all((n["source"] == "placed") == bool({"G01u0", "G01u1"} & set(n["units"].split(";"))) for n in nodes)
    table = rows(tmp_path / "placed/verdict.tsv")
    assert "G2.3" not in {r["metric"] for r in table} and not rows(tmp_path / "placed/genera.tsv")
    assert all("with placed units" in r["standing"] for r in table)


def test_what_a_species_name_is():
    for text, want in (("Aus bus", "Aus bus"), ("Aus io", "Aus io"), ("Aus bus cus", "Aus bus"),
                       ("Aus (Dus) bus", "Aus bus"), ("Aus bus-cus", "Aus bus-cus"), ("Aus bus Smith, 1900", "Aus bus"),
                       ("Aus mülleri", "Aus mülleri"), ("Aus sp", ""), ("Aus sp. 1", ""), ("Aus cf. bus", ""),
                       ("Aus cf bus", ""), ("Aus nr. bus", ""), ("Aus sp.nov", ""), ("Aus BOLD1", ""),
                       ("Aus bus1", ""), ("Aus bus x cus", ""), ("Aus", ""), ("Aus (Dus)", ""), ("aus bus", ""),
                       ("Aus b", ""), ("", ""), (None, "")):
        assert bin_names.binomial(text) == want, text


def test_the_name_to_look_a_tip_up_by():
    import map_tips
    usages = {"A": "Aus (Dus) bus Smith, 1900"}
    clb = SimpleNamespace(key=1, _get=lambda key, path, default: {"name": {"scientificName": usages[path[-1]]}})
    for col, want in (
            ({"col_id": "1", "col_name": "Aus (Dus) cus", "col_status": "accepted", "col_accepted_id": ""}, "Aus cus"),
            ({"col_id": "1", "col_name": "Eus cus", "col_status": "synonym", "col_accepted_id": "A"}, "Aus bus"),
            ({"col_id": "", "col_name": "", "col_status": "", "col_accepted_id": ""}, "Fus cus")):
        assert map_tips.query_name(clb, "Fus cus", col) == want


def test_an_interrupted_run_leaves_no_mapping_that_passes(tmp_path, monkeypatch):
    import map_tips
    (tmp_path / "mappings").mkdir()

    def write(name, unit, package):
        row = {**dict.fromkeys(map_tips.COLUMNS, ""), "tip": "a", "units": unit}
        map_tips.write_mapping(tmp_path / "mappings", [row], {"id": name, "marker": "COI",
                                                              "unit_source_sha256": package})

    write("cand02", "BOLD:AAA0001(1)", "old")
    write("cand01", "BOLD:AAA0002(1)", "old")
    assert [r["id"] for r in rows(tmp_path / "mappings/summary.tsv")] == ["cand01", "cand02"]
    assert bin_names.about_mappings(tmp_path, "old") == []
    write("cand01", "BOLD:AAA0003(1)", "new")                              # stopped after the first tree
    assert bin_names.about_mappings(tmp_path, "new") == ["cand02 was not made with this BOLD package"]
    whole = map_tips.write_whole

    def stopped(path, *rest):
        if path.name == "summary.tsv":
            raise KeyboardInterrupt
        whole(path, *rest)

    monkeypatch.setattr(map_tips, "write_whole", stopped)                  # and between a mapping and its row
    with pytest.raises(KeyboardInterrupt):
        write("cand01", "BOLD:AAA0004(1)", "new")
    assert bin_names.about_mappings(tmp_path, "new")[0].startswith("cand01 is not the mapping")


def test_the_backbone_is_listed_wherever_it_is(tmp_path):
    out, path = tmp_path / "run", tmp_path / "manifest.json"
    (out / "backbone").mkdir(parents=True)
    for name in ("run/grafted.tre", "run/reference.tre", "run/backbone/backbone.tre", "outside.tre"):
        (tmp_path / name).write_text(name)

    def listed(backbone, built=False):
        path.write_text(json.dumps({"configuration": {"effective": {
            "backbone": str(tmp_path / backbone), "backbone_build": {"enabled": built}}}}))
        return run_files.run_files(out, path, run_files.backbone_of(out, path))["files"]

    always = {"grafted.tre", "backbone/backbone.tre"}
    assert set(listed("outside.tre", built=True)) == set(listed("run/backbone/backbone.tre")) == always
    assert set(listed("outside.tre")) == always | {"configured backbone"}
    before = listed("run/reference.tre")
    assert set(before) == always | {"reference.tre"}
    (out / "reference.tre").write_text("another tree")
    assert listed("run/reference.tre")["reference.tre"] != before["reference.tre"]


def test_counting_the_names_in_a_unit(tmp_path, capsys):
    duckdb = pytest.importorskip("duckdb")
    columns = ("name", "query_name", "units")
    mapping = [("Aus bus", "Aus bus", "BOLD:AAA0001(4)"), ("Aus dus", "Aus eus", "BOLD:AAA0002(3)"), ("Aus", "", "")]
    write_rows(tmp_path / "mappings/cand01.tsv", [dict(zip(columns, m)) for m in mapping], columns)
    values = [("BOLD:AAA0001", "Aus bus", "COI-5P")] * 4 + [("BOLD:AAA0001", "Aus io", "COI-5P")] * 5 + [
        ("BOLD:AAA0001", "Aus io minor", "COI-5P"), ("BOLD:AAA0001", "Aus sp. 1", "COI-5P"),
        ("BOLD:AAA0001", None, "COI-5P"), ("BOLD:AAA0001", "Aus bus", "ITS"), ("BOLD:AAA0002", "Aus dus", "COI-5P"),
        ("BOLD:AAA0002", "Aus eus", "COI-5P"), ("BOLD:AAA0002", "Aus eus", "COI-5P"),
        ("BOLD:AAA0002", "Aus cf. eus", "COI-5P"), ("BOLD:AAA0009", "Aus bus", "COI-5P")]

    write_rows(tmp_path / "mappings/cand21.tsv", [dict(zip(columns, ("Aus", "", "")))], columns)
    its = {"id": "cand21", "marker": "ITS", "unit_source_sha256": "", "mapping_sha256": ""}

    def coi(package):
        return {"id": "cand01", "marker": "COI", "unit_source_sha256": scoring_inventory.sha256(package),
                "mapping_sha256": scoring_inventory.sha256(tmp_path / "mappings/cand01.tsv")}

    def summary(*listed):
        write_rows(tmp_path / "mappings/summary.tsv", listed, tuple(its))

    def made_with(package):
        summary(coi(package), its)

    def run(package, records, made=None):
        con = duckdb.connect()
        con.execute("CREATE TABLE t(bin_uri VARCHAR, species VARCHAR, marker_code VARCHAR)")
        con.executemany("INSERT INTO t VALUES (?, ?, ?)", records)
        con.execute(f"COPY t TO '{package}' (FORMAT parquet)")
        made_with(made or package)
        return bin_names.main([str(package), "--base", str(tmp_path)])

    # another package: refused by its checksum, also with the same counts, and by its counts; nothing is written
    assert run(tmp_path / "first.parquet", values) == 0
    for path in tmp_path.glob("bin_names.*"):
        path.unlink()
    assert run(tmp_path / "copy.parquet", [*values, ("BOLD:AAA0010", "Aus bus", "COI-5P")],
               tmp_path / "first.parquet") == 1
    assert "cand01 was not made with" in capsys.readouterr().err
    assert run(tmp_path / "other.parquet", values[1:]) == 1
    assert "not from the same BOLD package" in capsys.readouterr().err
    # a summary that does not say so of every mapping, as it is now
    first = tmp_path / "first.parquet"
    for listed, why in (((), "cand01 has 0 rows"), ((its,), "cand01 has 0 rows"), ((coi(first),), "cand21 has 0 rows"),
                        ((coi(first), coi(first), its), "cand01 has 2 rows"),
                        (({**coi(first), "mapping_sha256": ""}, its), "cand01 is not the mapping"),
                        (({**coi(first), "mapping_sha256": "m0"}, its), "cand01 is not the mapping"),
                        (({**coi(first), "marker": "ITS"}, its), "cand01 has BINs and is not a COI mapping")):
        summary(*listed)
        assert bin_names.main([str(first), "--base", str(tmp_path)]) == 1
        assert why in capsys.readouterr().err
    (tmp_path / "mappings/summary.tsv").unlink()
    assert bin_names.main([str(first), "--base", str(tmp_path)]) == 1
    assert "there is no mappings/summary.tsv" in capsys.readouterr().err
    assert not list(tmp_path.glob("bin_names.*"))
    assert run(tmp_path / "bold.parquet", values) == 0
    assert [tuple(r.values()) for r in rows(tmp_path / "bin_names.tsv")] == [
        ("BOLD:AAA0001", "Aus bus", "4", "4"), ("BOLD:AAA0001", "Aus io", "6", "5"),
        ("BOLD:AAA0002", "Aus dus", "1", "1"), ("BOLD:AAA0002", "Aus eus", "2", "2")]
    about = json.loads((tmp_path / "bin_names.json").read_text())
    assert about["package_sha256"] == scoring_inventory.sha256(tmp_path / "bold.parquet")
    assert about["bin_names_sha256"] == scoring_inventory.sha256(tmp_path / "bin_names.tsv")
    # the short name turns the majority: 4 of 10 and not 4 of 4; two names of one species count together
    table = bin_names.table_of(tmp_path / "bin_names.tsv")
    first, second, _ = rows(tmp_path / "mappings/cand01.tsv")
    assert bin_names.shares(first, table) == {"BOLD:AAA0001": (4, 10)}
    assert bin_names.shares(second, table) == {"BOLD:AAA0002": (3, 3)}


def test_pinned_nodes_and_the_choice_of_set(case, tmp_path, capsys):
    folder, point, units = case
    trees = dated(tmp_path, point, units, chosen="test")
    write_rows(tmp_path / "calibrations/x1.tsv",
               [{"tree_age": "100.00", "n_tips": 84, "tt_in_window": "yes"},
                {"tree_age": "100.00", "n_tips": 83, "tt_in_window": "yes"},
                {"tree_age": "", "n_tips": "", "tt_in_window": ""}], ("tree_age", "n_tips", "tt_in_window"))
    assert score(case, trees, tmp_path / "out", "--replicates", "none") == 1      # the test set has to be asked for
    assert "no calibration trees" in capsys.readouterr().err
    assert score(case, trees, tmp_path / "out", "--replicates", "none", "--set", "test") == 0
    assert "calibration trees" not in capsys.readouterr().out
    pinned = [n for n in rows(tmp_path / "out/nodes.tsv") if n["pinned"] == "yes"]
    assert [n["n_species"] for n in pinned] == ["84"]


def test_a_genus_in_two_trees_counts_once():
    genera = [{"genus": "A", "n_species": 5}, {"genus": "A", "n_species": 7}, {"genus": "B", "n_species": 5},
              {"genus": "B", "n_species": 5}]
    st.one_per_genus(genera)
    assert [g["counts"] for g in genera] == [False, True, True, False]


def test_tips_that_are_fossils_do_not_move_the_present(tmp_path):
    (tmp_path / "t.nwk").write_text("((a:0.1,b:0.1):0.2,fossil:0.1);")
    tree = st.load_dated(tmp_path / "t.nwk", "newick", 100)
    assert [round(n.age_ma, 6) for n in tree.preorder_internal_node_iter()] == [30, 10]


def test_the_inventory_is_up_to_date():
    """data/validation/inventory.tsv: after a change that is meant, run scripts/scoring_inventory.py and commit it."""
    base = REPO / "data/validation"
    assert rows(base / "inventory.tsv") == scoring_inventory.inventory(base)


def test_the_table_of_dated_trees():
    """Every tree of the table can be read, has a mapping for its tips, and has the set of split.tsv."""
    base = REPO / "data/validation"
    split = {r["id"]: r for r in rows(base / "split.tsv")}
    table = rows(base / "scoring.tsv")
    assert len({(r["id"], r["part"]) for r in table}) == len(table)
    for r in table:
        assert (r["set"], r["phylum"]) == (split[r["id"]]["set"], split[r["id"]]["phylum"])
        assert split[r["id"]]["status"] != "dropped" and split[r["id"]]["marker_test"] == "COI"
        tree = st.load_dated(base / r["file"], r["schema"], float(r["unit_ma"]))
        assert 30 < tree.seed_node.age_ma < 800      # the unit of time is right to a factor of 100
        assert st.tips(tree) <= {m["tip"] for m in rows(base / f"mappings/{r['id']}.tsv")}


def test_the_source_of_a_node_is_found_where_nodes_were_added_by_taxonomy(tmp_path):
    """Added nodes are named t<i> (#199), and the nodes after them no longer have the number of their place."""
    (tmp_path / "backbone").mkdir()
    (tmp_path / "backbone.tre").write_text("(A:9,((B:3,C:3):2,D:5):4);")
    write_rows(tmp_path / "backbone/node_ages.tsv",
               [{"node": "n0", "parent": "", "n_genera": 4, "source": "configured"},
                {"node": "t1", "parent": "n0", "n_genera": 3, "source": "interpolated"},
                {"node": "n2", "parent": "t1", "n_genera": 2, "source": "timetree_fit"}],
               ("node", "parent", "n_genera", "source"))
    write_rows(tmp_path / "provenance.tsv", [], ("genus", "crown_source"))
    run = SimpleNamespace(out=tmp_path, backbone=tmp_path / "backbone.tre")
    sources = st.Sources(run, {g.lower(): g for g in "ABCD"})
    assert sources.of(frozenset("bc")) == ("timetree", "") and sources.of(frozenset("bd")) == ("interpolated", "")
    assert sources.of(frozenset("ab")) == ("other_backbone", "")
