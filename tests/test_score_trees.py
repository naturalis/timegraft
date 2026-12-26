"""Scoring a run against dated trees (#157 to #159), on made-up runs and trees only."""

import csv
import itertools
import math
import random
import re
import shutil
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
    assert all(0.4 < float(g["b2_median"]) < 0.9 and float(g["b1"]) == 1 for g in genera)
    tree, = rows(tmp_path / "out/trees.tsv")
    assert float(tree["clade_distance"]) == float(tree["genus_clade_distance"]) == 0
    assert float(tree["patristic"]) == pytest.approx(1)
    found = verdict(tmp_path / "out")
    assert found["G2.1"] == "fail" and found["G2.3"] == "pass"     # 100% covered is above 98%
    assert found["G2.2 timetree"] == "not compared"


def test_ages_that_are_off_by_a_factor(case, tmp_path):
    folder, point, units = case
    # the same tree in another unit of time, and then with every age three times as large
    assert score(case, dated(tmp_path / "a", point, units, unit_ma=1), tmp_path / "one") == 0
    assert score(case, dated(tmp_path / "b", point, units, unit_ma=3), tmp_path / "three") == 0
    for n in rows(tmp_path / "three/nodes.tsv"):
        assert float(n["error_factor"]) == pytest.approx(3, rel=1e-6) and n["covered"] == "no"
    total = next(r for r in rows(tmp_path / "three/summary.tsv") if r["nodes"] == "matching" and r["group"] == "all")
    assert float(total["median_ratio"]) == pytest.approx(1 / 3) and float(total["coverage"]) == 0
    # as if the exact run were the legacy pipeline: every source is then worse than legacy, and the other way round
    for name, other, want in (("b", "one", "fail"), ("a", "three", "pass")):
        assert score(case, tmp_path / name / "scoring.tsv", tmp_path / f"{name}_against", "--legacy",
                     str(tmp_path / other)) == 0
        found = verdict(tmp_path / f"{name}_against")
        assert {found[f"G2.2 {s}"] for s in st.SOURCES} == {want}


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
    used = set(";".join(n["species"] for n in rows(tmp_path / "out/nodes.tsv")).split(";"))
    assert {"G00u0", "G00u1", "G00u2", "G00u3", "G02u0", "G03u0", "G04u0", "G05u0"}.isdisjoint(used)
    assert "G01u0" in used
    # G00 has two species left; the others of five or six are eligible
    assert "G00" not in {g["genus"] for g in rows(tmp_path / "out/genera.tsv")}
    assert len(rows(tmp_path / "out/genera.tsv")) == 13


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
    assert "judge nothing" not in capsys.readouterr().out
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
