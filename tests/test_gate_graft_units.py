"""The release gate counts every part of a genus that is divided into graft units (#151, #257).

A made-up benchmark of 256 genera on a balanced tree. In the default arm the genus G005 is divided: ``G005`` stays where
the whole genus is in legacy, and only its second part, ``G005~2``, is elsewhere and changes between the runs. Pairing
the genera of two runs by name finds nothing in any of these comparisons.
"""

import csv
import importlib.util
import json
import runpy
import shutil
import sys
from functools import lru_cache
from pathlib import Path

import dendropy
import pytest

from timegraft.backbone_build import REPORT_COLUMNS, date_topology
from timegraft.timetree import TimeTree

BENCH = Path(__file__).resolve().parents[1] / "data/iberia/consistency/benchmark"
LEVELS = (800.0, 650.0, 520.0, 380.0, 250.0, 140.0, 80.0, 45.0)
GENERA = [f"G{i:03d}" for i in range(256)]
PART = "G005~2"
CLEAN = ("G090", 30.0)  # where the second part is: on the stem of this genus, at this age
SEEDS = range(1, 6)


@pytest.fixture(autouse=True)
def harness(monkeypatch):
    monkeypatch.syspath_prepend(str(BENCH))
    monkeypatch.setenv("PYTHONPATH", str(BENCH.parents[3] / "src"))


def load(name):
    spec = importlib.util.spec_from_file_location(name, BENCH / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, columns or list(rows[0]), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bins(name):
    """Six BINs per genus; the last two of G005 are those of its second part."""
    i = int(name[1:4])
    own = [f"B{i:03d}{j}" for j in range(6)]
    return own[4:] if name == PART else own


def write_units(folder, divided, names=None):
    def genus(i, j):
        return PART if divided and i == 5 and j > 3 else GENERA[i]

    rows = [{"unit_id": f"B{i:03d}{j}", "genus": genus(i, j), "decision": "keep", "best_other_genus": ""}
            for i in range(256) for j in range(6)]
    for name in ("representatives.tsv", "filtered.tsv", "screened.tsv"):
        table(folder / name, rows)
    if divided:
        table(folder / "graft_units.tsv", [{"graft_unit": "G005", "genus": "G005", "n_units": 4},
                                           {"graft_unit": PART, "genus": "G005", "n_units": 2}])
        table(folder / "graft_unit_members.tsv", [
            {"unit_id": f"B005{j}", "genus": "G005", "graft_unit": genus(5, j)} for j in range(6)])


def fetch(url, payload=None):
    """TimeTree: the age of the deepest node of the balanced tree that holds all ids."""
    ids = sorted(int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+"))
    top = ids[0] ^ ids[-1]
    level = 8 - top.bit_length()
    return {"found_ids": ids, "precomputed_age": LEVELS[level] * (1 - 0.01 * ((ids[0] >> (8 - level)) % 7)),
            "adjusted_age": None} if level < 8 else {"found_ids": ids, "precomputed_age": None}


@lru_cache(None)
def backbone(part, kept):
    """(newick, rows of node_ages.tsv) of the balanced tree; ``part`` is where the second part is, or None."""
    def newick(names):
        half = len(names) // 2
        return names[0] if len(names) == 1 else f"({newick(names[:half])},{newick(names[half:])})"

    tree = dendropy.Tree.get(data=newick(GENERA) + ";", schema="newick", rooting="force-rooted",
                             preserve_underscores=True)
    if kept:
        tree.retain_taxa_with_labels([g for g in GENERA if g in kept])
    _, rows = date_topology(tree, {g: i for i, g in enumerate(GENERA)}, TimeTree(fetch=fetch))
    for row in rows:
        row["timetree_n_estimates"] = 5 if row["calibration_sigma"] else ""
    text = tree.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True)
    if part is None or part[0] not in {t.taxon.label for t in tree.leaf_node_iter()}:
        return text, rows
    # the second part joins the stem of another genus, at a node that is interpolated
    leaf = tree.find_node_with_taxon_label(part[0])
    stem = leaf.edge.length
    label = f"{part[0]}:{leaf.edge.length}"
    assert text.count(label) == 1
    text = text.replace(label, f"({part[0]}:{part[1]},'{PART}':{part[1]}):{stem - part[1]}")
    tree = dendropy.Tree.get(data=text, schema="newick", rooting="force-rooted", preserve_underscores=True)
    old = {r["node"]: r for r in rows}
    out, new_name, k = [], {}, 0
    for i, node in enumerate(tree.preorder_node_iter()):
        if not node.is_leaf() and PART in {c.taxon.label for c in node.child_nodes() if c.taxon}:
            added = i
    for i, node in enumerate(tree.preorder_node_iter()):
        if i != added and i != added + 2:
            new_name[f"n{k}"], k = f"n{i}", k + 1
    for i, node in enumerate(tree.preorder_node_iter()):
        if node.is_leaf():
            continue
        if i == added:
            up = next(n for n, x in enumerate(tree.preorder_node_iter()) if x is node.parent_node)
            row = dict.fromkeys(REPORT_COLUMNS, "") | {"n_genera": 2, "clade_genera": 2, "age": part[1]}
            row |= {"node": f"n{i}", "parent": f"n{up}", "source": "interpolated", "age_source": "interpolated",
                    "interpolated_from": f"n{up};tips"}
        else:
            before = next(b for b, a in new_name.items() if a == f"n{i}")
            row = dict(old[before], node=f"n{i}", n_genera=sum(1 for _ in node.leaf_iter()))
            row["parent"] = new_name.get(row["parent"], "")
            row["interpolated_from"] = ";".join(new_name.get(x, x) for x in (row["interpolated_from"] or "").split(";"))
        out.append(row)
    return text, out


def write_backbone(folder, part=None, kept=None, flags=()):
    folder.mkdir(parents=True, exist_ok=True)
    text, rows = backbone(part, kept)
    (folder / "backbone.tre").write_text(text)
    table(folder / "node_ages.tsv", rows, REPORT_COLUMNS)
    names = [g for g in GENERA if not kept or g in kept]
    names += [PART] if part and "G005" in names else []
    genera = [{"genus": g, "status": "in_synthesis", "ott_id": int(g[1:4]) + 1000, "ncbi_id": g[1:4],
               "ott_candidates_in_context": 1, "records_class": f"class{int(g[1:4]) >> 6}",
               "records_phylum": f"phylum{int(g[1:4]) >> 7}", "join_ncbi_id": "" if "~" in g else g[1:4],
               "join_ncbi_source": "ott", "anchor_node": g, "placement_action": "", "reanchor_target": ""}
              for g in names]
    table(folder / "genera.tsv", genera)
    table(folder / "concordance.tsv", [
        {"genus": g, "n_evaluable": 2, "n_flags": 2, "lineage_flag": "", "merged_flag": "", "neighbour_flag": "",
         "neighbour_hits": "", "concordance_flag": "flag", "placement_action": "reanchored"} for g in flags],
        ["genus", "n_evaluable", "n_flags", "lineage_flag", "merged_flag", "neighbour_flag", "neighbour_hits",
         "concordance_flag", "placement_action"])
    table(folder / "crown_ages.tsv", [{"genus": g, "crown_age": 10} for g in names])
    ages = {"severe": 1, "n": 100, "max_factor": 2.0, "p90_factor": 1.2, "weighted_rms": 0.5}
    (folder / "metadata.json").write_text(json.dumps({"ages": {"final": ages}}))
    (folder / "seconds.txt").write_text("1\n")


def write_run(folder, source, crown=None, odd=()):
    """The final trees and provenance of a run on the backbone ``source``. ``crown`` gives crown ages other than 6."""
    text = (source / "backbone.tre").read_text()
    tree = dendropy.Tree.get(data=text, schema="newick", rooting="force-rooted", preserve_underscores=True)
    rows = []
    for leaf in list(tree.leaf_node_iter()):
        name, stem = leaf.taxon.label, leaf.edge.length
        age = (crown or {}).get(name, 6.0 + int(name[1:4]) / 128)
        own = bins(name) if name != "G005" or PART not in text else bins(name)[:4]
        first, second = own[:len(own) // 2], own[len(own) // 2:]
        for clade in (first, second):
            leaf.add_child(node := dendropy.Node(edge_length=age / 2))
            for unit in clade:
                node.add_child(dendropy.Node(taxon=tree.taxon_namespace.require_taxon(unit), edge_length=age / 2))
        leaf.taxon, leaf.edge.length = None, stem - age
        rows.append({"genus": name, "status": "subtree", "n_units": len(own), "crown_age": age,
                     "crown_source": "midpoint", "barcode_age": age / 30 if name in odd else age, "root_to_tip": 0.05,
                     "violations": int(name in odd), "misplaced": "", "crown_age_min": age, "crown_age_max": age,
                     "rate_outliers": ""})
    folder.mkdir(parents=True, exist_ok=True)
    for name in ("grafted.tre", "timegraft.tre"):
        tree.write(path=folder / name, schema="newick", suppress_rooting=True, unquoted_underscores=True)
    table(folder / "provenance.tsv", rows)
    table(folder / "units_placed.tsv", [{"unit_id": "x", "status": "placed"}])


def make(bench, divided):
    """The whole benchmark; ``divided`` False gives one without graft units."""
    exp, part = bench / "exp", CLEAN if divided else None
    main, branch = bench / "main/results/iberia", bench / "branch/results/iberia"
    write_units(main / "units", False)
    write_units(exp / "legacy_units", False)
    write_units(branch / "units", divided)
    shutil.copytree(branch / "units", exp / "default_units_again")
    for folder in (main / "backbone", exp / "legacy_clean"):
        write_backbone(folder)
    for folder in (branch / "backbone", *(exp / n for n in ("default_clean", "default_norequery", "repro/again",
                                                            "repro/offline"))):
        write_backbone(folder, part)
    write_run(main, main / "backbone")
    write_run(branch, branch / "backbone", odd=("G005", PART) if divided else ("G005",))
    subsample = BENCH / "subsample.py"
    for s in SEEDS:
        for kind in ("inject", "inject_own", "inject_name"):
            folder = exp / f"{kind}/s{s}"
            chosen = [("G005", "phylum"), ("G010", "class")] if s == 1 else [("G011", "phylum"), ("G012", "class")]
            table(folder / "manifest.tsv", [{"seed": s, "genus": g, "kind": k} for g, k in chosen])
            write_backbone(folder / "legacy")
            moved = part
            if divided and s == 1:  # the second part of an injected genus is not found back
                moved = ("G120", 30.0)
            elif divided and s == 2:  # the injected errors move the second part of another genus
                moved = (CLEAN[0], 10.0)
            flags = [g for g, _ in chosen] + ([PART] if divided and s in (1, 3) else [])
            write_backbone(folder / "default", moved, flags=flags)
            if divided:
                write_units(folder / "units", True)
        for arm in ("legacy", "default"):
            write_backbone(exp / f"noise/s{s}/{arm}", part if arm == "default" else None)
        sys.argv = ["x", str(branch / "units"), str(s), str(exp / f"sub/s{s}/units")]
        runpy.run_path(str(subsample), run_name="__main__")
        names = frozenset((exp / f"sub/s{s}/units/genera.txt").read_text().split())
        for arm in ("legacy", "default"):
            write_backbone(exp / f"sub/s{s}/{arm}", part if arm == "default" and "G005" in names else None, names)
    for run in ("main", "branch"):
        (bench / f"{run}_run.json").write_text(json.dumps({"returncode": 0, "seconds": 60, "peak_rss_mb": 900}))
        (bench / run / ".snakemake/metadata").mkdir(parents=True)
    (bench / "tests.txt").write_text("5 passed\n")
    down = exp / "downstream"
    for arm in ("legacy", "default"):
        units = exp / "legacy_units" if arm == "legacy" else branch / "units"
        runs = [("clean", exp / f"{arm}_clean")]
        runs += [(f"{k}/s{s}", exp / f"{k}/s{s}/{arm}") for k in ("inject", "noise", "sub") for s in (1, 2)]
        for name, source in runs:
            # with perturbed ages the crown of the second part is three times as old
            crown = {PART: 18.0} if name.startswith("noise") else {}
            write_run(down / name / arm, source, crown)
            held = {r["genus"] for r in read(source / "genera.tsv")}
            table(down / name / arm / "units/representatives.tsv",
                  [r for r in read(units / "representatives.tsv") if r["genus"] in held])
    return bench


def record(bench):
    """Everything run_experiments.sh and run_downstream.sh leave besides, and what each result was made from."""
    exp, prov = bench / "exp", load("provenance")
    for path in [p.parent for p in exp.rglob("backbone.tre")] + [exp / f"noise/s{s}" for s in SEEDS]:
        (path / "cache.json").write_text(json.dumps({"mrca:1": {"v": 2, "age": 1}}))
    for name in ("start_cache.json", "union_cache.json"):
        (exp / name).write_text((exp / "default_clean/cache.json").read_text())
    shutil.copytree(exp / "legacy_units", exp / "whole_units", dirs_exist_ok=True)
    screened = [exp / "legacy_units", exp / "default_units_again"]
    for s in SEEDS:
        for kind in prov.INJECTIONS:
            (exp / kind / f"s{s}/taxonomy.tsv").write_text(f"{kind} {s}")
            screened.append(exp / kind / f"s{s}/units")
        load("graft_inputs").whole(exp / f"sub/s{s}/units", exp / f"sub/s{s}/units_legacy")
    for folder in screened:
        if folder.exists():
            for name in prov.SCREENED:
                if not (folder / name).exists():
                    shutil.copy(folder / "representatives.tsv", folder / name)
    for path in list(exp.glob("downstream/**/provenance.tsv")):
        (path.parent / "seconds.txt").write_text("1")
    given = {**dict.fromkeys(prov.OTOL, "an Open Tree file"), "overlay": "the arm", "genera": "genera of A0"}
    prov.dump(exp / "default_clean" / prov.RECORD, {"inputs": given})
    want = prov.expected(bench)

    def value(name, item):
        if isinstance(item, tuple):
            return prov.content(item[1]) if item[0] == "content" else given[item[1]]
        return prov.sha(item)

    for name, (inputs, sets, outputs) in want.items():
        folder, command = (exp / name).parent, [x for s in sets for x in ("--set", s)]
        kind, _, seed = name.removesuffix(f"/{prov.RECORD}").partition("/s")
        if kind in prov.INJECTIONS and seed.isdigit():
            command = ["inject.py", "", "", "", seed, "", "", "12", prov.INJECTIONS[kind]]
        prov.dump(exp / name, {"inputs": {k: value(k, v) for k, v in inputs.items()}, "command": command, "code": "x",
                               "cache_only": False, "outputs": prov.outputs_of(folder, outputs)})


def evaluate(bench, out, monkeypatch, script=BENCH / "evaluate.py"):
    """Run evaluate.py; the metrics by number. Fewer samples of the paired PD designs, for speed."""
    import benchlib

    whole = getattr(benchlib, "_paired_pd", benchlib.paired_pd)
    monkeypatch.setattr(benchlib, "_paired_pd", whole, raising=False)
    monkeypatch.setattr(benchlib, "paired_pd", lambda *a: whole(*a[:-1], 20))
    monkeypatch.setattr(sys, "argv", ["evaluate.py", str(bench), str(out)])
    runpy.run_path(str(script), run_name="__main__")
    return {r["metric"]: r for r in read(next(out.glob("metrics*.tsv")))}


@pytest.fixture(scope="module")
def divided(tmp_path_factory):
    sys.path.insert(0, str(BENCH))
    try:
        bench = make(tmp_path_factory.mktemp("divided"), True)
        record(bench)
        return bench
    finally:
        sys.path.remove(str(BENCH))


def test_a_changed_second_part_reaches_every_metric(divided, tmp_path, monkeypatch):
    metric = evaluate(divided, tmp_path / "out", monkeypatch)
    # an arm of Gate 1b is not judged on a run that may have asked the network
    assert not (tmp_path / "out/metrics.tsv").exists() and (tmp_path / "out/metrics_not_judged.tsv").exists()
    assert (tmp_path / "out/decision.txt").read_text().startswith("NOT JUDGED")
    pairs = {r["graft_unit"]: r for r in read(tmp_path / "out/graft_unit_pairs.tsv")}
    assert set(pairs) == {"G005", PART} and pairs["G005"]["factor"] == "1.000" and float(pairs[PART]["factor"]) > 1.4
    assert {r["unit_id"] for r in read(tmp_path / "out/graft_unit_bins.tsv")} == {f"B005{j}" for j in range(6)}
    # 6b: the only changed stems are that of the second part, whose cause is the division, and of its new neighbour
    traced = {r["genus"]: r for r in read(tmp_path / "out/stem_causes.tsv")}
    assert set(traced) == {PART, CLEAN[0]}
    assert "divided" in traced[PART]["causes"] and traced[PART]["traced"] == "yes"
    assert PART in {r["genus"] for r in read(tmp_path / "out/stem_changes.tsv")}
    assert "(2 of 2)" in metric["6b"]["default"]
    # 1b to 1f: G005 is flagged, but its second part is in another class than its records: it is not back
    rows = {(r["seed"], r["genus"]): r for r in read(tmp_path / "out/injection_genera.tsv")}
    assert rows["1", "G005"]["concordance_flag"] == "flag" and rows["1", "G005"]["default_own_class"] == "False"
    assert rows["1", "G010"]["default_own_class"] == "True"
    assert "(9 of 10)" in metric["1d"]["default"]
    # 1e: in replicate 3 the second part is flagged without an injected error; 1g: in replicate 2 its stem moves
    replicates = {r["seed"]: r for r in read(tmp_path / "out/injection_replicates.tsv")}
    assert [replicates[s]["false_flag_genera"] for s in "123"] == ["", "", "G005"]
    assert replicates["2"]["default_other_stems_moved"] == "2" and replicates["3"]["default_other_stems_moved"] == "0"
    # 3a, 8a: one genus, not two, has an odd crown and units on the wrong side of the root
    assert metric["3a"]["default"] == "1" and metric["3b"]["default"] == "1" and metric["8a"]["default"] == "1"
    # 5e: the crown of the second part moves by a factor 3 when the ages are perturbed
    noise = {(r["experiment"], r["seed"], r["arm"]): r for r in read(tmp_path / "out/downstream.tsv")}
    assert noise["noise", "1", "default"]["genera_compared"] == "257"
    assert noise["noise", "1", "legacy"]["genera_compared"] == "256"


def test_without_divided_genera_nothing_is_written_about_them(tmp_path, monkeypatch):
    metric = evaluate(make(tmp_path / "bench", False), tmp_path / "out", monkeypatch)
    assert metric["6b"]["default"] == "1.000 (0 of 0)" and metric["1d"]["default"] == "1.000 (10 of 10)"
    assert not list((tmp_path / "out").glob("graft_unit*"))


@pytest.mark.parametrize("damage, message", [
    ("members", "not made from"), ("table", "was not made from"), ("backbone", "changed after it was made"),
    ("injected", "do not say what they were made from"), ("legacy", "not made from"),
    ("downstream", "changed after it was made"), ("swap", "whole_units was not made from"),
    ("not divided again", "was not made from the taxonomy"), ("other half", "not made from the genera"),
    ("no records", "has no inputs.json"), ("settings", "other settings"), ("code", "other code"),
    ("errors", "another seed or kind"), ("zero splits", "do not say what they were made from")])
def test_a_mapping_that_does_not_fit_is_refused(divided, tmp_path, monkeypatch, damage, message):
    bench = tmp_path / "bench"
    shutil.copytree(divided, bench)
    units = bench / "branch/results/iberia/units"
    if damage == "members":
        table(units / "graft_unit_members.tsv", read(units / "graft_unit_members.tsv")[:-1])
    elif damage == "table":
        (units / "graft_units.tsv").unlink()
    elif damage == "backbone":
        rows = read(bench / "exp/noise/s4/default/genera.tsv")
        table(bench / "exp/noise/s4/default/genera.tsv", [r for r in rows if r["genus"] != PART])
    elif damage == "injected":
        shutil.rmtree(bench / "exp/inject_own/s3/units")
    elif damage == "legacy":
        for name in ("representatives.tsv", "graft_units.tsv", "graft_unit_members.tsv"):
            shutil.copy(units / name, bench / "exp/legacy_units" / name)
    elif damage == "swap":  # one BIN of either part in the other: the same names and numbers, and tables that agree
        for name in ("representatives.tsv", "graft_unit_members.tsv"):
            key = "genus" if name.startswith("rep") else "graft_unit"
            other = {"B0050": PART, "B0054": "G005"}
            table(units / name, [{**r, key: other.get(r["unit_id"], r[key])} for r in read(units / name)])
        load("graft_pairs").Units(units)  # nothing in the tables themselves shows it
    elif damage == "not divided again":  # units copied from the clean run
        path = bench / "exp/inject/s3/units/divide.json"
        path.write_text(path.read_text().replace(load("provenance").sha(bench / "exp/inject/s3/taxonomy.tsv"), "clean"))
    elif damage == "other half":  # the downstream run of a seed on the genera of another
        path = bench / "exp/downstream/sub/s1/default/inputs.json"
        sha = load("provenance").sha
        path.write_text(path.read_text().replace(sha(bench / "exp/sub/s1/units/genera.txt"),
                                                 sha(bench / "exp/sub/s2/units/genera.txt")))
    elif damage == "no records":
        (bench / "exp/default_clean/inputs.json").unlink()
    elif damage in ("settings", "code", "errors"):
        path = bench / "exp" / {"settings": "noise/s1/default", "code": "sub/s2/legacy", "errors": "inject_own/s2"}[
            damage] / "inputs.json"
        change = {"settings": {"command": []}, "code": {"code": "y"},
                  "errors": {"command": ["inject.py", "", "", "", "2", "", "", "12", "name"]}}[damage]
        path.write_text(json.dumps({**json.loads(path.read_text()), **change}))
    elif damage == "zero splits":  # the option is on and divides nothing in the full run, so the injected runs count
        write_units(units, False)
        table(units / "graft_units.tsv", [], ["graft_unit", "genus", "n_units"])
        shutil.rmtree(bench / "exp/inject/s1/units")
    else:
        path = bench / "exp/downstream/noise/s2/default/units/representatives.tsv"
        table(path, [dict(r, genus=r["genus"].split("~")[0]) for r in read(path)])
    with pytest.raises(SystemExit, match=message):
        evaluate(bench, tmp_path / "out", monkeypatch)


def test_a_part_without_a_place_in_the_backbone_is_an_untraced_stem(tmp_path):
    compare = load("compare_backbones")
    write_backbone(tmp_path / "a")
    write_backbone(tmp_path / "b")
    rows = read(tmp_path / "b/genera.tsv")
    table(tmp_path / "b/genera.tsv", [*rows, dict(rows[5], genus=PART)])
    found = compare.compare(compare.Backbone(tmp_path / "a"), compare.Backbone(tmp_path / "b"))
    assert [(r["genus"], r["traced"]) for r in found] == [(PART, "no")]


def test_a_divided_genus_that_loses_every_part_counts_as_moved_and_untraced(divided, tmp_path, monkeypatch):
    """1g and 6b, through the whole gate: no part of G005 has a place in one injected backbone, or in the default."""
    bench = tmp_path / "bench"
    shutil.copytree(divided, bench)
    without = frozenset(GENERA) - {"G005"}

    def lose(folder):
        genera = read(folder / "genera.tsv")
        write_backbone(folder, kept=without)
        table(folder / "genera.tsv", genera)  # they are still genera of the run

    before = {r["seed"]: r for r in _replicates(bench, tmp_path / "before", monkeypatch)}
    lose(bench / "exp/inject/s4/default")
    record(bench)
    after = {r["seed"]: r for r in _replicates(bench, tmp_path / "after", monkeypatch)}
    assert before["4"]["default_other_stems_moved"] == "0"
    # G005 itself, once, and the two genera its parts were next to, whose stems now go further back
    assert after["4"]["default_other_stems_moved"] == "3"
    assert after["4"]["default_other_genera"] == before["4"]["default_other_genera"]
    for name in ("default_clean", "default_norequery", "repro/again", "repro/offline"):
        lose(bench / "exp" / name)
    lose(bench / "branch/results/iberia/backbone")
    write_run(bench / "branch/results/iberia", bench / "branch/results/iberia/backbone")
    write_run(bench / "exp/downstream/clean/default", bench / "exp/default_clean")
    record(bench)
    metric = evaluate(bench, tmp_path / "lost", monkeypatch)
    untraced = {r["genus"] for r in read(tmp_path / "lost/stem_causes.tsv") if r["traced"] == "no"}
    assert {"G005", PART} <= untraced and metric["6b"]["status"] == "FAIL"


def _replicates(bench, out, monkeypatch):
    evaluate(bench, out, monkeypatch)
    return read(out / "injection_replicates.tsv")


VERDICT = ("judged.json", "metrics.tsv", "metrics_not_judged.tsv", "decision.txt")


@pytest.mark.parametrize("refusal", ["input", "version 1", "version 2", "failed build"])
def test_a_refused_evaluation_leaves_no_earlier_verdict(divided, tmp_path, monkeypatch, refusal):
    bench, out = tmp_path / "bench", tmp_path / "out"
    shutil.copytree(divided, bench)
    prov = load("provenance")
    with monkeypatch.context() as judged:  # as for a judged run, which test_gate_records.py makes with the scripts
        judged.setitem(sys.modules, "provenance", prov)
        judged.setattr(prov, "verify", lambda bench: {"trial": False})
        evaluate(bench, out, judged)
    assert json.loads((out / "judged.json").read_text())["judged"] is True
    assert (out / "metrics.tsv").exists() and (out / "decision.txt").read_text().startswith("decision (version 3)")
    if refusal == "input":
        (bench / "exp/noise/s4/default/genera.tsv").write_text("changed")
    elif refusal == "failed build":
        (bench / "exp/failed.txt").write_text("FAILED noise/s1/default")
    version = refusal.removeprefix("version ") if refusal.startswith("version") else "3"
    monkeypatch.setattr(sys, "argv", ["evaluate.py", str(bench), str(out), "--version", version])
    with pytest.raises(SystemExit, match={"input": "changed after", "failed build": "builds failed"}.get(
            refusal, "version 3 of the release gate only")):
        runpy.run_path(str(BENCH / "evaluate.py"), run_name="__main__")
    assert not [name for name in VERDICT if (out / name).exists()]


def test_the_collecting_run_of_arm_a0_is_not_judged(tmp_path, monkeypatch):
    bench, out = make(tmp_path / "bench", False), tmp_path / "out"
    (bench / "exp" / load("provenance").COLLECTING).write_text("{}")
    evaluate(bench, out, monkeypatch)
    assert (out / "metrics_not_judged.tsv").exists() and not (out / "metrics.tsv").exists()
    assert json.loads((out / "judged.json").read_text())["judged"] is False


def test_what_worst_stem_compares():
    graft = load("graft_pairs")

    class Tree(dict):
        leaf = property(lambda self: self)
        stem_age = dict.__getitem__

    whole, parts = [("G", "G")], [("G", "G"), ("G~2", "G~2")]
    assert graft.worst_stem(Tree(G=10), Tree(G=20), whole) == 2
    assert graft.worst_stem(Tree(G=10), Tree(), whole) is None  # as before there were graft units
    assert graft.worst_stem(Tree({"G": 10, "G~2": 10}), Tree(G=10), parts) == float("inf")
    assert graft.worst_stem(Tree({"G": 10, "G~2": 10}), Tree(), parts) == float("inf")
    assert graft.worst_stem(Tree(), Tree(), parts) is None
    assert graft.worst_stem(Tree(G=10), Tree(G=10), parts) == 1  # a part that is in neither is not compared
    assert graft.worst_stem(Tree(G=10), Tree(), [("G", "G"), ("G", "G~2")]) == float("inf")


def test_genera_divided_in_different_ways_pair_by_their_bins(tmp_path):
    graft = load("graft_pairs")
    write_units(tmp_path / "a", True)
    write_units(tmp_path / "b", True)
    # in b the two parts swap a BIN, and there is a third
    member = {"B0050": "G005", "B0051": "G005", "B0052": PART, "B0053": PART, "B0054": PART, "B0055": "G005~3"}
    for name in ("representatives.tsv",):
        table(tmp_path / "b" / name, [dict(r, genus=member.get(r["unit_id"], r["genus"]))
                                      for r in read(tmp_path / "b" / name)])
    table(tmp_path / "b/graft_units.tsv", [{"graft_unit": g, "genus": "G005", "n_units": n}
                                           for g, n in (("G005", 2), (PART, 3), ("G005~3", 1))])
    table(tmp_path / "b/graft_unit_members.tsv", [{"unit_id": u, "genus": "G005", "graft_unit": g}
                                                  for u, g in member.items()])
    a, b = graft.Units(tmp_path / "a"), graft.Units(tmp_path / "b")
    assert set(graft.pairs(a, b, "G005")) == {("G005", "G005"), ("G005", PART), (PART, PART), (PART, "G005~3")}
    assert graft.pairs(a, b, "G006") == [("G006", "G006")]


def test_legacy_gets_whole_genera_and_dropped_genera_lose_all_parts(tmp_path, monkeypatch):
    inputs = load("graft_inputs")
    write_units(tmp_path / "divided", True)
    write_units(tmp_path / "off", False)
    shutil.copy(tmp_path / "off/filtered.tsv", tmp_path / "divided/filtered_by_genus.tsv")
    inputs.whole(tmp_path / "divided", tmp_path / "whole")
    for name in ("representatives.tsv", "filtered.tsv", "screened.tsv"):
        assert (tmp_path / "whole" / name).read_bytes() == (tmp_path / "off" / name).read_bytes()
    shutil.copy(tmp_path / "divided/filtered.tsv", tmp_path / "divided/filtered_by_genus.tsv")
    with pytest.raises(SystemExit, match="filtered_by_genus"):
        inputs.whole(tmp_path / "divided", tmp_path / "whole")
    drawn = {}
    for name in ("off", "divided"):
        for seed in range(1, 9):
            out = tmp_path / f"sub_{name}_{seed}"
            monkeypatch.setattr(sys, "argv", ["x", str(tmp_path / name), str(seed), str(out)])
            runpy.run_path(str(BENCH / "subsample.py"), run_name="__main__")
            drawn[name, seed] = {r["unit_id"] for r in read(out / "representatives.tsv")}
            if name == "divided":
                parts = {r["graft_unit"] for r in read(out / "graft_units.tsv")}
                assert parts == ({"G005", PART} if "B0050" in drawn[name, seed] else set())
    assert all(drawn["off", s] == drawn["divided", s] for s in range(1, 9))
    assert len({"B0050" in drawn["off", s] for s in range(1, 9)}) == 2


def test_the_errors_are_drawn_from_the_run_with_whole_genera(tmp_path, monkeypatch):
    sep = "\t|\t"
    lines = [("1", "", "Metazoa", "kingdom", "")]
    lines += [(str(10 + p), "1", f"phylum{p}", "phylum", "") for p in range(2)]
    lines += [(str(20 + c), str(10 + (c >> 1)), f"class{c}", "class", "") for c in range(4)]
    lines += [(str(1000 + i), str(20 + (i >> 6)), g, "genus", f"ncbi:{i}") for i, g in enumerate(GENERA)]
    hosts = [(str(3000 + i), str(20 + i % 4), f"Host{i}", "genus", f"ncbi:{900 + i}") for i in range(200)]
    text = "".join(sep.join([*r, "", "", ""]) + "\n" for r in lines + hosts)
    (tmp_path / "taxonomy.tsv").write_text(f"uid{sep}parent_uid{sep}name{sep}rank{sep}sourceinfo{sep}\n" + text)
    (tmp_path / "synth.tre").write_text("(" + ",".join(f"(x)ott{h[0]}" for h in hosts) + ");")
    write_backbone(tmp_path / "off")
    write_backbone(tmp_path / "on", CLEAN)
    rows = read(tmp_path / "on/genera.tsv")  # divided, G005 has another status than the whole genus
    table(tmp_path / "on/genera.tsv", [dict(r, status="unmatched") if r["genus"].startswith("G005") else r
                                       for r in rows])

    def inject(name):
        monkeypatch.setattr(sys, "argv", ["x", *(str(tmp_path / n) for n in ("taxonomy.tsv", "synth.tre")),
                                          str(tmp_path / name / "genera.tsv"), "1", str(tmp_path / f"{name}.tsv"),
                                          str(tmp_path / f"{name}_manifest.tsv"), "30"])
        runpy.run_path(str(BENCH / "inject.py"), run_name="__main__")

    inject("off")
    assert len(read(tmp_path / "off_manifest.tsv")) == 60
    with pytest.raises(SystemExit, match="drawn from the run with whole genera"):
        inject("on")
