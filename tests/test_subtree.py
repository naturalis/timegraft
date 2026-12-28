"""Subtrees of the point tree and the replicates for a list of taxa (#163), against the whole trees."""

import csv
import gzip
import hashlib
import itertools
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

import dendropy
import pytest
import yaml

from timegraft import subtree, treeset
from timegraft.replicates import DRAW_COLUMNS, Settings, assemble, derive_seed, iter_rows, rate_factor, write_rows
from timegraft.subtree import Edges, Run, Unreadable, cut, main, numbers_of, prune, tips

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "data/builds/bold-coi-1"))
import build_state  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
BACKBONE = "(((Aus:10,Bus:10):20,(Cus:12,Dus:12):18):40,Eus:70);"
SUBTREES = {"Aus": ("((A1:2,A2:2):2,(A3:1,A4:1):3):0;", 4.0), "Bus": ("(B1:6,B2:6):0;", 6.0),
            "Cus": ("(C1:3,C2:3):0;", 3.0)}
PLACED = [  # by similarity; at identity 1; anchored to two units; on a genus's stem (twice); not placed
    ("N1", "no_genus", "placed", "A1", "Aus", "0.9500"), ("N2", "no_genus", "placed", "B1", "Bus", "1.0000"),
    ("N3", "genus_conflict", "placed", "C1;C2", "", "0.8500"), ("N4", "no_genus", "placed", "D1", "Dus", "0.8000"),
    ("A9", "screen_isolated", "genus_stem", "", "Aus", ""), ("D9", "screen_isolated", "genus_stem", "", "Dus", ""),
    ("N5", "no_genus", "unplaced", "", "", "")]
REPLICATES = {"n": 4, "seed": 7, "sources": {"genus_rate": True, "placement_stems": True}}


def read(text):
    return dendropy.Tree.get(data=text, schema="newick", preserve_underscores=True, rooting="force-rooted")


@pytest.fixture
def run(tmp_path):
    out = tmp_path / "run"
    cfg = tmp_path / "config.yaml"
    (tmp_path / "backbone.tre").write_text(BACKBONE)
    cfg.write_text(yaml.safe_dump({
        "marker": "coi", "backbone": str(tmp_path / "backbone.tre"), "prune_empty": True, "replicates": REPLICATES,
        "markers": {"coi": {"placement": {"height": "rate", "stem_fraction": 0.5}, "crown_age": {"rate": 0.0115}}}}))
    settings = Settings.from_config(REPLICATES)
    genus = {u: g for g, (text, _) in SUBTREES.items() for u in tips(read(text))} | {"D1": "Dus", "E1": "Eus"}
    write_rows(out / "units/screened_representatives.tsv", [{"unit_id": u, "genus": g} for u, g in genus.items()],
               ("unit_id", "genus"))
    write_rows(out / "units/representatives.tsv",
               [{"unit_id": u, "genus": g} for u, g in (genus | {"A9": "Aus", "D9": "Dus", "F1": "Fus"}).items()],
               ("unit_id", "genus"))
    write_rows(out / "genera/singles.tsv", [{"genus": "Dus", "unit_id": "D1"}, {"genus": "Eus", "unit_id": "E1"}],
               ("genus", "unit_id"))
    columns = ("unit_id", "reason", "status", "nearest_units", "genus", "identity")
    placements = [dict(zip(columns, row)) for row in PLACED]
    write_rows(out / "units_placed.tsv", placements, columns)
    (out / "replicates/backbone").mkdir(parents=True)
    for r in settings.replicates():
        # other stems in every replicate, one of them too short for its crown, which is then scaled down
        text = BACKBONE.replace("Aus:10,Bus:10):20", f"Aus:{4 + r},Bus:{4 + r}):{26 - r}")
        (out / f"replicates/backbone/{r:03d}.tre").write_text(text)
    write_rows(out / "replicates/seeds.tsv",
               [{"replicate": r, "seed": derive_seed(7, r)} for r in settings.replicates()], ("replicate", "seed"))
    write_rows(out / "replicates/draws/backbone.tsv",
               [row for r in settings.replicates() for row in rate_factor(settings, r)[1]], DRAW_COLUMNS)
    write_rows(out / "replicates/genus/shard_0.tsv.gz",
               [{"replicate": r, "genus": g, "seed": 0, "crown_age": age, "newick": text}
                for r in settings.replicates() for g, (text, age) in SUBTREES.items()],
               ("replicate", "genus", "seed", "crown_age", "newick"))
    tree = assemble(tmp_path / "backbone.tre", [out / "replicates/genus/shard_0.tsv.gz"], out / "genera/singles.tsv", 1)
    treeset.place_replicate(tree, placements, treeset.genus_units_of(iter_rows(out / "units/screened_representatives.tsv")),
                            Settings(), 0, rate=0.0115)
    (out / "timegraft.tre").write_text(tree.as_string(schema="newick", suppress_rooting=True))
    return tmp_path


def call(run, names, *extra, out="sub", settings=None):
    (run / "taxa.txt").write_text("\n".join(names) + "\n")
    return main([str(run / "run"), "--taxa", str(run / "taxa.txt"), "--out", str(run / out), *extra,
                 *(settings or ["--configfile", str(run / "config.yaml")])])


def manifest(run, records=None, build_1=False):
    """The part of a build's manifest that is read, for the run as it is now; ``build_1`` pins the records as the
    launcher of build 1 of the BOLD tree set does."""
    sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    pinned = {"sha256": sha(records) if records else "none"}
    if build_1:
        (run / "dropped_records.tsv").write_text("record_id\tunit_id\tgenus\tphylum\tletters\n")
        pinned = build_state.records_state(records, run / "dropped_records.tsv")
    (run / "manifest.json").write_text(json.dumps({
        "inputs": {"records": pinned},
        "configuration": {"effective": yaml.safe_load((run / "config.yaml").read_text()),
                          "seeds": {"seeds_tsv_sha256": sha(run / "run/replicates/seeds.tsv")}}}))
    return ["--manifest", str(run / "manifest.json")]


def shape(tree, wanted):
    """What a tree says about ``wanted``: the age of the common ancestor of every pair, the depth of every tip below
    the root of the whole tree, and the clades. Read off paths to the root, not with the code under test."""
    up = {}
    for leaf in tree.leaf_node_iter():
        if leaf.taxon.label in wanted:
            path, node, depth = {}, leaf, 0.0
            while node is not None:
                path[id(node)] = depth
                depth += node.edge.length or 0.0   # the root edge counts: the path to the root of the whole tree
                node = node.parent_node
            up[leaf.taxon.label] = (path, depth)
    pairs = {(a, b): min(d for n, d in up[a][0].items() if n in up[b][0])
             for a, b in itertools.combinations(sorted(wanted), 2)}
    below = {}
    for unit, (path, _) in up.items():
        for node in path:
            below.setdefault(node, set()).add(unit)
    return pairs, {u: depth for u, (_, depth) in up.items()}, {frozenset(s) for s in below.values() if len(s) > 1}


def stems_of(shaped):
    """The length of the edge above every clade but the widest, among the units of ``shape`` alone."""
    pairs, depths, clades = shaped
    age = lambda x, y: pairs[min(x, y), max(x, y)]
    out = {}
    for clade in clades:
        outside = depths.keys() - clade
        if outside:
            one = min(clade)
            out[clade] = min(age(one, x) for x in outside) - max(age(one, x) for x in clade if x != one)
    return out


def same(a, b, within=None):
    """The ages of common ancestors, the depths and the clades agree; or the ages and depths ``within`` so many Myr,
    and the clades once edges no longer than the two ages at their ends may be wrong are contracted (units equally
    near the same unit join at the same age, in either order)."""
    if within is not None:
        assert a[0] == pytest.approx(b[0], abs=within) and a[1] == pytest.approx(b[1], abs=within)
        for one, other in ((a, b), (b, a)):    # both ways: no clade with a stem longer than that is lost or new
            assert {c for c, stem in stems_of(one).items() if stem > 2 * within} <= other[2]
        return
    assert a[0] == pytest.approx(b[0], abs=1e-9)
    assert a[1] == pytest.approx(b[1], abs=1e-9)
    assert a[2] == b[2]


def test_a_pruned_tree_says_what_the_whole_tree_says(run):
    loaded = Run(run / "run", yaml.safe_load((run / "config.yaml").read_text()))
    trees = [loaded.point().as_string("newick")] + [t.as_string("newick") for _, t in
                                                   loaded.replicates(range(1, 5), run)]
    everything = tips(read(trees[0]))
    assert everything == {"A1", "A2", "A3", "A4", "A9", "B1", "B2", "C1", "C2", "D1", "D9", "E1", "N1", "N2", "N3", "N4"}
    assert len(set(trees)) == 5
    rng = random.Random(1)
    subsets = [set(rng.sample(sorted(everything), k)) for k in range(1, 17) for _ in range(8)]
    for text in trees:
        for wanted in subsets:
            pruned = prune(read(text), wanted)
            assert tips(pruned) == wanted
            assert all(len(n.child_nodes()) > 1 for n in pruned.preorder_node_iter() if not n.is_leaf())
            same(shape(pruned, wanted), shape(read(text), wanted))


def test_the_command_writes_the_pruned_trees_of_the_run(run):
    names = ["Aus", "N3", "D9", "Aus"]
    assert call(run, names, "--nexus") == 0
    wanted = {"A1", "A2", "A3", "A4", "A9", "N3", "D9"}
    loaded = Run(run / "run", yaml.safe_load((run / "config.yaml").read_text()))
    whole = [loaded.point()] + [t for _, t in loaded.replicates(range(1, 5), run)]
    lines = [(run / "sub/point.tre").read_text()] + (run / "sub/replicates.tre").read_text().splitlines()
    for text, tree in zip(lines, whole, strict=True):
        same(shape(read(text), wanted), shape(tree, wanted))
    rows = list(iter_rows(run / "sub/trees.tsv"))
    assert [r["tree"] for r in rows] == ["point"] + [f"replicate_{r}" for r in range(1, 5)]
    # the taxa meet 40 Ma below the root of the whole tree, and that path is kept
    assert {r["tips"] for r in rows} == {"7"}
    assert [float(r["root_edge"]) for r in rows] == pytest.approx([40.0] * 5)
    assert [float(r["root_age"]) for r in rows] == pytest.approx([30.0] * 5)
    sets = dendropy.TreeList.get(path=str(run / "sub/replicates.nex"), schema="nexus", preserve_underscores=True)
    assert len(sets) == 4 and tips(sets[0]) == wanted


def test_some_replicates_only(run):
    assert call(run, ["Aus"], "--replicates", "2,4", out="some") == 0
    assert call(run, ["Aus"], out="all") == 0
    lines = (run / "all/replicates.tre").read_text().splitlines()
    assert (run / "some/replicates.tre").read_text().splitlines() == [lines[1], lines[3]]
    assert call(run, ["Aus"], "--replicates", "none", out="point") == 0
    assert not (run / "point/replicates.tre").exists()
    assert call(run, ["Aus"], "--replicates", "5", out="no") == 1


def test_names_are_looked_up_and_reported(run):
    write_rows(run / "records.tsv", [{"unit_id": "A1", "species": "Aus bus"}, {"unit_id": "N1", "species": "Aus bus"},
                                     {"unit_id": "Z1", "species": ""}], ("unit_id", "species"))
    names = ["Aus bus", "N5", "Fus", "Z1", "Nobody"]
    assert call(run, names, "--records", str(run / "records.tsv")) == 1
    assert not (run / "sub/point.tre").exists()
    found = [(r["name"], r["matched_as"], r["unit_id"], r["status"], r["reason"])
             for r in iter_rows(run / "sub/taxa.tsv")]
    assert found == [
        ("Aus bus", "species", "A1", "in_tree", ""), ("Aus bus", "species", "N1", "in_tree", ""),
        ("N5", "unit", "N5", "not_in_tree", "unplaced: no_genus"),
        ("Fus", "genus", "F1", "not_in_tree", "genus not in the backbone"),
        ("Z1", "unit", "Z1", "not_in_tree", "not among the units of the run"),
        ("Nobody", "", "", "unknown_name", "no unit or genus of the run and no species of the records")]
    assert call(run, names, "--records", str(run / "records.tsv"), "--allow-missing") == 0
    assert tips(read((run / "sub/point.tre").read_text())) == {"A1", "N1"}


def test_a_single_unit_keeps_its_path_to_the_root(run):
    assert call(run, ["A1", "Nobody"], "--allow-missing") == 0
    for text in [(run / "sub/point.tre").read_text(), *(run / "sub/replicates.tre").read_text().splitlines()]:
        tree = read(text)
        assert tips(tree) == {"A1"} and sum(n.edge.length for n in tree.preorder_node_iter()) == pytest.approx(70)
    assert {(r["tips"], float(r["root_age"]), float(r["root_edge"])) for r in iter_rows(run / "sub/trees.tsv")} == {
        ("1", 0.0, 70.0)}
    assert call(run, ["Nobody"], "--allow-missing", out="none") == 1


def test_names_in_records_with_quoted_fields(run):
    """The record table is one of logical rows: a quoted field may hold a tab, a newline or a quote."""
    path = run / "records.tsv"
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows([("record_id", "family", "unit_id", "species"), ("1", "plain", "A1", "Aus normal"),
                          ("2", "a\ttab", "A2", "Aus quoted"), ("3", 'two\n"lines"', "B1", "Bus multiline")])
    names = ["Aus normal", "Aus quoted", "Bus multiline"]
    assert call(run, names, "--records", str(path)) == 0
    assert tips(read((run / "sub/point.tre").read_text())) == {"A1", "A2", "B1"}
    zipped = run / "records.tsv.gz"
    zipped.write_bytes(gzip.compress(path.read_bytes()))
    assert call(run, names, "--records", str(zipped), out="zipped") == 0


@pytest.mark.parametrize("text,message", [("unit_id\tname\nA1\tAus bus\n", "species"),
                                          ("unit_id\tspecies\nA1\n", "records.tsv"),
                                          ("unit_id\tspecies\nA1\tAus bus\textra\n", "records.tsv")])
def test_a_malformed_record_table_is_an_error(run, capsys, text, message):
    (run / "records.tsv").write_text(text)
    assert call(run, ["Aus bus", "A2"], "--records", str(run / "records.tsv"), "--allow-missing") == 1
    assert message in capsys.readouterr().err and not (run / "sub/point.tre").exists()


@pytest.mark.parametrize("build_1", (False, True))
def test_the_manifest_of_the_build_gives_the_settings(run, capsys, build_1):
    records = run / "records.tsv"
    write_rows(records, [{"unit_id": "A9", "species": "Aus bus"}, {"unit_id": "B1", "species": "Bus bus"}],
               ("unit_id", "species"))
    given = manifest(run, records, build_1)
    assert call(run, ["Aus"], out="config") == 0
    # another setting that no seed or rate draw shows: the configuration is taken at its word, and says so
    path = run / "config.yaml"
    text = path.read_text()
    assert "placement_stems: true" in text
    path.write_text(text.replace("placement_stems: true", "placement_stems: false"))
    assert call(run, ["Aus"], out="wrong") == 0
    assert (run / "wrong/replicates.tre").read_text() != (run / "config/replicates.tre").read_text()
    assert {r["settings"] for r in iter_rows(run / "wrong/trees.tsv")} == {"unverified"}
    # the manifest has the run's own settings
    assert call(run, ["Aus"], out="manifest", settings=given) == 0
    assert (run / "manifest/replicates.tre").read_text() == (run / "config/replicates.tre").read_text()
    assert {r["settings"] for r in iter_rows(run / "manifest/trees.tsv")} == {"manifest_unverified"}
    assert call(run, ["Aus bus", "B1"], "--records", str(records), out="named", settings=given) == 0
    # a manifest with the same seeds and other settings is refused if the run has its own
    path = run / "manifest.json"
    text = path.read_text()
    (run / "run/manifest.json").write_text(text)
    path.write_text(text.replace('"stem_fraction": 0.5', '"stem_fraction": 0.4'))
    assert path.read_text() != text
    assert call(run, ["Aus"], out="other", settings=given) == 1
    assert "is not the manifest of" in capsys.readouterr().err and not (run / "other/trees.tsv").exists()
    path.write_text(text)
    assert call(run, ["Aus"], out="own", settings=given) == 0
    assert {r["settings"] for r in iter_rows(run / "own/trees.tsv")} == {"manifest"}
    # and is refused with the records or the tree set of another run
    records.write_text(records.read_text().replace("Bus bus", "Bus aus"))
    capsys.readouterr()
    assert call(run, ["Aus bus", "B1"], "--records", str(records), out="other", settings=given) == 1
    assert "is not the record table" in capsys.readouterr().err
    seeds = run / "run/replicates/seeds.tsv"
    seeds.write_text(seeds.read_text() + "\n")
    assert call(run, ["Aus"], out="other", settings=given) == 1
    assert "another run" in capsys.readouterr().err and not (run / "other").exists()


def test_all_replicates_of_a_tree_set_that_the_configuration_lacks(run, capsys):
    path = run / "config.yaml"
    path.write_text(path.read_text().replace("n: 4", "n: 0"))
    assert call(run, ["Aus"]) == 1
    assert "holds a tree set" in capsys.readouterr().err
    assert call(run, ["Aus"], "--replicates", "none") == 0


def test_lists_of_replicates():
    assert numbers_of("1,3-5,4", 5) == [1, 3, 4, 5] and numbers_of("all", 2) == [1, 2] and numbers_of("none", 2) == []
    for text in ("1,4-2", "0", "6", "1,,2", "", "2-", "-2", "a", "1-6"):
        with pytest.raises(ValueError, match="--replicates"):
            numbers_of(text, 5)


def test_a_folder_with_the_trees_of_an_earlier_call_is_refused(run, capsys):
    assert call(run, ["Aus"], "--nexus") == 0
    before = {p.name: p.read_bytes() for p in (run / "sub").iterdir()}
    assert set(before) == {"taxa.tsv", "trees.tsv", "point.tre", "point.nex", "replicates.tre", "replicates.nex"}
    assert call(run, ["Bus"], "--replicates", "none") == 1
    assert "already holds" in capsys.readouterr().err
    assert {p.name: p.read_bytes() for p in (run / "sub").iterdir()} == before


def test_nothing_is_left_of_a_call_that_fails_halfway(run, monkeypatch, capsys):
    whole = Run.replicates

    def broken(self, *args):
        for r, tree in whole(self, *args):
            if r == 3:
                raise OSError("no space left on device")
            yield r, tree

    monkeypatch.setattr(Run, "replicates", broken)
    assert call(run, ["Aus"], "--nexus") == 1
    assert "no space left" in capsys.readouterr().err
    assert [p.name for p in (run / "sub").iterdir()] == ["taxa.tsv"]
    monkeypatch.undo()
    assert call(run, ["Aus"], "--nexus") == 0        # and the folder can be used again
    assert len((run / "sub/replicates.tre").read_text().splitlines()) == 4


def test_another_configuration_than_the_runs_is_refused(run, capsys):
    text = (run / "config.yaml").read_text()
    for old, new in (("seed: 7", "seed: 8"), ("n: 4", "n: 5"), ("genus_rate: true", "genus_rate: false")):
        assert old in text
        (run / "config.yaml").write_text(text.replace(old, new))
        assert call(run, ["Aus"]) == 1
        assert not (run / "sub/trees.tsv").exists()
        assert "do not fit" in capsys.readouterr().err


def test_a_placement_that_cannot_be_replayed_is_an_error(run, capsys):
    path = run / "run/units_placed.tsv"
    path.write_text(path.read_text().replace("C1;C2", "C8;C9"))
    assert call(run, ["Aus", "N3"]) == 1
    assert "N3 is placed near a unit that is not in a genus subtree" in capsys.readouterr().err
    assert call(run, ["Aus", "N3"], "--whole") == 1
    assert "replicate 1 lacks 1 units of the point tree: N3" in capsys.readouterr().err


@pytest.mark.skipif(shutil.which("snakemake") is None or shutil.which("vsearch") is None,
                    reason="snakemake or vsearch not installed")
def test_pd_on_the_subtrees_is_the_pd_of_the_workflow(tmp_path):
    """The workflow measures PD on whole replicates with the placed units on them; the subtree with its root edge has
    to give the same, for every sample and replicate of the toy run."""
    samples = {"one_genus": ["BOLD:AAA0001", "BOLD:AAA0003"], "placed": ["BOLD:AAZ0002", "BOLD:AAA0009"],
               "wide": ["BOLD:AAA0002", "BOLD:AAA0006", "BOLD:AAA0010", "BOLD:AAZ0002"]}
    write_rows(tmp_path / "samples.tsv", [{"sample": s, "unit_id": u, "abundance": 1} for s, us in samples.items()
                                          for u in us], ("sample", "unit_id", "abundance"))
    outdir = tmp_path / "out"
    sources = ("backbone_polytomies", "genus_crowns", "genus_roots", "genus_rate", "placement_stems")
    overlay = tmp_path / "overlay.yaml"
    overlay.write_text(yaml.safe_dump({
        "outdir": str(outdir), "samples": str(tmp_path / "samples.tsv"), "asvs": None, "asv_table": None,
        "replicates": {"n": 3, "seed": 5, "sources": dict.fromkeys(sources, True)}}))
    configs = [str(REPO / "config/config.yaml"), str(overlay)]
    subprocess.run(["snakemake", "--cores", "2", "--quiet", "rules", "--snakefile", str(REPO / "workflow/Snakefile"),
                    "--directory", str(REPO), "--configfile", *configs], check=True)
    expected = {(r["sample"], int(r["replicate"])): float(r["value"])
                for r in iter_rows(outdir / "replicates/diversity/faith_pd.tsv.gz")}
    assert len(expected) == 9
    for sample, units in samples.items():
        (tmp_path / "taxa.txt").write_text("\n".join(units))
        assert main([str(outdir), "--taxa", str(tmp_path / "taxa.txt"), "--configfile", *configs,
                     "--out", str(tmp_path / sample)]) == 0
        for r, text in enumerate((tmp_path / sample / "replicates.tre").read_text().splitlines(), 1):
            pd = sum(node.edge.length for node in read(text).preorder_node_iter())
            assert pd == pytest.approx(expected[sample, r], abs=1e-4)


def random_run(rng, folder, prune_empty=True, odd=False):
    """A run with every awkward placement there is, many times over: units near several genera, older than the stem of
    the genus they are near, at identity 1, on stems, and genera with units placed in other genera. With ``odd`` the
    names need quotes, and edges are at times very short or of length zero."""
    genera = [f"G[{i}] d'or, (x)" if odd else f"G{i}" for i in range(12)]
    note = "[&support=0.9]" if odd else ""     # a proper comment, to be read over

    def clade(names, age):
        if len(names) == 1:
            return ("'" + names[0].replace("'", "''") + "'" if odd else names[0]) + note, 0.0
        cut = rng.randrange(1, len(names))
        sides = []
        for part in (names[:cut], names[cut:]):
            near = rng.choice([1.0, 1 - 1e-7, 1 - 1e-5, None]) if odd else None
            text, own = clade(part, age * (near or rng.uniform(0.4, 0.9)))
            sides.append(f"{text}:{age - own:.17f}")
        return f"({','.join(sides)}){note}", age

    reps, shard, singles, rows = [], {}, [], []
    out = folder / "run"
    for g in genera[:-1]:                       # the last genus has no unit in a subtree and is pruned
        units = [f"{g}u{i}" for i in range(rng.choice([1, 1, 2, 4]))]
        reps += [(u, g) for u in units]
        if len(units) == 1:
            singles.append({"genus": g, "unit_id": units[0]})
        else:
            shard[g] = units
    grafted = [u for u, _ in reps]
    for i in range(40):
        genus = rng.choice(genera)
        of_genus = rng.random() < 0.6           # a unit set aside, which counts as one of its genus
        unit = f"P{i}"
        if of_genus:
            reps.append((unit, genus))
        if of_genus and rng.random() < 0.5:
            rows.append({"unit_id": unit, "status": "genus_stem", "nearest_units": "", "genus": genus, "identity": ""})
        else:
            near = rng.sample(grafted, rng.choice([1, 1, 1, 2]))
            rows.append({"unit_id": unit, "status": "placed", "nearest_units": ";".join(near), "genus": "",
                         "identity": rng.choice(["1.0000", "0.9900", "0.9500", "0.9000", "0.6000", "0.2000"])})
    for r in rows:
        r["reason"] = "x"
    write_rows(out / "units/screened_representatives.tsv", [{"unit_id": u, "genus": g} for u, g in reps],
               ("unit_id", "genus"))
    write_rows(out / "genera/singles.tsv", singles, ("genus", "unit_id"))
    write_rows(out / "units_placed.tsv", rows, ("unit_id", "reason", "status", "nearest_units", "genus", "identity"))
    settings = Settings.from_config(REPLICATES)
    (folder / "backbone.tre").write_text(clade(genera, 60.0)[0] + ";")
    (out / "replicates/backbone").mkdir(parents=True)
    parts = []
    for r in settings.replicates():
        (out / f"replicates/backbone/{r:03d}.tre").write_text(clade(genera, 60.0)[0] + ";")
        for g, units in shard.items():
            text, age = clade(units, rng.uniform(0.5, 20))
            parts.append({"replicate": r, "genus": g, "seed": 0, "crown_age": age, "newick": text + ";"})
    write_rows(out / "replicates/genus/shard_0.tsv.gz", parts, ("replicate", "genus", "seed", "crown_age", "newick"))
    write_rows(out / "replicates/seeds.tsv",
               [{"replicate": r, "seed": derive_seed(7, r)} for r in settings.replicates()], ("replicate", "seed"))
    write_rows(out / "replicates/draws/backbone.tsv",
               [row for r in settings.replicates() for row in rate_factor(settings, r)[1]], DRAW_COLUMNS)
    return Run(out, {"marker": "coi", "backbone": str(folder / "backbone.tre"), "prune_empty": prune_empty,
                     "replicates": REPLICATES, "markers": {"coi": {
                         "placement": {"height": "rate"}, "crown_age": {"rate": 0.0115}}}})


@pytest.mark.parametrize("odd", [False, True])
def test_pruning_first_gives_the_trees_of_pruning_last(tmp_path, odd):
    rng = random.Random(163)
    fewer = 0
    for i in range(25):
        run = random_run(rng, tmp_path / str(i), prune_empty=bool(i % 3), odd=odd)
        whole = {r: t for r, t in run.replicates(range(1, 5), tmp_path)}
        units = sorted(tips(whole[1]))
        for k in (1, 1, 2, 2, 3, 3, 5, 12):
            wanted = set(rng.sample(units, k))
            for r, tree in run.replicates(range(1, 5), tmp_path, wanted):
                fewer += len(tips(tree)) < len(units)
                # crown ages are stored to 6 decimals, so the depths of tips differ by that much, and the age of a
                # node by which of its tips it is read from
                # A genus with units on both sides of the root has no stem, so a unit for it is not in the replicate.
                there = wanted & tips(whole[r])
                assert wanted & tips(tree) == there
                if there:
                    same(shape(prune(tree, there), there), shape(whole[r], there), within=5e-6)
    assert fewer > 100      # and it did leave parts out


def test_labels_and_comments_are_read_as_dendropy_reads_them():
    assert cut("('A[1]':1,B:1);", {"A[1]"}) == "('A[1]':1.0);"
    assert cut("('A[1]':1,B:1);", {"A[1]", "B"}) == "('A[1]':1.0,B:1.0);"
    assert cut("(('it''s [x], (y)'[&a=1]:1,B:1)[90]:2,C:3);", {"it's [x], (y)", "C"}) == "('it''s [x], (y)':3.0,C:3.0);"
    nested = "((A[a [b] c]:1,B:1):2,C:3);"
    assert cut(nested, {"A"}) == nested                    # left whole rather than read wrongly
    edges = Edges("(('A[1]'[x]:1,'it''s':1):2,C:3);")
    assert set(edges.tip) == {"A[1]", "it's", "C"} and edges.common([edges.tip["A[1]"], edges.tip["it's"]]) != 0
    for text in (nested, "('A:1,B:1);"):
        with pytest.raises(Unreadable):
            Edges(text)


def test_a_backbone_that_only_dendropy_reads_gives_the_whole_replicate(run, caplog):
    caplog.set_level("INFO", logger="timegraft.subtree")
    assert call(run, ["A1", "C1"], out="before") == 0
    path = run / "run/replicates/backbone/002.tre"
    path.write_text(path.read_text().replace("Eus:70", "Eus[a [b] c]:70"))
    assert call(run, ["A1", "C1"], out="after") == 0
    assert [r for r in range(1, 5) if f"replicate {r} is assembled whole" in caplog.text] == [2]
    before, after = ((run / name / "replicates.tre").read_text().splitlines() for name in ("before", "after"))
    for a, b in zip(before, after, strict=True):
        same(shape(read(a), {"A1", "C1"}), shape(read(b), {"A1", "C1"}))


def test_a_genus_kept_without_units_is_a_tip_like_any_other(run):
    """With ``prune_empty: false`` a genus without units stays in the trees, under its own name."""
    path = run / "config.yaml"
    path.write_text(path.read_text().replace("prune_empty: true", "prune_empty: false"))
    for tree in [run / "backbone.tre", *(run / "run/replicates/backbone").glob("*.tre"), run / "run/timegraft.tre"]:
        text = tree.read_text().strip().removesuffix(";")
        tree.write_text(f"({text}:10,Hus:80);")
    for i, names in enumerate((["Hus"], ["Hus", "A9"], ["Hus", "N3", "Dus"])):
        assert call(run, names, out=f"first{i}") == 0 and call(run, names, "--whole", out=f"last{i}") == 0
        wanted = {r["unit_id"] for r in iter_rows(run / f"first{i}/taxa.tsv")}
        assert "Hus" in wanted
        first, last = ((run / f"{name}{i}/replicates.tre").read_text().splitlines() for name in ("first", "last"))
        for a, b in zip(first, last, strict=True):
            same(shape(read(a), wanted), shape(read(b), wanted))


@pytest.mark.parametrize("limit, value", [("HELD", 1), ("FEW", 2)])
def test_a_long_list_is_done_in_batches_or_whole(run, monkeypatch, caplog, limit, value):
    """Neither the number of replicates read together nor the choice for the whole tree changes a tree."""
    caplog.set_level("INFO", logger="timegraft.subtree")
    names = ["Aus", "N3", "D9"]
    assert call(run, names, out="plain") == 0
    assert caplog.text.count("genera bear on the taxa") == 1 and "units bear" not in caplog.text
    caplog.clear()
    monkeypatch.setattr(subtree, limit, value)
    assert call(run, names, out="limited") == 0
    assert caplog.text.count("genera bear on the taxa") == (4 if limit == "HELD" else 0)
    assert caplog.text.count("units bear on the taxa") == (0 if limit == "HELD" else 4)
    wanted = {r["unit_id"] for r in iter_rows(run / "plain/taxa.tsv")}
    plain, limited = ((run / name / "replicates.tre").read_text().splitlines() for name in ("plain", "limited"))
    for a, b in zip(plain, limited, strict=True):
        same(shape(read(a), wanted), shape(read(b), wanted))


def test_ages_from_terminal_edges_need_the_whole_replicate(run, caplog):
    """With ``height: terminal`` (ITS) a unit joins halfway along the edge of its nearest unit, whose length depends
    on every other unit that is there."""
    caplog.set_level("INFO", logger="timegraft.subtree")
    path = run / "config.yaml"
    path.write_text(path.read_text().replace("height: rate", "height: terminal"))
    for i, names in enumerate((["N1", "A1"], ["N1", "A3", "E1"], ["N2", "B1"])):
        first, last = f"first{i}", f"last{i}"
        assert call(run, names, "--allow-missing", out=first) == 0
        assert call(run, names, "--allow-missing", "--whole", out=last) == 0
        for a, b in zip((run / first / "replicates.tre").read_text().splitlines(),
                        (run / last / "replicates.tre").read_text().splitlines(), strict=True):
            same(shape(read(a), set(names)), shape(read(b), set(names)))
    assert "every replicate is assembled whole" in caplog.text


def test_the_command_gives_the_same_files_either_way(run):
    for i, names in enumerate((["Aus"], ["N3", "D9"], ["A9"], ["A9", "N2", "E1"], ["Aus", "Bus", "Cus", "Dus", "Eus"])):
        first, last = f"first{i}", f"last{i}"
        assert call(run, names, out=first) == 0 and call(run, names, "--whole", out=last) == 0
        wanted = {r["unit_id"] for r in iter_rows(run / first / "taxa.tsv")}
        for a, b in zip((run / first / "replicates.tre").read_text().splitlines(),
                        (run / last / "replicates.tre").read_text().splitlines(), strict=True):
            same(shape(read(a), wanted), shape(read(b), wanted))


def test_a_tie_that_rounding_decides_is_settled_on_the_whole_replicate(run, caplog):
    """A unit of Aus joined the backbone at the same age as another unit, so which of them is above is rounding."""
    caplog.set_level("INFO", logger="timegraft.subtree")
    assert call(run, ["A9", "E1"], out="before") == 0
    assert "assembled whole" not in caplog.text
    for path, line in (("units_placed.tsv", "A8\tscreen_other_genus\tplaced\tC1\tCus\t0.2000\n"
                                            "N8\tno_genus\tplaced\tC1\tCus\t0.2000\n"),
                       ("units/screened_representatives.tsv", "A8\tAus\n")):
        with open(run / "run" / path, "a") as handle:
            handle.write(line)
    assert call(run, ["A9", "E1"], out="after") == 0
    # in replicate 3 the rate is so high that A8 joins the stem of Cus: the units of Aus then meet at a node of the
    # backbone, whatever the order of A8 and N8
    assert [r for r in range(1, 5) if f"replicate {r} is assembled whole" in caplog.text] == [1, 2, 4]
    assert call(run, ["A9", "E1"], "--whole", out="whole") == 0
    first, last = ((run / name / "replicates.tre").read_text().splitlines() for name in ("after", "whole"))
    for a, b in zip(first, last, strict=True):
        same(shape(read(a), {"A9", "E1"}), shape(read(b), {"A9", "E1"}))


def test_the_graft_units_of_a_divided_genus_give_the_same_trees_as_whole_assembly(run):
    """With graft units (#151) a genus has several tips in the backbone; asked for by name, it gives all its units."""
    for path in [p for p in run.rglob("*") if p.is_file()]:  # Bus becomes the second graft unit of Aus
        packed = path.suffix == ".gz"
        text = (gzip.decompress(path.read_bytes()) if packed else path.read_bytes()).decode()
        path.write_bytes(gzip.compress(text.replace("Bus", "Aus~2").encode()) if packed
                         else text.replace("Bus", "Aus~2").encode())
    names = ["Aus", "N3"]
    call(run, names, out="fast")
    call(run, names, "--whole", out="whole")
    fast, whole = (sorted((run / out).rglob("*.tre")) for out in ("fast", "whole"))
    assert [p.name for p in fast] == [p.name for p in whole] and len(fast) >= 2
    wanted = {"A1", "A2", "A3", "A4", "A9", "B1", "B2", "N3"}
    for a, b in zip(fast, whole):
        a, b = shape(read(a.read_text()), wanted), shape(read(b.read_text()), wanted)
        assert a[0] == pytest.approx(b[0], abs=5e-6) and a[1] == pytest.approx(b[1], abs=5e-6) and a[2] == b[2]
