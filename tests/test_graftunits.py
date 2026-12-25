"""Genera that are not one clade, divided into graft units (#151)."""

import csv
import json
import random
import runpy
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import dendropy
import pytest

from timegraft import graftunits as gu
from timegraft.otol_static import SynthTree, Taxonomy, genus_anchors, genus_topology_newick
from timegraft.screening import screen
from timegraft.subtree import resolve
from timegraft.timetree import TimeTree

REPO = Path(__file__).parents[1]
SCRIPTS = REPO / "workflow/scripts"
# Xa has two species beside Ya, two beside Za and one loose; Va is a clade; Wa is broken up by the taxonomy alone
SPECIES = {"Xa": ["one", "two", "three", "four", "five", "six"], "Ya": ["one"], "Za": ["one"], "Va": ["one", "two"],
           "Wa": ["one", "two"], "Ua": ["one"]}
GENUS_ID = {g: 100 + i for i, g in enumerate(SPECIES)}
ID = {f"{g} {s}": GENUS_ID[g] * 10 + i for g, names in SPECIES.items() for i, s in enumerate(names)}
SYNTH = ("(((({Xa one},{Xa two})mrcax12,{Ya one})mrcaxy,(({Xa three},{Xa four})mrcax34,{Za one})mrcaxz)mrcaall,"
         "{Xa five},({Va one},{Va two})ott103,({Wa one},{Ua one})mrcawu,{Wa two})ott3;")
SUPPORT = {"mrcaxy": {"supported_by": 2}, "mrcaxz": {"supported_by": 1}, "mrcax12": {"supported_by": 3},
           "mrcaall": {"conflicts_with": 1}}


@pytest.fixture
def files(tmp_path):
    rows = [(1, "", "life", "no rank"), (2, 1, "Metazoa", "kingdom"), (3, 2, "Insecta", "class"),
            *((i, 3, g, "genus") for g, i in GENUS_ID.items()), *((i, i // 10, n, "species") for n, i in ID.items())]
    (tmp_path / "taxonomy.tsv").write_text(
        "uid\t|\tparent_uid\t|\tname\t|\trank\t|\tsourceinfo\t|\tuniqname\t|\tflags\t|\t\n"
        + "".join(f"{u}\t|\t{p}\t|\t{n}\t|\t{r}\t|\tncbi:{u}\t|\t\t|\t\t|\t\n" for u, p, n, r in rows))
    synth = SYNTH
    for name, uid in ID.items():
        synth = synth.replace("{" + name + "}", f"ott{uid}")
    (tmp_path / "synth.tre").write_text(synth)
    (tmp_path / "annotations.json").write_text(json.dumps(
        {"nodes": {k: {kind: {f"s{i}": "n" for i in range(n)} for kind, n in v.items()} for k, v in SUPPORT.items()}}))
    return tmp_path


def load(files):
    return SynthTree(files / "synth.tre"), Taxonomy(files / "taxonomy.tsv", set(SPECIES), context="Metazoa")


def names(genus="Xa", units=None):
    """A BIN per species, named after it, for all genera but those given in ``units``."""
    out = {g: {f"{g}-{s}": f"{g} {s}" for s in found} for g, found in SPECIES.items()}
    out[genus].update(units or {})
    return out


def divide(files, species, nearest=lambda queries, refs: {}, support=SUPPORT):
    synth, taxonomy = load(files)
    units, members = gu.split(species, synth, taxonomy, lambda labels: {k: support[k] for k in labels & set(support)},
                              nearest)
    return units, {m["unit_id"]: m for m in members}


def test_a_genus_is_divided_where_a_published_phylogeny_separates_its_species(files):
    units, members = divide(files, names())
    # species six is not in the synthesis: without a hit its BIN joins the largest unit
    assert {u["graft_unit"]: (u["evidence_node"], u["species"], u["n_units"]) for u in units} == {
        "Xa": ("mrcaxz", "Xa four;Xa three", 3), "Xa~2": ("mrcaxy", "Xa one;Xa two", 2), "Xa~3": ("", "Xa five", 1)}
    assert members["Xa-six"]["assigned_by"] == "default" and members["Xa-six"]["graft_unit"] == "Xa"
    assert {m["genus"] for m in members.values()} == {"Xa"}  # neither the clade Va nor Wa, broken up by taxonomy only
    assert [u["ott_species"] for u in units] == ["1002;1003", "1000;1001", "1004"]


def test_nodes_without_a_source_tree_divide_nothing(files):
    assert divide(files, names(), support={"mrcaxy": {"conflicts_with": 4}, "mrcax12": {"supported_by": 3}}) == ([], {})


def test_a_node_that_holds_no_other_genus_of_the_run_is_no_evidence(files):
    species = names()
    del species["Za"]
    synth, _ = load(files)
    taxonomy = Taxonomy(files / "taxonomy.tsv", set(species), context="Metazoa")
    units, _ = gu.split(species, synth, taxonomy, lambda labels: SUPPORT, lambda q, r: {})
    assert {u["evidence_node"] for u in units} == {"mrcaxy", ""}


def test_units_without_a_placed_species_join_their_nearest_one_species_at_a_time(files):
    asked = {}

    def nearest(queries, refs):
        asked.update(queries=queries, refs=refs)
        return {"Xa-six": ("Xa-one", 0.85), "six-b": ("Xa-three", 0.97), "bare": ("Xa-five", 0.9)}

    _, members = divide(files, names(units={"six-b": "Xa six", "six-c": "Xa six", "bare": "", "lost": ""}), nearest)
    assert asked["queries"] == ["Xa-six", "bare", "lost", "six-b", "six-c"] and len(asked["refs"]) == 5
    unit = {u: m["graft_unit"] for u, m in members.items()}
    # the best hit of species six decides for all its BINs, also the one without a hit
    assert unit["Xa-six"] == unit["six-b"] == unit["six-c"] == unit["Xa-three"]
    assert unit["bare"] == unit["Xa-five"] and members["lost"]["assigned_by"] == "default"
    assert members["six-c"]["nearest_unit"] == "Xa-three" and members["six-c"]["identity"] == "0.9700"


def test_each_unit_is_anchored_at_its_own_clade(files):
    units, _ = divide(files, names())
    synth, taxonomy = load(files)
    assert gu.expand(taxonomy, units) == {"Xa", "Xa~2", "Xa~3"}
    genera = sorted(set(SPECIES) | {"Xa~2", "Xa~3"})
    newick, _ = genus_topology_newick(synth, taxonomy, genera, genus_anchors(synth, taxonomy, genera, rule="majority"))
    tree = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")
    clades = {frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter()}
    assert {frozenset({"Xa", "Za"}), frozenset({"Xa~2", "Ya"})} <= clades
    assert taxonomy.genus["Xa"]["ncbi_id"] is None and taxonomy.genus["Ya"]["ncbi_id"] == GENUS_ID["Ya"]


def test_records_species_and_crowns_of_a_divided_genus(caplog):
    records = [{"unit_id": "b1", "genus": "Xa", "species": "Xa one"}, {"unit_id": "b1", "genus": "Ya", "species": ""},
               {"unit_id": "b2", "genus": "Ya", "species": ""}]
    renamed = list(gu.rename(records, [{"unit_id": "b1", "genus": "Xa", "graft_unit": "Xa~2"}]))
    assert [r["genus"] for r in renamed] == ["Xa~2", "Ya", "Ya"]
    sampled = {"Xa": {"Xa one", "Xa two", "Xa new"}, "Xa~2": {"Xa two"}}
    gu.own_species(sampled, [{"genus": "Xa", "graft_unit": "Xa", "species": "Xa one"},
                             {"genus": "Xa", "graft_unit": "Xa~2", "species": "Xa two"}])
    assert sampled == {"Xa": {"Xa one", "Xa new"}, "Xa~2": {"Xa two"}}
    table = {"Xa": {"age": 5.0}, "Ya": {"age": 3.0}}
    assert gu.known_crowns(table, ["Xa", "Xa~2", "Ya"]) == {"Ya": {"age": 3.0}} and "Xa" in caplog.text
    assert gu.known_crowns(table, ["Xa", "Ya"]) == table


def test_species_of_units_takes_the_commonest_name():
    records = [{"unit_id": "b", "genus": "Xa", "species": s} for s in ("Xa two", "Xa one", "Xa two", "", "", "")]
    records += [{"unit_id": "c", "genus": "Xa", "species": ""}, {"unit_id": "", "genus": "Xa", "species": "Xa one"}]
    assert gu.species_of_units(records) == {"Xa": {"b": "Xa two", "c": ""}}


def test_the_setting():
    assert [gu.normalise_mode(v) for v in (False, None, "phylogeny")] == ["off", "off", "phylogeny"]
    with pytest.raises(ValueError, match="graft_units.mode"):
        gu.normalise_mode("taxonomy")


def test_screening_judges_the_whole_genus_and_empties_no_unit():
    genus_of = {"a": "Xa", "b": "Xa", "c": "Xa", "d": "Ya", "e": "Ya"}
    # c is closer to Ya than to its congeners; a and b, of different units, are each other's best congener
    hits = {"a": [("b", 0.95), ("d", 0.90)], "c": [("a", 0.85), ("d", 0.95)], "d": [("e", 0.99)]}
    whole = {r["unit_id"]: r["decision"] for r in screen(genus_of, hits)}
    assert whole == {"a": "keep", "b": "keep", "c": "other_genus", "d": "keep", "e": "keep"}
    rows = {r["unit_id"]: r for r in screen(genus_of, hits, graft_unit_of={"a": "Xa", "b": "Xa~2", "c": "Xa~2"})}
    assert {u: r["decision"] for u, r in rows.items()} == whole
    assert rows["b"]["genus"] == "Xa~2" and rows["b"]["best_congener"] == "a" and rows["b"]["genus_units"] == 2
    alone = {r["unit_id"]: r for r in screen(genus_of, hits, graft_unit_of={"a": "Xa", "b": "Xa", "c": "Xa~2"})}
    assert alone["c"]["decision"] == "kept_whole_genus"


def test_a_genus_asked_of_a_finished_run_gives_all_its_graft_units(tmp_path):
    (tmp_path / "units").mkdir()
    (tmp_path / "units/representatives.tsv").write_text("unit_id\tgenus\na\tXa\nb\tXa~2\nc\tYa\n")
    run = SimpleNamespace(out=tmp_path, placements=[])
    found = {name: [r["unit_id"] for r in resolve([name], run, {"a", "b", "c"})] for name in ("Xa", "Xa~2", "Ya")}
    assert found == {"Xa": ["a", "b"], "Xa~2": ["b"], "Ya": ["c"]}


class Files(dict):
    def __getattr__(self, name):
        if name in self:
            return self[name]
        raise AttributeError(name)


def script(name, out, **parts):
    parts = {k: Files({a: str(b) if isinstance(b, Path) else b for a, b in v.items()}) for k, v in parts.items()}
    parts["params"]["src"] = str(REPO / "src")
    runpy.run_path(str(SCRIPTS / name), init_globals={"snakemake": SimpleNamespace(
        **parts, log=[str(out / f"{name}.log")], threads=1)})


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch not installed")
def test_the_scripts_divide_the_records_and_graft_each_unit_at_its_place(files, tmp_path, monkeypatch):
    rng = random.Random(1)
    sequence = {n: "".join(rng.choices("ACGT", k=400)) for n in ID}
    sequence["Xa six"] = "TT" + sequence["Xa three"][2:]
    out = tmp_path / "out"
    out.mkdir()
    lines = [f"r{i}\tb{i}\t{name.split()[0]}\t{name}\t{sequence[name]}\n" for name, i in ID.items()]
    (out / "by_genus.tsv").write_text("record_id\tunit_id\tgenus\tspecies\tsequence\n" + "".join(lines))
    opentree = dict(synth=files / "synth.tre", taxonomy=files / "taxonomy.tsv", annotations=files / "annotations.json")
    script("split_genera.py", out, input=dict(records=out / "by_genus.tsv", **opentree),
           output=dict(records=out / "records.tsv", units=out / "units.tsv", members=out / "members.tsv"),
           params=dict(context="Metazoa", placement={"place_identity": 0.8}))
    records = table(out / "records.tsv")
    assert Counter(r["genus"] for r in records) == {"Xa": 3, "Xa~2": 2, "Xa~3": 1, "Ya": 1, "Za": 1, "Va": 2, "Wa": 2,
                                                    "Ua": 1}
    assert [{**r, "genus": gu.genus_name(r["genus"])} for r in records] == table(out / "by_genus.tsv")
    six = next(m for m in table(out / "members.tsv") if m["species"] == "Xa six")
    assert six["assigned_by"] == "neighbour" and six["nearest_unit"] == f"b{ID['Xa three']}"

    asked = []

    def request(url, payload=None, **_):
        asked.append({int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")})
        return {"found_ids": sorted(asked[-1]), "precomputed_age": 100.0}

    monkeypatch.setattr(TimeTree.__init__, "__defaults__", (None, request, False, None))
    (out / "reps.tsv").write_text("unit_id\tgenus\n" + "".join(f"{r['unit_id']}\t{r['genus']}\n" for r in records))
    outputs = {k: out / f"{k}.tsv" for k in ("genera", "nodes", "crowns", "col_species", "concordance")}
    script("build_backbone.py", out,
           input=dict(reps=out / "reps.tsv", records=out / "records.tsv", graft_units=out / "units.tsv", screened=[],
                      overrides=[], **opentree),
           output=dict(tree=out / "backbone.tre", metadata=out / "metadata.json", **outputs),
           params=dict(settings={"source": "static", "context": "Metazoa", "col": {"enabled": False},
                                 "concordance": {"enabled": False}, "reanchor": {"mode": "off"}}))
    tree = dendropy.Tree.get(path=out / "backbone.tre", schema="newick", preserve_underscores=True)
    sisters = {frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter()}
    assert {frozenset({"Xa~2", "Ya"}), frozenset({"Xa", "Za"})} <= sisters  # species six makes the unit beside Za the largest
    assert json.loads((out / "metadata.json").read_text())["graft_units"] == {"genera_split": 1, "graft_units": 3,
                                                                             "units": 6}
    assert asked and not any(GENUS_ID["Xa"] in ids for ids in asked)  # the genus as a whole stands for no part of it
    crowns = {r["genus"]: r["query_ids"] for r in table(out / "crowns.tsv")}
    assert crowns["Xa~2"] == "1000+1001" and set(crowns["Xa"].split("+")) == {"1002", "1003", "1005"}


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not installed")
@pytest.mark.parametrize("mode", ["off", "phylogeny"])
def test_the_workflow_divides_genera_only_when_asked(files, tmp_path, mode):
    otol = tmp_path / "otol"
    for name in ("synth.tre", "taxonomy.tsv", "annotations.json"):
        folder = "ott3.7.3" if name == "taxonomy.tsv" else "opentree16.1"
        (otol / folder).mkdir(parents=True, exist_ok=True)
        shutil.copy(files / name, otol / folder / {"synth.tre": "labelled_supertree.tre"}.get(name, name))
    (tmp_path / "config.yaml").write_text(json.dumps({"outdir": str(tmp_path / "run"), "backbone_build": {
        "enabled": True, "otol_dir": str(otol), "graft_units": {"mode": mode}}}))
    plan = subprocess.run(["snakemake", "--dry-run", "--cores", "1", "--snakefile", REPO / "workflow/Snakefile",
                           "--directory", REPO, "--configfile", tmp_path / "config.yaml"],
                          capture_output=True, text=True)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert ("split_genera" in plan.stdout) == ("filtered_by_genus.tsv" in plan.stdout) == (mode == "phylogeny")
