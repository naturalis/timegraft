"""Grouping by taxonomy at the unresolved nodes of the backbone (#199)."""

import csv
import json
import runpy
from pathlib import Path
from types import SimpleNamespace

import dendropy
import pytest

from timegraft import replicates as rp
from timegraft.quality import clades as tree_clades
from timegraft.backbone_build import date_topology
from timegraft.otol_static import (SynthTree, Taxonomy, clade_richness, genus_anchors, genus_topology_newick, lineage,
                                   synth_nodes)
from timegraft.polytomies import group_by_taxonomy, group_richness, node_names, normalise_mode
from timegraft.timetree import TimeTree

# Insects with one resolved family (Aidae), a family the synthesis breaks up (Beidae, two tribes) and the rest
TAXA = """1 0 life|no rank
2 1 Metazoa|kingdom
3 2 Insecta|class
4 3 Aoptera|order
5 3 Boptera|order
10 4 Aidae|family
20 5 Beidae|family
21 20 Beini|tribe
22 20 Bini|tribe
30 5 Ceidae|family
40 5 Loosea clade|no rank
101 10 Aa|genus
102 10 Ab|genus
201 21 Ba|genus
202 21 Bb|genus
203 22 Bc|genus
204 22 Bd|genus
205 21 Be|genus
301 30 Ca|genus
401 40 Da|genus"""
GENERA = ["Aa", "Ab", "Ba", "Bb", "Bc", "Bd", "Ca", "Da"]


@pytest.fixture
def built(tmp_path):
    rows, species = [], []
    for line in TAXA.splitlines():
        head, rank = line.split("|")
        uid, parent, name = head.split(" ", 2)
        rows.append((uid, "" if parent == "0" else parent, name, rank))
        if rank == "genus":
            rows.append((uid + "0", uid, f"{name} one", "species"))
    rows = [("uid", "parent_uid", "name", "rank", "sourceinfo", "uniqname", "flags"),
            *((*r, f"ncbi:{r[0]}", "", "") for r in rows)]
    (tmp_path / "taxonomy.tsv").write_text("".join("\t|\t".join(r) + "\t|\t\n" for r in rows))
    # Insecta unresolved: Aidae a clade; (Ba,Bb) a clade; Bc, Bd, Be (not in the run), Ca and Da hang loose
    tips = {g: f"(ott{u}0)ott{u}" for g, u in
            dict(Aa=101, Ab=102, Ba=201, Bb=202, Bc=203, Bd=204, Be=205, Ca=301, Da=401).items()}
    (tmp_path / "synth.tre").write_text(
        "(({Aa},{Ab})ott10,({Ba},{Bb})mrcaott201ott202,{Bc},{Bd},{Be},{Ca},{Da})ott3;".format(**tips))
    taxonomy = Taxonomy(tmp_path / "taxonomy.tsv", set(GENERA), context="Metazoa")
    synth = SynthTree(tmp_path / "synth.tre")
    anchors, status = genus_anchors(synth, taxonomy, GENERA)
    newick, _ = genus_topology_newick(synth, taxonomy, GENERA, (anchors, status))
    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)
    return taxonomy, synth, anchors, tree


def clades(tree):
    return {frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter()}


def grouped(built, mode):
    taxonomy, synth, anchors, tree = built
    before = clades(tree)
    index = synth_nodes(synth, anchors, tree)
    added = group_by_taxonomy(tree, {g: lineage(taxonomy, g) for g in GENERA}, taxonomy.rank_name, mode)
    assert before <= clades(tree)  # no clade of the synthesis is lost
    return tree, added, {str(t): "".join(sorted(l.taxon.label for l in n.leaf_iter())) for n, t in added.items()}, index


def test_family_groups_a_broken_family_with_the_clade_it_holds(built):
    _, _, found, _ = grouped(built, "family")
    assert found == {"taxonomy_family:ott20:Beidae": "BaBbBcBd"}


def test_order_groups_what_the_families_leave(built):
    tree, added, found, _ = grouped(built, "family_order")
    assert found == {"taxonomy_family:ott20:Beidae": "BaBbBcBd", "taxonomy_order:ott5:Boptera": "BaBbBcBdCaDa"}
    family, order = (next(n for n, t in added.items() if t.rank == r) for r in ("family", "order"))
    assert family.parent_node is order and order.parent_node is tree.seed_node


def test_all_ranks_uses_tribes_but_no_unranked_taxon(built):
    _, _, found, _ = grouped(built, "all_ranks")
    assert found == {"taxonomy_tribe:ott22:Bini": "BcBd", "taxonomy_family:ott20:Beidae": "BaBbBcBd",
                     "taxonomy_order:ott5:Boptera": "BaBbBcBdCaDa"}


def test_off_changes_nothing_and_an_unknown_value_is_refused(built):
    tree = built[3]
    before = tree.as_string("newick")
    assert group_by_taxonomy(tree, {}, {}, "off") == {} and tree.as_string("newick") == before
    assert normalise_mode(False) == "off"
    with pytest.raises(ValueError, match="polytomies.taxonomy"):
        normalise_mode("genus")


def test_a_taxon_of_all_children_adds_nothing(built):
    taxonomy = built[0]
    tree = dendropy.Tree.get(data="(Aa,(Ba,Bc,Bd));", schema="newick", rooting="force-rooted")
    higher = {g: lineage(taxonomy, g) for g in GENERA}
    assert not group_by_taxonomy(tree, higher, taxonomy.rank_name, "family")


def test_a_clade_with_a_genus_of_another_family_is_not_grouped(built):
    taxonomy = built[0]
    tree = dendropy.Tree.get(data="((Ba,Ca),Bc,Bd,Aa);", schema="newick", rooting="force-rooted")
    added = group_by_taxonomy(tree, {g: lineage(taxonomy, g) for g in GENERA}, taxonomy.rank_name, "family")
    assert [sorted(l.taxon.label for l in n.leaf_iter()) for n in added] == [["Bc", "Bd"]]


def test_the_size_of_a_new_node_counts_its_own_genera_only(built):
    taxonomy, synth, anchors, tree = built
    richness = clade_richness(synth, anchors, tree, taxonomy)
    assert richness[tree.seed_node] == 9
    _, added, _, index = grouped(built, "all_ranks")
    sizes = {t.name: v for t, v in ((added[n], v) for n, v in group_richness(synth, taxonomy, index, added).items())}
    # Be, a genus of Beidae that is not in the run, hangs loose and counts for the family and the order
    assert sizes == {"Bini": 2, "Beidae": 5, "Boptera": 7}


def dated(built, mode):
    taxonomy, synth, anchors, tree = built
    before = {n: f"n{i}" for i, n in enumerate(tree.preorder_node_iter())}
    richness = clade_richness(synth, anchors, tree, taxonomy)
    index = synth_nodes(synth, anchors, tree)
    higher = {g: lineage(taxonomy, g) for g in GENERA}
    added = group_by_taxonomy(tree, higher, taxonomy.rank_name, mode)
    richness.update(group_richness(synth, taxonomy, index, added))

    def fetch(url, payload=None):  # TimeTree dates Aidae, and everything else at the root
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        return {"found_ids": sorted(ids), "precomputed_age": 50.0 if ids <= {101, 102, 1010, 1020} else 300.0}

    names = node_names(tree, before)
    tree, report = date_topology(tree, {g: [taxonomy.genus[g]["ncbi_id"]] for g in GENERA}, TimeTree(fetch=fetch),
                                 higher=higher, richness=richness, names=names,
                                 synth_nodes={n: str(t) for n, t in added.items()})
    return tree, {r["node"]: {k: str(v) for k, v in r.items()} for r in report}


def test_new_nodes_are_dated_recorded_and_leave_the_other_names_as_they_were(built):
    tree, nodes = dated(built, "family")
    assert [n for n in nodes if n.startswith("t")] == ["t1"]
    row = nodes["t1"]
    assert row["synth_node"] == "taxonomy_family:ott20:Beidae" and row["clade_genera"] == "5"
    assert row["age_source"] == "interpolated" and 0 < float(row["age"]) < 300
    stem = {l.taxon.label: l.edge.length for l in tree.leaf_node_iter()}
    assert stem["Bc"] == pytest.approx(float(row["age"]), abs=1e-3) and stem["Ca"] == pytest.approx(300, abs=1e-3)
    # the clade of Aidae and the root have the names they have without the option
    aidae = next(n for n, r in nodes.items() if r["example_genera"] == "Aa;Ab")
    assert nodes["n0"]["parent"] == "" and aidae.startswith("n")


def test_replicates_keep_the_new_node_and_draw_the_others_as_before(built):
    tree, nodes = dated(built, "family")
    settings = rp.Settings.from_config({"n": 3, "seed": 1, "sources": dict.fromkeys(rp.BACKBONE_SOURCES, True)})
    options = {"method": "fit", "interpolation": "pure_birth"}
    family = {"Ba", "Bb", "Bc", "Bd"}
    for r in (1, 2, 3):
        drawn, rows = rp.replicate_backbone(settings, r, dendropy.Tree(tree), nodes, options)
        assert all(len(n.child_nodes()) == 2 for n in drawn.preorder_internal_node_iter())
        assert frozenset(family) in clades(drawn)
        resolved = {d["quantity"] for d in rows if d["source"] == "backbone_polytomies"}
        assert resolved == {"n0:resolution", "t1:resolution"}


def test_a_node_has_the_same_draws_with_and_without_the_option(built):
    """The age drawn for Aidae is the same draw in both, as its name is."""
    settings = rp.Settings.from_config({"n": 1, "seed": 1, "sources": {"backbone_timetree": True}})
    taxonomy, synth, anchors, _ = built
    drawn = []
    for mode in ("off", "family"):
        tree, nodes = dated((taxonomy, synth, anchors, _plain(built)), mode)
        _, rows = rp.replicate_backbone(settings, 1, tree, nodes, {"method": "fit"})
        drawn.append({d["quantity"]: d["value"] for d in rows})
    assert drawn[0] and all(drawn[1][k] == v for k, v in drawn[0].items())


def _plain(built):
    taxonomy, synth, anchors, _ = built
    newick, _ = genus_topology_newick(synth, taxonomy, GENERA, (anchors, dict.fromkeys(anchors, "")))
    return dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)


def test_a_node_table_in_another_order_is_refused(built):
    tree, nodes = dated(built, "family")
    shuffled = dict(reversed(nodes.items()))
    with pytest.raises(ValueError, match="preorder"):
        rp._node_names(tree, shuffled)


SCRIPT = Path(__file__).parents[1] / "workflow/scripts/build_backbone.py"


class Files(dict):
    def __getattr__(self, name):
        if name in self:
            return self[name]
        raise AttributeError(name)


def run_script(folder, out, monkeypatch, mode, synth=None, annotations=None, age=None):
    """build_backbone.py on the files of ``built``, with a stand-in for TimeTree."""
    def request(url, payload=None, **_):
        ids = {int(i) for i in url.split("/mrca/id/")[1].split("/")[0].split("+")}
        return {"found_ids": sorted(ids), "precomputed_age": age(ids) if age else 50.0 if ids <= {101, 102, 1010, 1020} else 300.0}

    monkeypatch.setattr(TimeTree.__init__, "__defaults__", (None, request, False, None))
    out.mkdir()
    (out / "reps.tsv").write_text("unit_id\tgenus\n" + "".join(f"u{g}\t{g}\n" for g in GENERA))
    (out / "records.tsv").write_text("record_id\tunit_id\tgenus\tspecies\n"
                                     + "".join(f"r{g}\tu{g}\t{g}\t{g} one\n" for g in GENERA))
    settings = {"source": "static", "context": "Metazoa", "col": {"enabled": False}, "concordance": {"enabled": False},
                "reanchor": {"mode": "off"}, "crown_ages_from_timetree": False, "polytomies": {"taxonomy": mode}}
    if mode is None:
        del settings["polytomies"]
    names = {"tree": "backbone.tre", "genera": "genera.tsv", "nodes": "node_ages.tsv", "crowns": "crown_ages.tsv",
             "metadata": "metadata.json", "col_species": "col_species.tsv", "concordance": "concordance.tsv"}
    snakemake = SimpleNamespace(
        params=SimpleNamespace(src=str(SCRIPT.parents[2] / "src"), settings=settings), log=[str(out / "log")],
        input=Files(reps=out / "reps.tsv", records=out / "records.tsv", taxonomy=folder / "taxonomy.tsv",
                    synth=synth or folder / "synth.tre", screened=[], annotations=annotations or [], overrides=[]),
        output=SimpleNamespace(**{k: str(out / v) for k, v in names.items()}))
    runpy.run_path(str(SCRIPT), init_globals={"snakemake": snakemake})
    return {v: (out / v).read_text() for v in names.values()}


def test_the_script_writes_the_new_nodes_and_leaves_a_run_without_them_as_it_was(built, tmp_path, monkeypatch):
    absent = run_script(tmp_path, tmp_path / "absent", monkeypatch, None)
    assert run_script(tmp_path, tmp_path / "off", monkeypatch, False) == absent
    on = run_script(tmp_path, tmp_path / "on", monkeypatch, "all_ranks")
    assert "polytomies" not in json.loads(absent["metadata.json"])
    assert json.loads(on["metadata.json"])["polytomies"] == {
        "taxonomy": "all_ranks", "nodes_added": 3, "nodes_by_rank": {"tribe": 1, "family": 1, "order": 1},
        "genera_with_new_parent": 4}
    rows = {k: list(csv.DictReader(v["node_ages.tsv"].splitlines(), delimiter="\t"))
            for k, v in (("off", absent), ("on", on))}
    assert {r["node"] for r in rows["on"]} - {r["node"] for r in rows["off"]} == {"t1", "t2", "t3"}
    assert {r["synth_node"] for r in rows["on"] if r["node"][0] == "t"} == {
        "taxonomy_tribe:ott22:Bini", "taxonomy_family:ott20:Beidae", "taxonomy_order:ott5:Boptera"}
    # the table and the tree agree by position, as the quality report and the tree sets read them
    listed = tree_clades(on["backbone.tre"], dict.fromkeys(GENERA, "x"))
    assert [int(r["n_genera"]) for r in rows["on"]] == [n for _, n, _, _ in listed]
    tree = dendropy.Tree.get(data=on["backbone.tre"], schema="newick", rooting="force-rooted")
    assert list(rp._node_names(tree, {r["node"]: r for r in rows["on"]}).values())[:4] == [
        r["node"] for r in rows["on"]][:4]
