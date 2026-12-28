"""The known weaknesses of the backbone in a list of genera (#265)."""

import hashlib
import json
from pathlib import Path

import pytest

from test_graftunits import GENUS_ID, SPECIES, files  # noqa: F401  (files is a fixture)
from timegraft import genera_check
from timegraft.genera_check import OTOL_FILES, main
from timegraft.replicates import write_rows
from timegraft.robustness import check_provenance
from timegraft.seqio import read_tsv
from timegraft.subtree import record_outputs

# Xa and Va hang from the root, which has four children; OTT has both in one family
BACKBONE = "((Ya:5,Za:5):5,Xa:10,Va:10,(Wa:4,Ua:4):6);"


@pytest.fixture
def build(files):  # noqa: F811
    otol = files / "otol"
    for name, folder in (("synth.tre", "opentree"), ("annotations.json", "opentree"), ("taxonomy.tsv", "ott")):
        (otol / folder).mkdir(parents=True, exist_ok=True)
        (files / name).rename(otol / folder / name.replace("synth.tre", "labelled_supertree.tre"))
    path = otol / "ott/taxonomy.tsv"
    text = path.read_text()
    for genus in ("Xa", "Va"):
        text = text.replace(f"{GENUS_ID[genus]}\t|\t3\t", f"{GENUS_ID[genus]}\t|\t50\t")
    path.write_text(text + "50\t|\t3\t|\tXidae\t|\tfamily\t|\tncbi:50\t|\t\t|\t\t|\t\n")
    out = files / "run"
    units = [(f"{g}-{s}", g, f"{g} {s}") for g, names in SPECIES.items() for s in names]
    units += [("Xa-bare", "Xa", ""), ("Xa-aside", "Xa", "Xa one"), ("Qa-1", "Qa", "Qa one"), ("Ra-1", "Ra", "Ra one")]
    columns = ("unit_id", "genus", "species")
    everything = [dict(zip(columns, u)) for u in units]
    write_rows(out / "units/filtered.tsv", everything, columns)
    write_rows(out / "units/representatives.tsv", everything, ("unit_id", "genus"))
    write_rows(out / "units/screened_representatives.tsv", [r for r in everything if r["unit_id"] != "Ra-1"],
               ("unit_id", "genus"))
    write_rows(out / "units_placed.tsv", [{"unit_id": "Xa-aside", "status": "genus_stem"}], ("unit_id", "status"))
    write_rows(out / "genera/missing_from_backbone.tsv", [{"genus": "Qa", "n_units": 1}], ("genus", "n_units"))
    sizes = {g: len(names) for g, names in SPECIES.items()} | {"Xa": 7}
    write_rows(out / "provenance.tsv",
               [{"genus": g, "status": "subtree" if n > 1 else "single_unit", "n_units": n,
                 "crown_age": 3.0 if n > 1 else ""} for g, n in sizes.items()],
               ("genus", "status", "n_units", "crown_age"))
    matched(out)
    (out / "backbone/backbone.tre").write_text(BACKBONE)
    write_rows(out / "replicates/seeds.tsv", [{"replicate": 1, "seed": 7}], ("replicate", "seed"))
    (files / "genera.txt").write_text("Xa\nYa\nQa\nRa\nNever\nXa\n\nVa\n")
    manifest(files)
    return files


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(build, drop=(), **settings):
    """The part of a build's manifest that is read, for the files as they are now, without the pins in ``drop``."""
    found = {p.relative_to(build / "otol").as_posix(): sha(p) for p in sorted((build / "otol").glob("*/*"))
             if p.name not in drop}
    text = json.dumps({
        "inputs": {"records": {"sha256": "r"}, "backbone": {"otol": {"files": found}}},
        "configuration": {"effective": {"replicates": {"n": 1}, "backbone_build": {
            "enabled": True, "context": "Metazoa", **settings}},
            "seeds": {"seeds_tsv_sha256": sha(build / "run/replicates/seeds.tsv")}}})
    for folder in (build, build / "run"):               # the launcher leaves a copy with the output
        (folder / "manifest.json").write_text(text)


def matched(out, **changes):
    write_rows(out / "backbone/genera.tsv",
               [{"genus": g, "ott_id": i, "placement_action": "", **changes.get(g, {})} for g, i in GENUS_ID.items()],
               ("genus", "ott_id", "placement_action", "reanchor_target"))


def run(build, out="found", pins=None):
    code = main([str(build / "run"), "--genera", str(build / "genera.txt"), "--otol", str(build / "otol"), "--out",
                 str(build / out), *(pins or ("--manifest", str(build / "manifest.json")))])
    return code, {r["genus"]: r for r in read_tsv(build / out / "genera.tsv")} if code == 0 else {}


def test_the_genera_of_a_list(build):
    before = {p: p.stat().st_mtime_ns for p in (build / "run").rglob("*")}
    code, got = run(build)
    assert code == 0 and list(got) == ["Xa", "Ya", "Qa", "Ra", "Never", "Va"]
    assert before == {p: p.stat().st_mtime_ns for p in (build / "run").rglob("*")}
    assert {g: r["status"] for g, r in got.items()} == {
        "Xa": "subtree", "Ya": "single_unit", "Qa": "not_in_backbone", "Ra": "screened_out", "Never": "not_in_build",
        "Va": "subtree"}
    assert [got["Xa"][c] for c in ("bins", "stem_age", "crown_age", "on_polytomy", "siblings", "would_group")] == [
        "7", "10.000000", "3.000000", "True", "3", "family Xidae"]
    # one part of 2 with Za, one of 2 with Ya, one loose; six is not in the synthesis, and one BIN has no species. The
    # BIN that was set aside is of species one, but was not grafted
    assert [got["Xa"][c] for c in ("not_one_clade", "parts", "grafted_parts", "bins_elsewhere", "bins_unknown_part")] == [
        "True", "3", "3", "3", "2"]
    assert set(got["Xa"]["evidence_nodes"].split(";")) == {"mrcaxz", "mrcaxy"}
    assert [got["Ya"][c] for c in ("on_polytomy", "siblings", "would_group", "not_one_clade", "parts")] == [
        "False", "1", "", "False", "1"]
    assert got["Va"]["would_group"] == "family Xidae" and got["Va"]["not_one_clade"] == "False"
    assert got["Qa"]["on_polytomy"] == got["Never"]["not_one_clade"] == ""


def test_the_list_next_to_the_whole_build(build):
    assert run(build)[0] == 0
    got = summary(build / "found")
    assert [got["names in the list"][c] for c in ("genera", "all_genera")] == ["6", "8"]
    counts = {k: tuple(int(r[c]) for c in ("genera", "bins", "all_genera", "all_bins")) for k, r in got.items()
              if r["bins"]}
    assert counts == {"with grafted BINs": (3, 10, 6, 14), "stem starts at a polytomy": (2, 9, 2, 9),
                      "of these, taxonomy would group them": (2, 9, 2, 9),
                      "not one clade in a published phylogeny": (1, 7, 1, 7),
                      "of these, BINs outside the part with most of them": (1, 3, 1, 3),
                      "of these, BINs of an unknown part": (1, 2, 1, 2),
                      "exposed: stem at a polytomy, or not one clade": (2, 9, 2, 9),
                      "candidates for Gate 1b: would be grouped, or not one clade": (2, 9, 2, 9)}
    assert float(got["stem starts at a polytomy"]["bins_share"]) == pytest.approx(0.9)
    # 3 of the 6 names, and 6 of the 8 genera of the build
    assert [float(got["with grafted BINs"][c]) for c in ("genera_share", "all_genera_share")] == [0.5, 0.75]
    assert got["with grafted BINs"]["share_of"] == "names in the list" and {
        r["share_of"] for r in got.values()} == {"", "names in the list", "with grafted BINs"}


def summary(folder):
    return {r["what"].split(" (")[0]: r for r in read_tsv(folder / "summary.tsv")}


def test_a_polytomy_that_taxonomy_cannot_resolve_counts_as_exposure(build):
    """Without a family for Va and Xa, and with a second class, nothing groups Va, which is one clade."""
    path = build / "otol/ott/taxonomy.tsv"
    text = path.read_text().replace(f"{GENUS_ID['Va']}\t|\t50\t", f"{GENUS_ID['Va']}\t|\t2\t")
    path.write_text(text)
    manifest(build)
    code, got = run(build)
    assert code == 0 and [got["Va"][c] for c in ("on_polytomy", "would_group", "not_one_clade")] == ["True", "", "False"]
    found = summary(build / "found")
    assert [found[k]["bins"] for k in ("exposed: stem at a polytomy, or not one clade",
                                       "candidates for Gate 1b: would be grouped, or not one clade")] == ["9", "7"]


def test_the_largest_part_is_that_of_the_grafted_bins(build):
    """Before screening the part of species three and four has most BINs, and among the grafted ones it has the fewest."""
    out = build / "run"
    more = [{"unit_id": f"Xa-more-{i}", "genus": "Xa", "species": "Xa three"} for i in range(4)]
    for name in ("filtered", "representatives", "screened_representatives"):
        path = out / f"units/{name}.tsv"
        rows = read_tsv(path)
        if name == "screened_representatives":
            rows = [r for r in rows if r["unit_id"] != "Xa-four"]
        write_rows(path, [*rows, *more], tuple(rows[0]))
    aside = [{"unit_id": u, "status": "genus_stem"} for u in ("Xa-aside", *(r["unit_id"] for r in more))]
    write_rows(out / "units_placed.tsv", aside, ("unit_id", "status"))
    # grafted: one and two beside Ya; three beside Za; five loose; six and the BIN without a species unknown
    _, got = run(build)
    assert [got["Xa"][c] for c in ("parts", "grafted_parts", "bins_elsewhere", "bins_unknown_part")] == ["3", "3", "2", "2"]


def test_everything_that_is_read_is_recorded(build, monkeypatch):
    opened = set()
    original = genera_check.rows

    def noted(path, *args):
        opened.add(path)
        return original(path, *args)

    monkeypatch.setattr(genera_check, "rows", noted)
    assert run(build)[0] == 0
    found = {r["path"]: r for r in read_tsv(build / "found/inputs.tsv")}
    assert all(r["sha256"] == sha(Path(p)) for p, r in found.items())
    assert {str(p) for p in opened} | {str(build / p) for p in (
        "manifest.json", "run/manifest.json", "genera.txt", "run/backbone/backbone.tre", "run/replicates/seeds.tsv")} == {
        p for p, r in found.items() if not r["checked_against"]}
    assert {Path(p).name for p, r in found.items() if r["checked_against"] == "manifest of the build"} == set(OTOL_FILES)
    assert {(r["setting"], r["value"], r["from"]) for r in read_tsv(build / "found/settings.tsv")} == {
        (f"backbone_build.{k}", v, "manifest of the build") for k, v in (
            ("context", "Metazoa"), ("polytomies.taxonomy", "off"), ("graft_units.mode", "off"))}


def test_a_manifest_of_another_run_with_the_same_seeds(build, capsys):
    """The other run used another release of the annotations, and its manifest fits the files that are given."""
    own = (build / "run/manifest.json").read_text()
    path = build / "otol/opentree/annotations.json"
    path.write_text(path.read_text().replace("mrcaxz", "mrcaxx"))
    manifest(build)
    other = json.loads((build / "manifest.json").read_text())
    assert other["configuration"] == json.loads(own)["configuration"]                  # the seeds with it
    (build / "run/manifest.json").write_text(own)
    assert run(build)[0] == 2 and "is not the run of" in capsys.readouterr().err
    (build / "run/manifest.json").unlink()
    assert run(build, "b")[0] == 2 and "no manifest.json in" in capsys.readouterr().err


@pytest.mark.parametrize("name, old, new", [
    ("opentree/annotations.json", "mrcaxz", "mrcaxx"), ("opentree/labelled_supertree.tre", "ott103", "ott3103"),
    ("ott/taxonomy.tsv", "Xidae", "Yidae")])           # the ids of the genera are the same in all
def test_open_tree_files_of_another_release_are_refused(build, capsys, name, old, new):
    path = build / "otol" / name
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new))
    assert run(build)[0] == 2
    assert "not the files of the build" in (said := capsys.readouterr().err) and path.name in said
    assert not (build / "found/genera.tsv").exists()


def test_the_manifest_has_to_be_that_of_the_build(build, capsys):
    for i, (change, message) in enumerate((
            ({"drop": ["annotations.json"]}, "not one checksum for each"), ({"enabled": False}, "its own backbone"),
            ({"polytomies": {"taxonomy": "all_ranks"}}, "polytomies.taxonomy is all_ranks"),
            ({"graft_units": {"mode": "phylogeny"}}, "graft_units.mode is phylogeny"))):
        manifest(build, **change)
        assert run(build, f"a{i}")[0] == 2 and message in capsys.readouterr().err
    manifest(build, polytomies={"taxonomy": False}, graft_units={"mode": "off"})
    assert run(build, "b")[0] == 0
    write_rows(build / "run/replicates/seeds.tsv", [{"replicate": 1, "seed": 8}], ("replicate", "seed"))
    assert run(build, "c")[0] == 2 and "is not the run of" in capsys.readouterr().err
    manifest(build, context="Fungi")                 # which has none of these genera
    assert run(build, "d")[0] == 2


def test_a_run_without_a_manifest(build, capsys):
    pins = build / "otol.sha256"
    files_of = sorted((build / "otol").glob("*/*"))
    pins.write_text("".join(f"{sha(p)}  resources/{p.name}\n" for p in files_of))
    assert run(build, "a", pins=("--pins", str(pins), "--context", "Metazoa"))[0] == 2
    assert "has a manifest.json" in capsys.readouterr().err
    (build / "run/manifest.json").unlink()
    assert run(build, pins=("--pins", str(pins), "--context", "Metazoa"))[0] == 0
    assert {r["checked_against"] for r in read_tsv(build / "found/inputs.tsv")} == {"", "checksums given by hand"}
    assert [(r["value"], r["from"]) for r in read_tsv(build / "found/settings.tsv")] == [
        ("Metazoa", "given by hand"), ("unknown", "not checked"), ("unknown", "not checked")]
    pins.write_text("".join(f"{sha(p)}  {p.name}\n" for p in files_of[1:]))
    assert run(build, "b", pins=("--pins", str(pins), "--context", "Metazoa"))[0] == 2
    assert "not one checksum" in capsys.readouterr().err
    for options in (("--pins", str(pins)), ("--context", "Metazoa"),
                    ("--manifest", str(build / "manifest.json"), "--context", "Metazoa")):
        with pytest.raises(SystemExit):
            run(build, "c", pins=options)


def test_a_genus_that_was_moved_is_grouped_by_the_taxon_it_was_moved_to(build):
    matched(build / "run", Xa={"placement_action": "reanchored", "reanchor_target": "Metazoa (ott2)"})
    _, got = run(build)
    assert (got["Xa"]["moved"], got["Xa"]["on_polytomy"], got["Xa"]["would_group"]) == ("True", "True", "")
    assert got["Va"]["would_group"] == "class Insecta"            # with the others at the root, which are insects
    matched(build / "run", Xa={"placement_action": "reanchored", "reanchor_target": "Xidae (ott50)"})
    assert run(build, "b")[1]["Xa"]["would_group"] == "family Xidae"
    matched(build / "run", Xa={"placement_action": "reanchored"})
    assert run(build, "c")[0] == 2


def test_without_support_from_a_phylogeny_no_genus_is_flagged(build):
    (build / "otol/opentree/annotations.json").write_text(json.dumps(
        {"nodes": {"mrcaxy": {"conflicts_with": {"s": "n"}}}}))
    manifest(build)
    code, got = run(build)
    assert code == 0 and {r["not_one_clade"] for r in got.values()} == {"False", ""}


def test_what_does_not_fit_is_refused(build, capsys):
    matched(build / "run", Va={"ott_id": 999})
    assert run(build)[0] == 2 and "not the taxonomy of the build" in capsys.readouterr().err
    matched(build / "run")
    assert run(build)[0] == 0 and run(build)[0] == 2                              # what is there stays
    (build / "run/backbone/genera.tsv").write_text("genus\tott_id\nXa\t100\n")
    assert run(build, "b")[0] == 2 and "lacks 5 genera" in capsys.readouterr().err
    matched(build / "run")
    (build / "otol/copy").mkdir()
    (build / "otol/copy/taxonomy.tsv").write_text("")
    assert run(build, "c")[0] == 2 and "2 files taxonomy.tsv" in capsys.readouterr().err
    assert not (build / "b/genera.tsv").exists()
    with pytest.raises(SystemExit):
        run(build, "run/inside")


def test_robustness_takes_its_results_for_the_same_build_only(build):
    """What this writes is what timegraft.robustness checks."""
    assert run(build)[0] == 0
    out, pd = build / "run", build / "pd"
    write_rows(pd / "run.tsv", [{"what": "settings", "value": "manifest"}, {"what": "replicates", "value": "1"},
                                {"what": "manifest_sha256", "value": sha(out / "manifest.json")}], ("what", "value"))
    (pd / "replicates.tre").write_text("(a:1,b:1);\n")
    record_outputs(pd)
    assert check_provenance(pd, build / "found", out, try_out=True) == [1]
    with pytest.raises(ValueError, match="of 1 replicates, and the criteria are for 100"):
        check_provenance(pd, build / "found", out, try_out=False)
    path = out / "units/filtered.tsv"
    path.write_text(path.read_text() + "\n")
    with pytest.raises(ValueError, match="units/filtered.tsv differs"):
        check_provenance(pd, build / "found", out, try_out=True)
