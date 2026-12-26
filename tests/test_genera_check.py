"""The known weaknesses of the backbone in a list of genera (#265)."""

import json

import pytest

from test_graftunits import GENUS_ID, SPECIES, files  # noqa: F401  (files is a fixture)
from timegraft.genera_check import main
from timegraft.replicates import write_rows
from timegraft.seqio import read_tsv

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
    (files / "genera.txt").write_text("Xa\nYa\nQa\nRa\nNever\nXa\n\nVa\n")
    return files


def matched(out, **changes):
    write_rows(out / "backbone/genera.tsv",
               [{"genus": g, "ott_id": i, "placement_action": "", **changes.get(g, {})} for g, i in GENUS_ID.items()],
               ("genus", "ott_id", "placement_action", "reanchor_target"))


def run(build, out="found"):
    code = main([str(build / "run"), "--genera", str(build / "genera.txt"), "--otol", str(build / "otol"), "--out",
                 str(build / out)])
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
    # one part of 2 with Za, one of 2 with Ya, one loose; six is not in the synthesis and counts for the largest. The
    # BIN that was set aside is of species one, but was not grafted
    assert [got["Xa"][c] for c in ("not_one_clade", "parts", "bins_elsewhere")] == ["True", "3", "3"]
    assert set(got["Xa"]["evidence_nodes"].split(";")) == {"mrcaxz", "mrcaxy"}
    assert [got["Ya"][c] for c in ("on_polytomy", "siblings", "would_group", "not_one_clade", "parts")] == [
        "False", "1", "", "False", "1"]
    assert got["Va"]["would_group"] == "family Xidae" and got["Va"]["not_one_clade"] == "False"
    assert got["Qa"]["on_polytomy"] == got["Never"]["not_one_clade"] == ""


def test_the_list_next_to_the_whole_build(build):
    assert run(build)[0] == 0
    got = {r["what"].split(" (")[0]: r for r in read_tsv(build / "found/summary.tsv")}
    assert [got["names in the list"][c] for c in ("genera", "all_genera")] == ["6", "8"]
    counts = {k: tuple(int(r[c]) for c in ("genera", "bins", "all_genera", "all_bins")) for k, r in got.items()
              if r["bins"]}
    assert counts == {"in the tree": (3, 10, 6, 14), "stem starts at a polytomy": (2, 9, 2, 9),
                      "of these, taxonomy would group it": (2, 9, 2, 9),
                      "not one clade in a published phylogeny": (1, 7, 1, 7),
                      "of these, BINs outside the largest part": (1, 3, 1, 3),
                      "either: would be grouped, or not one clade": (2, 9, 2, 9)}
    assert float(got["stem starts at a polytomy"]["bins_share"]) == pytest.approx(0.9)
    assert len({r["sha256"] for r in read_tsv(build / "found/inputs.tsv")}) == 6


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
    code, got = run(build)
    assert code == 0 and {r["not_one_clade"] for r in got.values()} == {"False", ""}


def test_what_does_not_fit_is_refused(build, capsys):
    matched(build / "run", Va={"ott_id": 999})
    assert run(build)[0] == 2 and "not the taxonomy of the build" in capsys.readouterr().err
    matched(build / "run")
    assert run(build)[0] == 0 and run(build)[0] == 2                              # what is there stays
    (build / "run/backbone/genera.tsv").write_text("genus\tott_id\nXa\t100\n")
    assert run(build, "b")[0] == 2 and "lacks 5 genera" in capsys.readouterr().err
    (build / "otol/copy").mkdir()
    (build / "otol/copy/taxonomy.tsv").write_text("")
    assert run(build, "c")[0] == 2 and "2 files taxonomy.tsv" in capsys.readouterr().err
    assert not (build / "b/genera.tsv").exists()
    with pytest.raises(SystemExit):
        run(build, "run/inside")
