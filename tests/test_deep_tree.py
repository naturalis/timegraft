"""Trees as deep as those of the BOLD build (#152): 2,931 levels, and a genus tree longer than csv's default limit."""

import csv

import pytest

import test_subtree
from test_acceptance import build, check, failed  # noqa: F401  (build is a fixture)
from test_sample_pd import measure
from test_subtree import call, manifest, run  # noqa: F401  (run is a fixture)

LEVELS = 6000


@pytest.fixture(autouse=True)
def deep(monkeypatch):
    """One genus is a ladder, with a unit placed in it; csv has its default limit, as in a fresh interpreter."""
    step = 3.0 / (LEVELS - 1)
    text = "(" * (LEVELS - 1) + f"'BOLD:X0':{step:.8f}" + "".join(
        f",'BOLD:X{i}':{i * step:.8f})" + (f":{step:.8f}" if i < LEVELS - 1 else ":0;") for i in range(1, LEVELS))
    csv.field_size_limit(131072)
    assert len(text) > 131072
    monkeypatch.setitem(test_subtree.SUBTREES, "Cus", (text, 3.0))
    monkeypatch.setattr(test_subtree, "PLACED", [
        ("N3", "genus_conflict", "placed", "BOLD:X5;BOLD:X9", "", "0.9900") if row[0] == "N3" else row
        for row in test_subtree.PLACED])


def test_the_whole_trees_can_be_checked(build):  # noqa: F811
    code, found = check(build, "--replicates", "1,4", settings=manifest(build))
    assert code == 0 and not failed(found)


def test_subtrees_and_the_diversity_of_samples(run):  # noqa: F811
    assert call(run, ["Cus", "Aus", "N3"]) == 0
    csv.field_size_limit(131072)
    table = "sample\tunit_id\tabundance\n" + "".join(
        f"{s}\t{u}\t1\n" for s, units in (("s1", ("BOLD:X0", "BOLD:X5000", "A1", "N3")), ("s2", ("BOLD:X7", "B1", "N1")))
        for u in units)
    assert measure(run, table, "--modes") == 0
