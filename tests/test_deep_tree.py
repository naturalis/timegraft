"""Trees as deep as those of the BOLD build (#152): 2,931 levels, and a genus tree longer than csv's default limit."""

import csv
import subprocess
import sys

import dendropy
import pytest

import test_subtree
from test_acceptance import build  # noqa: F401  (a fixture)
from test_subtree import REPO, manifest, run  # noqa: F401  (run is a fixture)
from timegraft.deep import LEVELS, deep_trees

DEPTH = 5000


def ladder(depth):
    step = 3.0 / (depth - 1)
    return "(" * (depth - 1) + f"'BOLD:X0':{step:.10f}" + "".join(
        f",'BOLD:X{i}':{i * step:.10f})" + (f":{step:.10f}" if i < depth - 1 else ":0;") for i in range(1, depth))


@pytest.fixture(autouse=True)
def deep(monkeypatch):
    """One genus is a ladder, with a unit placed in it. The fixtures of the other tests read it in this process."""
    text = ladder(DEPTH)
    assert len(text) > 131072          # csv's default limit, which a fresh interpreter has
    monkeypatch.setitem(test_subtree.SUBTREES, "Cus", (text, 3.0))
    monkeypatch.setattr(test_subtree, "PLACED", [
        ("N3", "genus_conflict", "placed", "BOLD:X5;BOLD:X9", "", "0.9900") if row[0] == "N3" else row
        for row in test_subtree.PLACED])
    field = csv.field_size_limit()
    with deep_trees():
        yield
    csv.field_size_limit(field)


def tool(name, *args):
    """A tool in an interpreter of its own, as a user starts it: with Python's own limits."""
    done = subprocess.run([sys.executable, "-m", f"timegraft.{name}", *map(str, args)], cwd=REPO,
                          env={"PYTHONPATH": "src", "PATH": ""}, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]


def test_the_whole_trees_can_be_checked(build):  # noqa: F811
    tool("acceptance", build / "run", "--replicates", "1,4", "--out", build / "checks.tsv", *manifest(build))
    with open(build / "checks.tsv") as handle:
        assert {r["status"] for r in csv.DictReader(handle, delimiter="\t")} == {"pass", "not verified"}


def test_a_subtree(run):  # noqa: F811
    (run / "taxa.txt").write_text("Cus\nAus\nN3\n")
    tool("subtree", run / "run", "--taxa", run / "taxa.txt", "--out", run / "sub", *manifest(run))


def test_the_diversity_of_samples(run):  # noqa: F811
    units = {"s1": ("BOLD:X0", "BOLD:X4000", "A1", "N3"), "s2": ("BOLD:X7", "B1", "N1")}
    (run / "table.tsv").write_text("sample\tunit_id\tabundance\n" + "".join(
        f"{sample}\t{unit}\t1\n" for sample, found in units.items() for unit in found))
    tool("sample_pd", run / "run", "--table", run / "table.tsv", "--modes", "--out", run / "pd", *manifest(run))


def test_the_limit_is_put_back_and_still_guards():
    code = ("import sys; before = sys.getrecursionlimit(); import timegraft.subtree, timegraft.sample_pd, "
            "timegraft.acceptance, timegraft.genera_check; assert sys.getrecursionlimit() == before == 1000")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=REPO, env={"PYTHONPATH": "src", "PATH": ""})
    before = sys.getrecursionlimit()
    with pytest.raises(RecursionError), deep_trees():
        dendropy.Tree.get(data=ladder(LEVELS + 100), schema="newick")
    assert sys.getrecursionlimit() == before
