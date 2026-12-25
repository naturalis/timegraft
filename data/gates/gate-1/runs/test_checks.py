"""Positive and negative cases for the Gate 1 check scripts (#147).

    python -m pytest -q data/gates/gate-1/runs/test_checks.py
"""
from __future__ import annotations

import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
COMPARE, CENTRE = HERE / "compare_treesets.py", HERE / "centre_backbone.py"
R, N = 3, 2
POINT = "((x:1,y:1):1,z:2);\n"
HEADER = "metric\tsample\tsample_b\tpoint\tmedian\tlower\tupper\treplicates\n"


def gz(path: Path, text: str) -> None:
    path.write_bytes(gzip.compress(text.encode(), mtime=0))


def make_run(root: Path, backbones=None, off=False) -> Path:
    rep = root / "replicates"
    for d in ("backbone", "trees", "draws", "genus", "diversity"):
        (rep / d).mkdir(parents=True)
    (root / "backbone").mkdir()
    (root / "backbone" / "backbone.tre").write_text(POINT)
    (root / "grafted.tre").write_text(POINT)
    (rep / "seeds.tsv").write_text("replicate\tseed\n1\t1\n")
    for name in ("backbone", "placement") + tuple(f"shard_{i}" for i in range(N)):
        (rep / "draws" / f"{name}.tsv").write_text("replicate\tsource\n1\tx\n")
    for i in range(N):
        gz(rep / "genus" / f"shard_{i}.tsv.gz", "replicate\tgenus\n1\tA\n")
    for name in ("faith_pd", "mpd", "mpd_abundance", "unifrac_unweighted", "unifrac_weighted", "phylosor"):
        gz(rep / "diversity" / f"{name}.tsv.gz", "replicate\tsample\tvalue\n1\ts1\t4\n")
    (rep / "diversity" / "pd_ranks.tsv").write_text("sample\trank\ns1\t1\n")
    row = "faith_pd\ts1\t\t4\t4\t4\t4\t3\n" if off else "faith_pd\ts1\t\t4\t4.1\t3.5\t4.6\t3\n"
    (rep / "diversity" / "intervals.tsv").write_text(HEADER + row)
    trees = backbones or ["((x:1.1,y:1.1):0.9,z:2);\n", "((x:0.9,y:0.9):1.2,z:2.1);\n", POINT]
    for r in range(1, R + 1):
        (rep / "backbone" / f"{r:03d}.tre").write_text(POINT if off else trees[r - 1])
        (rep / "trees" / f"{r:03d}.tre").write_text(POINT)
    return root


def run(script: Path, *args) -> tuple[int, str]:
    p = subprocess.run([sys.executable, str(script), *map(str, args)], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def compare(*args):
    return run(COMPARE, *args, "--replicates", R, "--shards", N)


@pytest.fixture
def samples(tmp_path):
    p = tmp_path / "samples.tsv"
    p.write_text("sample\tunit_id\tabundance\ns1\tu1\t1\n")
    return p


def test_produced_and_same_pass(tmp_path):
    a, b = make_run(tmp_path / "a"), make_run(tmp_path / "b")
    assert compare("produced", a)[0] == 0
    assert compare("same", a, b)[0] == 0


@pytest.mark.parametrize("damage", ["missing_tree", "extra_tree", "empty_table", "missing_shard", "nan", "count"])
def test_produced_fails_on_partial_or_invalid_output(tmp_path, damage):
    a = make_run(tmp_path / "a")
    rep = a / "replicates"
    if damage == "missing_tree":
        (rep / "trees" / "003.tre").unlink()
    elif damage == "extra_tree":
        (rep / "trees" / "004.tre").write_text(POINT)
    elif damage == "empty_table":
        (rep / "seeds.tsv").write_text("")
    elif damage == "missing_shard":
        (rep / "genus" / "shard_1.tsv.gz").unlink()
    elif damage == "nan":
        (rep / "diversity" / "intervals.tsv").write_text(HEADER + "faith_pd\ts1\t\tnan\tnan\tnan\tnan\t3\n")
    elif damage == "count":
        (rep / "diversity" / "intervals.tsv").write_text(HEADER + "faith_pd\ts1\t\t4\t4\t4\t4\t2\n")
    code, out = compare("produced", a)
    assert code == 1 and "verdict: fail" in out


def test_same_fails_on_raw_gzip_difference(tmp_path):
    """Same content, different gzip header: not byte-identical, as GATE.md asks."""
    a, b = make_run(tmp_path / "a"), make_run(tmp_path / "b")
    path = b / "replicates" / "genus" / "shard_0.tsv.gz"
    path.write_bytes(gzip.compress(gzip.decompress(path.read_bytes()), mtime=12345))
    code, out = compare("same", a, b)
    assert code == 1 and "byte-identical" in out


def test_same_fails_on_content_difference(tmp_path):
    a, b = make_run(tmp_path / "a"), make_run(tmp_path / "b")
    (b / "replicates" / "trees" / "002.tre").write_text("((x:1,z:1):1,y:2);\n")
    assert compare("same", a, b)[0] == 1


def test_off_passes_and_fails(tmp_path, samples):
    good = make_run(tmp_path / "good", off=True)
    assert compare("off", good, "--samples", samples)[0] == 0
    wide = make_run(tmp_path / "wide")  # intervals not collapsed
    assert compare("off", wide, "--samples", samples)[0] == 1
    tree = make_run(tmp_path / "tree", off=True)
    (tree / "replicates" / "trees" / "002.tre").write_text("((x:1,z:1):1,y:2);\n")
    assert compare("off", tree, "--samples", samples)[0] == 1
    other = tmp_path / "other.tsv"
    other.write_text("sample\tunit_id\tabundance\ns2\tu1\t1\n")
    assert compare("off", good, "--samples", other)[0] == 1


def test_usage_errors(tmp_path):
    a = make_run(tmp_path / "a")
    assert run(COMPARE, "produced", a)[0] == 2                     # no R or N
    assert compare("same", a)[0] == 2                               # one run for same
    assert compare("off", a)[0] == 2                                # off without samples


def test_centre_passes(tmp_path):
    a = make_run(tmp_path / "a")
    code, out = run(CENTRE, a, "--replicates", R)
    assert code == 0 and "median over nodes: 1.0000" in out


@pytest.mark.parametrize("damage", ["lost_clade", "other_tips", "missing", "extra", "negative", "shifted"])
def test_centre_fails_closed(tmp_path, damage):
    trees = {"lost_clade": ["((x:1,z:1):1,y:2);\n"], "other_tips": ["((x:1,w:1):1,z:2);\n"],
             "negative": ["((x:-1,y:-1):3,z:2);\n"],
             "shifted": ["((x:2,y:2):2,z:4);\n"] * R}.get(damage, [])
    backbones = (trees + ["((x:1,y:1):1,z:2);\n"] * R)[:R]
    a = make_run(tmp_path / "a", backbones=backbones)
    d = a / "replicates" / "backbone"
    if damage == "missing":
        (d / "002.tre").unlink()
    elif damage == "extra":
        shutil.copy(d / "001.tre", d / "004.tre")
    code, out = run(CENTRE, a, "--replicates", R)
    assert code == 1 and "verdict: fail" in out, out
