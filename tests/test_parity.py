"""The parity check of the Gate 1 harness with the workflow (#226) fails closed (review of PR 231)."""
import importlib.util
import shutil
from pathlib import Path

import pytest

BENCH = Path(__file__).resolve().parents[1] / "data/iberia/consistency/benchmark"
spec = importlib.util.spec_from_file_location("parity", BENCH / "parity.py")
parity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parity)

HEADER = "genus\tstatus\tcrown_age\ttree_seconds\n"


def _run(root, shards=(0,), seconds="1.0"):
    (root / "subtrees").mkdir(parents=True)
    (root / "grafted.tre").write_text("((A:1,B:1):1,C:2);\n")
    (root / "timegraft.tre").write_text("((A:1,B:1):1,C:2);\n")
    (root / "units_placed.tsv").write_text("unit_id\tstatus\nq\tplaced\n")
    (root / "provenance.tsv").write_text(HEADER + f"G\tsubtree\t5.0\t{seconds}\n")
    for i in shards:
        for kind in ("roots", "topologies", "set_aside"):
            (root / f"subtrees/{kind}_{i}.tsv").write_text(f"genus\tvalue\nG\t{kind}\n")
        (root / f"subtrees/shard_{i}.tsv").write_text(HEADER + f"G\tsubtree\t5.0\t{seconds}\n")
    return root


@pytest.fixture
def pair(tmp_path):
    return _run(tmp_path / "w"), _run(tmp_path / "h", seconds="2.5")


def test_matching_outputs_with_other_run_times_pass(pair, capsys):
    assert parity.main(*pair, shards=1) == 0
    assert "verdict\tparity (1 shards)" in capsys.readouterr().out


def test_a_substantive_difference_fails_and_names_genus_and_column(pair, capsys):
    w, h = pair
    (h / "provenance.tsv").write_text(HEADER + "G\tsubtree\t6.0\t2.5\n")
    assert parity.main(w, h, shards=1) == 1
    assert "G:crown_age" in capsys.readouterr().out
    (h / "provenance.tsv").write_text(HEADER + "G\tsubtree\t5.0\t2.5\n")
    (h / "grafted.tre").write_text("((A:1,C:1):1,B:2);\n")
    assert parity.main(w, h, shards=1) == 1


@pytest.mark.parametrize("name", ["grafted.tre", "units_placed.tsv", "provenance.tsv", "subtrees/roots_0.tsv",
                                  "subtrees/shard_0.tsv"])
def test_a_required_file_missing_on_both_sides_fails(pair, name, capsys):
    for side in pair:
        (side / name).unlink()
    assert parity.main(*pair, shards=1) == 1
    assert "missing in workflow and harness" in capsys.readouterr().out


def test_a_shard_on_one_side_only_fails(pair, capsys):
    w, h = pair
    shutil.copy(h / "subtrees/shard_0.tsv", h / "subtrees/shard_1.tsv")
    assert parity.main(w, h) == 1
    assert "workflow shard_*: [0]" in capsys.readouterr().out  # the harness has shard 1, the workflow not
    assert parity.main(w, h, shards=1) == 1


def test_a_missing_companion_table_fails(pair, capsys):
    w, h = pair
    (h / "subtrees/topologies_0.tsv").unlink()
    assert parity.main(w, h, shards=1) == 1
    assert "harness topologies_*: []" in capsys.readouterr().out


def test_the_configured_number_of_shards_must_be_there(tmp_path, capsys):
    w, h = _run(tmp_path / "w", shards=(0, 1)), _run(tmp_path / "h", shards=(0, 1))
    assert parity.main(w, h, shards=2) == 0
    assert parity.main(w, h, shards=3) == 1
    assert "0 to 2 expected" in capsys.readouterr().out
    assert parity.main(w, h) == 0  # without --shards, the two sides must agree


def test_no_shards_at_all_fails(tmp_path):
    w, h = _run(tmp_path / "w", shards=()), _run(tmp_path / "h", shards=())
    assert parity.main(w, h) == 1
