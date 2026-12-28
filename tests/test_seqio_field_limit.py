"""read_tsv reads fields longer than csv's default limit (#152: the Megaselia genus tree), and leaves the
interpreter's limit as it found it."""
import csv

import pytest

from timegraft.seqio import read_tsv, wide_csv_fields, write_tsv

DEFAULT = 131072
REAL_LIMIT = csv.field_size_limit   # the real function, also while a test patches it


@pytest.fixture
def default_limit():
    before = REAL_LIMIT(DEFAULT)
    try:
        yield
    finally:
        REAL_LIMIT(before)


def test_read_tsv_reads_a_field_longer_than_the_csv_default(tmp_path, default_limit):
    newick = "(" + ",".join(f"t{i}:0.1" for i in range(30000)) + ");"
    assert len(newick) > DEFAULT
    path = tmp_path / "trees.tsv"
    write_tsv(path, [{"genus": "Megaselia", "tree": newick}], ["genus", "tree"])
    assert read_tsv(path) == [{"genus": "Megaselia", "tree": newick}]
    assert csv.field_size_limit() == DEFAULT


def test_read_tsv_restores_the_limit_when_the_read_fails(tmp_path, default_limit):
    with pytest.raises(FileNotFoundError):
        read_tsv(tmp_path / "missing.tsv")
    assert csv.field_size_limit() == DEFAULT
    with pytest.raises(IsADirectoryError):
        read_tsv(tmp_path)
    assert csv.field_size_limit() == DEFAULT


def test_wide_csv_fields_falls_back_where_maxsize_overflows(default_limit, monkeypatch):
    real = REAL_LIMIT

    def limited(*args):
        if args and args[0] > 2**31 - 1:
            raise OverflowError("Python int too large to convert to C long")
        return real(*args)

    monkeypatch.setattr(csv, "field_size_limit", limited)
    with wide_csv_fields():
        assert real() == 2**31 - 1
    assert real() == DEFAULT
