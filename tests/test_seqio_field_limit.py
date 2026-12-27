"""read_tsv reads fields longer than csv's default limit (#152: the Megaselia genus tree)."""
import csv

from timegraft.seqio import read_tsv, write_tsv


def test_read_tsv_reads_a_field_longer_than_the_csv_default(tmp_path):
    newick = "(" + ",".join(f"t{i}:0.1" for i in range(30000)) + ");"
    assert len(newick) > 131072
    path = tmp_path / "trees.tsv"
    write_tsv(path, [{"genus": "Megaselia", "tree": newick}], ["genus", "tree"])
    csv.field_size_limit(131072)   # the default, as a fresh interpreter has it
    rows = read_tsv(path)
    assert rows == [{"genus": "Megaselia", "tree": newick}]
