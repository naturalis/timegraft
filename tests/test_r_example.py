"""The R example for VPD, Rao's D and Dnn over a tree set (#65), examples/sample_diversity.R."""

import csv
import gzip
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "examples/sample_diversity.R"


def has_r() -> bool:
    exe = shutil.which("Rscript")
    return bool(exe) and subprocess.run([exe, "-e", "library(ape); library(picante)"], capture_output=True).returncode == 0


pytestmark = pytest.mark.skipif(not has_r(), reason="R with ape and picante not installed")

# a and b are 2 apart, c and d 4, and the pairs between them 6; the second replicate has all distances twice as long
POINT = "(('BOLD:AAA0001':1,b_1:1):2,(c:2,d:2):1):5;\n"
DOUBLE = "(('BOLD:AAA0001':2,b_1:2):4,(c:4,d:4):2):9;\n"
TIPS = [("01", "BOLD:AAA0001", 1), ("01", "b_1", 1), ("01", "c", 2), ("s2", "c", 3), ("s2", "d", 1), ("s3", "d", 7)]
MPD = {"01": 14 / 3, "s2": 4, "s3": "nan"}


def folder(path: Path, mpd=MPD, tips=TIPS) -> Path:
    (path / "point.tre").write_text(POINT)
    (path / "replicates.tre").write_text(POINT + DOUBLE)
    (path / "sample_tips.tsv").write_text(
        "\n".join("\t".join(map(str, r)) for r in [("sample", "unit_id", "abundance"), *tips]) + "\n")
    with gzip.open(path / "replicates.tsv.gz", "wt") as handle:
        handle.write("metric\tsample\tsample_b\treplicate\tvalue\n")
        for replicate, factor in ((3, 1), (7, 2)):        # the replicates asked for, whatever their numbers
            for sample, value in mpd.items():
                handle.write(f"mpd\t{sample}\t\t{replicate}\t{value if value == 'nan' else value * factor}\n")
    return path


def run(path: Path) -> subprocess.CompletedProcess:
    return subprocess.run(["Rscript", str(SCRIPT), str(path)], capture_output=True, text=True)


def test_values_worked_out_by_hand(tmp_path):
    done = run(folder(tmp_path))
    assert done.returncode == 0, done.stderr
    with open(tmp_path / "diversity_r.tsv") as handle:
        rows = {(r["metric"], r["sample"], r["sample_b"]): r for r in csv.DictReader(handle, delimiter="\t")}
    pairs = [("01", "s2"), ("01", "s3"), ("s2", "s3")]
    assert set(rows) == {(m, s, "") for m in ("vpd", "rao_d") for s in MPD} | {
        (m, *p) for m in ("rao_h", "dnn", "dnn_weighted") for p in pairs}
    # 01: reads 1:1:2 of a, b, c. Pairs 2, 6, 6 apart. Rao: 2 * (1/16 * 1 + 1/8 * 3 + 1/8 * 3)
    rao = {"01": 2 * (1 / 16 + 3 / 8 + 3 / 8), "s2": 2 * 3 / 16 * 2, "s3": 0}
    between = {("01", "s2"): 1 / 2 * 3 + 1 / 2 * 1 / 4 * 2, ("01", "s3"): 1 / 2 * 3 + 1 / 2 * 2, ("s2", "s3"): 3 / 4 * 2}
    expected = {("vpd", "01", ""): (4 + 36 + 36) / 3 - (14 / 3) ** 2, ("vpd", "s2", ""): 0,
                **{("rao_d", s, ""): v for s, v in rao.items()},
                **{("rao_h", *p): v - (rao[p[0]] + rao[p[1]]) / 2 for p, v in between.items()},
                # nearest: a 6, b 6, c 0 | c 0, d 4;  a 6, b 6, c 4 | d 4;  c 4, d 0 | d 0
                ("dnn", "01", "s2"): 16 / 5, ("dnn", "01", "s3"): 5, ("dnn", "s2", "s3"): 4 / 3,
                ("dnn_weighted", "01", "s2"): (6 / 4 + 6 / 4 + 4 / 4) / 2,
                ("dnn_weighted", "01", "s3"): (6 / 4 + 6 / 4 + 4 / 2 + 4) / 2, ("dnn_weighted", "s2", "s3"): 3 / 2}
    for key, value in expected.items():
        power = 2 if key[0] == "vpd" else 1
        got = {c: float(rows[key][c]) for c in ("point", "median", "lower", "upper")}
        low, high = value, value * 2 ** power
        assert got["point"] == pytest.approx(value, rel=1e-4, abs=1e-9), key
        assert got["median"] == pytest.approx((low + high) / 2, rel=1e-4, abs=1e-9), key
        assert got["lower"] == pytest.approx(low + 0.025 * (high - low), rel=1e-4, abs=1e-9), key
        assert got["upper"] == pytest.approx(low + 0.975 * (high - low), rel=1e-4, abs=1e-9), key
        assert rows[key]["replicates"] == "2"
    assert rows["vpd", "s3", ""]["median"] == "NA" and rows["vpd", "s3", ""]["replicates"] == "0"
    assert "MPD agrees" in done.stderr
    again = run(tmp_path)
    assert again.returncode and "exists" in again.stderr


def test_what_does_not_belong_together_is_refused(tmp_path):
    for name, change, message in (("mpd", {"mpd": {**MPD, "s2": 4.1}}, "MPD differs"),
                                  ("tips", {"tips": TIPS[:-3]}, "tips of a tree"),
                                  ("empty", {"tips": []}, "no sample has a tip")):
        (tmp_path / name).mkdir()
        done = run(folder(tmp_path / name, **change))
        assert done.returncode and message in done.stderr, name
        assert not (tmp_path / name / "diversity_r.tsv").exists()


def test_the_same_as_the_packages(tmp_path):
    """VPD as vegan's Lambda+, Rao's D and Dnn as picante's, on random trees and samples."""
    code = f"""
        args <- commandArgs(trailingOnly = TRUE)
        source_functions <- parse("{SCRIPT}")
        for (e in head(source_functions, -3)) eval(e, globalenv())
        set.seed(65)
        for (i in 1:20) {{
          tree <- rcoal(12)
          comm <- matrix(rpois(48, 1.2), 4, dimnames = list(letters[1:4], tree$tip.label))
          comm <- comm[, colSums(comm) > 0]; stopifnot(all(rowSums(comm > 0) > 1))
          tree <- keep.tip(tree, colnames(comm))
          d <- cophenetic(tree)[colnames(comm), colnames(comm)]
          m <- measures(d, comm); v <- function(x) m$value[m$metric == x]
          raoD <- picante::raoD(comm, tree)
          stopifnot(all.equal(v("rao_d"), unname(raoD$Dkk)), all.equal(v("rao_h"), raoD$H[upper.tri(raoD$H)]))
          lambda <- vegan::taxondive(comm, as.dist(d))$Lambda
          stopifnot(all.equal(v("vpd"), unname(lambda)))
          for (w in c(FALSE, TRUE)) {{
            theirs <- as.matrix(picante::comdistnt(comm, d, abundance.weighted = w))
            stopifnot(all.equal(v(if (w) "dnn_weighted" else "dnn"), theirs[upper.tri(theirs)]))
          }}
        }}
        cat("same")"""
    done = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True)
    assert done.stdout.endswith("same"), done.stderr


def test_samples_that_share_one_tip(tmp_path):
    folder(tmp_path, mpd={"s2": "nan", "s3": "nan"}, tips=[("s2", "d", 1), ("s3", "d", 7)])
    (tmp_path / "point.tre").write_text("d:5;\n")
    (tmp_path / "replicates.tre").write_text("d:5;\nd:6;\n")
    done = run(tmp_path)
    assert done.returncode == 0, done.stderr
    with open(tmp_path / "diversity_r.tsv") as handle:
        rows = {(r["metric"], r["sample_b"]): r["median"] for r in csv.DictReader(handle, delimiter="\t")}
    assert rows["vpd", ""] == "NA"
    assert [rows[m, "s3"] for m in ("rao_h", "dnn", "dnn_weighted")] == ["0", "0", "0"]
