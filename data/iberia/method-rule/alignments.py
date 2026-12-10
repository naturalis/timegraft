"""How well do the genus alignments of the reference run align, and does a better alignment help? (#148)

    PYTHONPATH=src python data/iberia/method-rule/alignments.py RESULTS OUT [--jobs 2]

RESULTS is the unpacked reference run (``data/iberia/iberia-reference.tar.gz``). For every genus of its shards
(``genera/shard_<i>.tsv``: units and outgroup units) three alignments are made:

- ``nt``: MAFFT on the nucleotides, as the run aligns them;
- ``nt_trim``: the same, with the leading and trailing columns that fewer than half the sequences cover cut off;
- ``codon``: a first, naive codon alignment (each sequence in its own best frame). It misaligned some genera,
  because a code with few stops leaves two frames of a barcode open; ``timegraft.alignment.codon_align``
  chooses frames by the nucleotide alignment instead. Its rows are left out of ``results/alignments.tsv``,
  and the codon alignment as the pipeline makes it is measured by ``run.py`` (``aln_*`` columns).

Per genus and alignment it records the length, the share of gap cells, and among the ingroup units the share
with an internal gap whose length is not a multiple of 3 (frame-breaking), the largest p-distance and the
median K2P distance. Per genus it also records how many ingroup units have a stop codon in their best frame,
which no alignment can repair. Writes ``OUT/alignments.tsv`` and ``OUT/summary.txt``.
"""
import argparse
import csv
import os
import re
import statistics
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from timegraft import distances
from timegraft.build import align_mafft
from timegraft.geneticcode import best_frame, translate
from timegraft.rooting_diagnostics import encode, pq_matrices

CODES = (5, 2)  # invertebrate and vertebrate mitochondrial: the two that matter for COI here
GAP_RUN = re.compile(r"-+")


def trim(items, min_cover=0.5):
    """Cut leading and trailing columns covered by fewer than ``min_cover`` of the sequences."""
    if not items:
        return items
    cols = np.array([list(s) for _, s in items])
    cover = (cols != "-").mean(axis=0)
    ok = np.flatnonzero(cover >= min_cover)
    if ok.size == 0:
        return items
    a, b = int(ok[0]), int(ok[-1]) + 1
    return [(n, s[a:b]) for n, s in items]


def codon_align(items):
    """Translate, align the proteins with MAFFT, put the codons back; returns (alignment, units with stops)."""
    prots, codons, stopped = [], [], set()
    for name, seq in items:
        seq = seq.replace("-", "").upper()
        frame, stops, code = min(((*best_frame(seq, c), c) for c in CODES), key=lambda x: x[1])
        cod = [seq[i:i + 3] for i in range(frame, len(seq) - 2, 3)]
        prot = translate(seq, code, frame).replace("*", "X")
        if stops:
            stopped.add(name)
        prots.append((name, prot))
        codons.append(cod)
    aligned = align_mafft_protein(prots)
    out = []
    for (name, aa), cod in zip(aligned, codons):
        it = iter(cod)
        out.append((name, "".join("---" if c == "-" else next(it) for c in aa)))
    return out, stopped


def align_mafft_protein(items):
    import shutil
    import subprocess
    import tempfile

    from timegraft.seqio import read_fasta, write_fasta
    if shutil.which("mafft") is None:
        raise RuntimeError("mafft not found")
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.fasta"
        write_fasta(src, [(f"s{i}", s) for i, (_, s) in enumerate(items)])
        res = subprocess.run(["mafft", "--auto", "--amino", "--quiet", str(src)], check=True,
                             capture_output=True, text=True)
        (Path(tmp) / "out.fasta").write_text(res.stdout)
        got = dict(read_fasta(Path(tmp) / "out.fasta"))
    return [(n, got[f"s{i}"].upper()) for i, (n, _) in enumerate(items)]


def measures(items, ingroup):
    L = len(items[0][1]) if items else 0
    seqs = [s for _, s in items]
    gap_cells = sum(s.count("-") for s in seqs) / (len(seqs) * L) if L else 0.0
    ing = [s for n, s in items if n in ingroup]
    breaking = sum(any(len(r) % 3 for r in GAP_RUN.findall(s.strip("-"))) for s in ing)
    maxp = 0.0
    if len(ing) > 1:
        P, Q, S = pq_matrices(encode(ing))
        pdist = np.where(S >= 100, P + Q, 0.0)
        maxp = float(np.nanmax(pdist))
    k2p = distances.matrix(ing, method="k2p") if len(ing) > 1 else np.zeros((1, 1))
    iu = np.triu_indices(len(ing), 1)
    return {"length": L, "gap_cells": round(gap_cells, 4),
            "frame_breaking": round(breaking / len(ing), 4) if ing else 0.0,
            "max_p": round(maxp, 4), "median_k2p": round(float(np.median(k2p[iu])), 4) if len(ing) > 1 else 0.0}


def one(args):
    genus, group = args
    items = group["in"] + group["out"]
    ingroup = {n for n, _ in group["in"]}
    nt = align_mafft(items)
    rows = {"nt": measures(nt, ingroup), "nt_trim": measures(trim(nt), ingroup)}
    cod, stopped = codon_align(items)
    rows["codon"] = measures(trim(cod), ingroup)
    stops_in = len(stopped & ingroup)
    return [{"genus": genus, "n_in": len(group["in"]), "n_seq": len(items), "alignment": k,
             "stops_in": stops_in, **v} for k, v in rows.items()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(lambda: {"in": [], "out": []})
    for path in sorted(a.results.glob("genera/shard_*.tsv")):
        for r in csv.DictReader(open(path), delimiter="\t"):
            groups[r["genus"]][r["role"]].append((r["unit_id"], r["sequence"]))
    rows = []
    with ProcessPoolExecutor(a.jobs) as pool:
        for i, out in enumerate(pool.map(one, sorted(groups.items()), chunksize=4), 1):
            rows.extend(out)
            if i % 100 == 0:
                print(i, file=sys.stderr, flush=True)
    with open(a.out / "alignments.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    lines = [f"genera: {len(groups)}"]
    for k in ("nt", "nt_trim", "codon"):
        rs = [r for r in rows if r["alignment"] == k]

        def q(key, p):
            v = sorted(r[key] for r in rs)
            return v[int(p * (len(v) - 1))]
        lines.append(f"{k}: length {q('length', .5)} ({q('length', .1)} to {q('length', .9)}); gap cells "
                     f"{q('gap_cells', .5):.3f} ({q('gap_cells', .1):.3f} to {q('gap_cells', .9):.3f}); "
                     f"genera with frame-breaking ingroup units {sum(r['frame_breaking'] > 0 for r in rs)}; "
                     f"ingroup units frame-breaking, mean share {statistics.fmean(r['frame_breaking'] for r in rs):.3f}; "
                     f"max p {q('max_p', .5):.3f} ({q('max_p', .1):.3f} to {q('max_p', .9):.3f})")
    nt = [r for r in rows if r["alignment"] == "nt"]
    lines.append(f"genera with an ingroup unit with a stop in its best frame: {sum(r['stops_in'] > 0 for r in nt)}; "
                 f"units: {sum(r['stops_in'] for r in nt)} of {sum(r['n_in'] for r in nt)}")
    text = "\n".join(lines)
    (a.out / "summary.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
