# The per-genus method rule on the reference run (#148)

Evidence for the rule of [#148](https://github.com/naturalis/timegraft/issues/148). Results: [`docs/science/results/2026-12-method-rule.md`](../../../docs/science/results/2026-12-method-rule.md).

    mkdir -p /tmp/ref && tar xzf data/iberia/iberia-reference.tar.gz -C /tmp/ref
    PYTHONPATH=src python data/iberia/method-rule/alignments.py /tmp/ref /tmp/mr --jobs 2
    PYTHONPATH=src python data/iberia/method-rule/run.py /tmp/ref /tmp/mrrun --jobs 2
    PYTHONPATH=src python data/iberia/method-rule/compare.py /tmp/mrrun

- `alignments.py`: every genus of the reference shards aligned with MAFFT as the run aligns it, with and without trimmed ends; per alignment its length, gap cells, ingroup units with a frame-breaking gap, largest p-distance and median K2P. About 50 minutes on two cores.
- `run.py`: every genus built twice, as the run was made (`current`) and by the rule (`rule`: `align: codon`, `trim: 0.5`, `tree: auto`, `ml.lengths: k2p`, IQ-TREE without bootstrap). Resumable. About 4.5 hours on two cores, nearly all of it IQ-TREE.
- `compare.py`: routes, divergence flags, and the change in crown age, crown source, within-genus PD and topology, by route.

`results/`:

- `alignments.tsv`: the output of `alignments.py` for the nucleotide alignments (`nt`, `nt_trim`). The script's first codon alignment, which read each sequence in its own best frame and misaligned some genera, is left out; the codon alignment the pipeline makes is measured in `rule.tsv.gz`.
- `current.tsv.gz`, `rule.tsv.gz`: the provenance row of each genus under each variant, with its dated subtree; `rule` has the route columns (`route`, `route_reason`, `align`, `aln_gap_cells`, `aln_frame_breaking`, `max_ingroup_p`, `divergence_flag`).
- `genera.tsv`, `summary.txt`: what `compare.py` writes.

Made on 10 December 2026 with MAFFT 7.505 and IQ-TREE 2.0.7, on the reference shards of `data/iberia/iberia-reference.tar.gz`.
