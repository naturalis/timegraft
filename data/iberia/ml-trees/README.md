# ML genus trees against BioNJ (#149)

The genus trees of the Iberian reference run built with BioNJ on K2P distances and with maximum likelihood (IQ-TREE, ModelFinder, 1,000 ultrafast bootstrap replicates), side by side. Results: [`docs/science/results/2026-12-ml-genus-trees.md`](../../../docs/science/results/2026-12-ml-genus-trees.md).

    mkdir -p /tmp/ref && tar xzf data/iberia/iberia-reference.tar.gz -C /tmp/ref
    PYTHONPATH=src python data/iberia/ml-trees/run.py /tmp/ref /tmp/mlt --jobs 2 --max-units 80 --timetree-only
    PYTHONPATH=src python data/iberia/ml-trees/compare.py /tmp/mlt

`run.py` builds every genus of the reference shards twice, with the configuration of `config/config.yaml` and `config/iberia.yaml`, and can be resumed. `--timetree-only` keeps the genera with a TimeTree crown below 0.9 of their stem (the set of the saturation analysis), `--max-units` leaves out larger genera. It needs IQ-TREE and MAFFT on the path. On two cores the run above took about 70 minutes.

`results/`:

- `bionj.tsv.gz`, `ml.tsv.gz`: the provenance row of each genus, with `tree_method`, `tree_model`, `tree_seconds` and the dated subtree (`newick`).
- `genera.tsv`: per genus, both methods side by side: root-to-tip distance, barcode and crown age and source, within-genus PD, Robinson-Foulds between the trees, run time, and how far the bootstrap trees lie from the ML tree and how their crowns vary.
- `summary.txt`: what `compare.py` prints.

The bootstrap trees themselves (`topologies.tsv.gz`, 7 MB) are not kept; `run.py` writes them again.
