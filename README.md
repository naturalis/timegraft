# timegraft

[![CI](https://github.com/naturalis/timegraft/actions/workflows/ci.yml/badge.svg)](https://github.com/naturalis/timegraft/actions/workflows/ci.yml)
[![Licence: Apache-2.0](https://img.shields.io/badge/licence-Apache--2.0-blue.svg)](LICENSE)
[![Output data: CC BY 4.0 (trees), CC BY-SA 4.0 (BOLD record tables)](https://img.shields.io/badge/output%20data-CC%20BY%204.0%20(trees)%20%7C%20CC%20BY--SA%204.0%20(BOLD%20record%20tables)-lightgrey.svg)](docs/technical/licences.md)
[![Python ≥ 3.10](https://img.shields.io/badge/python-%E2%89%A5%203.10-3776ab.svg?logo=python&logoColor=white)](pyproject.toml)
[![Snakemake ≥ 8](https://img.shields.io/badge/snakemake-%E2%89%A5%208-039475.svg)](https://snakemake.readthedocs.io)
[![Open issues](https://img.shields.io/github/issues/naturalis/timegraft.svg)](https://github.com/naturalis/timegraft/issues)
[![Last commit](https://img.shields.io/github/last-commit/naturalis/timegraft.svg)](https://github.com/naturalis/timegraft/commits/main)

**Dated phylogenies of DNA barcode reference libraries, for phylogenetic diversity of metabarcoding samples.**

`timegraft` builds a time-calibrated tree with barcode reference units at the tips (BINs for COI, UNITE species hypotheses for ITS), places metabarcoding sequences on it, and computes phylogenetic diversity per sample. Deep relationships and ages come from Open Tree of Life and TimeTree; barcodes are used only within genera, where they carry reliable signal. Branch lengths are in millions of years, so diversity is comparable across sites, studies and markers.

[**Documentation**](docs/README.md) · [**Quick start**](#quick-start) · [**How it works**](docs/science/how-it-works.md) · [**Roadmap**](docs/technical/roadmap.md) · [**Issues**](https://github.com/naturalis/timegraft/issues)

## Features

- Reads BOLD data packages (TSV or Parquet) or plain record tables
- Builds a dated genus-level backbone from Open Tree of Life release files and TimeTree, with the Catalogue of Life as identifier hub
- Checks the backbone before dating: genera that the Open Tree of Life misplaces are found and moved, and conflicting TimeTree ages are fitted together by their evidence
- One dated subtree per genus, in parallel, then grafted onto the backbone without any global tree search
- Marker plug-ins for filtering, distances, crown ages and dating; COI and ITS settings included
- Screens reference units that do not fit their genus, with a reason for every decision
- Matches metabarcoding ASVs to reference units and places unmatched ones on the tree
- Faith's PD, MPD, UniFrac and PhyloSor per sample and per pair of samples
- Validation of barcode distances against a reference tree, per taxonomic stratum
- Every age and placement traceable to its source in output tables

## Where this is going

timegraft runs today on regional reference libraries, producing one dated tree per run. The aim is the standard dated reference tree for metabarcoding of animals and fungi: **tree sets for all of BOLD and all of UNITE**, released alongside those databases, validated against fresh, independent published trees, with tools to extract subtrees, graft new sequences and compute PD with intervals. The [roadmap](docs/technical/roadmap.md) sets out the plan, its seven epics ([#128](https://github.com/naturalis/timegraft/issues/128) to [#134](https://github.com/naturalis/timegraft/issues/134)) and how we will know it has worked.

## Quick start

```bash
git clone https://github.com/naturalis/timegraft.git
cd timegraft
conda env create -f environment.yml   # once; afterwards: conda env update -n timegraft -f environment.yml --prune
conda activate timegraft
snakemake --cores 4                   # runs the toy example in config/config.yaml
```

(Or, without conda, `pip install -e ".[dev]"` and `snakemake --cores 4 --use-conda` do the same ([installation](docs/technical/installation.md)).)

The dated tree is written to `results/toy/timegraft.tre`. To run on your own data, see [running timegraft](docs/technical/running.md).

## Documentation

- **Technical** - [Installation](docs/technical/installation.md) · [Configuration](docs/technical/configuration.md) · [Constants](docs/technical/constants.md) · [Licences](docs/technical/licences.md) · [Running and outputs](docs/technical/running.md) · [Development](docs/technical/development.md) · [Roadmap](docs/technical/roadmap.md)
- **Scientific** - [Background](docs/science/background.md) · [Prior art](docs/science/prior-art.md) · [How it works](docs/science/how-it-works.md) · [Assumptions and limitations](docs/science/limitations.md) · [First results](docs/science/results/2026-11-iberia.md) · [Benchmark](data/iberia/consistency/benchmark/REPORT.md)
- **Manuscript** - [Draft preprint](docs/manuscript/manuscript.md)

## Citing

A preprint is in preparation ([draft](docs/manuscript/manuscript.md)). Until then, please cite this repository.

## Terms and licensing

Terms for the timegraft source code and results obtained with the pipeline:
- timegraft code is made available under the [Apache-2.0](LICENSE) license
- Trees built from BOLD (COI), with only BINs at the tips, and tables of timegraft's own results per BIN, without TimeTree data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). BOLD (Guelph) confirmed that ShareAlike does not apply to such trees.
- Tables that repackage BOLD records (record ids, taxonomy, sequences): [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), as BOLD's data packages require.
- Trees and tables built from UNITE (ITS): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Outputs that hold no source data: [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
  
Terms of the source data: 
- BOLD: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
- UNITE and the Catalogue of Life: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- Open Tree of Life [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
- TimeTree's terms do not allow its data or their transformations to be redistributed without permission. The TimeTree answers cached in this repository, TimeTree's ages and the dated trees derived from them are not offered under any licence: they are kept here only so that the published runs can be repeated, while TimeTree's permission is requested ([#140](https://github.com/naturalis/timegraft/issues/140)), and may not be redistributed outside the repository until it is granted. Details, and the fallback if permission does not come: [licences and rights](docs/technical/licences.md).

Developed at the [Naturalis Biodiversity Center](https://www.naturalis.nl). The design includes lessons learned from [bactria](https://github.com/naturalis/barcode-constrained-phylogeny), [evospaice](https://github.com/naturalis/evospaice), and [MDDB-phylogeny](https://github.com/naturalis/MDDB-phylogeny).
