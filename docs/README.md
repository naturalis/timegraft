# timegraft documentation

The documentation has three parts.

## Technical: using and developing timegraft

| Document | What it covers |
| --- | --- |
| [Installation](technical/installation.md) | Python package, Snakemake, external tools, conda |
| [Configuration](technical/configuration.md) | The configuration file: inputs, marker plug-ins, every setting |
| [Running and outputs](technical/running.md) | Running the workflow, the Snakemake DAG, output files, run times |
| [Guide to the BOLD COI research preview](technical/preview-guide.md) | For its first users: your own samples on the tree set, reading the results, limits (draft) |
| [Constants register](technical/constants.md) | Every numeric setting: value, origin, whether it was set before or after the first Iberian results, and whether it shapes the tree |
| [Licences and rights](technical/licences.md) | The terms of each source (TimeTree, Open Tree of Life, UNITE, Catalogue of Life, BOLD), what the repository holds from TimeTree, the licence of outputs, and the fallback |
| [Evidence and provenance](technical/provenance.md) | The evidence kept with the backbone, the TimeTree cache format, and a migration note for code that reads the outputs |
| [Development](technical/development.md) | Code layout, modules, plug-in points, extending, testing, conventions |
| [Roadmap](technical/roadmap.md) | Where the project is going (dated tree sets for all of BOLD and UNITE), the epics and gates that get it there, and where each known weakness is dealt with |

## Scientific: what timegraft does and why

| Document | What it covers |
| --- | --- |
| [Background](science/background.md) | The problem, the users, and the earlier attempts at Naturalis |
| [Prior art](science/prior-art.md) | Related work elsewhere and how timegraft relates to it |
| [How it works](science/how-it-works.md) | The method explained without code, with flowcharts |
| [Which node a divergence time may calibrate](science/calibration-principle.md) | The methodological principle for TimeTree ages where topologies differ (PI decision, 27 December 2026), where the pipeline does not follow it yet, and what still needs testing |
| [Assumptions and limitations](science/limitations.md) | What the method takes for granted, and where it is weak |
| [Case studies](science/case-studies.md) | The plan for the CBMA and eDentity case studies: input format, design, taxon scope, selection criteria |
| [Preview criteria](science/preview-criteria.md) | The numbers that decide whether the COI preview is fit for the first case study, fixed before any result (#265) |
| [First results](science/results/2026-11-iberia.md) | The first run on real data: genera of western Iberia (numbers since superseded) |
| [Screening reference units](science/results/2026-11-screening.md) | How many units do not fit their genus, what screening does about it, and what it changes |
| [Crown ages: rates, bounds and penalised likelihood](science/results/2026-11-dating.md) | Why crown ages are handled as a range between bounds, and why penalised likelihood and fitted rates are not used |
| [Ages for undated backbone nodes](science/results/2026-11-interpolation.md) | Pure birth on clade sizes against even spacing, tested on held-out TimeTree ages and on subsampled genera |
| [Benchmark of the consistency layer](../data/iberia/consistency/benchmark/REPORT.md) | The release gate of the checks and corrections of epic #46: two full runs compared, injected errors and noise, and what each part contributes |

The results pages record what was found at the time; each says where later work changed its numbers. The current numbers are those of the benchmark. `data/iberia/consistency/README.md` records, per issue of the consistency layer, what it did on the Iberian data.

## From here to the end state

The documentation describes the pipeline as it runs now. To follow it to where it is going, read in this order:

1. [How it works](science/how-it-works.md), ending with "What changes next", step by step.
2. [Assumptions and limitations](science/limitations.md), where each weakness points to the issue that deals with it next.
3. The [roadmap](technical/roadmap.md): the end state, how we will know we are there (the steps from 8 to 10 out of 10), the seven epics with their gates, and the twelve findings of the review of 21 November 2026 with where each stands.
4. For contributors, [development](technical/development.md#how-work-is-organised): how epics, gates and branches work.

## Manuscript

[docs/manuscript](manuscript/README.md) holds the draft of a preprint describing timegraft, as Markdown with a BibTeX file. It is a separate activity from the documentation and may lag behind or run ahead of the code.
