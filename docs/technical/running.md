# Running timegraft and its outputs

## Running

Run from the root of your checkout, in the `timegraft` conda environment ([installation](installation.md#with-conda-recommended)):

```bash
conda activate timegraft
```

Then:

```bash
snakemake --cores 4 --use-conda                                   # toy example
snakemake --cores 8 --use-conda --configfile config/config.yaml my_run.yaml
snakemake -n --configfile config/config.yaml my_run.yaml          # dry run: what would be done
```

## Preparing BOLD data

`timegraft.bcdm` also runs on its own, which is the practical way to cut a subset out of a full BOLD data package:

```bash
# 1. which genera occur in the region
python -m timegraft.bcdm BOLD.parquet regional.tsv \
    --taxon phylum=Annelida,Mollusca,Arthropoda,Echinodermata,Cnidaria,Bryozoa,Porifera \
    --exclude class=Insecta,Arachnida,Collembola,Diplopoda,Chilopoda \
    --country Portugal,Spain
cut -f3 regional.tsv | tail -n +2 | grep -v '^$' | sort -u > genera.txt

# 2. all BINs of those genera, worldwide, at most ten records per BIN
python -m timegraft.bcdm BOLD.parquet records.tsv --taxon genus=@genera.txt --max-per-unit 10
```

`rank=@file` reads names from a file, one per line. A list of genera from the samples themselves is a better filter than a country, as a regional BOLD subset also holds terrestrial and freshwater taxa.

### Fungal ITS from UNITE

A UNITE release can be read directly (`unite.path`; [#113](https://github.com/naturalis/timegraft/issues/113)), with `marker: its`. The fungal toy set reads an excerpt of the general release of 19 February 2025 (four genera of Boletales):

```bash
snakemake --cores 2 --use-conda --configfile config/config.yaml tests/data/toy_its/config.yaml
```

On its own, `python -m timegraft.unite sh_general_release_dynamic_s_19.02.2025_dev.fasta records.tsv --taxon order=Boletales` writes the record table. Use the untrimmed (`_dev`) file, so that ITSx has the flanks it finds the regions by.

### The Iberian run

The run in [the first results](../science/results/2026-11-iberia.md) used the BOLD public data package of 27 March 2026 and `config/iberia.yaml`. The records, the TimeTree answers and the outputs are in `data/iberia/`; the run of the current pipeline is `iberia-reference.tar.gz` (#77), and its README says how to rebuild it without the data package and without querying TimeTree or ChecklistBank; to cut the records yourself:

```bash
python -m timegraft.bcdm BOLD_Public.27-Mar-2026.parquet regional.tsv \
    --taxon phylum=Annelida,Mollusca,Arthropoda,Echinodermata,Cnidaria,Bryozoa,Porifera,Chordata \
    --exclude class=Insecta,Arachnida,Collembola,Diplopoda,Chilopoda,Amphibia,Reptilia,Aves,Mammalia \
    --country Portugal,Spain
cut -f3 regional.tsv | tail -n +2 | grep -v '^$' | sort -u > genera.txt
mkdir -p resources/iberia
python -m timegraft.bcdm BOLD_Public.27-Mar-2026.parquet resources/iberia/records.tsv \
    --taxon genus=@genera.txt --max-per-unit 10
snakemake --cores 8 --use-conda --configfile config/config.yaml config/iberia.yaml
```

## The workflow

Which rules run depends on the configuration: the backbone is either read or built, LSD2 is only built when selected, and placement, diversity and validation only run when their inputs are given. With everything switched on:

```mermaid
flowchart TB
    subgraph setup["Tools and reference files (once)"]
        download_otol["download_otol"]
        download_otol_annotations["download_otol_annotations"]
        build_lsd2["build_lsd2"]
    end
    subgraph units["Reference units"]
        bcdm_records["bcdm_records"]
        filter_records["filter_records"]
        representatives["representatives"]
        screen_units["screen_units"]
    end
    subgraph backbone["Backbone"]
        build_backbone["build_backbone"]
    end
    subgraph genus["Genus subtrees"]
        shard_genera["shard_genera"]
        build_shard["build_shard (one job per shard)"]
    end
    subgraph tree["Tree"]
        graft["graft"]
        place_units["place_units"]
    end
    subgraph samples["Samples"]
        place_asvs["place_asvs"]
        diversity["diversity"]
    end
    validate["validate"]
    all(["all"])

    bcdm_records -.-> filter_records
    filter_records --> representatives
    representatives --> build_backbone
    filter_records --> build_backbone
    screen_units --> build_backbone
    download_otol --> build_backbone
    download_otol_annotations -.-> build_backbone
    representatives --> screen_units
    filter_records --> screen_units
    screen_units --> shard_genera
    build_backbone --> shard_genera
    filter_records --> shard_genera
    shard_genera --> build_shard
    build_backbone --> build_shard
    build_lsd2 -.-> build_shard
    build_backbone --> graft
    shard_genera --> graft
    build_shard --> graft
    graft --> place_units
    screen_units --> place_units
    build_shard --> place_units
    filter_records --> place_units
    place_units --> place_asvs
    filter_records --> place_asvs
    representatives --> place_asvs
    place_asvs --> diversity
    representatives --> validate
    filter_records --> validate
    graft --> all
    place_units --> all
    diversity --> all
    validate --> all
```

Dashed arrows are optional: `bcdm_records` only runs when `bcdm.path` is set, `build_lsd2` only with `dating.method: lsd2`, `download_otol_annotations` only with `backbone_build.synthesis_support`. The backbone reads the screening (the nearest units of other genera are one of its placement checks), and `place_units` reads the units that genus subtrees left out for a long branch (`subtrees/set_aside_<shard>.tsv`). With `dating.method: chronos` the genus subtrees are built in an environment that also holds R and ape. To draw the graph for your own configuration:

```bash
snakemake --configfile config/config.yaml my_run.yaml --rulegraph mermaid-js
```

## Outputs

All under `outdir`.

| File | Content |
| --- | --- |
| `timegraft.tre` | The dated tree; tips are unit ids |
| `backbone/backbone.tre` | The dated backbone, one tip per genus (when built; otherwise the `backbone` input is used) |
| `grafted.tre` | The same, before units without a genus were placed |
| `provenance.tsv` | Per backbone genus: subtree, single unit or pruned; the number of units and of species named among their records (`n_species`, which decides the barcode cap of [#79](https://github.com/naturalis/timegraft/issues/79)); stem and crown age; where the crown age came from (`crown_source`), the bounds it lies between (`crown_lower`, `crown_upper`, `crown_upper_source`), the age from the barcodes before any bound (`barcode_age`), the TimeTree value (`timetree_crown`) with the species it is the crown of (`crown_basis`), its plausibility against the barcodes (`crown_plausibility`, `timetree_ratio`, `ratio_allowed`) and the decision in words (`crown_decision`; [#54](https://github.com/naturalis/timegraft/issues/54)), the mean root-to-tip distance of the rooted genus tree (`root_to_tip`) and the units far beyond it with what was done with them (`rate_outliers`, `rate_outlier_z`, `rate_outlier_action`; [#55](https://github.com/naturalis/timegraft/issues/55)) and the substitution rate with its source (`rate`, `rate_source`); rooting method, number of units on the wrong side of the root and the genus's units among the outgroup (`violations`, `misplaced`), and those left out of the subtree for it (`misplaced_set_aside`, `misplaced_action`; with `rooting.misplaced_action: set_aside`, #75); how uncertain the root is and what that does to the ages (see below); dating method; outgroup |
| `backbone/genera.tsv` | How each genus was matched in OTT and placed in the synthesis; the ids OTT holds for it, its OTT lineage and that of its reference records, and the clade it is anchored at ([provenance](provenance.md)) |
| `backbone/node_ages.tsv` | Per backbone node: age, its source, TimeTree's raw answer, the NCBI ids queried, and a conflict ratio; the evidence behind TimeTree's age (estimates, studies, interval, the node it dated) and the support of the node in the synthesis ([provenance](provenance.md)) |
| `backbone/crown_ages.tsv` | TimeTree crown age estimates of the species sampled in the run (or of the whole genus where that is not possible), with the species queried, both answers and TimeTree's evidence ([provenance](provenance.md#crown-ages-from-the-sampled-species)) |
| `backbone/col_species.tsv` | With `backbone_build.col.species`: each species name of the records resolved in the Catalogue of Life, with its NCBI id ([provenance](provenance.md#catalogue-of-life-as-identifier-hub)) |
| `backbone/concordance.tsv` | Per genus: three independent checks of its placement in OToL (reference lineage, merged NCBI ids, barcode neighbours) and a flag where two fail, sorted for review, with what was done about it ([provenance](provenance.md#placement-concordance)); flagged genera are moved before dating ([re-anchoring](provenance.md#re-anchoring-flagged-genera)) |
| `backbone/metadata.json` | Releases the backbone was built from, the format version of each output and of the TimeTree cache, and a summary of the TimeTree evidence |
| `units/source.tsv` | With `unite.path`: the UNITE file read, its release and SHA-256, and how many records were read, kept and filtered out ([#113](https://github.com/naturalis/timegraft/issues/113)). With `bcdm.path`: the file read, the marker filtered on and the counts ([#210](https://github.com/naturalis/timegraft/issues/210)) |
| `units/preprocessed.tsv`, `units/5_8S.fasta` | With ITS extraction or the chimera check on: the records with their sequence cut down to the chosen region, and the 5.8S of each record |
| `units/rejected.tsv` | Records rejected by the filter, with the reason (`too_short`, `too_ambiguous`, `stop_codon`, `reverse_complement`); with ITS preprocessing also those rejected there (`no_ITS2`, `chimera` and so on) |
| `units/representatives.tsv`, `units/unassigned.tsv` | One representative per unit, with the rule that chose it (`longest` or `medoid`, the marker's `representative`) and its length in unambiguous bases; units without a usable genus |
| `units/screened.tsv` | Per unit: the screening decision (`keep`, `other_genus`, `isolated`, `numt_like`, `kept_whole_genus`, or `not_screened` with screening off), its nearest unit of the same genus and of another genus with their identities and where they came from, the thresholds that applied, the reason in words, and the codon comparison with its nearest relative ([#38](https://github.com/naturalis/timegraft/issues/38), [#55](https://github.com/naturalis/timegraft/issues/55); columns in [provenance](provenance.md#screening-units)) |
| `units/screening_calibration.tsv` | Per class: the identities to the nearest congener, the shares nearer to another genus and set aside, and a suggested `min_identity` ([configuration](configuration.md#thresholds-per-class)) |
| `units/screened_representatives.tsv`, `units/screened_unassigned.tsv` | The representatives that build the genus subtrees, and the units to be placed: those without a usable genus plus those set aside by screening (reason `screen_other_genus`, `screen_isolated` or `screen_numt_like`); units left out of their genus subtree for a long branch (reason `screen_rate_outlier`, in `subtrees/set_aside_<shard>.tsv`) are placed the same way |
| `subtrees/shard_<i>.tsv` | Per genus of the shard: its provenance row and its dated subtree as Newick; `graft` joins them into `provenance.tsv` |
| `subtrees/set_aside_<i>.tsv` | Units left out of their genus subtree for a long branch (`screening.rate_outlier_action: set_aside`) or because the root put them among the outgroup (`rooting.misplaced_action: set_aside`); empty otherwise. They are placed like units set aside by screening |
| `genera/missing_from_backbone.tsv` | Genera with units that are not in the backbone |
| `genera/taxonomy.tsv` | Family, order, class and phylum per genus (the most common value among its records), used to resolve rates per taxon |
| `units_placed.tsv` | What happened to each unit without a genus or set aside by screening: `placed` next to its nearest unit, `genus_stem` (set aside, matching nothing: on the stem of its own genus), or `unplaced` |
| `placement/placements.tsv` | Per ASV: matched, placed or unplaced, with unit, identity and attachment age |
| `placement/timegraft_placed.tre` | The tree with placed ASVs added |
| `diversity/alpha.tsv` | Per sample: richness, Faith's PD, MPD (presence and abundance-weighted), in Ma. `faith_pd_crown_min`, `faith_pd_crown_max`, `mpd_crown_min` and `mpd_crown_max` give PD and MPD with every genus crown at its lower and at its upper bound (`crown_lower`, `crown_upper` in `provenance.tsv`): the part of a value that rests on crown ages. A genus without a lower bound collapses to its stem |
| `diversity/beta.tsv` | Per pair of samples: unweighted and weighted UniFrac, PhyloSor |
| `diversity/units_not_in_tree.tsv` | Sample units not in the tree |
| `validation/` | Sampled pairs, correlations per stratum, binned medians, plateau onset, `saturation.png` |
| `replicates/` | With `replicates.n` > 0 only: the tree set, by parts (see [Tree sets](#tree-sets)) |
| `logs/` | One log per job, with counts of what was kept and why |

The root uncertainty columns of `provenance.tsv` ([#34](https://github.com/naturalis/timegraft/issues/34); empty with `rooting.uncertainty: false`):

| Column | Meaning |
| --- | --- |
| `root_ambiguity` | MAD's root ambiguity index on the genus tree: the best root's score over the second best. Close to 1: another root is about as good. Empty with two units |
| `root_alternatives` | Distinct root positions on the genus tree whose outgroup edge has at most one unit more on the wrong side than the best edge, the chosen root included. 1: no plausible alternative. Empty without an outgroup |
| `crown_age_min`, `crown_age_max` | Not the bounds of the crown age (those are `crown_lower` and `crown_upper`): the range of the crown age over the chosen root, those alternatives, the MAD root (and the midpoint root without an outgroup), and the genus without its `misplaced` units, rooted on the outgroup. Only for crown ages taken from the barcodes (`rate` and `midpoint` sources, including those moved to a bound); table and fraction ages do not depend on the root |
| `pd_rel_range` | Range of the subtree's total branch length (within-genus PD) over the same roots, dated as the subtree was, divided by the chosen subtree's. The root without the misplaced units is left out here, as it covers fewer units |

## Tree sets

With `replicates.n` > 0 ([configuration](configuration.md#general-settings), [#142](https://github.com/naturalis/timegraft/issues/142)) a run also writes a tree set: `n` replicate trees, each one draw from the uncertainty that the point tree collapses to a single value. The point tree (`timegraft.tre`, `grafted.tre`, `provenance.tsv`) is built exactly as without replicates. The replicates are drawn from its parts, so alignments, distance matrices, genus trees, VSEARCH hits and TimeTree answers are computed once.

Replicates are stored by parts, because whole trees for a million tips times 100 replicates are too large to store and ship:

| File | Content |
| --- | --- |
| `replicates/backbone/<r>.tre` | The backbone of replicate `r` (`001`, `002`, ...; zero-padded to the width of `n`, at least three digits) |
| `replicates/genus/shard_<i>.tsv.gz` | The genus subtrees of shard `i` in every replicate: `replicate`, `genus`, `seed`, `crown_age`, `newick` |
| `replicates/draws/backbone.tsv`, `replicates/draws/shard_<i>.tsv` | Every draw made: `replicate`, `scope` (`backbone` or `genus:<name>`), `source`, `quantity`, `central` value, drawn `value`, `seed` ([provenance](provenance.md#tree-sets-draws-and-seeds)) |
| `replicates/seeds.tsv` | The seed of each replicate |

A whole replicate tree is assembled on request, as the rule `assemble_replicate`:

```bash
snakemake results/iberia/replicates/trees/001.tre --cores 1 --use-conda --configfile config/config.yaml config/iberia.yaml
```

or, for a whole tree or the subtree spanning a list of units and genera (one per line; a genus stands for all its units), from the command line:

```bash
PYTHONPATH=src python -m timegraft.replicates results/iberia 1 -o replicate_001.tre
PYTHONPATH=src python -m timegraft.replicates results/iberia 1 --taxa taxa.txt -o subtree_001.tre
```

A name in the list that is not in the tree is an error, so that an incomplete subtree is never written without notice; `--allow-missing` leaves such names out with a warning instead. Assembly reads the genus tables one row at a time and keeps only the replicate asked for.

The assembled tree is grafted from the parts exactly as `grafted.tre` is from the point parts: units placed after grafting (set aside by screening, or without a genus) are not in it. The diversity step below places them on each replicate.

Which uncertainty a replicate carries is set per source in `replicates.sources`; with none on, every replicate equals the point tree. The backbone sources of [#143](https://github.com/naturalis/timegraft/issues/143) are `backbone_timetree` (TimeTree's times and ages, refitted), `backbone_interpolation` (the ages of nodes TimeTree does not date) and `backbone_polytomies` (random resolutions of polytomies), for example:

```bash
snakemake --cores 8 --use-conda --configfile config/config.yaml config/iberia.yaml \
    --config 'replicates={"n": 100, "seed": 1, "sources": {"backbone_timetree": true, "backbone_interpolation": true, "backbone_polytomies": true}}'
```

The first two read the calibrations and interpolated positions of the built backbone (`backbone/node_ages.tsv`), so they need `backbone_build.enabled`; with a given backbone only `backbone_polytomies` can be used. What each draws is in [provenance](provenance.md#tree-sets-draws-and-seeds). The genus sources of [#144](https://github.com/naturalis/timegraft/issues/144) are `genus_crowns` (crown ages between their bounds, or around TimeTree's), `genus_roots` (one of the other plausible roots of a genus) and `genus_rate` (one factor on the substitution rate per replicate). With `tree: ml`, `genus_topologies` ([#149](https://github.com/naturalis/timegraft/issues/149)) draws one of each genus's bootstrap trees. Genus crowns always follow the replicate's own stem, whichever sources are on. `placement_stems` (#146) draws where along its genus's stem a unit placed there after grafting branches off. By default (`replicates.stem_floor`) no backbone draw gives a genus a stem younger than its crown's lower bound allows, so the backbone draws wait for the genus step.

### Subtrees for a list of taxa

`timegraft.subtree` ([#163](https://github.com/naturalis/timegraft/issues/163)) writes the point tree and the replicates pruned to a list of taxa, with the units placed after grafting on every replicate:

```bash
PYTHONPATH=src python -m timegraft.subtree results/bold_coi_1 --taxa taxa.txt --out results/subtree \
    --manifest results/bold_coi_1/manifest.json --records resources/bold/records.tsv
```

`taxa.txt` holds one unit, genus or species per line; species need `--records`, the record table the run read. `--replicates` takes `all` (the default), `none` or numbers such as `1,2,5-10`. The output folder of the run is only read.

Placed units get their ages from the run's settings. `--manifest`, the `manifest.json` of a build ([#152](https://github.com/naturalis/timegraft/issues/152)), gives those the build was made with, and the tree set and the record table must have the checksums in it. For a run without a manifest, `--configfile config/config.yaml config/iberia.yaml` takes the files the run was built with, in the same order. A `replicates` block that does not fit the run's seeds and rate draws is then refused, but another difference, such as in `placement` or in `placement_stems`, cannot be seen: it would give the placed units other ages. The command warns of that, and `trees.tsv` says `unverified` under `settings`. If the output folder has no `manifest.json` of its own, nothing shows that the one given is of this run, since other runs can have the same seeds: `trees.tsv` then says `manifest_unverified`.

| File | Content |
| --- | --- |
| `point.tre` | The pruned point tree (`timegraft.tre`) |
| `replicates.tre` | The pruned replicates, one per line; with `--nexus` both files are written as `.nex` too |
| `trees.tsv` | Per tree: its line, the number of tips, the age of its root, the length of its root edge, and where the settings are from: `manifest`, `manifest_unverified` or `unverified` |
| `taxa.tsv` | One row per name and unit: what the name matched (`unit`, `genus`, `species`), whether the unit is in the tree, and if not, why |

A name or unit that is not in the tree is an error; `--allow-missing` leaves it out instead, and `taxa.tsv` lists it either way. A single unit gives a tree of one tip on the path to the root. The files appear together once all are complete, and nothing but `taxa.tsv` is left of a call that failed. A folder that already holds the trees of an earlier call is refused. A placed unit that is in the point tree and cannot be placed on a replicate is always an error.

**The root edge.** The taxa may meet well below the root of the whole tree. The length of the subtree's root edge is the distance between the two roots. Faith's PD, UniFrac and PhyloSor count the path to the root, so a tool that ignores the root edge gives other values on the subtree than on the whole tree; MPD does not depend on it.

**What is assembled.** Only the units that decide where the listed ones stand are put on each replicate's backbone: their nearest units if they were placed, and for a unit on the stem of its genus also that genus and whatever was placed on the same edge. The trees are those of assembling every replicate whole and pruning it afterwards, which `--whole` does. Where a unit of such a genus joined at exactly the same age as another, rounding decides which is above, and that replicate is assembled whole (the log says so). So is a replicate for which the listed taxa need more than a quarter of all units, or whose backbone holds Newick that only the full reader understands. The two ways agree to the 6 decimals crown ages are stored with: ages and depths, and every clade whose stem is longer than that. With `height: terminal` (ITS) placed units join at a fraction of an edge whose length depends on every other unit, so every replicate is assembled whole. On synthetic parts of the size of a BOLD release (1.3 million units, 300 taxa) a replicate takes about 5 seconds and 1.1 GB, against 95 seconds and 2.5 GB whole.

### Diversity across a tree set

With samples (`samples`, or `asvs` and `asv_table`) and `replicates.n` > 0, the rule `treeset_diversity` ([#146](https://github.com/naturalis/timegraft/issues/146)) assembles every replicate tree, places on it again everything the point run placed after grafting (units without a usable genus or set aside, then the ASVs), at the age each would get in that replicate (the replicate's own rate; a unit on its genus's stem halfway, or anywhere along it with `placement_stems`), and computes the measures of the point diversity step on it. It writes, in `replicates/diversity/`:

| File | Content |
| --- | --- |
| `faith_pd.tsv.gz`, `mpd.tsv.gz`, `mpd_abundance.tsv.gz` | One line per replicate and sample: `replicate`, `sample`, `value` |
| `unifrac_unweighted.tsv.gz`, `unifrac_weighted.tsv.gz`, `phylosor.tsv.gz` | One line per replicate and pair of samples: `replicate`, `sample_a`, `sample_b`, `value` |
| `intervals.tsv` | Per measure and sample (or pair: `sample_b`): the `point` value (from the point tree, as in `diversity/`), the `median` and the 95% interval (`lower`, `upper`; 2.5% and 97.5% quantiles, interpolated as numpy does) across the `replicates` |
| `pd_ranks.tsv` | Per pair of samples, the share of replicates in which each has more PD than the other (`share_a_greater`, `share_b_greater`; ties within 10⁻⁹ in neither) |

and the stem positions drawn in `replicates/draws/placement.tsv`. The tables are in long format, one table per measure with a replicate column, so that tools reading a tree set's diversity (#133) need no other structure. With no source on, every replicate's value is the point value. How wide the intervals are on the Iberian reference run, and which source matters for which kind of sample: [results](../science/results/2026-12-tree-set-diversity.md).

### Diversity of other samples

`timegraft.sample_pd` ([#65](https://github.com/naturalis/timegraft/issues/65)) computes the same measures, with the same intervals, for samples that were not part of the run:

```bash
PYTHONPATH=src python -m timegraft.sample_pd results/bold_coi_1 --table samples.tsv --out results/sample_pd \
    --manifest results/bold_coi_1/manifest.json --records resources/bold/records.tsv
```

`samples.tsv` is tab-separated: long, with the columns `sample`, `unit_id` and optionally `abundance` (1 without it), or wide, with `unit_id` as its first column and one column of abundances per sample. A table that starts with `unit_id` and has a column `sample` can be read both ways, so it is refused until `--format long` or `--format wide` says which it is. The other options are those of `timegraft.subtree`, which provides the trees; as there, `--configfile` is for a run without a manifest, and a folder with earlier results is refused.

Sequences instead of units go onto a finished run in the same way, without a new run and without writing in its folder:

```bash
PYTHONPATH=src python -m timegraft.sample_pd results/bold_coi_1 --asvs asvs.fasta --asv-table asv_table.tsv \
    --out results/my_samples --threads 8 --manifest results/bold_coi_1/manifest.json
```

They are matched to units or placed on the point tree and every replicate as the workflow does with `asvs` and `asv_table`, with the same results. `placements.tsv` says where each went, and the other tables name ASVs where they say units. `--trees` writes the trees of the samples' tips as well (`point.tre`, and `replicates.tre` with one tree per line), for other tools. `sample_tips.tsv` is the table that goes with them. The root edge of these trees is the path from the samples' common ancestor to the root of the whole tree. It counts in PD, UniFrac and PhyloSor here. Check how another program treats a root edge before comparing its values with these.

| File | Content |
| --- | --- |
| `diversity.tsv` | Per measure and sample (or pair: `sample_b`): the `point` value, and the `median` and 95% interval (`lower`, `upper`) over the replicates |
| `pd_ranks.tsv` | Per pair of samples, the share of replicates in which each has more PD than the other |
| `coverage.tsv` | Per sample, how many of its units and how much of its abundance is in the tree |
| `missing.tsv` | Every unit of every sample that is not in the tree, its share of the abundance, and why it is not |
| `where.tsv` | Per sample and kind of place (`where`), the number and share of its units or ASVs and of its abundance: `grafted_unit` (a unit of a genus subtree, or an ASV that matches one), `placed_unit` (a unit that was itself placed after grafting, or an ASV that matches one), `ambiguous` (an ASV equally near to several units), `placed_asv` (an ASV placed below the matching identity) and `not_in_tree`. The five add up to the sample |
| `inputs.tsv` | The SHA-256 checksums of the tables and sequences that were given, by the name of their option |
| `run.tsv` | The output folder of the run, where its settings are from (`settings`, as in `trees.tsv` of a [subtree](#subtrees-for-a-list-of-taxa)) the checksum of the manifest, and the numbers of the replicates |
| `outputs.tsv` | The checksums of all files here, by which `timegraft.robustness` tells that it reads these |
| `replicates.tsv.gz` | Every value on every replicate |
| `sample_tips.tsv` | The abundance per sample and tip of the tree that the measures are of: `sample`, `unit_id`, `abundance` |

**With and without the weaker parts.** `--modes` adds `modes.tsv` ([#265](https://github.com/naturalis/timegraft/issues/265)): the same samples measured in several ways, on every replicate, to see whether a pattern rests on the tree and on which part of it. It has the columns of `diversity.tsv` and two more, which are crossed so that ways can be compared on the same taxa:

| Column | Values |
| --- | --- |
| `taxa` | `all`: everything of the samples that is in the tree. `grafted`: only units of the genus subtrees, and ASVs that match one, without anything placed by similarity |
| `tree` | `full`: the trees as they are. `polytomy`: every genus of two units or more is a polytomy at its own crown age, with what was placed inside it, and the tree above is unchanged. `none`: no tree, with `richness`, `bray_curtis` (of the shares of the abundance) and `jaccard` (of presence), which have a `point` value only. They are of the tips that the samples have in the tree, not of the ASV table: ASVs that match one unit are one tip, and what is not in the tree is left out |

`modes_replicates.tsv.gz` has every value on every replicate in the four ways with a tree. Compare two ways by the difference between their values on the same replicate, and take the median and the interval of those differences. Whether the intervals in `modes.tsv` overlap says little, as both ways move with the same trees.

With `--trees` as well, `mode_trees` has a folder for each of these ways (`all_full`, `all_polytomy`, `grafted_full`, `grafted_polytomy`), with its own trees, tips and values, so that the R script below gives VPD, Rao's quadratic entropy and Dnn for each:

```bash
for way in results/my_samples/mode_trees/*; do Rscript examples/sample_diversity.R "$way"; done
```

A sample without any grafted unit has no rows for `grafted`: its measures are not defined, which is not the same as zero. `where.tsv` shows it, with 0 for `grafted_unit`. The trees then have to hold every grafted unit of the genera concerned, so this takes longer.

The measures count only units that are in the tree, so read them next to `coverage.tsv`. A sample with a single unit in the tree has a PD (the path from that unit to the root) but no MPD. A sample without any unit in the tree has no result. Its coverage and its missing units are reported in any case. The intervals express the uncertainty of the tree set, not that of sampling or of missing units.

VPD, Rao's quadratic entropy (within samples and between them) and Dnn come from an R script that reads the results of `sample_pd` made with `--trees`, and needs only the package `ape`:

```bash
Rscript examples/sample_diversity.R results/my_samples
```

It computes them on the point tree and on every replicate, and writes `diversity_r.tsv` with the columns of `diversity.tsv`, so with a median and a 95% interval, and `diversity_r_replicates.tsv.gz` with the value on every replicate. The top of the script says what each measure is; Rao's takes the age of the common ancestor as the distance, and the others the path between two tips, which is twice that. It also computes MPD, and stops if that differs from timegraft's on the point tree or any replicate, as then trees and tables do not belong together. That is a sanity check and no proof: other trees can have the same MPD. The distances between all tips of the samples are held in memory at once, which grows with the square of their number: about 0.8 GB per copy for 10,000 tips, with a few copies. The values are those of `picante` (`raoD`, `comdistnt`) and of Lambda+ in `vegan`, which a test checks. For another measure, `point.tre`, `replicates.tre` and `sample_tips.tsv` are what other packages need.

There is a [worked example](../../data/iberia/diversity-example/README.md) of all these measures on a tree set of the Iberian run, with the results and how to read them.

## Quality report

`timegraft.quality` ([#153](https://github.com/naturalis/timegraft/issues/153)) checks a finished run from its output folder. It only reads that folder, asks no web service and does not start the workflow, so it can be run on the outputs of a frozen build:

```bash
PYTHONPATH=src python -m timegraft.quality data/iberia/records.tsv.gz results/iberia --out results/quality_iberia --replicates 100
```

The first argument is the record table the run read. `--backbone` names the backbone of a run that was given one instead of building it, `--genera-report` the `genera.tsv` of a build's `genera_report.py`, and `--baseline` names the `quality_classes.tsv` of the Iberian reference run, to judge the flag rates by. One of four options says how many replicates there should be, because a replicate that is missing from every table leaves no trace in the output folder:

| Option | Use |
| --- | --- |
| `--manifest manifest.json` | A release: the number of replicates is the one the build was configured for, and `replicates/seeds.tsv` and the record table must have the checksums in the manifest. If the output folder has a `manifest.json`, as a build by the launcher does, it must be the same file. If it has none, the report says that the manifest is `not verified` and that this is no release validation |
| `--replicates R` | A run without a manifest: replicates 1 to R must be there, and no others |
| `--exploratory` | The number is taken from the run itself. The report says that it is not a release validation |
| `--point-only` | A run without a tree set. The report says that no replicate was checked; a run that does have a tree set is refused |

The exit status is 0 if no check fails, 1 if one fails, and 2 if a file is missing or malformed; in that last case nothing is written. A check that is `not verified` does not change it: whoever automates a release must read the results in `quality_report.tsv` too.

| File | Content |
| --- | --- |
| `quality_report.md` | The checks, the number of units per status and the reasons, for reading |
| `quality_report.tsv` | One row per check: `check`, `result` (`pass`, `fail` or `not verified`), `value`, `detail` (examples of what failed) |
| `quality_classes.tsv` | One row per class, with rows for backbone nodes that span classes and for the whole run: units, where the ages of backbone nodes and genus crowns come from, the counts and rates of the flags, and `flagged` |
| `quality_units.tsv.gz` | One row per unit of the records: `unit_id`, `genus`, `status`, `reason` |

`grafted.tre` and `timegraft.tre` hold different tips, and the report counts them apart. A unit is `grafted` (a tip of `grafted.tre`, and so of every replicate), `placed` (a tip of `timegraft.tre` only, put there after grafting; no replicate stores it), `not_placed` (the placement step found no place for it), `not_in_backbone` (its genus is listed as missing from the backbone, and is), `rejected` (every one of its records was, by its identifier) or `unaccounted`. An `unaccounted` unit fails the report. The replicates are checked from their stored parts: no unit may be in the parts of two genera, and each must hold every genus of the backbone, and every genus subtree with the same tips as in the point tree. Each replicate backbone must also hold every clade of the point backbone, with all tips equally far from the root, and the median over the backbone's nodes of the median replicate age over the point age must lie between 0.95 and 1.05, as in metric 2c (iii) of [Gate 1](../../data/gates/gate-1/GATE.md). The same ratio for genus crowns is reported and not judged.

The files in `replicates/` must be exactly those of the replicates and shards, since assembling a replicate reads any genus table it finds there; replicate numbers must be written as assembling compares them (`1`, not `01`); every tree must be well-formed Newick with branch lengths; and every crown age must be a number. Whether a stored crown age equals the depth of its subtree is not checked here, but on [whole trees](#checks-of-whole-trees).

The flag rates are those of metric G2.4 of Gate 2, fixed in the same file, counted per 1,000 units of a class:

| Rate | Counts |
| --- | --- |
| `genera_flagged` | Genera whose placement was flagged (`concordance_flag` `flag`) or moved (`placement_action` `reanchored`) |
| `units_set_aside` | Units with a genus that a screen set aside (reasons `screen_*`); not units whose records name conflicting genera |
| `crowns_demoted` | TimeTree crowns demoted to an upper bound (`crown_plausibility` `implausible`) |
| `timetree_flagged` | TimeTree answers for backbone nodes that date another node (`timetree_node_check` `wider`, `narrower`, `overlap` or `mismatch`), that the node check did not use as they were, or that are outliers of the fit; and crowns not used because they are too young (`implausible_young`) |

As G2.4 is written, the rates (`_rate`) are per 1,000 units of the class, and classes with at least 1,000 units are judged (`flagged`), from the counts and not from the rounded rates in the table. Only units with a genus can be flagged, and more than half of the BINs of BOLD have none, which lowers these rates against those of the Iberian run. The report therefore also gives the rates per 1,000 units with a genus (`_rate_with_genus`) and what the same rule would flag by them (`flagged_with_genus`). These are for information and decide nothing. Units whose records name conflicting genera were set aside by no screen; they are counted in `units_genus_conflict` and in no rate. A flagged class does not fail the report: G2.4 asks for its cause to be recorded.

## Checks of whole trees

`timegraft.acceptance` ([#265](https://github.com/naturalis/timegraft/issues/265)) assembles some replicates whole, one at a time and with the placed units on them, and checks those trees and the point tree. The quality report reads only the parts they are stored in. It is part of accepting a build before it is handed over:

```bash
PYTHONPATH=src python -m timegraft.acceptance results/bold_coi_1 --manifest manifest.json \
    --replicates 1,50,100 --out results/checks_bold_coi_1.tsv
```

Without `--replicates` it takes the first, the middle and the last. For a run without a manifest, `--configfile` gives the settings, as for `timegraft.subtree`. The output has one row per tree and check, with `status` (`pass`, `fail`, `empty` or `not verified`), the number of things `compared` and examples of what is wrong:

| Check | What it compares |
| --- | --- |
| `newick` | The tree, written out and read again: well-formed, no negative or infinite branch length (the root edge included), all tips equally far from the root. If this fails the checks below are not made for that tree |
| `tips` | No tip twice, and exactly the units of the genus subtrees, the genera of one unit and the placed units |
| `stored_crowns` | The crown age stored with each genus subtree, with the depth of that subtree |
| `genus_crowns` | The age of the common ancestor of a genus's units in the tree, with the stored crown age, or with the age it is scaled down to where the stem of the genus is too short in that replicate |
| `backbone_ages` | The age of every backbone node in the tree, and of the start of the root edge, with its age in the backbone |
| `backbone_clades` | How the genera are grouped in the tree, with the clades of the backbone: none is missing and none is added, for instance within a polytomy. Edges shorter than the tolerance do not count |
| `subtrees` | The subtree `timegraft.subtree` gives for a random set of units, with the whole tree pruned to them: the age of the common ancestor of every pair, and the distance to the root. Both are first checked for branch lengths and tips, as above. `--taxa` (100) units are drawn of each kind: from genus subtrees, placed by similarity, and placed on the stem of their genus |
| `run_identity` | The manifest given, with the `manifest.json` in the output folder. Without one there, or with `--configfile`, the status is `not verified`, and the checks validate no release |
| `build_unchanged` | The names, sizes and modification times of all files of the run, before and after |

The exit status is 0 if no check fails, 1 if one fails, and 2 if a file cannot be read or a check had nothing to compare. A `run_identity` that is `not verified` does not change it: whoever automates a release must read `status` too. These checks say that the trees are what the parts say, not that a placement or an age is right.

## Run times

The full Iberian run (102,794 records, 24,882 units with a genus, 1,186 genera in the backbone; the largest genus has 1,035 units) takes about 47 minutes on 2 cores with a filled TimeTree cache, and at most 1.1 GB of memory: 1,072 MB for the whole process tree, 943 MB for the largest single process. These are the figures of the reference run of 26 November 2026 (`data/iberia/consistency/benchmark/results_108/gate/runtime.tsv`, time per rule summed over its jobs). Of that, the genus subtrees with MAFFT take 54 minutes of job time, about 27 minutes on two cores; placing units without a genus or set aside takes 14 minutes, screening 3, shard preparation half a minute, the backbone 23 seconds, the graft 18 and the representatives 10. Earlier runs, for comparison: the gate runs of #73 to #108 took 48 to 58 minutes and up to 1.3 GB ([benchmark](../../data/iberia/consistency/benchmark/REPORT.md)); the representatives took about 3 minutes until [#112](https://github.com/naturalis/timegraft/issues/112), with the same output; and the second screening search for one-sided hits ([#85](https://github.com/naturalis/timegraft/issues/85)) nearly tripled the screening time. A first run without a cache takes much longer: the node check of [#108](https://github.com/naturalis/timegraft/issues/108) asks ChecklistBank for NCBI lineages and TimeTree for probe queries, which take TimeTree several seconds each, and a default run started from a cache without those answers spent 2 h 22 min on the backbone step alone (#122). Start from `data/iberia/timetree_cache.json` where the run is the Iberian one. What a build of all of BOLD will cost on the bare-metal nodes, per 10,000 BINs and per release, is measured in [#150](https://github.com/naturalis/timegraft/issues/150): `bash data/compute/run_node.sh 96 BOLD_Public.<date>.parquet` runs the Iberian data at the defaults with 100 replicates and the diversity of Gate 1's samples on each, times the largest genera of BOLD, and predicts a release against the budget of Gate 1; see [`data/compute/README.md`](../../data/compute/README.md). The result, from the node run and a scaling slice of 176,150 BOLD units (18 December 2026): a release of BOLD (592,662 units in 62,938 genera) is predicted to take 0.4 days on one 96-core node, point tree and 100 replicates, with about 14 GB of storage. Memory: no process of the slice went above 3.6 GB; scaled linearly to a release, the largest single jobs are predicted at about 12 GiB (`treeset_diversity`) and 7 GiB (`place_units`, measured with the placement code before [#211](https://github.com/naturalis/timegraft/issues/211) and not again since, so an upper bound; `slice/scaling.tsv`). The longest step is the tree-set diversity, 4.1 h as one job; then the genus subtrees, 2.2 h, and screening, 1.1 h. Placement takes about 8 minutes since [#211](https://github.com/naturalis/timegraft/issues/211) replaced its scan of the tree per unit with an index of the leaves; before, it was 20.3 h of a 1.2-day release. Not included is the backbone's querying of TimeTree and ChecklistBank with an empty cache: 8.5 h for the slice's 21,796 genera, so roughly a day for a release, once per cache ([estimate](../../data/compute/results/slice/as-is/estimate.md); Gate 1's [report](../../data/gates/gate-1/REPORT.md), metric 5).

## Rooting diagnostics

After a run, `timegraft.rooting_diagnostics` rebuilds every genus tree from the run's outputs and reports why outgroup rooting failed and how much the fallback changes ([#19](https://github.com/naturalis/timegraft/issues/19)). Point `--run` at the run's output folder (the one holding `genera/` and `subtrees/`), and run it where MAFFT is on the path, for instance in the workflow's conda environment:

```bash
python -m timegraft.rooting_diagnostics --run results/iberia --threads 8
```

Settings come from `config/config.yaml` unless other files are given with `--configfile`. If the run's sequences are unaligned and the marker says `align: none`, they are aligned with MAFFT, as the run must have done. The output goes to `diagnostics/rooting/per_genus.tsv` and `report.md` in the run folder. Use `--no-variants` to skip re-running the failed genera with other outgroups and a gamma-corrected distance, `--genera` to look at a few genera only, and `--random-pairs 20` to also test 20 random outgroup pairs from the sister genus per genus (this roughly doubles the run time).

## Known weaknesses in a list of genera

`timegraft.genera_check` ([#265](https://github.com/naturalis/timegraft/issues/265)) says which genera of a list are affected by two known weaknesses of the backbone, and puts the counts next to those for all genera of the build. It only reads a build that made its own backbone, and the Open Tree files that build used:

```bash
PYTHONPATH=src python -m timegraft.genera_check results/bold_coi_1 --genera genera.txt --otol resources/otol \
    --manifest manifest.json --out results/genera_check
```

The Open Tree files must have the checksums in the manifest of the build, and the manifest must be the `manifest.json` in the output folder of the build, or a copy of it: with files of another release the flags would differ, or vanish, without any sign of it. A build that already used `polytomies.taxonomy` or `graft_units` is refused. For a run without a manifest in its output folder, `--pins` takes the checksums of the three files as `sha256sum` writes them, together with `--context`. `inputs.tsv` and `settings.tsv` then say that these were given by hand.

| Flag in `genera.tsv` | Meaning |
| --- | --- |
| `on_polytomy` | The stem of the genus starts at a backbone node with more than two children, which the synthesis leaves unresolved, so it can be far too old ([#199](https://github.com/naturalis/timegraft/issues/199)). `siblings` counts the others at that node, and `would_group` names the taxon that `polytomies.taxonomy: all_ranks` would join the genus in, if any |
| `not_one_clade` | A published phylogeny in the synthesis puts the sampled species of the genus in different clades with other genera, and the build grafted it as one ([#151](https://github.com/naturalis/timegraft/issues/151)). `parts` says how many, by all sampled species. The next columns are of its grafted BINs only: `grafted_parts` over how many parts they are spread, `bins_elsewhere` how many are outside the part that has most of them, and `bins_unknown_part` how many have no species that the synthesis holds, so that their part is unknown |

`status` says what became of a genus that is not in the tree: `not_in_build`, `screened_out`, `not_in_backbone`, or the status in `provenance.tsv`. `inputs.tsv` has the checksums of everything that was read.

`summary.tsv` has the counts. Its second row says how many of the names in the list have grafted BINs at all; all other shares are of those genera and their grafted BINs. BINs that were placed on the finished tree are not counted, so none of these is a share of the whole tree, nor of the reads or the PD of a sample. Two rows combine the weaknesses:

- `exposed`: the stem starts at a polytomy, or the genus is not one clade. This is what [#265](https://github.com/naturalis/timegraft/issues/265) asks for.
- `candidates for Gate 1b`: the same, but of the polytomies only those where taxonomy would group the genus, so where the options of Gate 1b could change something. This is the share that the limits of the [preview criteria](../science/preview-criteria.md) apply to.

A flag is evidence of the weakness and not proof that an age is wrong, and a genus without one is not thereby right. The numbers that decide what follows from the counts are fixed in those criteria, before the tool is run on a case.

## Do patterns survive without the affected genera?

`timegraft.robustness` ([#265](https://github.com/naturalis/timegraft/issues/265)) carries out step 2 of the [preview criteria](../science/preview-criteria.md), which has the tests, limits and definitions. It needs the three files of a case (`CASE`), and what `sample_pd` made of them on all 100 replicates, with `--trees`:

```bash
export PYTHONPATH=src
python -m timegraft.sample_pd results/bold_coi_1 --manifest results/bold_coi_1/manifest.json \
    --asvs CASE/asvs.fasta --asv-table CASE/asv_table.tsv --trees --threads 8 --out DIVERSITY
# the genera of the samples, and which of them are affected
python -m timegraft.robustness genera CASE DIVERSITY results/bold_coi_1 --out genera_of_samples.txt
python -m timegraft.genera_check results/bold_coi_1 --genera genera_of_samples.txt --otol resources/otol \
    --manifest results/bold_coi_1/manifest.json --out CHECKED
# the tests
python -m timegraft.robustness test CASE DIVERSITY results/bold_coi_1 --genera-check CHECKED --out ROBUSTNESS
```

| File | Content |
| --- | --- |
| `outcome.tsv` | Per measure (MPD, Faith's PD, both UniFracs) every test with its `value`, `limit` and `result`, and a row `outcome`: `GO`, `conditional GO` or `NO-GO`. A robust test `does not count` if too little is left |
| `samples.tsv` | Per sample its ASVs and reads in the tree, the shares of affected ASVs, reads and PD, and whether each measure exists with all taxa (`before`) and without the affected genera (`after`) |
| `positions.tsv` | Per position the median shares, and the number of samples for each measure |
| `contrasts.tsv` | Per measure and replicate the contrast between below the farm and upstream, with all taxa and without the affected genera |
| `draws.tsv` | Every random removal per measure, with its correlation, or the reason why it did not count |
| `asv_table_all.tsv`, `asv_table_without.tsv` | The ASV table with the libraries of each sample pooled, with all ASVs and without those of the affected genera |
| `inputs.tsv` | The checksums of all files read |

Where the criteria ask for the results without the affected genera, measure both tables and compare them:

```bash
for t in all without; do
  python -m timegraft.sample_pd results/bold_coi_1 --manifest results/bold_coi_1/manifest.json \
      --asvs CASE/asvs.fasta --asv-table ROBUSTNESS/asv_table_$t.tsv --trees --modes --threads 8 --out DIVERSITY_$t
done
```

Compare the two on the same replicate (`replicates.tsv.gz`), not by whether their intervals overlap. This is not what `--modes` does: that leaves out what was placed by similarity, or flattens every genus, and keeps the affected genera.

Everything has to be of one build, the one of the `manifest.json` in its output folder. `sample_pd` and `genera_check` must both have been run with that manifest, the files of the build must be those that `genera_check` read, and its Open Tree files those of the manifest. The files in both folders must be those listed in their `outputs.tsv`, so results that either tool wrote before it made that file have to be made again. Anything else is refused.

Tips without any branch length between them and the root have no UniFrac and no share of PD. Such a value is not left out: what rests on it is undefined too, and a test on it is not passed. A measure with an undefined value for any eligible sample or pair, on any replicate, is a NO-GO, and `outcome.tsv` counts them. A tree with a missing, negative or infinite branch length is refused.

A case in which no ASV in the tree has a genus cannot be assessed, and both commands say so. If only some have none, they count as not affected, and a warning gives their number. Two samples may not end up with the same name when the libraries of a sample are pooled as `A+B`.

The exit status is 0 whatever the outcome is, and 2 if something is missing or does not fit. `--try-out` accepts any replicates and a run without a manifest, for made-up data, and the outcomes then say that they are none. With 3,000 ASVs in 36 samples a random removal takes about 2.5 seconds on 100 replicates, so the 200 take roughly ten minutes.
