# BOLD COI build 1 (#152)

The first full BOLD COI build: the research preview of [milestone 1](https://github.com/naturalis/timegraft/milestone/1), built from the tag [`gate-1`](https://github.com/naturalis/timegraft/releases/tag/gate-1) at the settings Gate 1 froze. It gives the point tree, the placements and a tree set of 100 replicates with every source of uncertainty on (kept as its parts: replicate backbones and genus tables, from which any replicate tree is assembled on demand), and two records next to them: every genus built or listed with the reason it was not (`genera.tsv`), and the provenance manifest (`manifest.json`).

## What runs

- **Code:** the build commit is `gate-1` plus only this folder. `run_build.sh` refuses any other: a commit that does not descend from the tag, a file changed outside `data/builds/bold-coi-1/` since the tag, or a modified tracked file. Changes that reached `main` after the tag (such as #240) are not in the build.
- **Records:** the BOLD public data package of 30 October 2026 (`BOLD_Public.30-Oct-2026.parquet`), cut with `timegraft.bcdm` to COI-5P with at most ten records per BIN, the longest unambiguous ones (#210), as the Iberian records Gate 1 judged were cut. No taxon or country filter. Genera outside Metazoa, the backbone's context, are listed in `genera.tsv` with their reason.
- **Settings:** `config/config.yaml`, then `config/iberia.yaml` (the settings Gate 1 judged: rooting, codon alignment, the built backbone from OToL 16.1, OTT 3.7.3, TimeTree and COL26.10 XR, literature crown ages), then [`bold.yaml`](bold.yaml), which changes only the records, the output folder, 96 shards and the tree set (R = 100, seed 1, every source on, one IQ-TREE thread per genus). Nothing else differs from what Gate 1 judged.
- **Calibration cache:** the TimeTree and ChecklistBank cache given as `CACHE` is copied to `resources/api_cache.json`; genera it lacks are asked online, a few at a time, and added to that copy. The manifest records the cache at the start and at the end (entries, checksum). A ChecklistBank or TimeTree outage stops the build (an error answer is never cached); it is then carried on with `RESUME=1`.
- **BINs without a genus** (Rutger's choice, 25 December 2026: as frozen). The preflight of 25 December found 24,641,657 records in the package; 5,070,828 are kept, in 1,319,832 BINs: 566,871 with a genus and 752,961 without. Under the frozen `place_unassigned_units: true`, a BIN without a genus is placed next to its nearest unit when at least 80% identical (3,858 of a random 4,000 had such a match), so the point tree `timegraft.tre` may reach about 1.3 million tips, over half without a genus. `grafted.tre` is the tree of the genera only, and the 100 replicate trees hold the genera only (placement comes after grafting). The cost estimate of #150 counted the BINs with a genus only; the placement search adds about 3.3 hours (extrapolated from the sample), and attaching the tips more, not measured.
- **The cache** is the one the Gate 1 tree sets started from (277,597 entries, sha256 `a5a045c2…b556`). The newer cache of metric 1 (147,569 entries) holds 3,743 answers this one lacks and differs on 1,905 shared ones; it is not used, so the build's ages come from the same answers Gate 1 judged, plus what is asked anew. Of the 62,340 genera of the records, 40,359 have no Catalogue of Life answer in the cache yet, so the first-time queries may take more than a day.
- **Not in the build:** the diversity of samples (#65) and the quality report (#153), which read the build's outputs.

## Files

| File | What it is |
| --- | --- |
| `run_build.sh` | the launcher, fail closed: `toy` (every step on the toy data) or `bold`; `DRYRUN=1` stops after `snakemake -n`; `RESUME=1` carries on an interrupted build, after checking it is the same build |
| `bold.yaml`, `toy.yaml` | the overlays of the two modes |
| `build_state.py` | the state of a build across attempts: its identity, the records' checksum and their checked sort, the starting cache, the attempt log |
| `genera_report.py` | every genus of the records, built or with the step whose evidence explains it (no unit, screened out, not in the backbone, or its status in `provenance.tsv`); exits 1 if any genus is unaccounted for, 2 if a table it needs is missing or malformed |
| `manifest.py` | the provenance manifest: commit and tag, input versions and checksums, calibration sources (cache at start and end, with snapshots), the effective configuration and the seeds, every attempt with its run time and memory, the cost of assembling one replicate |
| `test_build.py` | 17 tests of the three scripts: `python -m pytest -q data/builds/bold-coi-1/test_build.py` (not under `tests/`, so CI does not run them: they are part of the preflight below) |
| `test_launcher.sh` | the launcher end to end on the toy data, in fresh worktrees: a complete build, an interrupted one resumed (two attempts in the manifest), resume refused after the package or the records changed or without a first attempt, an interrupted ingest redone, and the refusals of a fresh start |

**The state folder**, `results/bold_coi_1.build/`, next to the output and kept across attempts: `identity.json` (commit, tag commit, package, source cache, OToL files and overlays, each with its SHA-256), `records.json` (the checksum of the complete record table, which is cut from the package, checked and sorted as logical records (`build_state.py sort-records`: the converter's header, ten fields per record, exactly as many records as the ingest's `kept` count; then sorted bytewise by their fields and written in the converter's own dialect), written to `records.tsv.partial` and renamed only once both have finished; the ingest alone gives the same records in a different order on each run, which the sort removes), `cache_start.json.gz` (the cache the build started from), `attempts.jsonl` (each attempt's start and end, its `WORK`, the cache entries at each, its exit status, wall time and peak memory) `assemble_001.json` (the time and memory of assembling replicate 001, kept by any later attempt that finds the tree) and, at the end, `cache_end.json.gz`. The three OToL files (synthesis tree, taxonomy, annotations) must be in place and non-empty when the identity is recorded, so that no download changes them between attempts; a starting-cache snapshot broken off by an interruption is recreated from the pinned source cache on the next attempt. A resume recomputes the identity and the records' checksum and refuses any difference.

**`WORK`** (one per attempt) holds `status.tsv` (exit status of every step), one log per step, `tools.txt`, `conda_env.txt`, `run.json` (from `monitor.py`), `assemble_001.json` (when it assembled replicate 001), `genera.tsv`, `genera.txt` and `manifest.json`; the last three are copied into the output folder.

**Replicate trees are assembled on demand.** `assemble_replicate` reads every genus table of the tree set for each tree it makes, so asking for all 100 in the build would read the tree set 100 times, with up to 96 whole trees in memory at once; Gate 1's cost (metric 5) did not measure that. The build therefore keeps the tree set as its parts, assembles replicate 001 alone at the end and records its time and memory in the manifest. In the #150 slice (176,150 units, 20 replicates) one assembly took at most 10 s and 345 MB; scaled to this build, roughly 3 minutes and 1.1 GB per tree, not yet measured at this size. With replicate 001's figures in hand, the other trees are made as they are needed (#163), or in bounded batches (`snakemake --cores 8 ... results/bold_coi_1/replicates/trees/NNN.tre`).

## Running it on srv-0002

Every step, in order. Each uses its own `WORK` folder, which must not exist yet.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s bold1            # or, if it exists: tmux attach -t bold1
conda activate timegraft
cd ~/timegraft
git fetch origin bold-coi-1 && git fetch origin tag gate-1
git worktree add --detach ~/data/bold1/repo2 origin/bold-coi-1
cd ~/data/bold1/repo2
git log -1 --oneline         # the head of bold-coi-1

# 1. the tests of the scripts and of the launcher (a few minutes; SCRATCH must not exist)
python -m pytest -q data/builds/bold-coi-1/test_build.py
bash data/builds/bold-coi-1/test_launcher.sh ~/data/bold1/launcher_tests

# 2. the preflight: the identity recorded, the records cut from the package, the cache checked against its
#    checksum and copied, the OToL files linked, and a dry run
DRYRUN=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_pre2 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/timegraft/resources/api_cache.json ~/timegraft/resources/otol \
    a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556

# 3. the build: RESUME=1 checks the identity and records of step 2 and carries on from there
RESUME=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_1 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/timegraft/resources/api_cache.json ~/timegraft/resources/otol \
    a5a045c2b061fc58ec26464706c56fa3a3acd3726ca5dd8d7f0132c43c35b556
```

Detach with Ctrl-b then d; re-attach with `tmux attach -t bold1`. If the build stops (an outage, say), start it again with `RESUME=1` and a new `WORK` (`~/data/bold1/work_2`, and so on); Snakemake carries on where it stopped. The outputs are in `~/data/bold1/repo2/results/bold_coi_1/`, its state in `~/data/bold1/repo2/results/bold_coi_1.build/`.

## Expected cost

From #150 (`data/gates/gate-1/REPORT.md`, metric 5): about 0.4 days on the node for a release of about 600,000 BINs with a genus, plus the placement of the BINs without one (above), plus about a day of first-time TimeTree and ChecklistBank queries for genera the cache lacks. Both are estimates: no build of this size has run yet, and #152 asks for the run time and resources to be recorded, which `run.json` and the manifest do.
