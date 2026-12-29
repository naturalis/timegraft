# BOLD COI build 1 (#152)

The first full BOLD COI build: the research preview of [milestone 1](https://github.com/naturalis/timegraft/milestone/1), built from the tag [`gate-1`](https://github.com/naturalis/timegraft/releases/tag/gate-1) at the settings Gate 1 froze. It gives the point tree, the placements and a tree set of 100 replicates with every source of uncertainty on (kept as its parts: replicate backbones and genus tables, from which any replicate tree is assembled on demand), and two records next to them: every genus built or listed with the reason it was not (`genera.tsv`), and the provenance manifest (`manifest.json`).

## What runs

- **Code:** the build commit is `gate-1` plus only this folder. `run_build.sh` refuses any other: a commit that does not descend from the tag, a file changed outside `data/builds/bold-coi-1/` since the tag, or a modified tracked file. Changes that reached `main` after the tag (such as #240) are not in the build.
- **Records:** the BOLD public data package of 30 October 2026 (`BOLD_Public.30-Oct-2026.parquet`), cut with `timegraft.bcdm` to COI-5P records of the 28 animal phyla in [`animal_phyla.txt`](animal_phyla.txt), with at most ten records per BIN, the longest unambiguous ones (#210), as the Iberian records Gate 1 judged were cut (those were chosen from animal phyla too). No country filter. Records whose sequence holds a letter that is not a nucleotide code are then left out and listed in `dropped_records.tsv` of the state folder (always written; only its header when none is left out).
- **Why animals only** (first attempt, 25 and 26 December 2026). Without a phylum filter, 60 genera with 501 BINs that BOLD lists as kingdom Protista (red and brown algae, diatoms, water moulds, ciliates, Apicomplexa) reached the backbone, whose context is Metazoa: 7 of them, *Plasmodium* and *Tetrahymena* among them, on the root, giving the tree a root of 1,455 Ma, and most of the rest under animal homonyms (the red alga *Corallina*, the diatom *Nitzschia*). An earlier version of this README said such genera would be left out; they were not. BOLD's own `kingdom` column splits the package's 43 phyla into 28 Animalia and 15 Protista, with no other value and no empty phylum; `timegraft.bcdm` filters by phylum, so the 28 are kept by name (a list of what to keep, so a new protist group in a later package cannot slip in). Of the 1,319,840 BINs with COI-5P records, 1,313,775 are animal; 11 BINs hold records of both kingdoms and keep their animal records only.
- **Not nucleotides.** The first attempt stopped on 3 records whose sequence holds the letter `I` (`BIFG009-14`, `BIFG010-14` in `BOLD:AAJ1694`; `SUN102-18` in `BOLD:ACC0741`), which MAFFT refuses; 11 of the 96 genus shards failed on them, as one of the BINs is also an outgroup. Every other letter in the records is a DNA code (IUPAC, or a gap). Both BINs keep other records.
- **Settings:** `config/config.yaml`, then `config/iberia.yaml` (the settings Gate 1 judged: rooting, codon alignment, the built backbone from OToL 16.1, OTT 3.7.3, TimeTree and COL26.10 XR, literature crown ages), then [`bold.yaml`](bold.yaml), which changes only the records, the output folder, 96 shards and the tree set (R = 100, seed 1, every source on, one IQ-TREE thread per genus). Nothing else differs from what Gate 1 judged.
- **Calibration cache:** the TimeTree and ChecklistBank cache given as `CACHE` is copied to `resources/api_cache.json`; genera it lacks are asked online, a few at a time, and added to that copy. The manifest records the cache at the start and at the end (entries, checksum). A ChecklistBank or TimeTree outage stops the build (an error answer is never cached); it is then carried on with `RESUME=1`.
- **BINs without a genus** (Rutger's choice, 25 December 2026: as frozen). The preflight of 25 December found 24,641,657 records in the package; 5,070,828 are kept, in 1,319,832 BINs: 566,871 with a genus and 752,961 without. Under the frozen `place_unassigned_units: true`, a BIN without a genus is placed next to its nearest unit when at least 80% identical (3,858 of a random 4,000 had such a match), so the point tree `timegraft.tre` may reach about 1.3 million tips, over half without a genus. `grafted.tre` is the tree of the genera only, and the 100 replicate trees hold the genera only (placement comes after grafting). The cost estimate of #150 counted the BINs with a genus only; the placement search adds about 3.3 hours (extrapolated from the sample), and attaching the tips more, not measured.
- **The cache.** The first attempt started from the cache the Gate 1 tree sets started from (277,597 entries, sha256 `a5a045c2…b556`) and added 379,840 answers in its backbone step (Catalogue of Life and TimeTree), kept on srv-0002 as `~/data/bold1/cache_after_backbone.json.gz` (657,437 entries; unpacked sha256 `bb68f3b1…d946`). The rebuild starts from that cache, so its ages come from the same answers Gate 1 judged plus those the first attempt asked, and only genera new to it are asked again. The manifest records the source cache and both snapshots.
- **Not in the build:** the diversity of samples (#65) and the quality report (#153), which read the build's outputs.

## Files

| File | What it is |
| --- | --- |
| `run_build.sh` | the launcher, fail closed: `toy` (every step on the toy data) or `bold`; `DRYRUN=1` stops after `snakemake -n`; `RESUME=1` carries on an interrupted build, after checking it is the same build |
| `bold.yaml`, `toy.yaml` | the overlays of the two modes |
| `animal_phyla.txt` | the 28 phyla BOLD lists as kingdom Animalia in the package of 30 October 2026, the only ones the build keeps |
| `build_state.py` | the state of a build across attempts: its identity, the records' checksum and their checked sort, the starting cache, the attempt log |
| `genera_report.py` | every genus of the records, built or with the step whose evidence explains it (no unit, screened out, not in the backbone, or its status in `provenance.tsv`); exits 1 if any genus is unaccounted for, 2 if a table it needs is missing or malformed |
| `manifest.py` | the provenance manifest: commit and tag, input versions and checksums, calibration sources (cache at start and end, with snapshots), the effective configuration and the seeds, every attempt with its run time and memory, the cost of assembling one replicate |
| `test_build.py` | 20 tests of the three scripts: `python -m pytest -q data/builds/bold-coi-1/test_build.py` (not under `tests/`, so CI does not run them: they are part of the preflight below) |
| `guide_trial.py` | after the build: runs every command of the [guide](../../../docs/technical/preview-guide.md) on it, as the guide has them, with made-up samples (#265) |
| `test_guide_trial.py` | its checks refuse incomplete results: 29 tests on made-up tables, also not in CI |
| `test_launcher.sh` | the launcher end to end on the toy data, in fresh worktrees: a complete build, an interrupted one resumed (two attempts in the manifest), resume refused after the package or the records changed or without a first attempt, an interrupted ingest redone, and the refusals of a fresh start |

**The state folder**, `results/bold_coi_1.build/`, next to the output and kept across attempts: `identity.json` (commit, tag commit, package, source cache, OToL files and overlays, each with its SHA-256), `records.json` (the checksums of the complete record table and of `dropped_records.tsv`, with the ingest's `kept` count, the records retained and the records left out, which must add up to it; a resume refuses a missing or changed list as it refuses changed records, and the manifest refuses to list any but the pinned one. The record table, which is cut from the package, checked and sorted as logical records (`build_state.py sort-records`: the converter's header, ten fields per record, exactly as many records as the ingest's `kept` count; then sorted bytewise by their fields and written in the converter's own dialect), written to `records.tsv.partial` and renamed only once both have finished; the ingest alone gives the same records in a different order on each run, which the sort removes), `cache_start.json.gz` (the cache the build started from), `attempts.jsonl` (each attempt's start and end, its `WORK`, the cache entries at each, its exit status, wall time and peak memory) `assemble_001.json` (the time and memory of assembling replicate 001, kept by any later attempt that finds the tree) and, at the end, `cache_end.json.gz`. The three OToL files (synthesis tree, taxonomy, annotations) must be in place and non-empty when the identity is recorded, so that no download changes them between attempts; a starting-cache snapshot broken off by an interruption is recreated from the pinned source cache on the next attempt. A resume recomputes the identity and the records' checksum and refuses any difference.

**`WORK`** (one per attempt) holds `status.tsv` (exit status of every step), one log per step, `tools.txt`, `conda_env.txt`, `run.json` (from `monitor.py`), `assemble_001.json` (when it assembled replicate 001), `genera.tsv`, `genera.txt` and `manifest.json`; the last three are copied into the output folder.

**Replicate trees are assembled on demand.** `assemble_replicate` reads every genus table of the tree set for each tree it makes, so asking for all 100 in the build would read the tree set 100 times, with up to 96 whole trees in memory at once; Gate 1's cost (metric 5) did not measure that. The build therefore keeps the tree set as its parts, assembles replicate 001 alone at the end and records its time and memory in the manifest. In the #150 slice (176,150 units, 20 replicates) one assembly took at most 10 s and 345 MB; scaled to this build, roughly 3 minutes and 1.1 GB per tree, not yet measured at this size. With replicate 001's figures in hand, the other trees are made as they are needed (#163), or in bounded batches (`snakemake --cores 8 ... results/bold_coi_1/replicates/trees/NNN.tre`).

## Running it on srv-0002

Every step, in order. Each uses its own `WORK` folder, which must not exist yet.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s bold1            # or, if it exists: tmux attach -t bold1
conda activate timegraft
cd ~/timegraft
git fetch origin main && git fetch origin tag gate-1
B=<build commit>   # the head commit of the PR that last changed this folder, as briefed; not main
git worktree add --detach ~/data/bold1/repo7 "$B"
cd ~/data/bold1/repo7
git log -1 --oneline
gunzip -c ~/data/bold1/cache_after_backbone.json.gz > ~/data/bold1/cache_after_backbone.json
sha256sum ~/data/bold1/cache_after_backbone.json   # bb68f3b180d0b24e03540f4fe48520cb746f174452ada377305322c7f7d4d946

# 1. the tests of the scripts and of the launcher (a few minutes; SCRATCH must not exist)
python -m pytest -q data/builds/bold-coi-1/test_build.py
bash data/builds/bold-coi-1/test_launcher.sh ~/data/bold1/launcher_tests7

# 2. the preflight: the identity recorded, the records cut from the package, the cache checked against its
#    checksum and copied, the OToL files linked, and a dry run
DRYRUN=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_pre7 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/data/bold1/cache_after_backbone.json ~/timegraft/resources/otol \
    bb68f3b180d0b24e03540f4fe48520cb746f174452ada377305322c7f7d4d946

# 3. the build: RESUME=1 checks the identity and records of step 2 and carries on from there
RESUME=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_7 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/data/bold1/cache_after_backbone.json ~/timegraft/resources/otol \
    bb68f3b180d0b24e03540f4fe48520cb746f174452ada377305322c7f7d4d946
```

Detach with Ctrl-b then d; re-attach with `tmux attach -t bold1`. If the build stops (an outage, say), start it again with `RESUME=1` and a new `WORK` (`~/data/bold1/work_8`, and so on); Snakemake carries on where it stopped. If it was killed or the node restarted, Snakemake's lock is left behind and the resume stops with "Directory cannot be locked": check that no Snakemake of the build still runs (`pgrep -af snakemake`), then in the worktree `snakemake --unlock --cores 1 --configfile config/config.yaml config/iberia.yaml data/builds/bold-coi-1/bold.yaml`, then resume. The backbone step keeps the TimeTree answers it gathers in memory and writes them to the cache only when it ends, so do not stop the build or restart the node during that step. The outputs are in `~/data/bold1/repo7/results/bold_coi_1/`, its state in `~/data/bold1/repo7/results/bold_coi_1.build/`.

## The build of 26 and 27 December 2026

Run on srv-0002 from commit `bcbb78e` (PR 264), worktree `~/data/bold1/repo7`, in two attempts; the outputs and the measured cost are on #152.

- **Attempt 1** (`work_7`, 26 Dec 21:51 UTC) stopped at the graft (27 Dec 04:29 UTC), after all 96 shards: the genus tree of *Megaselia* (3,345 BINs) is a 184,296-character field, over the default field limit of Python's csv module (131,072), which `timegraft.seqio.read_tsv` kept (fixed on main in PR 273, after the build).
- **Attempt 2** (`work_8`, from 08:15 UTC) resumed at the same commit with the limit raised from outside the code, by Rutger's choice: `PYTHONPATH=~/data/bold1/graftprobe/csvlimit`, a folder holding only `sitecustomize.py` (181 bytes, sha256 `9292d2232fe9b582720d04f85fa415db03b57b779b65f5084a367dfe61cf79b3`), which every Python process of the build imports at start:

  ```python
  # Raise Python's CSV field limit: a genus tree of >131,072 characters (Megaselia) does not fit the default (srv-0002, 27 Dec 2026)
  import csv, sys
  csv.field_size_limit(sys.maxsize)
  ```

  It changes no code and no result, only the size of field the csv module accepts; the manifest does not see it, so it is recorded here and on #152. The build ended at 11:36 UTC with exit status 0.

A rebuild from this folder at this commit needs the same `PYTHONPATH`.

## Expected cost

From #150 (`data/gates/gate-1/REPORT.md`, metric 5): about 0.4 days on the node for a release of about 600,000 BINs with a genus, plus the placement of the BINs without one (above), plus about a day of first-time TimeTree and ChecklistBank queries for genera the cache lacks. Both are estimates: no build of this size has run yet, and #152 asks for the run time and resources to be recorded, which `run.json` and the manifest do.
