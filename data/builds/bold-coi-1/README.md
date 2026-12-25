# BOLD COI build 1 (#152)

The first full BOLD COI build: the research preview of [milestone 1](https://github.com/naturalis/timegraft/milestone/1), built from the tag [`gate-1`](https://github.com/naturalis/timegraft/releases/tag/gate-1) at the settings Gate 1 froze. It gives the point tree, the placements and a tree set of 100 replicates with every source of uncertainty on, and two records next to them: every genus built or listed with the reason it was not (`genera.tsv`), and the provenance manifest (`manifest.json`).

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
| `run_build.sh` | the launcher, fail closed: `toy` (every step on the toy data) or `bold`; `DRYRUN=1` stops after `snakemake -n`; `RESUME=1` carries on an interrupted build |
| `bold.yaml`, `toy.yaml` | the overlays of the two modes |
| `genera_report.py` | every genus of the records, built or with the step that explains it (no unit, screened out, not in the backbone, or its status in `provenance.tsv`); exits 1 if any genus is unaccounted for |
| `manifest.py` | the provenance manifest: commit and tag, input versions and checksums, calibration sources, the effective configuration and the seeds, run time and peak memory |
| `test_build.py` | tests of the two scripts (`python -m pytest -q data/builds/bold-coi-1/test_build.py`) |

What `WORK` holds: `status.tsv` (exit status of every step), one log per step, `inputs.tsv`, `start_cache.json`, `tools.txt`, `conda_env.txt`, `run.json` (wall time and peak memory, from `monitor.py`), `genera.tsv`, `genera.txt` (counts per reason) and `manifest.json`. The last two are copied into the output folder.

## Running it on srv-0002

Every step, in order. Each uses its own `WORK` folder, which must not exist yet.

```bash
ssh rutger.vos@srv-0002.hosts.naturalis.io
tmux new -s bold1            # or, if it exists: tmux attach -t bold1
conda activate timegraft
cd ~/timegraft
git fetch origin bold-coi-1 && git fetch origin tag gate-1
git worktree add ~/data/bold1/repo origin/bold-coi-1
cd ~/data/bold1/repo
git log -1 --oneline         # the head of bold-coi-1

# 1. tests of the two scripts, then the toy run (a minute)
python -m pytest -q data/builds/bold-coi-1/test_build.py
bash data/builds/bold-coi-1/run_build.sh toy ~/data/bold1/work_toy 8

# 2. the preflight: the records cut from the package, the cache copied, the OToL files linked, and a dry run
DRYRUN=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_pre 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/timegraft/resources/api_cache.json ~/timegraft/resources/otol

# 3. the build (RESUME=1 keeps the records and the cache of step 2; Snakemake starts from the beginning)
RESUME=1 bash data/builds/bold-coi-1/run_build.sh bold ~/data/bold1/work_1 96 \
    ~/data/BOLD_Public.30-Oct-2026.parquet ~/timegraft/resources/api_cache.json ~/timegraft/resources/otol
```

Detach with Ctrl-b then d; re-attach with `tmux attach -t bold1`. If the build stops (an outage, say), start it again with `RESUME=1` and a new `WORK` (`~/data/bold1/work_2`, and so on); Snakemake carries on where it stopped. The outputs are in `~/data/bold1/repo/results/bold_coi_1/`.

## Expected cost

From #150 (`data/gates/gate-1/REPORT.md`, metric 5): about 0.4 days on the node for a release of about 600,000 BINs with a genus, plus the placement of the BINs without one (above), plus about a day of first-time TimeTree and ChecklistBank queries for genera the cache lacks. Both are estimates: no build of this size has run yet, and #152 asks for the run time and resources to be recorded, which `run.json` and the manifest do.
