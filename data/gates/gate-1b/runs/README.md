# Scripts of Gate 1b

The known-answer tests of rule 5 of [`GATE.md`](../GATE.md). They run on the output folder of arm A0 and build backbones only, with the workflow's own scripts, so no genus tree is built.

| File | What it does |
| --- | --- |
| `run_known.py` | runs either test, in the three stages below |
| `collapse.py` | #199: takes a random fifth of the supported backbone nodes out of the synthesis, per seed |
| `score_known_199.py` | #199: compares the backbones with the uncollapsed one, per value of the option |
| `known_151.py` | #151: gives pairs of genera one neutral name, divides them with the workflow's script and counts what is recovered |

## The three stages

Collecting answers and judging are separate, so that nothing built with a changing cache is ever scored.

```bash
cd data/gates/gate-1b/runs
# 1. draw the cases, from a clean checkout; no network, nothing is built
python run_known.py 199 prepare --a0 A0 --otol OTOL --work ~/known_199
python run_known.py 151 prepare --a0 A0 --otol OTOL --work ~/known_151

# 2. collect what the cache lacks: with network access, one backbone at a time, no scores
python run_known.py 199 collect --work ~/known_199 --cache start_cache.json
python run_known.py 151 collect --work ~/known_151 --cache ~/known_199/locked_cache.json
```

The second collection starts from the answers of the first, so no question is asked twice. The arms of the gate add theirs in the same way. `collect` stops if an answer was replaced, and `collected.json` records from which cache it started and what it made of it.

Then the cases and the final cache are pinned, in a commit:

```bash
# 3. in data/gates/gate-1b
mkdir -p pinned
cp ~/known_199/cohort.json pinned/known_199.json
cp ~/known_151/cohort.json pinned/known_151.json
# the errors and dropped genera of the release gate, from the run of arm A0 that collected answers (rule 3)
python ../../iberia/consistency/benchmark/provenance.py cohort BENCH_A0/exp pinned/release_gate.json
sha256sum locked_cache.json > pinned/cache.sha256   # the cache with the answers of all arms and tests
```

```bash
# 4. judge: from the locked cache only, a missing answer stops it
python run_known.py 199 judge --work ~/known_199 --cache locked_cache.json --start start_cache.json --jobs 4
python run_known.py 151 judge --work ~/known_151 --cache locked_cache.json --start start_cache.json --jobs 4
```

`judge` refuses to start if a case, an input, the cache or the code is not what was pinned. `start_cache.json` is the cache the Gate 1 tree sets started from. Its checksum is in `GATE.md`, and the locked cache has to hold all its answers unchanged. `judge` builds everything in `WORK/judged` and never looks at `WORK/collect`. Every backbone there has a `provenance.json` with the checksums of what it was made from and of its own files, and one that does not fit is built again. The verdict is in `known_199.json` and `known_151.json`, the figures per seed in the tables next to it. A verdict of an earlier call is removed first.

If the code changes after the cases were drawn, draw them again in a new folder. The same code and inputs give the same cases, so only the pinned file has to be renewed.

The release gate of rule 3 has the same two stages, in [the benchmark folder](../../../iberia/consistency/benchmark/README.md#an-arm-of-gate-1b).

`prepare --trial` allows fewer seeds and other settings, to try the scripts. Its verdict says so and is never a pass.
