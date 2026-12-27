# Acceptance and quality checks of build 1

Checks of the first full BOLD COI build (#152, #153, #265), run on 27 December 2026 on srv-0002 at commit `fc8807d` (branch `issue-265-deep-trees`). They only read the build.

- **Build:** `~/data/bold1/repo7/results/bold_coi_1`, manifest sha256 `1d5486173a20e39a69981bc19994049da88f4e80b110a15b43900f088fbe5b39`.
- **Iberian baseline:** Gate 1 tree set a, `~/data/gate1/run4/results/gate1_treeset_a`, records sha256 `3f959b6825346dd360ead0e4679dee4b0b24580cfe1414481d6fe3d67f1b6674`.

| Files | Run | Exit code | Wall time | Peak memory |
| --- | --- | --- | --- | --- |
| `checks.tsv` | acceptance | 0 | 15 min 18 s | 4.6 GB |
| `quality/` | quality, BOLD | 0 | 5 min 45 s | 1.2 GB |
| `quality_iberia/` | quality, Iberia | 0 | 11 s | 48 MB |
| `run_files.json` | checksums of the run's files | 0 | 2 s | not measured |

The commands, in the environment `timegraft`, from the root of the worktree:

```bash
export PYTHONPATH=src
B=~/data/bold1/repo7/results/bold_coi_1
RECORDS=~/data/bold1/repo7/resources/bold/records.tsv
G=~/data/gate1/run4
O=~/data/accept265
nice python -m timegraft.acceptance $B --manifest $B/manifest.json --replicates 1,50,100 --out $O/checks.tsv
nice python -m timegraft.quality $RECORDS $B --manifest $B/manifest.json --genera-report $B/genera.tsv --out $O/quality
nice python -m timegraft.quality $G/resources/iberia/records.tsv $G/results/gate1_treeset_a --replicates 100 --out $O/quality_iberia
python data/validation/scripts/run_files.py $B $B/manifest.json > $O/run_files.json
```

`quality/` was made without `--baseline`, so it judges no class by its flag rates (G2.4). The per-unit tables (`quality_units.tsv.gz`) stay on the node.
