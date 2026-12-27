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

## Result

All checks passed. The one figure that stood out, a median replicate crown of 0.636 times the point crown, comes from unresolved backbone nodes ([#199](https://github.com/naturalis/timegraft/issues/199)). There the median replicate stem is 0.29 of the one in the point tree and the median crown 0.51; at resolved nodes these are 1.05 and 1.01. The replicates resolve such nodes at random, which shortens the stems. Take ages and PD from the replicates, not from the point tree.

## Flagged classes and what is behind them

By G2.4, against the Iberian tree set, 17 of the 22 classes with at least 1,000 units are flagged. The verdicts follow from the two `quality_classes.tsv` files here. The causes below are read from the counts per class; no single genus or node was inspected.

| Flag | Classes | Behind it |
| --- | --- | --- |
| `genera_flagged` | Aves, Bivalvia, Branchiopoda, Clitellata, Copepoda, Eurotatoria, Malacostraca, Polychaeta, Teleostei | 1 to 9 genera per class. All but Aves and Eurotatoria are compared with an Iberian rate of zero, so that one genus is enough |
| `crowns_demoted` | Amphibia, Branchiopoda, Chilopoda, Chromadorea, Gymnolaemata, Ophiuroidea, Polychaeta, Reptilia | 1 to 6 crowns per class |
| `timetree_flagged`, land vertebrates | Amphibia, Aves, Mammalia, Reptilia | 976 flags. TimeTree dates far more of these classes than of others, so there is more to flag per BIN. Per 100 ages taken from TimeTree they have 18 to 33 flags, fewer than the 36 of the whole build |
| `timetree_flagged`, other classes | Branchiopoda, Chromadorea, Gymnolaemata, Hydrozoa, Ophiuroidea, Polychaeta | 1 to 13 flags per class |
| `units_set_aside` | Hydrozoa, Ophiuroidea | 101 and 102 units, 9.7% and 9.1% of those with a genus, against 6.9% in the whole build. The Iberian rates rest on 4 and 3 units |

**What the rule does not show.** G2.4 counts flags per unit of a class, and more than half of the units have no genus. Counted per 100 ages taken from TimeTree (backbone nodes, also through enclosing taxa, and genus crowns), the whole build has 36 `timetree_flagged` against 20 in the Iberian run, and Insecta, which G2.4 does not flag, has 44. So more of TimeTree's ages than in the Iberian run belong to another node or do not fit the others. These figures are approximate, since a flagged answer that was not used is in the numerator only.
