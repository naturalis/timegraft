# Cost of a release (#150)

Measurement run: 23,143 units in 1,186 genera, 100 replicates, ML size limit 100 sequences, on 96 cores.
Wall time 0.97 h; peak memory 10014 MB.

## Per 10,000 units, at the run's mix of genus sizes

- job hours, point tree (no replicates): 3.9
  - genus subtrees: 3.8, of which by route:
    - k2p (34 genera, 6,730 units in the run): alignment 0.14, tree 0.00
    - ml (1,005 genera, 16,266 units in the run): alignment 0.84, tree 3.01
    - rest of the genus step (outgroups, rooting, dating, rebuilds): 0.40
  - other rules (screening, placement, backbone, graft): 0.1
- job hours, tree set (100 replicates): 0.3
- job hours, point tree and tree set: 4.3
- storage (GB): 0.24

## The largest genera of BOLD, timed directly

| Genus | Units | Alignment (h) | Tree (h) | Route | Peak memory (MB) | Status |
| --- | --- | --- | --- | --- | --- | --- |
| Scythris | 498 | 0.00 | 0.00 | k2p | 124 | done |
| Glyptapanteles | 989 | 0.00 | 0.00 | k2p | 188 | done |
| Pheidole | 2046 | 0.01 | 0.00 | k2p | 454 | done |
| Megaselia | 3457 | 0.02 | 0.03 | k2p | 1110 | done |

## A release of 592,662 units in 62,938 genera (bold_genus_sizes.tsv)

| ML size limit | Replicates | Job hours | Longest genus (h) | Days on the node | Fits the budget |
| --- | --- | --- | --- | --- | --- |
| 100 | 100 | 242 | 0.6 | 0.9 | yes |
| 50 | 100 | 201 | 0.6 | 0.9 | yes |
| 25 | 100 | 166 | 0.6 | 0.8 | yes |
| 0 | 100 | 106 | 0.6 | 0.8 | yes |
| 100 | 50 | 232 | 0.6 | 0.6 | yes |
| 50 | 50 | 192 | 0.6 | 0.6 | yes |
| 25 | 50 | 156 | 0.6 | 0.6 | yes |
| 0 | 50 | 96 | 0.6 | 0.6 | yes |

Longest steps at the frozen settings: treeset_diversity 11.7 h; place_units 5.9 h; genus subtrees 2.2 h.
Storage: about 14 GB, scaled from the run's bytes per unit.
**Gate 1, metric 5: passes under linear scaling only** at the frozen settings (0.9 days).
Not yet measured: how place_units, treeset_diversity grow with the number of units. Each runs as one job and takes a tenth or more of the predicted time, scaled here linearly; the scaling slice (run_slice.sh) measures their exponents.

Genus subtrees are predicted genus by genus from the fits. Every other rule is scaled linearly with the number of units, which is optimistic for the searches (screening, placement) whose cost grows faster. A rule run as one job is a step of its own, its wall time scaled; a rule run as many jobs spreads over the cores, or takes its longest job. The steps are added as if none overlapped. Job hours are summed wall times of jobs, not CPU hours: a job with several threads counts once.
