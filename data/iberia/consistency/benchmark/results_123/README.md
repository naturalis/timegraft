# Answers that date another node, without making ages depend on the sample (#123)

> **Superseded (21 December 2026).** These builds predate the TimeTree queries of #210 (PR #217), which change the answers every mode works from. They were repeated in [results_204](../results_204/README.md), where no mode met the preregistered criterion against `report`. The conclusion below that whole clades with bounds work best is withdrawn; nothing here should be relied on for a choice of default.

The node check of #108 records whether each TimeTree answer dates the intended backbone node (`timetree_node_check`). Rejecting the answers it calls `wider` or `narrower` made backbone ages depend on which genera a run samples, and failed 6f of the release gate, so `report` became the default and nothing is rejected. [#123](https://github.com/naturalis/timegraft/issues/123) asks for a use of the check whose effect does not switch on and off with the sample, and lists four options. This folder compares them on the Iberian backbone.

## What was added

`ages.node_check` gains two settings and four modes (`backbone_build._other_node_use`, `otol_static.CladeCheck`):

| Setting | Values |
| --- | --- |
| `mode` | `report` (default, unchanged), `reject` (as in #108), and new: `downweight` (option 2), `bound` (option 1), `attach` and `attach_bound` (option 4), `off` |
| `basis` | `run` (default: the genera of the run, as in #108) or `clade` (option 3: whole clades) |
| `tolerance` | 0.1: with `basis: clade`, the share of genera on one side but not the other above which an answer dates another node |
| `sigma_factor` | 3.0: with `mode: downweight` |

- **`bound`.** A `wider` answer dates an ancestor of the node, so it is an upper bound on the node's age; a `narrower` one dates a clade within it, so it is a lower bound. The ages are fitted and interpolated without the bounds; each bound the result breaks becomes a calibration at the bound (with the answer's sigma), and the ages are fitted again (at most `BOUND_ROUNDS`, 20; the clean Iberian build with clade bounds settles in 3). A bound that holds changes nothing. A bound is a one-sided soft constraint, so a bound in use can still be broken where other calibrations outweigh it, and one whose age moves to its own side is released again (both since the review of PR #204). On the clean Iberian builds the fit leaves 14 of the 33 bounds in use broken with `bound` (by a factor of at most 1.21) and 10 of the 30 with clade `bound` (at most 1.53), where other calibrations outweigh them; the build logs report it. Rebuilt with the release step and the fixes of that review on 17 December 2026, 5c and 5d are unchanged for every mode; a few bounds fewer are in use, and the 2a and 2b of `attach` now count its attached calibrations. `timetree_check_use` records `upper_bound` or `lower_bound`, with `:used` where it became a calibration (source `timetree_bound_fit`).
- **`downweight`.** The answer is kept, with its sigma multiplied by `sigma_factor`.
- **`attach`.** A named answer is moved to the backbone node that holds exactly the genera of the run within the taxon TimeTree reports, if that node has no answer of its own that is kept (source `timetree_attached_fit`; `calibration_from` names the node it came from). The rest is rejected (`attach`) or bounded (`attach_bound`). Only with `basis: run`, since it matches genera of the run.
- **`basis: clade`.** Instead of the genera of the run, both sides are whole clades. The backbone node stands for its node in the synthesis tree (the MRCA of its genera's anchors), with the genera of all tips below it. TimeTree's taxon stands for the OTT taxon with that NCBI id, with the genera of the synthesis below it in OTT. An answer is `narrower` where more than `tolerance` of the clade's genera are outside the taxon, and a named answer `wider` where more than `tolerance` of the taxon's genera are outside the clade (`timetree_clade_check`, with both shares). A clade that two runs share is the same synthesis node in both, so the outcome no longer depends on what else is sampled. An unnamed answer (a clade TimeTree made inside an NCBI polytomy) lies somewhere within the NCBI common ancestor of the ids it recognised. Only `narrower` can be told from that ancestor; it is otherwise `unchecked` and kept. Telling `wider` needs the probes of #108, which use genera of the run.

`node_ages.tsv` is format 9: it adds `timetree_check_use`, `calibration_from` and `timetree_clade_check`. With the default `report` (and with `reject`), every other column and `backbone.tre`, `crown_ages.tsv` and `genera.tsv` are byte-identical to `main` (checked on the clean Iberian build).

## Method

Every build is offline, from the units of the reference run of #77 (`iberia-reference.tar.gz`, with `filtered.tsv` rebuilt from the records) and the Iberian cache merged with the benchmark cache, on OTT 3.7.3 and synthesis 16.1. With `report`, the clean build is byte-identical to the reference run (`backbone.tre`, `node_ages.tsv`, `crown_ages.tsv`, `genera.tsv`). Per mode (`run_modes.sh`):

- the clean build;
- five builds with half the genera (`subsample.py`, seeds 1 to 5, as in the gate);
- five with every TimeTree age perturbed (`perturb_cache.py`, sigma 0.3, seeds 1 to 5; re-queries off, as in the gate).

`compare_modes.py` computes the metrics of the backbone part of the gate (version 3), each mode against its own clean build. 2a and 2b count only the answers a mode uses as calibrations, so modes that leave answers out are measured on fewer. It also measures the mechanism behind #123: of the clades a subsampled build shares with the clean one, those whose answer the mode's own check flags in one build only, and how far their ages move.

`report` reproduces the numbers of #108 exactly (5c 1.255, 5d 1.495), and so does `raw` with `off` (1.271, 1.604). `reject` does not: rebuilt here it gives 5c 1.329 and 5d 1.419, where `results_108/gate_reject/` has 1.391 and 1.535 (and `raw` with `reject` 1.360 and 1.463 against 1.437 and 1.564). The check outcomes of the clean build are the same as in #108 (118 rejected), and the code of the check has not changed since. The likeliest cause is that the subsampled `reject` builds of #108 ran online and some of their probe queries failed. Those answers are not in the benchmark cache, which holds the answers of the later `report` gate. Rebuilt offline, the numbers here are reproducible. Every mode below was built the same way.

## Result

`modes.tsv`:

| | `report` | `reject` | `downweight` | `bound` | `attach` | `attach_bound` | clade `reject` | clade `bound` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Calibrations | 387 | 328 | 387 | 356 | 333 | 356 | 331 | 356 |
| Answers flagged (of 454) | (118) | 118 | 118 | 118 | 118 | 118 | 69 | 69 |
| Bounds used, upper / lower | | | | 25 / 8 | | 21 / 7 | | 15 / 15 |
| Answers attached | | | | | 5 | 5 | | |
| 2a off by more than 1.5 | 4 | 3 | 6 | 3 | 3 | 3 | 2 | 3 |
| 2b weighted RMS | 0.354 | 0.225 | 0.237 | 0.261 | 0.223 | 0.261 | 0.293 | 0.315 |
| 5a noise, 90% quantile | 1.492 | 1.483 | 1.494 | 1.467 | 1.482 | 1.480 | 1.492 | 1.492 |
| 5b noise, share over 1.5 | 0.092 | 0.087 | 0.096 | 0.081 | 0.085 | 0.085 | 0.093 | 0.094 |
| **5c** half the genera, clades | **1.255** | 1.329 | 1.271 | 1.261 | 1.269 | 1.258 | 1.273 | **1.220** |
| **5d** half the genera, stems | **1.495** | 1.419 | 1.540 | 1.344 | 1.326 | 1.334 | 1.468 | **1.436** |
| Shared clades flagged in one build only (of 1,289) | 135 | 135 | 135 | 135 | 135 | 135 | 24 | 24 |
| Those, 90% quantile of the age factor | 1.204 | 1.701 | 1.275 | 1.512 | 1.587 | 1.483 | 2.041 | 1.611 |
| The others, 90% quantile | 1.064 | 1.129 | 1.082 | 1.107 | 1.111 | 1.084 | 1.095 | 1.089 |

The acceptance criterion of #123 is 5c at most 1.255 and 5d at most 1.495 (`report`), and 6f passing.

**Only `basis: clade` with `mode: bound` meets both.** 5c is 1.220 and 5d 1.436, with robustness to noise practically unchanged (5a 1.492, 5b 0.094 against 0.092) and 2b lower than `report` (0.315 against 0.354).

**Bounds help, but cannot fix a check that depends on the sample.** With `basis: run`, `bound` and `attach_bound` bring 5d down to 1.33 to 1.34, well below `report`. 5c stays at 1.258 to 1.261, just above it. The last rows show why. In 135 shared clades the check gives `wider` or `narrower` in one build and not in the other: when the genera outside a node are dropped, a wider answer looks like a match. A bound limits how far such a clade moves (90% quantile 1.51 against 1.70 when rejected), but where the check is blind the same answer is used as a point calibration. The detection itself switches, whatever is done with what it detects.

**Whole clades remove most of the switching.** With `basis: clade`, 24 of the 1,289 shared clades are flagged in one build only, against 135. The remaining switches come from TimeTree's answer itself changing with the picks, or from the NCBI ancestor of an unnamed answer changing with the ids recognised. They move far (1.61 with bounds), but they are few.

**Rejecting on whole clades is worse than bounding on them** (5c 1.273 against 1.220). A rejected answer is interpolated over a long gap whether or not its bound would have held. With bounds, 38 of the 69 flagged answers change nothing.

**`downweight` does little.** A factor 3 on sigma barely moves the fit where nothing else constrains the node, as for step 1 of #108. It is the least robust under subsampling (5d 1.540).

**`attach` finds little to attach**: 5 of the 45 flagged named answers, since the node that a named taxon matches usually has an answer of its own. The other 113 flagged answers are rejected (or bounded), so it behaves much like `reject` (or `bound`).

### The tolerance

`tolerance/modes.tsv`, clade `bound`:

| Tolerance | Flagged | Bounds used | 5c | 5d | Switching clades |
| --- | --- | --- | --- | --- | --- |
| 0.05 | 80 | 32 | 1.201 | 1.415 | 29 |
| 0.1 | 69 | 31 | 1.220 | 1.436 | 24 |
| 0.2 | 57 | 26 | 1.220 | 1.430 | 21 |

The result does not depend much on the tolerance. 0.1 was chosen before these runs, and is kept.

## What this does not show

- **6f has not been run.** It needs the genus stage carried through on the clean build and on two subsampled ones per mode (`downstream.py`; `pd_modes.py` computes 6f and 5f from them, on the same samples for every mode). On two cores this is about half an hour per run, several hours for two modes, and was stopped before it finished. #123 requires it before a mode becomes the default, as does the gate run that would follow.
- **Five subsamples per mode.** The differences in 5c between modes with `basis: run` (1.255 to 1.271) are within what five seeds can resolve. The difference of clade `bound` (1.220) is larger, and holds for every tolerance tried. More seeds need new TimeTree answers: the picks of a new subsample are not in the cache.
- **Whether the bounded or interpolated ages are right.** As in #108, the gate has no external truth for backbone ages; #24 and #158 have.
- **Hold-out (4a, 4b) and the downstream metrics** were not measured.
- **Unnamed answers that are wider.** With `basis: clade` they are kept (`unchecked`): their NCBI ancestor holds more than the node TimeTree dated, so only `narrower` can be told without probes. This is where most of the run check's flags came from (60 of 99 `wider`). Probing them with genera of the synthesis rather than of the run would make that sample-independent as well, at the cost of new TimeTree queries.
- **#118.** Matching TimeTree's own tree, once available, dates nodes by content and would make this check unnecessary for the nodes it covers.

## Files

| File | Contents |
| --- | --- |
| `run_modes.sh` | All builds of this comparison, offline; with `DOWN_MODES` also the downstream runs for 6f |
| `compare_modes.py` | The table above from the builds (`modes.tsv`), and the shared clades flagged in one build only (`switches.tsv`) |
| `pd_modes.py` | 6f and 5f per mode, on the same samples (version 3 of the gate); not yet run |
| `modes.tsv`, `switches.tsv` | The comparison of all modes |
| `tolerance/` | The same for clade `bound` with tolerance 0.05, 0.1 and 0.2 (no noise builds) |
