# Scripts of Gate 1b

The known-answer tests of rule 5 of [`GATE.md`](../GATE.md). They run on the output folder of arm A0 and build backbones only, with the workflow's own scripts, so no genus tree is built. Nothing is to be run before `GATE.md` is merged.

| File | What it does |
| --- | --- |
| `collapse.py` | #199: takes a random fifth of the supported backbone nodes out of the synthesis, per seed |
| `run_known_199.sh` | builds the backbone from each of those, without the option and with each value |
| `score_known_199.py` | compares them with the backbone of A0; `known_199.tsv` has the verdict per value |
| `known_151.py` | #151: gives pairs of genera one neutral name (`make`), divides them with the workflow's script (`split`) and counts what is recovered (`score`); `known_151.json` has the verdict |
| `run_known_151.sh` | runs all steps of that test |

A first run with `ONLINE=1` asks TimeTree what the pinned cache does not hold. The answers are added to it with `data/iberia/consistency/benchmark/merge_caches.py`, and the judged run is made from the locked result, without network access.
