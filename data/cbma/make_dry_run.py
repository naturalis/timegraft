"""Made-up samples for the dry run of the CBMA case study (#185): ``python make_dry_run.py FOLDER``.

Five positions along a stream with three replicates each, from the five ASVs of the toy data set. ``asv_02`` is missing
at the farm and just below it, as if the farm had removed its lineage. Writes ``feature_table.tsv``, as ``biom convert
--to-tsv`` writes a QIIME 2 feature table, and ``samples.tsv``.
"""

import random
import sys
from pathlib import Path

POSITIONS = {-500: "upstream", 0: "farm", 100: "below", 500: "downstream", 2000: "downstream"}
ASVS = {"asv_01": 300, "asv_02": 200, "asv_03": 80, "asv_04": 20, "asv_05": 60}     # mean reads
GONE = {("asv_02", 0), ("asv_02", 100)}

folder = Path(sys.argv[1])
rng = random.Random(185)
samples = [(f"cbma_{site}_{abs(position)}_{r}", site, position, r) for position, site in POSITIONS.items()
           for r in (1, 2, 3)]
lines = ["# Constructed from biom file", "\t".join(["#OTU ID", *(s[0] for s in samples), "taxonomy"])]
for asv, mean in ASVS.items():
    reads = [0 if (asv, position) in GONE else int(mean * rng.uniform(0.5, 1.5)) for _, _, position, _ in samples]
    lines.append("\t".join([asv, *(f"{n}.0" for n in reads), "k__Animalia"]))
(folder / "feature_table.tsv").write_text("\n".join(lines) + "\n")
rows = ["\t".join(("sample", "site", "position", "replicate", "date", "marker", "primers", "batch"))]
rows += ["\t".join(map(str, (name, site, position, r, "2027-01-18", "COI", "made up", f"pcr_{r}")))
         for name, site, position, r in samples]
(folder / "samples.tsv").write_text("\n".join(rows) + "\n")
