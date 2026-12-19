"""Age (Ma) of the ingroup crown of a calibration tree, for ``backbone_build.root_age`` (#83).

    python3 data/calibration/root_age.py cand10

The backbone of a group's run is rooted at the most recent common ancestor of its genera. Where TimeTree has
no age for that node, the workflow needs ``backbone_build.root_age``. The group's own reference tree is a
calibration tree (Gate 1 metric 6 allows it), so its ingroup crown stands in. ``source`` is ``configured`` in
the backbone's ``node_ages.tsv`` for such a root, so the coverage check can tell it from a TimeTree age.
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "data/validation/scripts"))
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from saturation import tree_ages  # noqa: E402

cid = sys.argv[1]
validation = ROOT / "data/validation"
tree, scale = tree_ages(validation, cid)
tree.is_rooted = True
ingroup = {r["tip"] for r in csv.DictReader(open(validation / "mappings" / f"{cid}.tsv"), delimiter="\t")
           if r["ingroup"] == "yes"}
taxa = [leaf.taxon for leaf in tree.leaf_node_iter() if leaf.taxon.label in ingroup]
print(f"{tree.mrca(taxa=taxa).age * scale:.2f}")
