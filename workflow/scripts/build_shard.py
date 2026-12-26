"""Build a dated subtree for every genus in one shard."""

import logging
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")
logging.captureWarnings(True)  # warnings from the library (e.g. k2p pairs with no site in common) go to the log too

from timegraft.build import build_genus, tree_to_newick
from timegraft.calibrate import read_crown_table
from timegraft.dating import plausibility_for
from timegraft.graft import PROVENANCE_COLUMNS
from timegraft.graftunits import genus_name, known_crowns
from timegraft.replicates import ROOT_COLUMNS, TOPOLOGY_COLUMNS
from timegraft.rates import Rates
from timegraft.seqio import read_tsv, write_tsv

# crown ages: a point age in the user's table is used as is; its minimum and
# maximum, the TimeTree estimates and the stem age bound the age from the barcodes
known, timetree_crowns, crown_basis = {}, {}, {}
if snakemake.input.crown_ages:
    known = read_crown_table(snakemake.input.crown_ages)
if snakemake.input.timetree_crowns:
    for r in read_tsv(snakemake.input.timetree_crowns):
        if r.get("crown_age"):  # empty for a genus sampled with a single species (#54)
            timetree_crowns[r["genus"]] = float(r["crown_age"])
            crown_basis[r["genus"]] = r.get("crown_basis") or "global"

groups = defaultdict(lambda: {"in": [], "out": [], "stem": None, "species": {}, "codes": {}})
for row in read_tsv(snakemake.input.shard):
    group = groups[row["genus"]]
    group[row["role"]].append((row["unit_id"], row["sequence"]))
    group["stem"] = float(row["stem_age"])
    if row["role"] == "in" and row.get("species"):  # empty without names, or in shards written before #79
        group["species"][row["unit_id"]] = row["species"].split(";")
    if row.get("genetic_code"):  # empty in shards written before #148
        group["codes"][row["unit_id"]] = int(row["genetic_code"])

marker_cfg = dict(snakemake.params.marker_cfg)
crown_cfg = marker_cfg["crown_age"]
if marker_cfg.get("tree") in ("ml", "auto"):
    # IQ-TREE gets the threads Snakemake allocated, which --cores can make fewer than ml.threads
    marker_cfg["ml"] = {**(marker_cfg.get("ml") or {}), "threads": int(snakemake.threads)}
if "timetree_max_ratio" in crown_cfg:
    logging.warning("crown_age.timetree_max_ratio is no longer used: TimeTree crown ages are now an upper "
                    "bound on the age from the barcodes (crown_age.timetree_bound), not accepted or rejected")
# the substitution rate per genus, from its taxonomy (rate method only)
rates = Rates(crown_cfg.get("rate"), crown_cfg.get("rates"), snakemake.input.rate_table or None)
# a graft unit (#151) has the rates and settings of its genus, but not the crown age of the genus as a whole
taxonomy = {r["genus"]: {**r, "genus": genus_name(r["genus"])} for r in read_tsv(snakemake.input.taxonomy)}
known = known_crowns(known, taxonomy)
if snakemake.input.lsd2:
    marker_cfg["dating"] = {**marker_cfg.get("dating", {}), "executable": str(Path(snakemake.input.lsd2).resolve())}

out, set_aside, roots, topologies = [], [], [], []
for genus in sorted(groups):
    group = groups[genus]
    # plausibility settings per taxon (#83): the genus gets those of its most specific taxon with an entry
    plausibility, plausibility_source = plausibility_for(crown_cfg.get("plausibility"), taxonomy.get(genus))
    genus_cfg = {**marker_cfg, "crown_age": {**crown_cfg, "plausibility": plausibility}}
    tree, provenance = build_genus(genus, group["in"], group["out"], group["stem"],
                                   genus_cfg, known, timetree_crowns, rooting=snakemake.params.rooting,
                                   rate=rates.resolve(taxonomy.get(genus)), crown_basis=crown_basis,
                                   unit_species=group["species"], unit_codes=group["codes"])
    provenance["plausibility_source"] = plausibility_source
    out.append({**provenance, "newick": tree_to_newick(tree)})
    # for tree sets (#144): the chosen root (0, its tree being the subtree above) with the crown's inputs at full
    # precision, then the other plausible roots, dated
    inputs = provenance.get("_crown_inputs") or {}
    exact = {"rate": "" if inputs.get("rate") is None else repr(float(inputs["rate"])),
             "timetree_crown": "" if inputs.get("timetree") is None else repr(float(inputs["timetree"]))}
    if inputs:
        roots.append({"genus": genus, "root": 0, "label": "chosen", "distance": repr(float(inputs["distance"])),
                      "crown_age": repr(float(inputs["crown_age"])), "newick": "", **exact})
    roots.extend({"genus": genus, "root": i, "label": alt["label"], "distance": repr(float(alt["distance"])),
                  "crown_age": repr(float(alt["crown_age"])), "newick": alt["newick"], **exact}
                 for i, alt in enumerate(provenance.get("_root_trees") or (), start=1))
    # bootstrap trees of an ML genus tree (#149), rooted and dated, for genus_topologies
    topologies.extend({"genus": genus, "tree": t["tree"], "distance": repr(float(t["distance"])),
                       "crown_age": repr(float(t["crown_age"])), "newick": t["newick"]}
                      for t in provenance.get("_topologies") or ())
    if provenance.get("rate_outlier_action") == "set_aside":
        # units with a long branch, left out of the subtree (#55): placed later like units set aside by screening
        names = set(provenance["rate_outliers"].split(";"))
        set_aside.extend({"unit_id": unit, "reason": "screen_rate_outlier", "genera": f"{genus}:",
                          "n_records": "", "record_id": "", "sequence": seq}
                         for unit, seq in group["in"] if unit in names)
    if provenance.get("misplaced_action") == "set_aside":
        # units the root put among the outgroup, left out of the subtree (#75): placed like the others
        names = set(provenance["misplaced_set_aside"].split(";"))
        set_aside.extend({"unit_id": unit, "reason": "screen_root_misplaced", "genera": f"{genus}:",
                          "n_records": "", "record_id": "", "sequence": seq}
                         for unit, seq in group["in"] if unit in names)
    if provenance.get("overlap_set_aside"):
        # units that share too few sites with the rest of the genus alignment (#210), also of a genus left with
        # a single unit by the screen: placed like the others
        reasons = dict(item.rsplit(":", 1) for item in provenance["overlap_set_aside"].split(";"))  # BOLD:AAA0001:no_overlap
        set_aside.extend({"unit_id": unit, "reason": f"screen_{reasons[unit]}", "genera": f"{genus}:",
                          "n_records": "", "record_id": "", "sequence": seq}
                         for unit, seq in group["in"] if unit in reasons)
    logging.info("%s: %d units, crown %s Ma (%s), rooting %s (%s misplaced), tree %s (%s, %s s)", genus,
                 provenance["n_units"], provenance["crown_age"], provenance["crown_source"], provenance["rooting"],
                 provenance["violations"] or 0, provenance["tree_method"], provenance["tree_model"],
                 provenance["tree_seconds"])

write_tsv(snakemake.output[0], out, list(PROVENANCE_COLUMNS) + ["newick"])
write_tsv(snakemake.output.roots, roots, ROOT_COLUMNS)
write_tsv(snakemake.output.topologies, topologies, TOPOLOGY_COLUMNS)
write_tsv(snakemake.output.set_aside, set_aside, ["unit_id", "reason", "genera", "n_records", "record_id", "sequence"])
if set_aside:
    logging.info("%d units with long branches, misplaced by the root or without overlap set aside from their genus subtrees",
                 len(set_aside))
