"""Genus topology from Open Tree of Life (static files or API), dated with TimeTree."""

import json
import logging
from collections import Counter, defaultdict
import sys
from pathlib import Path

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

import dendropy

from timegraft import __version__, graftunits, polytomies
from timegraft.backbone_build import (GENERA_COLUMNS, REPORT_COLUMNS, age_fit_summary, date_topology, genera_rows,
                                      join_ncbi,
                                      records_lineage, timetree_summary)
from timegraft.col import SPECIES_COLUMNS, compare_ids
from timegraft.otol_static import CROWN_COLUMNS
from timegraft.seqio import read_tsv, write_tsv
from timegraft.timetree import CACHE_VERSION, TimeTree, is_legacy
from timegraft.webapi import JsonCache

settings = snakemake.params.settings
cache = JsonCache(settings.get("cache"))
# version 1 cache entries are asked again for their evidence, keeping their ages (#47)
timetree = TimeTree(cache, upgrade_legacy=bool(settings.get("upgrade_cache", True)))
genera = sorted({r["genus"] for r in read_tsv(snakemake.input.reps)})
crowns = []
lineage_of = records_lineage(read_tsv(snakemake.input.records)) if snakemake.input.records else {}
extra = [lineage_of]
# parts of genera that are not one clade (#151); every other name is its own genus
graft_units = getattr(snakemake.input, "graft_units", None)  # absent in the harness of the release gate
graft_units = read_tsv(graft_units) if graft_units else []
graftunits.check(graft_units, {r["unit_id"]: r["genus"] for r in read_tsv(snakemake.input.reps)})
if not graft_units and graftunits.normalise_mode((settings.get("graft_units") or {}).get("mode", "off")) != "off" \
        and not getattr(snakemake.input, "graft_units", None):
    raise ValueError("backbone_build.graft_units is on, but no units/graft_units.tsv is given")
split = {r["graft_unit"] for r in graft_units}
genus_names = sorted({graftunits.genus_name(g) for g in genera})
synth_nodes, support = None, None
tax_mode = polytomies.normalise_mode((settings.get("polytomies") or {}).get("taxonomy", "off"))  # (#199)
tax_groups, tax_genera, node_names = {}, {}, None
node_check_info: dict = {}  # what the node check decided and how its bounds settled (#204 review)
clade_check = None  # the node check on whole clades (#123), with the static Open Tree files
concordance = []
id_screen = None  # the NCBI ids re-anchored genera may be dated with (#69)

# COL XR as identifier hub (#48): genera (and optionally species) resolved with the lineage of their records
col_cfg = settings.get("col") or {}
col_rows, col_species, clb = {}, [], None
if col_cfg.get("enabled", True):
    from timegraft.col import KINGDOMS, ChecklistBank, resolve_genera

    clb = ChecklistBank(col_cfg.get("release", "3LXR"), cache)
    kingdom = KINGDOMS.get(settings.get("context") or "", settings.get("context"))
    try:
        col_rows = resolve_genera(clb, genus_names, lineage_of, kingdom, workers=int(col_cfg.get("workers", 4)))
    finally:
        cache.save()
    if split:  # looked up once per genus; the NCBI id of the genus stands for none of its parts
        col_rows = {g: {**col_rows[graftunits.genus_name(g)], **({"col_ncbi_id": ""} if g in split else {})}
                    for g in genera}
    extra.append(col_rows)

try:
    if settings.get("source", "static") == "static":
        from timegraft.otol_static import (SynthTree, Taxonomy, clade_richness, crown_ages,
                                           genus_anchor_info, genus_anchors, genus_topology_newick, lineage,
                                           lineage_names, lookup_ids, synth_nodes as synth_node_index,
                                           synthesis_support)

        # COL breaks ties between OTT homonyms, and only those (#48)
        prefer = {g: int(r["col_ott_id"]) for g, r in col_rows.items()
                  if r.get("col_ott_id") and r.get("col_confidence") in ("high", "medium")}
        # species named after a genus outside its matched taxon, for re-anchoring within the target (#101)
        by_name = bool((settings.get("reanchor") or {}).get("species_by_name", True))
        taxonomy = Taxonomy(snakemake.input.taxonomy, set(genus_names), context=settings.get("context"), prefer=prefer,
                            species_by_name=by_name)
        graftunits.expand(taxonomy, graft_units)
        synth = SynthTree(snakemake.input.synth)
        # genera that are not a node of the synthesis: anchored on the majority clade of their species,
        # preferably of the species sampled in this run (#51)
        an_cfg = settings.get("anchoring") or {}
        # the species sampled in this run: the names in the records of each genus
        sampled = defaultdict(set)
        for r in read_tsv(snakemake.input.records):
            if r.get("genus") and r.get("species"):
                sampled[r["genus"]].add(r["species"].strip())
        graftunits.own_species(sampled, graft_units, taxonomy)
        anchor_diagnostics = {}
        anchors, placed = genus_anchors(synth, taxonomy, genera, rule=an_cfg.get("rule", "majority"),
                                        sampled=sampled if an_cfg.get("prefer_sampled", True) else None, share=float(an_cfg.get("share", 0.5)),
                                        min_species=int(an_cfg.get("min_species", 3)),
                                        min_sampled=int(an_cfg.get("min_sampled", 2)),
                                        diagnostics=anchor_diagnostics)
        extra.append(anchor_diagnostics)
        newick, placed = genus_topology_newick(synth, taxonomy, genera, (anchors, placed))
        matches = {g: {**taxonomy.genus[g], "status": placed.get(g, taxonomy.genus[g]["status"])} for g in genera}
        ncbi = {g: lookup_ids(taxonomy, g) for g in genera}
        extra.append(join_ncbi(ncbi, matches, col_rows, taxonomy.match_info, col_cfg.get("join", "col")))
        extra.append({g: {"col_ott_vs_ott": compare_ids(r.get("col_ott_id", ""), "", str(matches[g]["ott_id"] or ""))}
                      for g, r in col_rows.items()})
        if col_cfg.get("species", False) and clb is not None:
            from timegraft.col import resolve_species

            names = {}
            for r in read_tsv(snakemake.input.records):
                if r.get("species") and r.get("genus") in matches:
                    names.setdefault(r["species"].strip(), r["genus"])
            try:
                col_species = resolve_species(clb, names, lineage_of, kingdom, taxonomy.species_ncbi,
                                              workers=int(col_cfg.get("workers", 4)))
            finally:
                cache.save()
        higher = {g: lineage(taxonomy, g) for g in genera}
        tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted", preserve_underscores=True)

        # placement concordance (#49), on the topology as OToL gives it
        conc_cfg = settings.get("concordance") or {}
        re_cfg = settings.get("reanchor") or {}
        reference, phylum, hits, conc_settings = {}, {}, defaultdict(list), {}
        if conc_cfg.get("enabled", True):
            from timegraft import concordance as cc
            from timegraft.col import NCBI_DATASET, ChecklistBank

            info = taxonomy.match_info
            for g in set(genera) | set(lineage_of):
                col = col_rows.get(g) or {}
                rec = lineage_of.get(g) or {}
                if col.get("col_id"):
                    reference[g] = ("col", {r: col.get(f"col_{r}", "") for r in ("family", "order", "class", "phylum")})
                elif rec:
                    reference[g] = ("records", {r: rec.get(f"records_{r}", "")
                                                for r in ("family", "order", "class", "phylum")})
                phylum[g] = col.get("col_phylum") or rec.get("records_phylum") or ""
            names = cc.name_index(taxonomy)
            client = clb or ChecklistBank(col_cfg.get("release", 316691), cache)
            merged = {g: [i for i in (info.get(g, {}).get("ott_ncbi_ids") or "").split(";") if i] for g in genera}
            try:
                classifications = {i: client.classification(NCBI_DATASET, i)
                                   for ids in merged.values() if len(ids) > 1 for i in ids}
            finally:
                cache.save()
            for r in read_tsv(snakemake.input.screened) if snakemake.input.screened else []:
                if r.get("best_other_genus"):
                    hits[r["genus"]].append(r["best_other_genus"])
            conc_settings = dict(flag_level=cc.LEVELS[conc_cfg.get("flag_level", "class")],
                                 max_share=float(conc_cfg.get("max_share", 0.0)),
                                 min_hits=int(conc_cfg.get("min_hits", 5)),
                                 min_flags=int(conc_cfg.get("min_flags", 2)),
                                 lineage_alone=cc.level_setting(conc_cfg.get("lineage_alone_level", "class")))
            concordance = cc.assess(taxonomy, names, genera, matches, reference, merged, classifications, hits,
                                    cc.backbone_sisters(tree), phylum, lineage_names, **conc_settings)

            # re-anchoring of flagged genera, before anything is derived from the placement (#50)
            from timegraft import reanchor as ra

            mode = ra.normalise_mode(re_cfg.get("mode", "apply"))  # an unquoted YAML `off` arrives as False
            if mode != "off":

                overrides = ra.read_overrides(snakemake.input.overrides if snakemake.input.overrides else None)
                provenance, moved = ra.plan(synth, taxonomy, names, matches, anchors, concordance,
                                            {g: ref for g, (_, ref) in reference.items()}, overrides, mode,
                                            cc.LEVELS[re_cfg.get("min_severity", "class")],
                                            within=re_cfg.get("within_target", "majority"),
                                            sampled=sampled if an_cfg.get("prefer_sampled", True) else None,
                                            share=float(an_cfg.get("share", 0.5)),
                                            min_species=int(an_cfg.get("min_species", 3)),
                                            min_sampled=int(an_cfg.get("min_sampled", 2)), by_name=by_name)
                if moved:
                    for g, (node, uid) in moved.items():
                        anchors[g], placed[g] = node, f"reanchored:{synth.label[node]}"
                        higher[g] = ra.lineage_from(taxonomy, uid)
                    newick, placed = genus_topology_newick(synth, taxonomy, genera, (anchors, placed))
                    for g in genera:
                        matches[g]["status"] = placed.get(g, matches[g]["status"])
                    tree = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted",
                                             preserve_underscores=True)
                    # the barcode-neighbour check again, on the corrected topology, for the audit
                    after = cc.backbone_sisters(tree)
                    for row in concordance:
                        if row["genus"] in after:
                            row["neighbour_concordance_after"] = cc.neighbour_concordance(
                                row["genus"], hits.get(row["genus"], []), after[row["genus"]], phylum,
                                min_hits=conc_settings["min_hits"])["neighbour_concordance"]
                for row in concordance:
                    for key in ("placement_action", "reanchor_how", "reanchor_species_inside"):
                        row[key] = provenance.get(row["genus"], {}).get(key, "")
                extra.append(provenance)
                # a genus whose species were found by name inside its target is dated with their ids, not with
                # those of the matched taxon, which belong to another animal; its genus id is kept (#101). This
                # holds with or without the identifier check below, which only filters the ids
                own = {g: [(u, n) for u, _, n in ra.named_species(taxonomy, g, uid)]
                       for g, (_, uid) in moved.items() if provenance[g]["reanchor_how"].endswith(";by_name")}
                if not re_cfg.get("check_ids", True):
                    for g in sorted(own):
                        ncbi[g] = ra.with_species(ncbi[g], lookup_ids(taxonomy, g, species=own[g])[1:])
                # the ids a moved genus is dated with: only those whose NCBI lineage agrees with its new place,
                # so no species of another animal merged into it by OTT reaches TimeTree (#69)
                if moved and re_cfg.get("check_ids", True):
                    def classify(ncbi_id):
                        return client.classification(NCBI_DATASET, str(ncbi_id))

                    try:
                        id_screen = ra.IdScreen(classify, {g: ra.id_reference(taxonomy, classify, uid)
                                                           for g, (_, uid) in moved.items()},
                                                cc.LEVELS[re_cfg.get("min_severity", "class")])
                        for g in sorted(moved):
                            value = ncbi[g] if isinstance(ncbi[g], (list, tuple)) else [ncbi[g]]
                            ncbi[g] = id_screen.screen(
                                g, value,
                                lambda keep, g=g: lookup_ids(taxonomy, g, keep=keep, species=own.get(g))[1:])
                    finally:
                        cache.save()
            extra.append({r["genus"]: {k: r[k] for k in ("lineage_distance", "merged_id_distance",
                                                         "neighbour_concordance", "concordance_flag")}
                          for r in concordance})

        # genera in the full clade of every node, for the pure-birth interpolation (#16)
        richness = clade_richness(synth, anchors, tree, taxonomy)
        synth_index = synth_node_index(synth, anchors, tree)
        if tax_mode != "off":
            # genera of one family (or order, ...) hanging from an unresolved node get a node of their own (#199)
            before = {node: f"n{i}" for i, node in enumerate(tree.preorder_node_iter())}
            tax_groups = polytomies.group_by_taxonomy(tree, higher, taxonomy.rank_name, tax_mode)
            node_names = polytomies.node_names(tree, before)
            tax_genera = polytomies.group_genera(synth, taxonomy, synth_index, tax_groups)
            richness.update(polytomies.group_richness(tax_genera))
        # evidence for the consistency layer (#47): how each genus was matched and anchored,
        # and which synthesis node stands behind each backbone node
        extra += [taxonomy.match_info, {g: lineage_names(taxonomy, g) for g in genera},
                  genus_anchor_info(synth, taxonomy, anchors)]
        synth_nodes = {n: synth.label[m] for n, m in synth_index.items() if not n.is_leaf() and synth.label[m]}
        nc_cfg = (settings.get("ages") or {}).get("node_check") or {}
        if nc_cfg.get("basis", "run") == "clade" and nc_cfg.get("mode", "off") not in ("off", False):
            # which node TimeTree dated, judged on whole clades of the synthesis (#123)
            from timegraft.otol_static import CladeCheck

            whole = CladeCheck(synth, taxonomy, snakemake.input.taxonomy)

            def clade_check(node, ncbi_id):
                # a node added by taxonomy (#199) has no synthesis node: its own genera are compared
                clade = synth_index.get(node, tax_genera.get(node))
                return whole.shares(clade, ncbi_id) if clade is not None else None
        if snakemake.input.annotations:
            support = synthesis_support(snakemake.input.annotations, set(synth_nodes.values()))
        synth_nodes.update((n, str(group)) for n, group in tax_groups.items())  # these rest on taxonomy alone
        if settings.get("crown_ages_from_timetree", True):
            # the crown of the species sampled in the run, not of the whole genus (#54); species ids from
            # COL where it resolved them with confidence (col.species), otherwise from OTT
            cq_cfg = settings.get("crown_query") or {}
            col_ncbi = {r["species"]: int(r["col_ncbi_id"]) for r in col_species
                        if r.get("col_ncbi_id") and r.get("col_confidence") in ("high", "medium")}
            graftunits.own_species(sampled, graft_units, taxonomy, col_ncbi)
            crowns = crown_ages(taxonomy, timetree, [g for g in genera if g in placed and placed[g] != "unmatched"],
                                sampled=sampled, basis=cq_cfg.get("basis", "sampled"),
                                min_sampled=int(cq_cfg.get("min_sampled", 2)),
                                single_species=cq_cfg.get("single_species", "none"), species_ncbi=col_ncbi,
                                keep=id_screen.keep if id_screen is not None else None)
        if id_screen is not None:
            # after the crown queries, which may check further (sampled) ids
            extra.append({g: id_screen.genera_row(g) for g in id_screen.references})
            for row in concordance:
                if row["genus"] in id_screen:
                    row.update(id_screen.audit_row(row["genus"]))
    else:
        from timegraft.opentree import OpenTree, genus_topology

        if tax_mode != "off":
            raise ValueError("backbone_build.polytomies.taxonomy needs the static Open Tree files (source: static)")
        otol = OpenTree(cache)
        context = settings.get("context") or "All life"
        matches = otol.match_genera(genera, context=context)
        ott_to_genus = {m["ott_id"]: g for g, m in matches.items() if m["status"] == "matched"}
        newick, missing, broken = otol.induced_subtree(ott_to_genus)
        for ott, reason in missing.items():
            matches[ott_to_genus.pop(ott)]["status"] = f"not_in_synthesis:{reason}"
        for ott in broken:
            matches[ott_to_genus[ott]]["status"] = "attached_at_mrca"
        tree = genus_topology(newick, ott_to_genus, broken)
        ncbi = {g: m["ncbi_id"] for g, m in matches.items()}
        extra.append(join_ncbi(ncbi, matches, col_rows, None, col_cfg.get("join", "col")))
        higher = None
        richness = None

    # which node TimeTree dated, from NCBI lineages in ChecklistBank (#108, step 2)
    node_check = (settings.get("ages") or {}).get("node_check") or {}
    lineage = None
    if node_check.get("mode", "off") not in ("off", False):  # YAML 1.1 reads an unquoted off as False
        from timegraft.col import ChecklistBank

        lineage = (clb or ChecklistBank(col_cfg.get("release", 316691), cache)).ncbi_lineage
    # a dated reference tree to match nodes against (#118); its paths are relative to the working directory
    ref_cfg = settings.get("reference") or {}
    reference = None
    if ref_cfg.get("mode", "off") not in ("off", False):
        from timegraft.ttmatch import Reference

        # the rule declares the files as inputs, so replacing one rebuilds the backbone
        raw_path = snakemake.input.get("reference_raw") or ref_cfg["raw"]
        adjusted_path = snakemake.input.get("reference_adjusted") or ref_cfg.get("adjusted")
        # a genus divided into graft units (#151) is not one clade, so the reference cannot stand for its parts
        reference = Reference.from_files([g for g in genera if g not in split], raw_path, adjusted_path)
    tree, report = date_topology(tree, ncbi, timetree, per_side=int(settings.get("per_side", 2)),
                                 root_age=settings.get("root_age"),
                                 per_genus=int(settings.get("species_per_genus", 3)), higher=higher,
                                 max_genera=int(settings.get("max_genera", 25)),
                                 interpolation=settings.get("interpolation", "pure_birth"), richness=richness,
                                 synth_nodes=synth_nodes, support=support,
                                 method=(settings.get("ages") or {}).get("method", "fit"),
                                 fit=(settings.get("ages") or {}).get("fit") or {},
                                 requery=(settings.get("ages") or {}).get("requery") or {},
                                 timetree_time=(settings.get("ages") or {}).get("timetree_time") or {},
                                 node_check=node_check, lineage=lineage, clade_check=clade_check,
                                 reference=reference, reference_mode=ref_cfg.get("mode", "off"),
                                 diagnostics=node_check_info, names=node_names)
finally:
    cache.save()

Path(snakemake.output.tree).write_text(tree.as_string(schema="newick", suppress_rooting=True))
write_tsv(snakemake.output.genera, genera_rows(matches, *extra), GENERA_COLUMNS)
write_tsv(snakemake.output.nodes, report, REPORT_COLUMNS)
write_tsv(snakemake.output.crowns, crowns, CROWN_COLUMNS)
write_tsv(snakemake.output.col_species, col_species, SPECIES_COLUMNS)
from timegraft.concordance import COLUMNS as CONCORDANCE_COLUMNS
write_tsv(snakemake.output.concordance, concordance, CONCORDANCE_COLUMNS)

# what the backbone was built from, and in what format the outputs are (#47)
entries = [v for k, v in cache.data.items() if k.startswith("mrca:") and isinstance(v, dict)]
metadata = {
    "output_format": {"genera.tsv": 8, "node_ages.tsv": 10, "crown_ages.tsv": 3, "concordance.tsv": 5,
                      "timetree_cache": CACHE_VERSION},
    # which species the TimeTree crown ages are the crowns of (#54)
    "crowns": {"settings": settings.get("crown_query") or {},
               "genera_by_basis": dict(Counter(r.get("crown_basis") or "" for r in crowns))},
    "timegraft_version": __version__,
    "source": settings.get("source", "static"),
    "taxonomy": settings.get("taxonomy", "ott3.7.3") if settings.get("source", "static") == "static" else "api",
    "synthesis": settings.get("synthesis", "opentree16.1") if settings.get("source", "static") == "static" else "api",
    "context": settings.get("context"),
    "synthesis_support": support is not None,
    "concordance": {
        "settings": settings.get("concordance") or {},
        "genera_by_flag": dict(Counter(r["concordance_flag"] or "concordant" for r in concordance)),
        "flagged_by_rule": dict(Counter(r["flag_rule"] for r in concordance if r.get("flag_rule"))),
    },
    # the reference tree nodes were matched against (#118)
    "reference": None if reference is None else {
        "settings": ref_cfg, "name": reference.name,
        "genera_usable": len(reference.usable()), "genera_scattered": sorted(reference.scattered()),
        "genera_misplaced": sorted(reference.misplaced()),
        "nodes_by_outcome": dict(Counter(r["reference_match"] for r in report if r["reference_match"])),
    },
    "ages": {
        "settings": settings.get("ages") or {},
        # conflict metrics over all calibrations: the final ages and those of the precedence rule (#52)
        **age_fit_summary(report),
        "node_check": node_check_info,
        # re-queried conflicting nodes by class and confidence (#53)
        "requery": {
            "by_class": dict(Counter(r["conflict_class"] for r in report if r.get("conflict_class"))),
            "by_detail": dict(Counter(r["conflict_detail"] for r in report if r.get("conflict_detail"))),
            "by_confidence": dict(Counter(f"{r['conflict_class']}:{r['conflict_confidence'] or '-'}"
                                          for r in report if r.get("conflict_class"))),
        },
    },
    "anchoring": {
        "settings": settings.get("anchoring") or {},
        "genera_by_status": dict(Counter(m["status"].split(":")[0] for m in matches.values())),
    },
    "reanchor": {
        "settings": settings.get("reanchor") or {},
        "genera_by_action": dict(Counter(r.get("placement_action") for r in concordance if r.get("placement_action"))),
        # NCBI ids of the moved genera checked against their new place, and dropped by reason (#69)
        "ids": None if id_screen is None else {
            "checked": sum(len(d) for d in id_screen.decisions.values()),
            "dropped_by_reason": dict(Counter(r for d in id_screen.decisions.values() for r in d.values() if r)),
            "genera_without_ids": sorted(g for g in id_screen.references
                                         if not any(not r for r in id_screen.decisions[g].values())),
        },
    },
    "col": None if clb is None else {
        **clb.info,
        "join": col_cfg.get("join", "col"),
        "genera_by_confidence": dict(Counter(r.get("col_confidence") or "unresolved" for r in col_rows.values())),
        "genera_by_ncbi_path": dict(Counter(r.get("col_ncbi_path") or "none" for r in col_rows.values())),
        "genera_joined_with_col_ncbi": sum(1 for r in genera_rows(matches, *extra) if r["join_ncbi_source"] == "col"),
        "species": len(col_species),
    },
    "timetree": {
        **timetree_summary(report, crowns),
        "cache_entries": len(entries),
        "cache_entries_legacy": sum(1 for v in entries if is_legacy(v)),
        "cache_entries_upgraded": sum(1 for v in entries if "upgraded_from" in v),
        "cache_entries_fresh_age_differs": sum(1 for v in entries if "fresh_age" in v),
    },
}
if tax_mode != "off":  # only then, so that the outputs of a run without it stay as they were (#199)
    metadata["polytomies"] = {"taxonomy": tax_mode, "nodes_added": len(tax_groups),
                              "nodes_by_rank": dict(Counter(group.rank for group in tax_groups.values())),
                              "genera_with_new_parent": sum(c.is_leaf() for n in tax_groups for c in n.child_nodes())}
if split:
    metadata["graft_units"] = {"genera_split": len({r["genus"] for r in graft_units}), "graft_units": len(split),
                               "units": sum(int(r["n_units"]) for r in graft_units)}
Path(snakemake.output.metadata).write_text(json.dumps(metadata, indent=1, sort_keys=True) + "\n")
sources = {}
for row in report:
    sources[row["source"]] = sources.get(row["source"], 0) + 1
logging.info("%d genera in backbone; node ages by source: %s (interpolation: %s); %d crown ages from TimeTree",
             len(tree.leaf_nodes()), sources, settings.get("interpolation", "pure_birth"), len(crowns))
