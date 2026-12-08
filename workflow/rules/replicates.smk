"""Tree sets: replicate backbones and genus subtrees, stored by parts (#142).

Runs only with replicates.n > 0. The point tree is built as before; the replicates are drawn from its parts, so
that alignments, distances, genus trees and TimeTree answers are computed once.
"""

REPLICATE_LABELS = [replicate_label(r, REPLICATES.n) for r in REPLICATES.replicates()]
_BUILD = config.get("backbone_build") or {}
_AGES = _BUILD.get("ages") or {}
# what the backbone draws need of the point build (#143): its age settings and, when built, node_ages.tsv
REPLICATE_BACKBONE_OPTIONS = {
    "method": _AGES.get("method", "fit"),
    "fit": _AGES.get("fit") or {},
    "factor": (_AGES.get("timetree_time") or {}).get("factor", 1.5),
    "interpolation": _BUILD.get("interpolation", "pure_birth"),
}


rule replicate_backbone:
    input:
        unpack(lambda wildcards: {"backbone": BACKBONE,
                                  **({"nodes": f"{OUT}/backbone/node_ages.tsv"} if BUILD_BACKBONE else {})}),
    output:
        trees=expand(f"{OUT}/replicates/backbone/{{r}}.tre", r=REPLICATE_LABELS),
        draws=f"{OUT}/replicates/draws/backbone.tsv",
        seeds=f"{OUT}/replicates/seeds.tsv",
    params:
        src=SRC,
        settings=config.get("replicates"),
        options=REPLICATE_BACKBONE_OPTIONS,
        outdir=f"{OUT}/replicates/backbone",
    log:
        f"{OUT}/logs/replicate_backbone.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/replicate_backbone.py"


rule replicate_genus:
    input:
        shard=f"{OUT}/subtrees/shard_{{i}}.tsv",
        roots=f"{OUT}/subtrees/roots_{{i}}.tsv",
        # the stems of every replicate backbone: crowns are bounded by the replicate's own stem (#144)
        backbones=rules.replicate_backbone.output.trees,
        crown_ages=config["crown_ages"] if config.get("crown_ages") else [],
    output:
        genus=f"{OUT}/replicates/genus/shard_{{i}}.tsv.gz",
        draws=f"{OUT}/replicates/draws/shard_{{i}}.tsv",
    params:
        src=SRC,
        settings=config.get("replicates"),
        crown_cfg=MARKER_CFG["crown_age"],
    log:
        f"{OUT}/logs/replicate_genus_{{i}}.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/replicate_genus.py"


# on request only, e.g. snakemake results/replicates/trees/001.tre: a whole replicate tree from its parts
rule assemble_replicate:
    input:
        backbone=f"{OUT}/replicates/backbone/{{r}}.tre",
        point_backbone=BACKBONE,
        genus=expand(f"{OUT}/replicates/genus/shard_{{i}}.tsv.gz", i=SHARDS),
        singles=rules.shard_genera.output.singles,
    output:
        f"{OUT}/replicates/trees/{{r}}.tre",
    params:
        src=SRC,
        prune_empty=config["prune_empty"],
        cap_fraction=MARKER_CFG["crown_age"].get("cap_fraction", 0.9),
    log:
        f"{OUT}/logs/assemble_replicate_{{r}}.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/assemble_replicate.py"
