"""Tree sets: replicate backbones and genus subtrees, stored by parts (#142).

Runs only with replicates.n > 0. The point tree is built as before; the replicates are drawn from its parts, so
that alignments, distances, genus trees and TimeTree answers are computed once.
"""

REPLICATE_LABELS = [replicate_label(r, REPLICATES.n) for r in REPLICATES.replicates()]


rule replicate_backbone:
    input:
        backbone=BACKBONE,
    output:
        trees=expand(f"{OUT}/replicates/backbone/{{r}}.tre", r=REPLICATE_LABELS),
        draws=f"{OUT}/replicates/draws/backbone.tsv",
        seeds=f"{OUT}/replicates/seeds.tsv",
    params:
        src=SRC,
        settings=config.get("replicates"),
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
    output:
        genus=f"{OUT}/replicates/genus/shard_{{i}}.tsv.gz",
        draws=f"{OUT}/replicates/draws/shard_{{i}}.tsv",
    params:
        src=SRC,
        settings=config.get("replicates"),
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
        genus=expand(f"{OUT}/replicates/genus/shard_{{i}}.tsv.gz", i=SHARDS),
        singles=rules.shard_genera.output.singles,
    output:
        f"{OUT}/replicates/trees/{{r}}.tre",
    params:
        src=SRC,
        prune_empty=config["prune_empty"],
    log:
        f"{OUT}/logs/assemble_replicate_{{r}}.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/assemble_replicate.py"
