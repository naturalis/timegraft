"""Dated genus-level backbone from Open Tree of Life and TimeTree."""

BB = config.get("backbone_build", {})
# the dated reference tree(s) of #118, inputs of build_backbone when the matching is on
REFERENCE = BB.get("reference") or {}
REFERENCE_ON = REFERENCE.get("mode", "off") not in ("off", False)
STATIC = BB.get("source", "static") == "static"
OTOL_DIR = BB.get("otol_dir", "resources/otol")
SYNTH = f"{OTOL_DIR}/{BB.get('synthesis', 'opentree16.1')}/labelled_supertree.tre"
TAXONOMY = f"{OTOL_DIR}/{BB.get('taxonomy', 'ott3.7.3')}/taxonomy.tsv"
# support of each synthesis node by source trees, recorded in node_ages.tsv (#47)
SUPPORT = STATIC and BB.get("synthesis_support", True)
ANNOTATIONS = f"{OTOL_DIR}/{BB.get('synthesis', 'opentree16.1')}/annotations.json"


rule download_otol:
    output:
        synth=SYNTH,
        taxonomy=TAXONOMY,
    params:
        synthesis=BB.get("synthesis", "opentree16.1"),
        taxonomy=BB.get("taxonomy", "ott3.7.3"),
        directory=lambda w, output: str(Path(output.taxonomy).parent.parent),
    log:
        f"{OUT}/logs/download_otol.log",
    conda:
        "../envs/download.yaml"
    shell:
        """
        (
        curl -sSfL -o {output.synth} \
          https://files.opentreeoflife.org/synthesis/{params.synthesis}/{params.synthesis}_tree/labelled_supertree/labelled_supertree.tre
        curl -sSfL https://files.opentreeoflife.org/ott/{params.taxonomy}/{params.taxonomy}.tgz \
          | tar xzf - -C {params.directory} {params.taxonomy}/taxonomy.tsv
        ) > {log} 2>&1
        """


rule download_otol_annotations:
    output:
        ANNOTATIONS,
    params:
        synthesis=BB.get("synthesis", "opentree16.1"),
    log:
        f"{OUT}/logs/download_otol_annotations.log",
    conda:
        "../envs/download.yaml"
    shell:
        """
        curl -sSfL -o {output} \
          https://files.opentreeoflife.org/synthesis/{params.synthesis}/{params.synthesis}_tree/annotations.json \
          > {log} 2>&1
        """


if GRAFT_UNITS:

    if not (STATIC and SUPPORT):
        raise ValueError("backbone_build.graft_units needs the static Open Tree files with the support of their nodes "
                         "(source: static, synthesis_support: true)")

    rule split_genera:
        input:
            records=rules.filter_records.output.kept,
            synth=SYNTH,
            taxonomy=TAXONOMY,
            annotations=ANNOTATIONS,
        output:
            records=KEPT,
            units=f"{OUT}/units/graft_units.tsv",
            members=f"{OUT}/units/graft_unit_members.tsv",
        params:
            src=SRC,
            context=BB.get("context"),
            # as in rule representatives, so that a BIN has the same genus and representative in both
            max_records=config["max_records_per_unit"],
            genus_agreement=config["genus_agreement"],
            rule=MARKER_CFG.get("representative", "medoid"),
            placement=MARKER_CFG["placement"],
        threads: 4
        log:
            f"{OUT}/logs/split_genera.log",
        conda:
            "../envs/timegraft.yaml"
        script:
            "../scripts/split_genera.py"


rule build_backbone:
    input:
        graft_units=rules.split_genera.output.units if GRAFT_UNITS else [],
        reps=rules.representatives.output.reps,
        records=KEPT,
        screened=rules.screen_units.output.screened,
        synth=SYNTH if STATIC else [],
        taxonomy=TAXONOMY if STATIC else [],
        annotations=ANNOTATIONS if SUPPORT else [],
        overrides=(BB.get("reanchor") or {}).get("overrides") or [],
        # the dated reference tree(s) of #118, so that replacing one rebuilds the backbone
        reference_raw=REFERENCE.get("raw") or [] if REFERENCE_ON else [],
        reference_adjusted=REFERENCE.get("adjusted") or [] if REFERENCE_ON else [],
    output:
        tree=f"{OUT}/backbone/backbone.tre",
        genera=f"{OUT}/backbone/genera.tsv",
        nodes=f"{OUT}/backbone/node_ages.tsv",
        crowns=f"{OUT}/backbone/crown_ages.tsv",
        metadata=f"{OUT}/backbone/metadata.json",
        col_species=f"{OUT}/backbone/col_species.tsv",
        concordance=f"{OUT}/backbone/concordance.tsv",
    params:
        src=SRC,
        settings=BB,
    log:
        f"{OUT}/logs/build_backbone.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/build_backbone.py"
