"""From raw records to one representative per reference unit."""


if not UNITE.get("path"):

    rule bcdm_records:
        input:
            BCDM.get("path") or [],
        output:
            records=f"{OUT}/units/records.tsv",
            source=f"{OUT}/units/source.tsv",
        params:
            src=SRC,
            marker=BCDM.get("marker", "COI-5P"),
            taxa=BCDM.get("taxa", {}),
            countries=BCDM.get("countries", []),
        log:
            f"{OUT}/logs/bcdm_records.log",
        conda:
            "../envs/timegraft.yaml"
        script:
            "../scripts/bcdm_records.py"


if UNITE.get("path"):

    rule unite_records:
        input:
            UNITE["path"],
        output:
            records=f"{OUT}/units/records.tsv",
            source=f"{OUT}/units/source.tsv",
        params:
            src=SRC,
            taxa=UNITE.get("taxa") or {},
            max_per_unit=UNITE.get("max_per_unit"),
            release=UNITE.get("release") or "",
        log:
            f"{OUT}/logs/unite_records.log",
        conda:
            "../envs/timegraft.yaml"
        script:
            "../scripts/unite_records.py"


CHIMERA_CFG = MARKER_CFG.get("chimera") or {}
# the reference set of a reference chimera check is an input, so that a changed file is noticed
CHIMERA_REFERENCE = (CHIMERA_CFG.get("reference") or []) if (
    CHIMERA_CFG.get("enabled") and CHIMERA_CFG.get("method") == "reference") else []


rule its_preprocess:
    input:
        records=SOURCE_RECORDS,
        reference=CHIMERA_REFERENCE,
    output:
        kept=f"{OUT}/units/preprocessed.tsv",
        rejected=f"{OUT}/units/rejected_preprocessing.tsv",
        five_eight_s=f"{OUT}/units/5_8S.fasta",
    params:
        src=SRC,
        extraction=MARKER_CFG.get("extraction") or {},
        chimera=MARKER_CFG.get("chimera") or {},
    threads: 2
    log:
        f"{OUT}/logs/its_preprocess.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/its_preprocess.py"


# with backbone_build.graft_units (#151) the records get graft units for genera in rule split_genera, before any
# other step reads them
KEPT = f"{OUT}/units/filtered.tsv"


rule filter_records:
    input:
        records=RECORDS,
        # records rejected by ITS preprocessing, listed in rejected.tsv with the others
        prior_rejected=f"{OUT}/units/rejected_preprocessing.tsv" if (ITS_EXTRACT or ITS_CHIMERA) else [],
    output:
        kept=f"{OUT}/units/filtered_by_genus.tsv" if GRAFT_UNITS else KEPT,
        rejected=f"{OUT}/units/rejected.tsv",
    params:
        src=SRC,
        marker=config["marker"],
        options=config["markers"][config["marker"]]["filter"],
    log:
        f"{OUT}/logs/filter_records.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/filter_records.py"


rule representatives:
    input:
        KEPT,
    output:
        reps=f"{OUT}/units/representatives.tsv",
        unassigned=f"{OUT}/units/unassigned.tsv",
    params:
        src=SRC,
        max_records=config["max_records_per_unit"],
        genus_agreement=config["genus_agreement"],
        rule=MARKER_CFG.get("representative", "medoid"),
    log:
        f"{OUT}/logs/representatives.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/representatives.py"


rule screen_units:
    input:
        reps=rules.representatives.output.reps,
        unassigned=rules.representatives.output.unassigned,
        records=KEPT,
    output:
        screened=f"{OUT}/units/screened.tsv",
        reps=f"{OUT}/units/screened_representatives.tsv",
        unassigned=f"{OUT}/units/screened_unassigned.tsv",
        calibration=f"{OUT}/units/screening_calibration.tsv",
    params:
        src=SRC,
        marker=config["marker"],
        settings=config["markers"][config["marker"]].get("screening", {}),
        filter=config["markers"][config["marker"]]["filter"],
    threads: 4
    log:
        f"{OUT}/logs/screen_units.log",
    conda:
        "../envs/timegraft.yaml"
    script:
        "../scripts/screen_units.py"
