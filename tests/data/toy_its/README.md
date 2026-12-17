# Fungal ITS toy set (#113)

A small ITS run for tests and examples, read with `config.yaml` on top of `config/config.yaml`.

- `unite.fasta`: 18 records from the UNITE general FASTA release for Fungi of 19 February 2025 (version 10.0, dynamic species hypotheses with singletons, untrimmed file `sh_general_release_dynamic_s_19.02.2025_dev.fasta`), unchanged: four reference sequences (`refs`) each of *Suillus*, *Rhizopogon*, *Boletus* and *Tylopilus*, one Boletaceae species hypothesis without a genus, and one *Lactifluus* (Russulales), which the taxa filter of `config.yaml` leaves out. Source: UNITE (https://unite.ut.ee; Abarenkov et al. 2024, Nucleic Acids Research 52: D791–D797, https://doi.org/10.1093/nar/gkad1039).
- `asvs.fasta`, `asv_table.tsv`: five ASVs in two soil samples. Four are the ITS2 of toy records with one or two substitutions; one is the ITS2 of the *Lactifluus* record, which has no genus in the run and is left unplaced.
- `backbone.tre`: an invented dated backbone of the four genera (ages in Ma, not real estimates).
- `crown_ages.tsv`: empty, so crowns come from the stem fraction of the ITS defaults.
