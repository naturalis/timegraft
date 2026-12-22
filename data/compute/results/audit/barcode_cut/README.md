# Cut to the reference barcodes (#221)

On the #150 slice rerun, 48 genera (0.4%) had only whole-gene COI records. `trim_max_length` then found no record to count the cover over, so their alignments kept the whole gene (up to 1,563 columns). Their crown ages came from about 1,500 bp, while the rate and the saturation plateau were set on the 658 bp barcode.

With `trim_reference: coi`, such an alignment is first cut to the columns that four reference barcodes take when MAFFT adds them (`--add --keeplength`). The span runs from the median of their first columns to the median of their last, in whole codons. `trim` then counts the cover over all sequences within that span. The references are in `src/timegraft/data/coi_barcode_references.fasta`: BOLD records of the calibration groups of #83 from Diptera, Coleoptera, Lepidoptera and Characiformes. Every genus with at least one sequence of at most `trim_max_length` bases is aligned exactly as before.

## Check against known truth

`check.py` uses the 28 genera of the #83 calibration records (`data/calibration/records_*.tsv.gz`) that have at least 3 whole-gene records (over 1,000 bp) and 3 barcodes (640 to 670 bp). Each genus is aligned twice, as the workflow does (codon, trim 0.5, trim_max_length 700):

- **truth:** its whole-gene records together with its barcodes, so the barcodes' cover finds the region (#210);
- **test:** its whole-gene records alone, with the reference cut.

For each whole-gene record, the check compares where its cut piece starts and ends in its own sequence. The reference records are left out of every genus.

| | records |
|---|---|
| both ends within 3 bases (one codon) | 118 of 148 |
| both ends within 6 bases | 138 |
| within 15 bases (Ips: its barcodes span 666 bases, the references 660) | 145 |
| shorter: the record begins inside the barcode and `trim` 0.5 cuts the overhang of the others (Cylas 2, Uleiota 1) | 3 |

Two genera (Aegosoma, Parapolybia) are not in the table. For them, MAFFT 7.525 in the sandbox crashed in the codon alignment's `--addfragments` step, which comes before the cut, in both arms. Every genus that was aligned was cut (`align` ends in "cut to the reference barcodes"), from 1,092 to 1,542 columns down to 453 to 660. Per-record figures are in `genera.tsv`.

Run, from the repository root, with MAFFT on the path (about 2 minutes):

    PYTHONPATH=src python data/compute/results/audit/barcode_cut/check.py data/compute/results/audit/barcode_cut/genera.tsv
