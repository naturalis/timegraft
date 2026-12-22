# Cut to the reference barcodes (#221)

On the #150 slice rerun, 48 genera (0.4%) had only whole-gene COI records. `trim_max_length` then found no record to count the cover over, so their alignments kept the whole gene (up to 1,563 columns). Their crown ages came from about 1,500 bp, while the rate and the saturation plateau were set on the 658 bp barcode.

With `trim_reference: coi`, such an alignment is first cut to the columns that four reference barcodes take when MAFFT adds them (`--add --keeplength`). A reference counts as placed if MAFFT kept at least 80% of its bases. At least three placed references must agree, each within 30 columns of the medians of the first and last columns of all placed ones. The span then runs from the median of their first columns to the median of their last, in whole codons. If MAFFT fails, too few references agree, or the span is shorter than half of `trim_max_length`, nothing is cut, and the genus's `align` records why ("not cut: reference barcodes not placed (...)"; review of PR 230). `trim` then counts the cover over all sequences within that span. The references are in `src/timegraft/data/coi_barcode_references.fasta`: BOLD records of the calibration groups of #83 from Diptera, Coleoptera, Lepidoptera and Characiformes. Every genus with at least one sequence of at most `trim_max_length` bases is aligned exactly as before.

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

The figures above were measured again with the agreement check and were unchanged: the same 26 genera were cut, and `genera.tsv` is identical.

## The slice genera themselves

`slice48.sh` runs the harness twice on srv-0002, at epic-130 and at the branch of #221. Both runs use the 48 genera of the #150 slice whose alignments were longer than 860 columns (`slice_genera.txt`, from `../slice_rerun/genera.tsv`), with the slice's units, backbone and settings. `compare.py` then gives each genus before and after: alignment columns, the overlap screen, status and crown age. Genera whose alignment is not cut must come out the same.

### Result (srv-0002, 22 Dec 2026; base 8e30d5c, after f5cfec5; slice `results/slice210`)

- **The cut.** All 48 genera were cut to the reference barcodes. None was flagged, and no MAFFT error appears in either log. Every one of them had no sequence of at most 700 bases, outgroup included.
- **Alignment length.** The median went from 1,539 to 660 columns; after the cut, alignments range from 624 to 660 columns.
- **Screens and status.** No genus changed status. The overlap screen set nothing aside in either run.
- **Rate-outlier screen.** It now sets one unit aside in three genera, where before it set none aside. `place_units` puts each of the three back in its own genus.

  | genus | units | set aside | outlier z before, after | crown age |
  |---|---|---|---|---|
  | Cardellina | 4 to 3 | BOLD:AAK2617 | 0.73, 15.50 | 3.1536, unchanged (TimeTree) |
  | Hyalenna | 5 to 4 | BOLD:ACQ6690 | 2.75, 3.55 | 6.6330, unchanged (TimeTree) |
  | Pharmacus | 17 to 16 | BOLD:AGK5753 | 2.33, 4.27 | 7.0532 to 6.5557 |

- **Crown ages.** 29 of the 48 crown ages come from TimeTree, and none of those changed. The other 19 use the midpoint of the barcode age and the stem cap, which now comes from the barcode region. For those 19 the median ratio after/before is 1.013, ranging from 0.799 (Chartergus) to 1.140 (Neonetus); 11 got older and 8 younger.
