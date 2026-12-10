"""ITS preprocessing (#113): cut out the ITS region with ITSx, then look for chimeras with VSEARCH.

Records rejected here are written with their reason and added to ``units/rejected.tsv`` by the record filter.
The 5.8S of every record in which ITSx found it goes to ``units/5_8S.fasta``, for coarse placement.
"""

import logging
import sys

sys.path.insert(0, snakemake.params.src)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO, format="%(message)s")

from timegraft.its import chimeras, extract
from timegraft.seqio import read_records, write_fasta, write_tsv

extraction = dict(snakemake.params.extraction)
chimera = dict(snakemake.params.chimera)
records = read_records(snakemake.input.records)
columns = list(records[0].keys()) if records else ["record_id", "unit_id", "genus", "sequence"]
rejected, five_eight = [], []
kept = records
if extraction.get("enabled"):
    kept, out, five_eight = extract(kept, region=extraction.get("region", "ITS2"), taxa=extraction.get("taxa", "F"),
                                    cpu=snakemake.threads, executable=extraction.get("executable") or "ITSx")
    rejected += out
    logging.info("extraction of %s: kept %d of %d records; %d without the region; 5.8S found in %d",
                 extraction.get("region", "ITS2"), len(kept), len(records), len(out), len(five_eight))
if chimera.get("enabled"):
    before = len(kept)
    kept, out = chimeras(kept, method=chimera.get("method", "denovo"), reference=str(snakemake.input.reference) if snakemake.input.reference else None,
                         threads=snakemake.threads)
    rejected += out
    logging.info("chimera check (%s): %d of %d records flagged", chimera.get("method", "denovo"), len(out), before)
write_tsv(snakemake.output.kept, kept, columns)
write_tsv(snakemake.output.rejected, rejected, ["record_id", "unit_id", "genus", "reason"])
write_fasta(snakemake.output.five_eight_s, five_eight)
