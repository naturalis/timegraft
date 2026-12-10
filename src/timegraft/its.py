"""Preprocessing of fungal ITS records: region extraction with ITSx and a chimera check with VSEARCH (#113).

ITS records come with variable flanks: parts of the small subunit (SSU), 5.8S and large subunit (LSU) genes
that are conserved across fungi and would make unrelated sequences look alike to k-mer distances. ITSx finds
the regions with HMMs and cuts out the one that forms the unit sequence: ``ITS1``, ``ITS2`` or ``full``
(ITS1, 5.8S and ITS2). The 5.8S of each record is kept separately, for coarse placement of ASVs not identified
to genus. Records in which ITSx does not find the region are rejected, with the reason.

Chimeras, sequences joined from two templates during PCR, are looked for with UCHIME as VSEARCH implements it:
``denovo`` (each sequence against the more abundant sequences of the same set; identical sequences are counted
as abundance), or ``reference`` (against a reference set of non-chimeric sequences, such as UNITE's UCHIME
reference data set).
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from .seqio import write_fasta

REGIONS = {"ITS1": "ITS1", "ITS2": "ITS2", "full": "full"}
FIVE_EIGHT_S = "5_8S"


def _read_fasta(path: Path) -> dict[str, str]:
    out, name, chunks = {}, None, []
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(chunks)
            # with --preserve T, ITSx keeps the header; our neutral names have no spaces or bars
            name, chunks = line[1:].split()[0].split("|")[0], []
        elif line:
            chunks.append(line)
    if name is not None:
        out[name] = "".join(chunks)
    return out


def extract(records: list[dict], region: str = "ITS2", taxa: str = "F", cpu: int = 1,
            executable: str = "ITSx") -> tuple[list[dict], list[dict], list[tuple[str, str]]]:
    """Cut the ``region`` out of every record's sequence with ITSx.

    ``taxa`` is ITSx's profile set (``-t``; ``F`` for fungi). Returns the kept records, with ``sequence``
    replaced by the region; the rejected ones, with ``reason`` ``no_<region>`` (ITSx found no such region);
    and the 5.8S of each record in which ITSx found it, as
    (record_id, sequence).
    """
    if region not in REGIONS:
        raise ValueError(f"extraction region must be one of {sorted(REGIONS)}, not {region!r}")
    program = shutil.which(executable)
    if program is not None:
        program = os.path.abspath(program)  # ITSx runs in a temporary folder, where a relative path breaks
    if program is None:
        raise RuntimeError(f"{executable} not found on PATH; install ITSx (bioconda itsx) or set "
                           "markers.its.extraction.enabled: false")
    if not records:
        return [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.fasta"
        write_fasta(src, [(f"r{i}", r["sequence"].replace("-", "")) for i, r in enumerate(records)])
        prefix = Path(tmp) / "itsx"
        command = [program, "-i", str(src), "-o", str(prefix), "-t", taxa, "--cpu", str(cpu), "--preserve", "T",
                   "--save_regions", "ITS1,5.8S,ITS2", "--complement", "T",  # the full region is always written
                   "--silent", "T", "--graphical", "F", "--positions", "F", "--not_found", "F", "--summary", "F",
                   "--detailed_results", "F"]
        # ITSx writes a temporary folder in the working directory, so it runs in the temporary one
        result = subprocess.run(command, capture_output=True, text=True, cwd=tmp)
        written = Path(f"{prefix}.ITS1.fasta").exists()  # --save_regions writes it even when empty
        if result.returncode != 0 or not written or "ERROR" in result.stdout + result.stderr:
            raise RuntimeError(f"ITSx failed ({result.returncode}): {(result.stdout + result.stderr)[-2000:]}")
        found = _read_fasta(Path(f"{prefix}.{REGIONS[region]}.fasta"))
        five_eight = _read_fasta(Path(f"{prefix}.{FIVE_EIGHT_S}.fasta"))
    kept, rejected = [], []
    for i, record in enumerate(records):
        seq = found.get(f"r{i}", "").upper()
        if not seq:
            rejected.append({**record, "reason": f"no_{region}"})
        else:
            kept.append({**record, "sequence": seq})
    return kept, rejected, [(records[int(k[1:])]["record_id"], v.upper()) for k, v in sorted(
        five_eight.items(), key=lambda kv: int(kv[0][1:]))]


def chimeras(records: list[dict], method: str = "denovo", reference: str | None = None, threads: int = 1,
             executable: str = "vsearch") -> tuple[list[dict], list[dict]]:
    """Split ``records`` into non-chimeric and chimeric (``reason`` ``chimera``) with VSEARCH's UCHIME.

    ``denovo``: identical sequences are merged first and their count is the abundance UCHIME needs; a sequence
    is flagged if it is a chimera of more abundant ones. ``reference``: each sequence is checked against the
    FASTA file ``reference``. Sequences UCHIME cannot decide on are kept.
    """
    if method not in ("denovo", "reference"):
        raise ValueError(f"chimera method must be denovo or reference, not {method!r}")
    if method == "reference" and not reference:
        raise ValueError("chimera method reference needs a reference FASTA file (chimera.reference)")
    program = shutil.which(executable)
    if program is None:
        raise RuntimeError(f"{executable} not found on PATH")
    program = os.path.abspath(program)
    if not records:
        return [], []
    groups: dict[str, list[int]] = defaultdict(list)
    for i, record in enumerate(records):
        groups[record["sequence"].replace("-", "").upper()].append(i)
    uniques = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[1][0]))
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.fasta"
        write_fasta(src, [(f"u{j};size={len(idx)}", seq) for j, (seq, idx) in enumerate(uniques)])
        bad = Path(tmp) / "chimeras.fasta"
        if method == "denovo":
            command = [program, "--uchime_denovo", str(src)]
        else:
            command = [program, "--uchime_ref", str(src), "--db", str(reference)]
        command += ["--chimeras", str(bad), "--threads", str(threads), "--quiet", "--sizein"]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"vsearch failed ({result.returncode}): {result.stderr[-2000:]}")
        flagged = {name.split(";")[0] for name in _read_fasta(bad)}
    chimeric = {i for j, (_, idx) in enumerate(uniques) if f"u{j}" in flagged for i in idx}
    kept = [r for i, r in enumerate(records) if i not in chimeric]
    rejected = [{**r, "reason": "chimera"} for i, r in enumerate(records) if i in chimeric]
    return kept, rejected
