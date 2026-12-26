"""The inputs of the release gate when the default arm divides genera into graft units (#151, #257).

    python graft_inputs.py whole UNITS OUT
    python graft_inputs.py divide --repo REPO --units WHOLE --taxonomy FILE --otol DIR --out OUT [--overlay FILE ...]
                                  [--threads N]

``whole`` writes the units of a run with the names the genera had before the division, for the legacy arm, which has
the option off. Where UNITS has ``filtered_by_genus.tsv``, the records have to come out equal to it.
``divide`` divides the genera of WHOLE again with another OTT taxonomy, by the workflow's own ``split_genera.py``. An
injected error is one of the taxonomy, and so also reaches the step that divides genera: dividing with the unchanged
taxonomy would keep that error from the option. ``screen.py`` then has to be run on OUT.
"""

import argparse
import os
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

from backbone import settings_for
from timegraft.graftunits import genus_name, rename
from timegraft.seqio import read_tsv, write_tsv

NAMES = ("genus", "best_other_genus")


def whole(units, out):
    out.mkdir(parents=True, exist_ok=True)
    for name in ("representatives.tsv", "filtered.tsv", "screened.tsv"):
        rows = read_tsv(units / name)
        columns = list(rows[0])
        write_tsv(out / name, ({**r, **{k: genus_name(r[k]) for k in NAMES if r.get(k)}} for r in rows), columns)
    before = units / "filtered_by_genus.tsv"
    if before.exists() and before.read_bytes() != (out / "filtered.tsv").read_bytes():
        raise SystemExit(f"{units}: the records are not those of filtered_by_genus.tsv with other genus names")
    if (units / "unassigned.tsv").exists():
        link(units / "unassigned.tsv", out / "unassigned.tsv")


def link(target, path):
    if path.is_symlink() or path.exists():
        path.unlink()
    os.symlink(target.resolve(), path)


def divide(repo, records, reps, taxonomy, otol, out, cfg, threads=4):
    """Write ``filtered.tsv``, ``representatives.tsv`` and the tables of graft units to ``out``, for the records and
    representatives of whole genera."""
    out.mkdir(parents=True, exist_ok=True)
    marker = cfg["markers"][cfg["marker"]]
    synthesis = Path(otol) / cfg["backbone_build"].get("synthesis", "opentree16.1")
    runpy.run_path(f"{repo}/workflow/scripts/split_genera.py", init_globals={"snakemake": SimpleNamespace(
        input=SimpleNamespace(records=str(records), synth=str(synthesis / "labelled_supertree.tre"),
                              taxonomy=str(taxonomy), annotations=str(synthesis / "annotations.json")),
        output=SimpleNamespace(records=str(out / "filtered.tsv"), units=str(out / "graft_units.tsv"),
                               members=str(out / "graft_unit_members.tsv")),
        params=SimpleNamespace(src=f"{repo}/src", context=cfg["backbone_build"].get("context"),
                               max_records=cfg["max_records_per_unit"], genus_agreement=cfg["genus_agreement"],
                               rule=marker.get("representative", "medoid"), placement=marker["placement"]),
        log=[str(out / "split_genera.log")], threads=threads)})
    rows = read_tsv(reps)
    write_tsv(out / "representatives.tsv", rename(rows, read_tsv(out / "graft_unit_members.tsv")), list(rows[0]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    step = sub.add_parser("whole")
    step.add_argument("units", type=Path)
    step.add_argument("out", type=Path)
    step = sub.add_parser("divide")
    for name in ("repo", "units", "taxonomy", "otol", "out"):
        step.add_argument(f"--{name}", type=Path, required=True)
    step.add_argument("--overlay", action="append", default=[])
    step.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    if args.step == "whole":
        whole(args.units, args.out)
    else:
        divide(args.repo, args.units / "filtered.tsv", args.units / "representatives.tsv", args.taxonomy, args.otol,
               args.out, settings_for(args.repo, args.overlay), args.threads)
        link(args.units / "unassigned.tsv", args.out / "unassigned.tsv")


if __name__ == "__main__":
    sys.exit(main())
