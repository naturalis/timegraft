"""What a release costs: analysis of the measurement run of #150.

    PYTHONPATH=src python data/compute/analyse.py RUN OUT [--cores 96] [--genus-sizes bold_genus_sizes.tsv]
        [--budget-days 14] [--run-json OUT/run.json]

RUN is the output folder of the measurement run (``results/compute``, made by ``run_node.sh``), OUT where the
tables go (``data/compute/results``). From the run it takes:

- **time per job and per rule**, from Snakemake's job records (``.snakemake/metadata``, the jobs whose outputs
  lie in RUN), summed over jobs as CPU time and counted;
- **time per genus**, from ``provenance.tsv``: alignment (``align_seconds``) and tree (``tree_seconds``), by
  route (``ml``, ``k2p``; ``bionj`` where ``tree`` is not ``auto``) and number of sequences (units and outgroup),
  with a power law ``seconds = a * n ** b`` fitted per part and route;
- **storage**, the size of each output folder, per unit;
- **wall time and peak memory** of the whole run, from ``monitor.py`` (``--run-json``).

It then predicts a release: per 10,000 units at the run's mix of genus sizes, and, with ``--genus-sizes`` (BINs
per genus, from ``genus_sizes.py``), for that set of genera. The genus subtrees are predicted genus by genus
from the fits; every other rule is scaled by the number of units, linearly, which is optimistic for the
searches (screening, placement) whose cost grows faster than that. Days on the node are the CPU time over the
cores or the longest single genus, whichever is larger. Against the budget of Gate 1 (metric 5: 14 days on one
node) it reports whether the release fits, and if not, the fallbacks in the gate's order: a lower size limit for
ML trees, then 50 replicates instead of 100.

Writes ``rules.tsv``, ``genera.tsv``, ``fits.tsv``, ``storage.tsv`` and ``estimate.md`` to OUT.
"""
import argparse
import base64
import csv
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
GENUS_RULES = {"build_shard"}
REPLICATE_RULES = {"replicate_backbone", "replicate_genus", "assemble_replicate", "treeset_diversity"}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, columns=None):
    columns = columns or (list(rows[0]) if rows else [])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def jobs(run: Path, workdir: Path):
    """Snakemake's records of the jobs whose outputs lie in ``run``: (rule, start, end), one per job.

    Snakemake keeps a record per output file; the outputs of one job share its ``job_hash``."""
    by_job = {}
    meta = workdir / ".snakemake" / "metadata"
    run_abs = str(run.resolve())
    for path in meta.iterdir() if meta.exists() else ():
        try:
            target = base64.urlsafe_b64decode(path.name + "=" * (-len(path.name) % 4)).decode()
        except (ValueError, UnicodeDecodeError):
            continue
        target_abs = target if target.startswith("/") else str((workdir / target).resolve())
        if not target_abs.startswith(run_abs):
            continue
        try:
            m = json.load(open(path))
        except (OSError, ValueError):
            continue
        if m.get("rule") and m.get("starttime") is not None and m.get("endtime") is not None:
            key = (m["rule"], m.get("job_hash") or target)
            start, end = by_job.get(key, (m["starttime"], m["endtime"]))
            by_job[key] = (min(start, m["starttime"]), max(end, m["endtime"]))
    return sorted((rule, start, end) for (rule, _), (start, end) in by_job.items())


def merge(base, extra):
    for k, v in extra.items():
        base[k] = merge(dict(base.get(k) or {}), v) if isinstance(v, dict) and isinstance(base.get(k), dict) else v
    return base


def fit(points):
    """Least squares of log seconds on log n: (a, b) of seconds = a * n ** b, or None."""
    pts = [(math.log(n), math.log(s)) for n, s in points if n > 0 and s > 0]
    if len(pts) < 3 or len({x for x, _ in pts}) < 2:
        return None
    mx = statistics.fmean(x for x, _ in pts)
    my = statistics.fmean(y for _, y in pts)
    b = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
    return math.exp(my - b * mx), b


def du(path: Path) -> int:
    try:
        return int(subprocess.run(["du", "-sb", str(path)], capture_output=True, text=True).stdout.split()[0])
    except (IndexError, ValueError):
        return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cores", type=int, default=96)
    ap.add_argument("--genus-sizes", type=Path)
    ap.add_argument("--budget-days", type=float, default=14.0)
    ap.add_argument("--run-json", type=Path)
    ap.add_argument("--large", type=Path, help="timings of the largest genera of BOLD, from large_genera.py")
    ap.add_argument("--workdir", type=Path, default=ROOT)
    ap.add_argument("--n-outgroup", type=int, default=10)
    ap.add_argument("--ml-max-sequences", type=int)
    ap.add_argument("--replicates", type=int)
    ap.add_argument("--configfile", nargs="+", type=Path,
                    default=[ROOT / "config/config.yaml", ROOT / "config/iberia.yaml", ROOT / "data/compute/node.yaml"],
                    help="the configuration of the run, merged in order")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cfg = {}
    for path in a.configfile:
        cfg = merge(cfg, yaml.safe_load(open(path)) or {})
    marker = (cfg.get("markers") or {}).get(cfg.get("marker", "coi"), {})
    ml_max = a.ml_max_sequences or int((marker.get("route") or {}).get("ml_max_sequences", 100))
    replicates = a.replicates if a.replicates is not None else int((cfg.get("replicates") or {}).get("n", 0))

    # time per rule
    per_rule = defaultdict(lambda: {"jobs": 0, "cpu_seconds": 0.0, "longest_job": 0.0})
    for rule, start, end in jobs(a.run, a.workdir):
        r = per_rule[rule]
        r["jobs"] += 1
        r["cpu_seconds"] += end - start
        r["longest_job"] = max(r["longest_job"], end - start)
    write_tsv(a.out / "rules.tsv", [{"rule": k, **v} for k, v in sorted(per_rule.items(), key=lambda kv: -kv[1]["cpu_seconds"])],
              ["rule", "jobs", "cpu_seconds", "longest_job"])

    # time per genus
    prov = read_tsv(a.run / "provenance.tsv")
    units = sum(int(r["n_units"] or 0) for r in prov)
    genera = []
    for r in prov:
        if r["status"] != "subtree":
            continue
        n_out = len([x for x in r.get("outgroup", "").split(";") if x])
        genera.append({"genus": r["genus"], "n_units": int(r["n_units"]), "n_sequences": int(r["n_units"]) + n_out,
                       "route": r.get("route") or r.get("tree_method", ""), "tree_method": r.get("tree_method", ""),
                       "align_seconds": float(r.get("align_seconds") or 0), "tree_seconds": float(r.get("tree_seconds") or 0),
                       "source": "run"})
    if a.large and a.large.exists():
        for r in read_tsv(a.large):
            if r["status"] == "done":
                genera.append({"genus": r["genus"], "n_units": int(r["n_units"]), "n_sequences": int(r["n_sequences"]),
                               "route": r["route"], "tree_method": r["route"], "align_seconds": float(r["align_seconds"]),
                               "tree_seconds": float(r["tree_seconds"]), "source": "large"})
    write_tsv(a.out / "genera.tsv", genera)
    fits = {}
    rows = []
    for part in ("align", "tree"):
        groups = {"all": genera} if part == "align" else defaultdict(list)
        if part == "tree":
            for g in genera:
                groups[g["route"]].append(g)
        for route, gs in groups.items():
            f = fit([(g["n_sequences"], g[f"{part}_seconds"]) for g in gs])
            if f:
                fits[(part, route)] = f
                rows.append({"part": part, "route": route, "genera": len(gs), "a": f[0], "b": f[1],
                             "seconds_total": sum(g[f"{part}_seconds"] for g in gs),
                             "n_min": min(g["n_sequences"] for g in gs), "n_max": max(g["n_sequences"] for g in gs)})
    write_tsv(a.out / "fits.tsv", rows)

    # storage
    storage = []
    for sub in sorted(p for p in a.run.iterdir() if p.is_dir() and not p.name.startswith(".")):
        size = du(sub)
        storage.append({"folder": sub.name, "bytes": size, "bytes_per_unit": size / units if units else 0})
    write_tsv(a.out / "storage.tsv", storage)

    # prediction
    other = {k: v["cpu_seconds"] for k, v in per_rule.items() if k not in GENUS_RULES}
    other_seconds_per_unit = sum(v for k, v in other.items() if k not in REPLICATE_RULES) / units if units else 0
    repl_seconds_per_unit = sum(v for k, v in other.items() if k in REPLICATE_RULES) / units if units else 0
    bytes_per_unit = sum(s["bytes"] for s in storage) / units if units else 0
    # the genus step beyond alignment and tree (outgroups, rooting, dating, rebuilds), per unit
    run_genera = [g for g in genera if g["source"] == "run"]
    shard_rest = sum(per_rule[r]["cpu_seconds"] for r in GENUS_RULES if r in per_rule) \
        - sum(g["align_seconds"] + g["tree_seconds"] for g in run_genera)
    shard_rest_per_unit = max(shard_rest, 0) / units if units else 0

    def genus_cost(n_units, limit):
        if n_units < 2:
            return 0.0, 0.0
        n = n_units + a.n_outgroup
        route = "ml" if n <= limit else "k2p"
        al = fits.get(("align", "all"))
        tr = fits.get(("tree", route)) or fits.get(("tree", "bionj"))
        seconds = (al[0] * n ** al[1] if al else 0) + (tr[0] * n ** tr[1] if tr else 0)
        return seconds, seconds

    def release(sizes, limit, n_rep):
        total_units = sum(sizes)
        per_genus = [genus_cost(n, limit) for n in sizes]
        genus_cpu = sum(c for c, _ in per_genus)
        longest = max((w for _, w in per_genus), default=0)
        genus_cpu += shard_rest_per_unit * total_units
        rest = other_seconds_per_unit * total_units
        repl = repl_seconds_per_unit * total_units * (n_rep / replicates if replicates else 0)
        cpu = genus_cpu + rest + repl
        days = max(cpu / a.cores, longest) / 86400
        return {"units": total_units, "genera": len(sizes), "genus_cpu_h": genus_cpu / 3600, "other_cpu_h": rest / 3600,
                "replicates_cpu_h": repl / 3600, "cpu_h": cpu / 3600, "longest_genus_h": longest / 3600, "days": days,
                "storage_gb": bytes_per_unit * total_units / 1e9}

    run_sizes = [int(r["n_units"] or 0) for r in prov]
    scale = 10000 / units if units else 0
    lines = ["# Cost of a release (#150)", ""]
    run_info = json.load(open(a.run_json)) if a.run_json and a.run_json.exists() else {}
    lines.append(f"Measurement run: {units:,} units in {len(prov):,} genera, {replicates} replicates, "
                 f"ML size limit {ml_max} sequences, on {a.cores} cores.")
    if run_info:
        lines.append(f"Wall time {run_info.get('seconds', 0) / 3600:.2f} h; peak memory {run_info.get('peak_rss_mb', '?')} MB.")
    lines += ["", "## Per 10,000 units, at the run's mix of genus sizes", ""]
    est = release(run_sizes, ml_max, replicates)
    for k in ("genus_cpu_h", "other_cpu_h", "replicates_cpu_h", "cpu_h"):
        lines.append(f"- {k.replace('_', ' ')}: {est[k] * scale:.1f}")
    lines.append(f"- storage (GB): {est['storage_gb'] * scale:.2f}")
    large = [r for r in read_tsv(a.large)] if a.large and a.large.exists() else []
    if large:
        lines += ["", "## The largest genera of BOLD, timed directly", "",
                  "| Genus | Units | Alignment (h) | Tree (h) | Route | Peak memory (MB) | Status |", "| --- | --- | --- | --- | --- | --- | --- |"]
        for r in large:
            h = lambda v: f"{float(v) / 3600:.2f}" if v else ""
            lines.append(f"| {r['genus']} | {r['n_units']} | {h(r.get('align_seconds'))} | {h(r.get('tree_seconds'))} | "
                         f"{r.get('route', '')} | {r.get('peak_rss_mb', '')} | {r['status']} |")
    if a.genus_sizes:
        sizes = [int(r["n_units"]) for r in read_tsv(a.genus_sizes)]
        lines += ["", f"## A release of {sum(sizes):,} units in {len(sizes):,} genera ({a.genus_sizes.name})", ""]
        table = ["| ML size limit | Replicates | CPU hours | Longest genus (h) | Days on the node | Fits the budget |",
                 "| --- | --- | --- | --- | --- | --- |"]
        verdict = None
        for limit in (ml_max, 50, 25, 0):
            for n_rep in (replicates, 50):
                e = release(sizes, limit, n_rep)
                ok = e["days"] <= a.budget_days
                table.append(f"| {limit} | {n_rep} | {e['cpu_h']:,.0f} | {e['longest_genus_h']:.1f} | {e['days']:.1f} | "
                             f"{'yes' if ok else 'no'} |")
                if ok and verdict is None:
                    verdict = (limit, n_rep, e)
        lines += table + [""]
        e0 = release(sizes, ml_max, replicates)
        lines.append(f"Storage: about {e0['storage_gb']:,.0f} GB, scaled from the run's bytes per unit "
                     f"(the tree set's parts grow with the number of replicates).")
        if verdict and verdict[:2] == (ml_max, replicates):
            lines.append(f"**Gate 1, metric 5: passes** at the frozen settings ({verdict[2]['days']:.1f} days).")
        elif verdict:
            lines.append(f"**Gate 1, metric 5: passes only with the fallback** ML size limit {verdict[0]}, "
                         f"{verdict[1]} replicates ({verdict[2]['days']:.1f} days), the first in the gate's order that fits.")
        else:
            lines.append("**Gate 1, metric 5: does not fit** with any fallback of the gate.")
    lines += ["", "Rules other than the genus subtrees are scaled linearly with the number of units, which is optimistic "
              "for the searches (screening, placement) whose cost grows faster. Days are CPU time over the cores, or the "
              "longest single genus where that is longer."]
    (a.out / "estimate.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
