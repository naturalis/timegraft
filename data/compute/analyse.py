"""What a release costs: analysis of the measurement run of #150.

    PYTHONPATH=src python data/compute/analyse.py RUN OUT [--cores 96] [--genus-sizes bold_genus_sizes.tsv]
        [--budget-days 14] [--run-json OUT/run.json]

RUN is the output folder of the measurement run (``results/compute``, made by ``run_node.sh``), OUT where the
tables go (``data/compute/results``). From the run it takes:

- **time per job and per rule**, from Snakemake's job records (``.snakemake/metadata``, the jobs whose outputs
  lie in RUN): jobs, their summed wall times and the longest;
- **time per genus**, from ``provenance.tsv``: alignment (``align_seconds``) and tree (``tree_seconds``), by
  route (``ml``, ``k2p``; ``bionj`` where ``tree`` is not ``auto``) and number of sequences (units and outgroup),
  with a power law ``seconds = a * n ** b`` fitted per part and route;
- **storage**, the size of each output folder, per unit;
- **wall time and peak memory** of the whole run, from ``monitor.py`` (``--run-json``).

It then predicts a release: per 10,000 units at the run's mix of genus sizes, and, with ``--genus-sizes`` (BINs
per genus, from ``genus_sizes.py``), for that set of genera. The genus subtrees are predicted genus by genus
from the fits; a size or route without a fit is not predicted, rather than taken as free. Every other rule is
scaled by the number of units, linearly, which is optimistic for the searches (screening, placement) whose cost
grows faster than that. Days on the node add up the steps: a rule run as one job takes its scaled wall time, a
rule run as many jobs its summed time over the cores or its longest job. Against the budget of Gate 1 (metric 5: 14 days on one
node) it reports whether the release fits, and if not, the fallbacks in the gate's order: a lower size limit for
ML trees, then 50 replicates instead of 100.

Two options replace assumptions with measurements of the scaling slice (``run_slice.sh``):

- ``--scaling scaling.tsv`` (from ``slice_scaling.py``): the rules listed there are scaled by
  ``(units / run units) ** exponent`` instead of linearly;
- ``--sharded RULE ...``: the rules of the tree set listed are costed as one job per replicate, as they would run
  once sharded (#152), as many at a time as the cores and the node's memory allow (``--node-memory-gib``, 90% of
  it usable), with the memory per job from ``scaling.tsv``.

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
PER_REPLICATE_RULES = {"assemble_replicate"}  # one job per replicate tree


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
    ap.add_argument("--scaling", type=Path, help="exponents per rule, from slice_scaling.py")
    ap.add_argument("--sharded", nargs="*", default=[], help="tree-set rules to cost as one job per replicate")
    ap.add_argument("--node-memory-gib", type=float, default=1154.0)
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
    scaling = {r["rule"]: r for r in read_tsv(a.scaling)} if a.scaling else {}
    exponents = {rule: float(r["exponent"]) for rule, r in scaling.items()}
    for rule in a.sharded:
        if rule not in REPLICATE_RULES or rule in PER_REPLICATE_RULES:
            raise SystemExit(f"--sharded: {rule} is not a rule of the tree set run as one job")

    # time per rule
    per_rule = defaultdict(lambda: {"jobs": 0, "job_seconds": 0.0, "longest_job": 0.0})
    for rule, start, end in jobs(a.run, a.workdir):
        r = per_rule[rule]
        r["jobs"] += 1
        r["job_seconds"] += end - start
        r["longest_job"] = max(r["longest_job"], end - start)
    write_tsv(a.out / "rules.tsv", [{"rule": k, **v} for k, v in sorted(per_rule.items(), key=lambda kv: -kv[1]["job_seconds"])],
              ["rule", "jobs", "job_seconds", "longest_job"])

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

    # prediction. A rule run as one job (screening, placement, the backbone, the graft, the replicate backbones)
    # is a step of its own: its wall time scales with the number of units and nothing runs beside it. A rule run
    # as many jobs (the genus shards, the replicate genus shards, the replicate trees) spreads over the cores, one
    # core per job as node.yaml sets: its wall time is its summed job time over the cores, or its longest job,
    # whichever is longer. The steps are added up as if none overlapped, which the workflow's dependencies allow
    # only in part, so the days are an upper bound on that account.
    bytes_per_unit = sum(s["bytes"] for s in storage) / units if units else 0
    # the genus step beyond alignment and tree (outgroups, rooting, dating, rebuilds), per unit
    run_genera = [g for g in genera if g["source"] == "run"]
    shard_rest = sum(per_rule[r]["job_seconds"] for r in GENUS_RULES if r in per_rule) \
        - sum(g["align_seconds"] + g["tree_seconds"] for g in run_genera)
    shard_rest_per_unit = max(shard_rest, 0) / units if units else 0

    def genus_cost(n_units, limit):
        """Seconds of one genus, from the fits; raises KeyError naming the missing fit rather than guess."""
        if n_units < 2:
            return 0.0
        n = n_units + a.n_outgroup
        route = "ml" if n <= limit else "k2p"
        if ("align", "all") not in fits:
            raise KeyError("alignment")
        # a run with tree: bionj builds what the k2p route builds (K2P distances, BioNJ)
        tree = fits.get(("tree", route)) or (fits.get(("tree", "bionj")) if route == "k2p" else None)
        if tree is None:
            raise KeyError(f"tree, route {route}")
        al = fits[("align", "all")]
        return al[0] * n ** al[1] + tree[0] * n ** tree[1]

    def release(sizes, limit, n_rep):
        """The release: job hours per part, and days on the node; ``missing`` names a fit the prediction lacks."""
        total_units = sum(sizes)
        f = total_units / units if units else 0
        try:
            per_genus = [genus_cost(n, limit) for n in sizes]
        except KeyError as e:
            return {"missing": f"no measurement of the {e.args[0]}"}
        genus_jobs = sum(per_genus) + shard_rest_per_unit * total_units
        steps = {"genus subtrees": max(genus_jobs / a.cores, max(per_genus, default=0))}
        hours = {"genus": genus_jobs, "other": 0.0, "replicates": 0.0}
        sharding = {}
        for rule, r in per_rule.items():
            if rule in GENUS_RULES or rule == "all":
                continue
            # by the measured exponent where the slice gives one, otherwise linearly
            g = f ** exponents[rule] if rule in exponents else f
            k = g * (n_rep / replicates if rule in REPLICATE_RULES and replicates else 1)
            if rule in PER_REPLICATE_RULES and replicates:  # one job per replicate: more jobs, not longer ones
                total, longest = r["job_seconds"] * g * n_rep / replicates, r["longest_job"] * g
            else:
                total, longest = r["job_seconds"] * k, r["longest_job"] * k
            hours["replicates" if rule in REPLICATE_RULES else "other"] += total
            if rule in a.sharded and replicates and n_rep:
                # one job per replicate, as many at a time as the cores and the memory allow, in waves
                per_job = total / n_rep
                slots = a.cores
                mem = (scaling.get(rule) or {}).get("release_memory_gib")
                if mem:
                    # per job at the release's size, scaled to this release's units
                    per_job_gib = float(mem) * total_units / float(scaling[rule]["release_units"])
                    slots = max(1, min(a.cores, int(0.9 * a.node_memory_gib // per_job_gib)))
                sharding[rule] = (slots, per_job / 3600)
                steps[rule] = math.ceil(n_rep / slots) * per_job
            else:
                steps[rule] = longest if r["jobs"] == 1 else max(total / a.cores, longest)
        return {"units": total_units, "genera": len(sizes), "genus_h": hours["genus"] / 3600,
                "other_h": hours["other"] / 3600, "replicates_h": hours["replicates"] / 3600,
                "job_h": sum(hours.values()) / 3600, "longest_genus_h": max(per_genus, default=0) / 3600,
                "days": sum(steps.values()) / 86400, "steps": steps, "storage_gb": bytes_per_unit * total_units / 1e9,
                "sharding": sharding}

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
    if "missing" in est:
        lines.append(f"Not predicted: {est['missing']}.")
    else:
        # the genus step by route, as measured in the run (alignment and tree), and the rest of the genus step
        by_route = defaultdict(lambda: {"genera": 0, "units": 0, "align": 0.0, "tree": 0.0})
        for g in run_genera:
            r = by_route[g["route"] or "?"]
            r["genera"] += 1
            r["units"] += g["n_units"]
            r["align"] += g["align_seconds"]
            r["tree"] += g["tree_seconds"]
        h = lambda seconds: seconds * scale / 3600
        lines.append(f"- job hours, point tree (no replicates): {(est['genus_h'] + est['other_h']) * scale:.1f}")
        lines.append(f"  - genus subtrees: {est['genus_h'] * scale:.1f}, of which by route:")
        for route, r in sorted(by_route.items()):
            lines.append(f"    - {route} ({r['genera']:,} genera, {r['units']:,} units in the run): alignment "
                         f"{h(r['align']):.2f}, tree {h(r['tree']):.2f}")
        lines.append(f"    - rest of the genus step (outgroups, rooting, dating, rebuilds): {h(max(shard_rest, 0)):.2f}")
        lines.append(f"  - other rules (screening, placement, backbone, graft): {est['other_h'] * scale:.1f}")
        lines.append(f"- job hours, tree set ({replicates} replicates): {est['replicates_h'] * scale:.1f}")
        lines.append(f"- job hours, point tree and tree set: {est['job_h'] * scale:.1f}")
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
        table = ["| ML size limit | Replicates | Job hours | Longest genus (h) | Days on the node | Fits the budget |",
                 "| --- | --- | --- | --- | --- | --- |"]
        verdict, frozen = None, None
        # the gate's order: every lower ML size limit at the full tree set first, then 50 replicates
        for n_rep in dict.fromkeys((replicates, 50)):
            for limit in dict.fromkeys((ml_max, 50, 25, 0)):
                e = release(sizes, limit, n_rep)
                if "missing" in e:
                    table.append(f"| {limit} | {n_rep} | {e['missing']} | | | not judged |")
                    continue
                ok = e["days"] <= a.budget_days
                table.append(f"| {limit} | {n_rep} | {e['job_h']:,.0f} | {e['longest_genus_h']:.1f} | {e['days']:.1f} | "
                             f"{'yes' if ok else 'no'} |")
                if (limit, n_rep) == (ml_max, replicates):
                    frozen = e
                if ok and verdict is None:
                    verdict = (limit, n_rep, e)
        lines += table + [""]
        if frozen:
            slowest = sorted(frozen["steps"].items(), key=lambda kv: -kv[1])[:3]
            lines.append("Longest steps at the frozen settings: "
                         + "; ".join(f"{k} {v / 3600:.1f} h" for k, v in slowest) + ".")
            lines.append(f"Storage: about {frozen['storage_gb']:,.0f} GB, scaled from the run's bytes per unit.")
            for rule, (slots, per_job_h) in sorted(frozen["sharding"].items()):
                lines.append(f"Sharded by replicate: {rule}, {replicates} jobs of {per_job_h:.1f} h each, "
                             f"{slots} at a time (cores and memory).")
        # what the verdict rests on: single-job rules that take a tenth of the time or more and are scaled
        # linearly, without a measured exponent, and rules costed as sharded that are not sharded yet
        basis = frozen or (verdict[2] if verdict else None)
        linear = sorted(rule for rule, r in per_rule.items()
                        if r["jobs"] == 1 and rule not in exponents and rule not in GENUS_RULES and rule != "all"
                        and basis and basis["days"] and basis["steps"].get(rule, 0) / 86400 >= 0.1 * basis["days"])
        condition = ""
        if linear:
            condition += " under linear scaling only"
        if a.sharded:
            condition += f", on condition that {', '.join(a.sharded)} is sharded by replicate (#152)"
        if frozen and verdict and verdict[:2] == (ml_max, replicates):
            lines.append(f"**Gate 1, metric 5: passes{condition}** at the frozen settings ({verdict[2]['days']:.1f} days).")
        elif verdict:
            lines.append(f"**Gate 1, metric 5: passes only with the fallback** ML size limit {verdict[0]}, "
                         f"{verdict[1]} replicates ({verdict[2]['days']:.1f} days), the first in the gate's order that "
                         f"fits{';' + condition if condition else ''}.")
        if verdict and linear:
            many = len(linear) > 1
            lines.append(f"Not yet measured: how {', '.join(linear)} {'grow' if many else 'grows'} with the number of "
                         f"units. {'Each runs' if many else 'It runs'} as one job and takes a tenth or more of the "
                         "predicted time, scaled here linearly; the scaling slice (run_slice.sh) measures "
                         f"{'their exponents' if many else 'its exponent'}.")
        elif verdict:
            pass  # the verdict line above says it all; nothing rests on linear scaling
        elif any("not judged" in row for row in table):
            lines.append("**Gate 1, metric 5: not judged**: a measurement the prediction needs is missing (above).")
        else:
            lines.append("**Gate 1, metric 5: does not fit** with any fallback of the gate.")
    if exponents:
        scaled = "; ".join(f"{rule} {b:.2f}" for rule, b in sorted(exponents.items()))
        how = (f"Scaled by the exponents measured on the slice ({a.scaling.name}: {scaled}); every other rule is "
               "scaled linearly with the number of units.")
    else:
        how = ("Every other rule is scaled linearly with the number of units, which is optimistic for the searches "
               "(screening, placement) whose cost grows faster.")
    lines += ["", f"Genus subtrees are predicted genus by genus from the fits. {how} A "
              "rule run as one job is a step of its own, its wall time scaled; a rule run as many jobs spreads over the "
              "cores, or takes its longest job. The steps are added as if none overlapped. Job hours are summed wall "
              "times of jobs, not CPU hours: a job with several threads counts once."]
    (a.out / "estimate.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
