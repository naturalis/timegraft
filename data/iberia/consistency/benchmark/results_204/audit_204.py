"""Audit the retained outputs of a run204.sh run, after the results review of #204 (review 6451737286).

    python audit_204.py WORK OUT_DIR

Reads only; rebuilds nothing. Exits 1 if an integrity check fails. Writes to OUT_DIR:

- ``integrity.txt``: one line per check:
  1. every expected build (the modes and tolerance arms of WORK/settings.txt on ``clean`` and every seed, the
     modes also on every noise build) is there, with a DONE whose checksums hold;
  2. the frozen cache still matches its DONE; the sha256 of it and of every noise cache; each noise cache made
     again by perturb_cache.py equals the kept one as JSON;
  3. the units still match units.sha256, and each subsample made again by subsample.py equals the kept one;
  4. every sample (clean, seeds and noise builds) has the same topology and the same raw evidence in every mode
     that holds it, node by node: ids asked and picked, what TimeTree found, named and did not find, its raw and
     adjusted ages and estimate counts (check_arms.py compared noise builds only with their clean build);
  5. ``synth_node`` is unique in every build.
- ``outcomes.tsv``: per mode, over the clean build and the subsamples pooled: outcome by check basis (run or
  clade) and by what TimeTree's answer was (a named taxon or an unnamed ancestor), with the treatment each got.
  Flagged outcomes are split into conflicts (wider, narrower, overlap, mismatch: the evidence contradicts the
  node) and missing information (unchecked).
- ``correspondence.tsv``: per ``_corr`` mode and build, the correspondence outcomes, the answers it used as
  wider, and those where an enclosing pick lies outside the parent while the check itself found a match
  (``contradicts``).
- ``bounds.tsv``: per build with bounds, whether the active-set fit settled, its rounds, the bounds in use and
  broken, and the largest factor broken.

Containment is judged on today's synthesis and taxonomy as the run used them (the coverage probes and the
taxonomy of enclosing picks are heuristics); NCBI's own lineages are not fetched again here.
"""
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import dendropy

csv.field_size_limit(10**9)
HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
OUTPUTS = ("backbone.tre", "node_ages.tsv", "metadata.json", "genera.tsv", "crown_ages.tsv")
EVIDENCE = ("query_ids", "query_genera", "timetree_attempt", "timetree_picks", "timetree_correspondence",
            "timetree_unfound", "timetree_evidence", "timetree_found_ids", "timetree_mrca_ncbi", "timetree_age",
            "timetree_adjusted_age", "timetree_n_estimates", "timetree_n_studies", "timetree_estimate_min",
            "timetree_estimate_max", "timetree_ci_low", "timetree_ci_high")
CONFLICT = ("wider", "narrower", "overlap", "mismatch")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows(folder):
    return list(csv.DictReader(open(Path(folder) / "node_ages.tsv"), delimiter="\t"))


def done_ok(folder):
    done = Path(folder) / "DONE"
    if not done.is_file() or not done.stat().st_size:
        return False
    for line in done.read_text().split("\n"):
        if line.strip():
            digest, name = line.split(maxsplit=1)
            f = Path(folder) / name.strip().lstrip("*")
            if not f.is_file() or sha(f) != digest:
                return False
    return True


def topology(folder):
    tree = dendropy.Tree.get(path=str(Path(folder) / "backbone.tre"), schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    return frozenset(frozenset(l.taxon.label for l in n.leaf_iter()) for n in tree.preorder_internal_node_iter())


def settings(work):
    out = {}
    for line in (Path(work) / "settings.txt").read_text().split("\n"):
        if line.strip():
            k, _, v = line.partition(" ")
            out[k] = v.split()
    return out


def basis_outcome(row):
    """The check the mode decides by and its outcome: on whole clades where the build has it, else on the run."""
    clade = (row.get("timetree_clade_check") or "").split(";")[0]
    return ("clade", clade) if clade else ("run", row["timetree_node_check"])


def main():
    work, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = settings(work)
    seeds, noise = cfg.get("seeds", []), cfg.get("noise", [])
    modes, tolerance = cfg.get("modes", []), cfg.get("tolerance", [])
    samples = ["clean", *(f"s{s}" for s in seeds)]
    exp = work / "exp"
    lines, failed = [], False

    def report(ok, text):
        nonlocal failed
        failed |= not ok
        lines.append(f"{'ok  ' if ok else 'FAIL'} {text}")

    # 1. builds
    expected = [(m, s) for m in modes + tolerance for s in samples] + [(m, f"n{k}") for m in modes for k in noise]
    missing = [f"{m}/{s}" for m, s in expected if not done_ok(exp / m / s)]
    extra = sorted(f"{d.parent.name}/{d.name}" for d in exp.glob("*/*") if d.is_dir()
                   and (d.parent.name, d.name) not in set(expected))
    report(not missing, f"1 builds: {len(expected) - len(missing)} of {len(expected)} expected builds done with "
                        f"checksums holding" + (f"; missing or broken: {', '.join(missing[:10])}" if missing else ""))
    lines.append(f"     other folders under exp/: {', '.join(extra) if extra else 'none'}")
    leftovers = sorted(str(p.relative_to(work)) for p in exp.glob("*/*.cache"))
    report(not leftovers, f"1 cache copies left behind: {len(leftovers)}")

    # 2. caches
    frozen = work / "frozen"
    report(done_ok(frozen), f"2 frozen cache matches its DONE; sha256 {sha(frozen / 'cache.json')}, "
                            f"{len(json.load(open(frozen / 'cache.json')))} entries")
    with tempfile.TemporaryDirectory() as tmp:
        for k in noise:
            kept = frozen / f"noise_s{k}.json"
            again = Path(tmp) / f"noise_s{k}.json"
            subprocess.run([sys.executable, str(BENCH / "perturb_cache.py"), str(frozen / "cache.json"), k, str(again)],
                           check=True, stdout=subprocess.DEVNULL)
            same = json.load(open(kept)) == json.load(open(again))
            report(same, f"2 noise cache {k}: sha256 {sha(kept)}; made again, equal as JSON: {'yes' if same else 'no'}")

        # 3. units and subsamples
        units = work / "units"
        sums = [l.split() for l in (work / "units.sha256").read_text().split("\n") if l.strip()]
        bad = [n for d, n in sums if sha(units / n) != d]
        report(not bad, f"3 units match units.sha256" + (f"; changed: {', '.join(bad)}" if bad else ""))
        for s in seeds:
            again = Path(tmp) / f"s{s}"
            subprocess.run([sys.executable, str(BENCH / "subsample.py"), str(units), s, str(again)], check=True,
                           stdout=subprocess.DEVNULL)
            kept = work / "sub" / f"s{s}"
            names = sorted(p.name for p in kept.iterdir() if p.is_file())
            differ = [n for n in names if not (again / n).is_file() or sha(again / n) != sha(kept / n)]
            report(not differ, f"3 subsample s{s}: {len(names)} files, made again identical: "
                               f"{'yes' if not differ else 'no (' + ', '.join(differ) + ')'}; "
                               f"sha256 of representatives.tsv {sha(kept / 'representatives.tsv')}")

    # 4. the same evidence in every arm of a sample
    checked, differ = 0, []
    for sample in samples + [f"n{k}" for k in noise]:
        have = [m for m in modes + tolerance if (exp / m / sample / "node_ages.tsv").exists()]
        if not have:
            continue
        ref = have[0]
        ref_top = topology(exp / ref / sample)
        ref_ev = {r["node"]: tuple(r.get(c, "") for c in EVIDENCE) for r in rows(exp / ref / sample)}
        for m in have[1:]:
            checked += 1
            if topology(exp / m / sample) != ref_top:
                differ.append(f"{m}/{sample}: topology")
                continue
            ev = {r["node"]: tuple(r.get(c, "") for c in EVIDENCE) for r in rows(exp / m / sample)}
            bad = [n for n in ref_ev if ev.get(n) != ref_ev[n]] + [n for n in ev if n not in ref_ev]
            if bad:
                n = bad[0]
                cols = [c for c, a, b in zip(EVIDENCE, ref_ev.get(n, ()), ev.get(n, ())) if a != b]
                differ.append(f"{m}/{sample}: {len(bad)} nodes, first {n} ({', '.join(cols) or 'missing'})")
    report(not differ, f"4 arms: {checked} builds compared with the first mode of their sample on topology and "
                       f"{len(EVIDENCE)} evidence columns, {len(differ)} differ"
                       + (f"; {'; '.join(differ[:5])}" if differ else ""))

    # 5. synth_node unique
    dup = []
    for m, s in expected:
        if (exp / m / s / "node_ages.tsv").exists():
            ids = [r["synth_node"] for r in rows(exp / m / s) if r.get("synth_node")]
            if len(ids) != len(set(ids)):
                dup.append(f"{m}/{s} ({len(ids) - len(set(ids))} repeated)")
    report(not dup, f"5 synth_node unique in every build" + (f"; not in {', '.join(dup[:10])}" if dup else ""))

    (out_dir / "integrity.txt").write_text("\n".join(lines) + "\n")

    # descriptive: outcomes and treatments, clean and subsamples pooled
    with open(out_dir / "outcomes.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["mode", "builds", "basis", "answer", "outcome", "kind", "treatment", "count"])
        for m in modes + tolerance:
            c = Counter()
            for s in samples:
                for r in rows(exp / m / s):
                    if not r["timetree_age"]:
                        continue
                    basis, oc = basis_outcome(r)
                    named = "named" if (r.get("timetree_check_evidence") or "").startswith("taxon") else "unnamed"
                    kind = "conflict" if oc in CONFLICT else "missing information" if oc == "unchecked" else "no flag"
                    use = (r.get("timetree_check_use") or "kept").split(":")[0]
                    if ";used" in (r.get("timetree_correspondence_check") or ""):
                        use += " (correspondence)"
                    c[(basis, named, oc, kind, use)] += 1
            for k, v in sorted(c.items()):
                w.writerow([m, "clean+seeds", *k, v])

    with open(out_dir / "correspondence.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["mode", "build", "outcome", "count", "used as wider", "contradicts a match"])
        for m in (m for m in modes + tolerance if "_corr" in m):
            for s in samples:
                c, used, contra = Counter(), Counter(), Counter()
                for r in rows(exp / m / s):
                    if not r["timetree_age"]:
                        continue
                    v = r.get("timetree_correspondence_check") or ""
                    o = v.split(";")[0]
                    c[o] += 1
                    used[o] += ";used" in v
                    contra[o] += ";contradicts" in v
                for o in sorted(c):
                    w.writerow([m, s, o, c[o], used[o], contra[o]])

    with open(out_dir / "bounds.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        keys = ("total", "upper", "lower", "settled", "rounds", "in_use", "calibrating", "merged", "broken_in_use",
                "max_factor_in_use", "broken_not_in_use", "max_factor_not_in_use")
        w.writerow(["mode", "build", *keys])
        for m, s in expected:
            p = exp / m / s / "metadata.json"
            if not p.exists():
                continue
            b = json.load(open(p))["ages"].get("node_check", {}).get("bounds") or {}
            if b.get("total"):
                w.writerow([m, s, *(b.get(k, "") for k in keys)])

    print((out_dir / "integrity.txt").read_text(), end="")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
