"""Known-answer test of #151: does the option find two genera again that were given one name?

``run_known.py 151`` runs all steps and the backbones between them. The rules are in ``GATE.md`` (rule 5).

:func:`make` draws the pairs and writes, per seed, the records and representatives (``merged/``) and the OTT taxonomy
with each pair as one genus: a new identifier, a neutral name, neutral names for its species. The species keep their
OTT identifiers, through which the synthesis knows them. Which genus a BIN is of is in ``truth.tsv`` only, which no
step but :func:`score` reads. :func:`split` runs the workflow's own ``split_genera.py`` on that.
"""

from __future__ import annotations

import math
import random
import runpy
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median
from types import SimpleNamespace

import dendropy
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path[:0] = [str(REPO / "src"), str(REPO / "data/iberia/consistency/benchmark")]

from backbone import settings_for  # noqa: E402
from timegraft.graftunits import check, genus_name, rename, species_of_units  # noqa: E402
from timegraft.otol_static import SynthTree, Taxonomy, synthesis_support  # noqa: E402
from timegraft.seqio import read_tsv, write_tsv  # noqa: E402

SEEDS, N_PAIRS, N_CONTROLS, FEWEST = 5, 50, 50, 30
RECOVERED = PURE = 0.95
KINDS = ("family", "order", "control")
PAIR_COLUMNS = ("name", "kind", "genus_a", "genus_b", "units_a", "units_b", "evidence")
TRUTH_COLUMNS = ("unit_id", "name", "genus", "kind")
SEED_COLUMNS = ("seed", "pairs", "pairs_family", "pairs_order", "controls", "units", "recovered", "share_recovered",
                "recovered_family", "units_family", "recovered_order", "units_order", "recovered_by_species",
                "units_by_species", "recovered_by_neighbour", "units_by_neighbour", "missing", "controls_divided",
                "clades_divided", "not_in_backbone", "error_off", "error_on",
                "better")


def otol_files(otol: Path) -> tuple[Path, Path, Path, dict]:
    cfg = settings_for(str(REPO))
    bb = cfg["backbone_build"]
    synthesis, taxonomy = otol / bb.get("synthesis", "opentree16.1"), otol / bb.get("taxonomy", "ott3.7.3")
    return synthesis / "labelled_supertree.tre", synthesis / "annotations.json", taxonomy / "taxonomy.tsv", cfg


class Pool:
    """The genera that can be paired, and what the synthesis says about a pair of them."""

    def __init__(self, reps: list[dict], records: list[dict], genera: list[dict], synth: SynthTree, taxonomy: Taxonomy,
                 support):
        self.synth, self.size = synth, synth.subtree_sizes()
        self.units = Counter(r["genus"] for r in reps)
        names = species_of_units(records, {r["unit_id"]: r["genus"] for r in reps})
        genus_of = synth.tip_genera(taxonomy)
        run = [m["ott_id"] for m in taxonomy.genus.values() if m["ott_id"] is not None]
        # tips that are a species, not a genus the synthesis has no species of
        named = {f"ott{u}" for g in taxonomy.genus for u, _ in taxonomy.species.get(g, [])}
        species = np.array([label in named for label in synth.label], dtype=bool)
        in_run = np.isin(genus_of, run) & (genus_of >= 0)
        self.any, self.any_species = (np.concatenate([[0], np.cumsum(m)]) for m in (in_run, in_run & species))
        self.clade, self.placed, self.tips, self.species_tips, self.taxon = {}, {}, {}, {}, {}
        order = np.argsort(genus_of, kind="stable")
        for r in genera:
            genus = r["genus"]
            uid = taxonomy.genus.get(genus, {}).get("ott_id")
            if r["status"] != "in_synthesis" or uid is None or f"ott{uid}" not in synth.index or self.units[genus] < 2:
                continue
            own = {u for u, _ in taxonomy.species.get(genus, [])}
            placed = {taxonomy.species_uid.get(s) for s in names.get(genus, {}).values()} & own
            placed = sorted(synth.index[f"ott{u}"] for u in placed if f"ott{u}" in synth.index)
            if placed:
                self.clade[genus] = synth.mrca(placed) if len(placed) > 1 else placed[0]
                self.placed[genus] = np.array(placed)
                first, last = np.searchsorted(genus_of, [uid, uid + 1], sorter=order)
                self.tips[genus] = order[first:last]
                self.species_tips[genus] = self.tips[genus][species[self.tips[genus]]]
                self.taxon[genus] = {"family": r.get("ott_family") or "", "order": r.get("ott_order") or ""}
        on_paths = {synth.label[n] for node in self.clade.values() for n in synth.path_to_root(node)}
        self.supported = {label for label, kinds in support(on_paths - {""}).items() if kinds.get("supported_by")}

    def below(self, node: int, positions: np.ndarray) -> int:
        """How many of the sorted ``positions`` are at or below ``node``."""
        return int(np.searchsorted(positions, node + int(self.size[node])) - np.searchsorted(positions, node))

    def others(self, node: int, *pair: str, species: bool = False) -> int:
        """Tips below ``node`` of genera of the run outside ``pair``: all, or only those that are a species."""
        held, tips = (self.any_species, self.species_tips) if species else (self.any, self.tips)
        return int(held[node + int(self.size[node])] - held[node]) - sum(self.below(node, tips[g]) for g in pair)

    def separates(self, node: int, genus: str, other: str) -> bool:
        """Whether a published phylogeny supports ``node``, and it holds all sampled species of ``genus``, none of
        ``other`` and a species of a third genus of the run."""
        return (self.synth.label[node] in self.supported
                and self.below(node, self.placed[genus]) == len(self.placed[genus])
                and not self.below(node, self.placed[other])
                and self.others(node, genus, other, species=True) > 0)

    def judge(self, a: str, b: str) -> tuple[str, str]:
        """``positive`` with the node that separates the two, ``control``, or neither."""
        top = self.synth.mrca([self.clade[a], self.clade[b]])
        if not self.others(top, a, b):
            return "control", ""
        for genus, other in ((a, b), (b, a)):  # a node above ``top`` holds species of both
            for node in self.synth.path_to_root(self.clade[genus]):
                if node == top:
                    break
                if self.separates(node, genus, other):
                    return "positive", self.synth.label[node]
        return "", ""

    def pairs(self) -> dict[str, list[tuple[str, str, str]]]:
        """All pairs of genera of one family or order, by kind, and all controls."""
        out = {k: [] for k in KINDS}
        groups = {rank: defaultdict(list) for rank in ("family", "order")}
        for genus, taxon in sorted(self.taxon.items()):
            for rank, by_name in groups.items():
                if taxon[rank]:
                    by_name[taxon[rank]].append(genus)
        done = set()
        for rank, by_name in groups.items():
            for members in by_name.values():
                for a, b in combinations(members, 2):
                    if (a, b) in done:
                        continue
                    done.add((a, b))
                    if rank == "order" and not (self.taxon[a]["family"] and self.taxon[b]["family"]):
                        continue  # not known to be of different families
                    verdict, evidence = self.judge(a, b)
                    if verdict:
                        out["control" if verdict == "control" else rank].append((a, b, evidence))
        return out


def draw(pairs: dict[str, list], rng: random.Random, n: int = N_PAIRS, n_controls: int = N_CONTROLS) -> list[dict]:
    """Pairs that share no genus: the controls first, as they are the fewest, then half of ``n`` of either kind."""
    used, out = set(), []
    shuffled = {k: rng.sample(v, len(v)) for k, v in pairs.items()}

    def take(kind: str, wanted: int) -> int:
        found = 0
        for a, b, evidence in shuffled[kind]:
            if found == wanted:
                break
            if a not in used and b not in used:
                used.update((a, b))
                out.append({"kind": kind, "genus_a": a, "genus_b": b, "evidence": evidence})
                found += 1
        return found

    take("control", n_controls)
    family = take("family", n // 2)
    order = take("order", n - n // 2)
    order += take("order", n // 2 - family)  # where one kind runs short, the other fills up
    take("family", n - family - order)
    rng.shuffle(out)
    for i, row in enumerate(out, 1):
        row["name"] = f"Pair{i:03d}"
    return out


def merge(pairs: list[dict], records: list[dict], reps: list[dict], taxonomy: Path, out: Path, uid_of: dict[str, int],
          rng: random.Random) -> None:
    """Write the records, representatives and taxonomy in which every pair is one genus (module docstring).

    Only a BIN's records of its own genus change. A record that names a genus of a pair in a BIN of another genus, or
    in one whose genera conflict, stays as it is: with a new name it could change which genus the BIN has.
    """
    own = {r["unit_id"]: r["genus"] for r in reps}
    name_of = {g: p["name"] for p in pairs for g in (p["genus_a"], p["genus_b"])}
    head, *rows = Path(taxonomy).read_text(encoding="utf-8").rstrip("\n").split("\n")
    cells = [r.split("\t|\t") for r in rows]
    parent = {c[0]: c[1] for c in cells}
    new = max(int(u) for u in parent) + 1
    new_uid = {p["name"]: str(new + i) for i, p in enumerate(pairs)}
    genus_uid = {str(uid_of[g]): name for g, name in name_of.items()}

    def ancestors(uid: str) -> list[str]:
        path = []
        while uid:
            path.append(uid)
            uid = parent.get(uid, "")
        return path

    # species of the pairs: in OTT below either genus, and in the records under its name
    species: dict[str, set[str]] = defaultdict(set)
    below: dict[str, str] = {}
    for c in cells:
        if c[3] == "species":
            hit = next((genus_uid[u] for u in ancestors(c[0]) if u in genus_uid), None)
            if hit:
                below[c[0]] = hit
                species[hit].add(c[2])
    for r in records:
        if r["genus"] in name_of and own.get(r["unit_id"]) == r["genus"] and (r.get("species") or "").strip():
            species[name_of[r["genus"]]].add(r["species"].strip())
    neutral = {}
    for name, found in sorted(species.items()):
        for i, s in enumerate(rng.sample(sorted(found), len(found)), 1):
            neutral[name, s] = f"{name} sp{i:04d}"

    out.mkdir(parents=True, exist_ok=True)
    with open(out / "taxonomy.tsv", "w", encoding="utf-8") as handle:
        handle.write(head + "\n")
        for p in pairs:
            above_b = set(ancestors(str(uid_of[p["genus_b"]])))
            shared = next(u for u in ancestors(str(uid_of[p["genus_a"]])) if u in above_b)
            handle.write("\t|\t".join([new_uid[p["name"]], shared, p["name"], "genus", "", "", ""]) + "\t|\t\n")
        for c in cells:
            if c[0] in genus_uid:  # no longer a genus, and nameless: a group within the pair
                name = genus_uid[c[0]]
                c = [c[0], new_uid[name], f"{name} group", "no rank", "", "", *c[6:]]
            elif c[0] in below:
                c = [c[0], c[1], neutral[below[c[0]], c[2]], *c[3:5], "", *c[6:]]
            handle.write("\t|\t".join(c) + "\n")
    folder = out / "merged"
    folder.mkdir(exist_ok=True)
    changed = []
    for r in records:
        if r["genus"] in name_of and own.get(r["unit_id"]) == r["genus"]:
            name, s = name_of[r["genus"]], (r.get("species") or "").strip()
            r = {**r, "genus": name, "species": neutral.get((name, s), "")}
        changed.append(r)
    write_tsv(folder / "filtered.tsv", changed, list(records[0]))
    write_tsv(folder / "representatives.tsv", [{**r, "genus": name_of.get(r["genus"], r["genus"])} for r in reps],
              list(reps[0]))
    write_tsv(folder / "screened.tsv", [], ["unit_id", "genus", "best_other_genus"])
    kind = {p["name"]: p["kind"] for p in pairs}
    write_tsv(out / "truth.tsv", [{"unit_id": r["unit_id"], "name": name_of[r["genus"]], "genus": r["genus"],
                                   "kind": kind[name_of[r["genus"]]]} for r in reps if r["genus"] in name_of],
              TRUTH_COLUMNS)


def make(a0: Path, otol: Path, out: Path, seeds: int) -> dict:
    """Draw the pairs from the output folder ``a0`` of arm A0; returns them per seed, with the number to draw from."""
    synth_path, annotations, taxonomy_path, cfg = otol_files(otol)
    reps, records = read_tsv(a0 / "units/representatives.tsv"), read_tsv(a0 / "units/filtered.tsv")
    taxonomy = Taxonomy(taxonomy_path, {r["genus"] for r in reps}, context=cfg["backbone_build"].get("context"))
    pool = Pool(reps, records, read_tsv(a0 / "backbone/genera.tsv"), SynthTree(synth_path), taxonomy,
                lambda labels: synthesis_support(annotations, labels))
    found = pool.pairs()
    uid_of = {g: m["ott_id"] for g, m in taxonomy.genus.items()}
    eligible = {k: len(v) for k, v in found.items()}
    print(f"{len(pool.clade)} genera can be paired; eligible pairs: {eligible}")
    draws = {"genera": len(pool.clade), "eligible": eligible}
    for seed in range(1, seeds + 1):
        rng = random.Random(seed)
        pairs, folder = draw(found, rng), out / f"seed_{seed:02d}"
        for p in pairs:
            p.update(units_a=pool.units[p["genus_a"]], units_b=pool.units[p["genus_b"]])
        merge(pairs, records, reps, taxonomy_path, folder, uid_of, rng)
        write_tsv(folder / "pairs.tsv", pairs, PAIR_COLUMNS)
        draws[f"seed_{seed:02d}"] = pairs
        print(f"seed {seed}: {dict(Counter(p['kind'] for p in pairs))}")
    return draws


def split(folder: Path, out: Path, otol: Path, threads: int) -> None:
    """Divide the genera of the seed in ``folder``; writes the units as the backbone wants them to ``out``."""
    synth, annotations, _, cfg = otol_files(otol)
    out.mkdir(parents=True, exist_ok=True)
    runpy.run_path(str(REPO / "workflow/scripts/split_genera.py"), init_globals={"snakemake": SimpleNamespace(
        input=SimpleNamespace(records=str(folder / "merged/filtered.tsv"), synth=str(synth),
                              taxonomy=str(folder / "taxonomy.tsv"), annotations=str(annotations)),
        output=SimpleNamespace(records=str(out / "filtered.tsv"), units=str(out / "graft_units.tsv"),
                               members=str(out / "graft_unit_members.tsv")),
        params=SimpleNamespace(src=str(REPO / "src"), context=cfg["backbone_build"].get("context"),
                               max_records=cfg["max_records_per_unit"], genus_agreement=cfg["genus_agreement"],
                               rule=cfg["markers"][cfg["marker"]].get("representative", "medoid"),
                               placement=cfg["markers"][cfg["marker"]]["placement"]),
        log=[str(out / "split_genera.log")], threads=threads)})
    reps = read_tsv(folder / "merged/representatives.tsv")
    write_tsv(out / "representatives.tsv", rename(reps, read_tsv(out / "graft_unit_members.tsv")), list(reps[0]))
    write_tsv(out / "screened.tsv", [], ["unit_id", "genus", "best_other_genus"])


def recovered(units: dict[str, str], genus_of: dict[str, str]) -> set[str]:
    """The BINs of one pair that are in the graft unit matched to their genus, where that unit is nearly pure.

    ``units`` gives the graft unit of the BINs that have one, ``genus_of`` the true genus of all BINs of the pair.
    """
    held: dict[str, Counter] = defaultdict(Counter)
    for unit, name in units.items():
        held[name][genus_of[unit]] += 1
    a, b = sorted(set(genus_of.values()))
    names = [*sorted(held), None]  # None: a genus without a graft unit of its own
    options = [(x, y) for x in names for y in names if x is None or x != y]
    x, y = max(options, key=lambda o: sum(held[n][g] for n, g in zip(o, (a, b)) if n is not None))
    good = {n: g for n, g in ((x, a), (y, b)) if n is not None and held[n][g] >= PURE * sum(held[n].values())}
    return {unit for unit, name in units.items() if good.get(name) == genus_of[unit]}


def stems(folder: Path) -> dict[str, float]:
    tree = dendropy.Tree.get(path=folder / "backbone.tre", schema="newick", preserve_underscores=True)
    return {t.taxon.label: float(t.edge.length) for t in tree.leaf_node_iter()}


def checked(folder: Path, split_folder: Path) -> tuple[list[dict], dict[str, dict[str, str]], dict[str, str]]:
    """The pairs of a seed, the true genus of every BIN per pair, and the graft unit of every BIN of the run.

    Refuses tables that are not of one and the same run: a BIN that is lost must count, not go unnoticed.
    """
    pairs, truth = read_tsv(folder / "pairs.tsv"), read_tsv(folder / "truth.tsv")
    merged = {r["unit_id"]: r["genus"] for r in read_tsv(folder / "merged/representatives.tsv")}
    rows = read_tsv(split_folder / "representatives.tsv")
    unit_of = {r["unit_id"]: r["genus"] for r in rows}
    members = read_tsv(split_folder / "graft_unit_members.tsv")
    by_pair: dict[str, dict[str, str]] = defaultdict(dict)
    for r in truth:
        by_pair[r["name"]][r["unit_id"]] = r["genus"]
    wrong = []
    if sum(map(len, by_pair.values())) != len(truth) or set(by_pair) != {p["name"] for p in pairs}:
        wrong.append("truth.tsv does not list the BINs of the pairs once")
    for p in pairs:
        held = Counter(by_pair[p["name"]].values())
        if held != {p["genus_a"]: int(p["units_a"]), p["genus_b"]: int(p["units_b"])}:
            wrong.append(f"{p['name']} has other BINs in truth.tsv than in pairs.tsv")
        if by_pair[p["name"]].keys() != {u for u, g in merged.items() if g == p["name"]}:
            wrong.append(f"{p['name']} has other BINs in the merged representatives than in truth.tsv")
    if len(unit_of) != len(rows) or not unit_of.keys() <= merged.keys():
        wrong.append("the divided representatives are not those of the merged genera")
    if any(genus_name(name) != merged.get(unit) for unit, name in unit_of.items()):
        wrong.append("a BIN is in a graft unit of another genus")
    if len({m["unit_id"] for m in members}) != len(members) or any(
            unit_of.get(m["unit_id"], m["graft_unit"]) != m["graft_unit"] for m in members):
        wrong.append("the members of the graft units are not those of the representatives")
    try:
        check(read_tsv(split_folder / "graft_units.tsv"), unit_of)
    except ValueError as error:
        wrong.append(str(error))
    if wrong:
        raise SystemExit(f"{folder}: {'; '.join(wrong[:3])}")
    return pairs, by_pair, unit_of


def score_seed(folder: Path, built: Path, true: dict[str, float], in_synthesis: set[str]) -> dict:
    """The figures of one seed: the cases in ``folder``, and in ``built`` the division and the two backbones."""
    pairs, by_pair, unit_of = checked(folder, built / "split")
    how = {r["unit_id"]: r["assigned_by"] for r in read_tsv(built / "split/graft_unit_members.tsv")}
    off, on = stems(built / "off"), stems(built / "on")
    divided = {r["genus"] for r in read_tsv(built / "split/graft_units.tsv")}
    genera = {g for p in pairs if p["kind"] != "control" for g in (p["genus_a"], p["genus_b"])}
    names = {p["name"] for p in pairs if p["kind"] != "control"}
    if genera - true.keys() or names - off.keys():
        raise SystemExit(f"{folder}: a genus of a pair is missing from the backbone without the option")
    row, errors = Counter(), {"off": [], "on": []}
    for pair in pairs:
        row[f"pairs_{pair['kind']}"] += 1
        if pair["kind"] == "control":
            row["controls_divided"] += pair["name"] in divided
            continue
        genus_of = by_pair[pair["name"]]
        units = {u: unit_of[u] for u in genus_of if u in unit_of}
        good = recovered(units, genus_of)
        row["missing"] += len(genus_of) - len(units)
        for unit, genus in genus_of.items():
            # without a place in the backbone a BIN is not recovered and has no age to be closer to the truth
            placed = unit in units and units[unit] in on
            row["not_in_backbone"] += unit in units and not placed
            by = how.get(unit, "undivided")
            for key in ("", f"_{pair['kind']}", f"_by_{by}"):
                row[f"units{key}"] += 1
                row[f"recovered{key}"] += unit in good and placed
            errors["off"].append(abs(math.log(off[pair["name"]] / true[genus])))
            errors["on"].append(abs(math.log(on[units[unit]] / true[genus])) if placed else math.inf)
    values = {k: median(v) if v else math.nan for k, v in errors.items()}  # no pair at all: inconclusive
    return {**dict.fromkeys(SEED_COLUMNS, 0), **row, "pairs": row["pairs_family"] + row["pairs_order"],
            "controls": row["pairs_control"], "clades_divided": len(divided & in_synthesis),
            "share_recovered": row["recovered"] / max(row["units"], 1),
            "error_off": values["off"], "error_on": values["on"],
            "better": int(values["on"] < values["off"])}


def judge(rows: list[dict]) -> dict:
    """The verdict of rule 5 over all seeds."""
    share = sum(r["recovered"] for r in rows) / max(sum(r["units"] for r in rows), 1)
    checks = {"at least 95% of the BINs of the pairs recovered": share >= RECOVERED,
              "no control and no clade divided": not any(r["controls_divided"] or r["clades_divided"] for r in rows),
              "stem ages closer to the truth in every seed": all(r["better"] for r in rows)}
    enough = len(rows) == SEEDS and all(r["pairs"] >= FEWEST for r in rows)
    verdict = "inconclusive" if not enough else "pass" if all(checks.values()) else "fail"
    return {"verdict": verdict, "seeds": len(rows), "share_recovered": round(share, 4),
            "fewest_pairs": min((r["pairs"] for r in rows), default=0), "checks": checks}


def score(cases: Path, built: Path, out: Path, seeds) -> dict:
    """Judge the backbones in ``built`` on the ``cases``; writes ``known_151_seeds.tsv`` to ``out``."""
    true = stems(built / "true")
    clades = {r["genus"] for r in read_tsv(built / "true/genera.tsv") if r["status"] == "in_synthesis"}
    rows = [{**score_seed(cases / f"seed_{s:02d}", built / f"seed_{s:02d}", true, clades), "seed": s} for s in seeds]
    write_tsv(out / "known_151_seeds.tsv", [
        {**r, **{k: f"{r[k]:.4f}" for k in ("share_recovered", "error_off", "error_on")}} for r in rows], SEED_COLUMNS)
    return judge(rows)
