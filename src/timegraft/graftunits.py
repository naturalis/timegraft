"""Graft units: a genus whose species the synthesis puts in different clades is split before trees are built (#151).

A genus is a partition for the computation. Where it is also one clade nothing is lost by grafting it as one, but where
a published phylogeny places some of its species closer to another genus than to the rest, one graft is an error by
construction. Here such a genus is divided into graft units, each with its own place, stem, crown age and outgroups.

**When a genus is split.** A node of the synthesis is evidence against a genus if it is supported by at least one
published phylogeny and holds a sampled species of the genus and a species of another genus of the run, but not all
sampled species of the genus. Nodes that rest on the taxonomy alone never split a genus. A species belongs to the
smallest such node that holds it, and species in none of them stay together; the species of one node, or of none,
are a graft unit. A genus that is itself a node of the synthesis is never split.

**Which unit a BIN is in.** The genus of a BIN is decided first, by the rule that decides it without the option
(:func:`timegraft.units.representatives`), and only the BIN's records of that genus count here. A BIN whose genera
conflict is no evidence and in no unit; it is placed as before. A BIN is in the unit of its species, the commonest name
among those records. BINs without a species that the
synthesis holds join the unit of the nearest BIN of their genus that has one, all BINs of one species together; those
without a hit join the largest unit.

The largest unit keeps the name of the genus and the others are called ``<genus>~2``, ``<genus>~3`` and so on. The
names replace the genus in the records, so that every later step works per graft unit without knowing it.
"""

from __future__ import annotations

import logging
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Mapping

import numpy as np

MARK = "~"
MODES = ("off", "phylogeny")
UNIT_COLUMNS = ("graft_unit", "genus", "evidence_node", "supported_by", "n_units", "n_by_species", "n_by_neighbour",
                "n_by_default", "species", "placed_species", "ott_species")
MEMBER_COLUMNS = ("unit_id", "genus", "graft_unit", "species", "assigned_by", "nearest_unit", "identity")


def normalise_mode(value) -> str:
    """The setting ``backbone_build.graft_units.mode``; YAML 1.1 reads an unquoted ``off`` as False."""
    mode = "off" if value is False or value is None else value
    if mode not in MODES:
        raise ValueError(f"backbone_build.graft_units.mode must be one of {', '.join(MODES)}, not {value!r}")
    return mode


def genus_name(name: str) -> str:
    """The genus of a graft unit: the name itself, unless the genus was split."""
    return name.split(MARK, 1)[0]


class _Clades:
    """Which clades of the synthesis hold a genus together with others of the run."""

    def __init__(self, synth, taxonomy):
        self.synth, self.sizes = synth, synth.subtree_sizes()
        genus_of = synth.tip_genera(taxonomy)
        wanted = [m["ott_id"] for m in taxonomy.genus.values() if m["ott_id"] is not None]
        self._run = np.concatenate([[0], np.cumsum(np.isin(genus_of, wanted) & (genus_of >= 0))])
        self._order = np.argsort(genus_of, kind="stable")  # tips by genus, in preorder within each
        self._sorted = genus_of[self._order]

    def candidates(self, ott_id: int, species: list[int]) -> set[int]:
        """The clades that hold some of the nodes ``species`` of a genus, not all, and a tip of another genus."""
        held: Counter = Counter(step for node in species for step in self.synth.path_to_root(node))
        first, last = np.searchsorted(self._sorted, [ott_id, ott_id + 1])
        own = self._order[first:last]
        out = set()
        for node, n in held.items():
            if n < len(species):
                stop = node + int(self.sizes[node])
                if self._run[stop] - self._run[node] > np.searchsorted(own, stop) - np.searchsorted(own, node):
                    out.add(node)
        return out


def species_of_units(records: Iterable[Mapping[str, str]], genus_of: Mapping[str, str]) -> dict[str, dict[str, str]]:
    """Per genus and BIN, the commonest species name among the BIN's records of that genus, or an empty text.

    ``genus_of`` gives the genus of every BIN that has one; its records of other genera, and BINs not in it, are
    left out, so every BIN is in one genus at most.
    """
    names: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    for r in records:
        if r["genus"] and genus_of.get(r["unit_id"]) == r["genus"]:
            names[r["genus"]][r["unit_id"]][(r.get("species") or "").strip()] += 1
    out: dict[str, dict[str, str]] = {}
    for genus, units in names.items():
        out[genus] = {}
        for unit, counts in units.items():
            counts.pop("", None)
            out[genus][unit] = min(counts, key=lambda s: (-counts[s], s)) if counts else ""
    return out


def split(species: Mapping[str, Mapping[str, str]], synth, taxonomy,
          support: Callable[[set[str]], Mapping[str, Mapping[str, int]]],
          nearest: Callable[[list[str], list[str]], Mapping[str, tuple[str, float]]]) -> tuple[list[dict], list[dict]]:
    """The graft units of every genus that is split, and the BINs in each (``UNIT_COLUMNS``, ``MEMBER_COLUMNS``).

    ``species`` is what :func:`species_of_units` gives, ``support`` returns the annotations of the synthesis for a
    set of node labels (:func:`timegraft.otol_static.synthesis_support`), and ``nearest`` the best hit of each BIN of
    a first list among those of a second, as (BIN, identity).
    """
    clades = _Clades(synth, taxonomy)
    found: dict[str, tuple[dict[str, int], set[int]]] = {}  # per genus: node per sampled species, candidate clades
    for genus in sorted(species):
        match = taxonomy.genus.get(genus) or {}
        if match.get("ott_id") is None or f"ott{match['ott_id']}" in synth.index:
            continue
        if MARK in genus:
            raise ValueError(f"a genus name with {MARK!r}, which marks graft units: {genus}")
        own = {uid for uid, _ in taxonomy.species.get(genus, [])}
        nodes = {}
        for name in set(species[genus].values()) - {""}:
            uid = taxonomy.species_uid.get(name)
            if uid in own and f"ott{uid}" in synth.index:
                nodes[name] = synth.index[f"ott{uid}"]
        candidates = clades.candidates(match["ott_id"], sorted(set(nodes.values())))
        if candidates:
            found[genus] = nodes, candidates
    counts = support({synth.label[n] for _, candidates in found.values() for n in candidates if synth.label[n]})

    unit_rows, member_rows = [], []
    for genus, (nodes, candidates) in found.items():
        evidence = {n for n in candidates if counts.get(synth.label[n], {}).get("supported_by")}

        def smallest(node: int) -> int:
            return next((step for step in synth.path_to_root(node) if step in evidence), -1)

        place = {name: smallest(node) for name, node in nodes.items()}  # -1: in no evidence clade
        if len(set(place.values())) < 2:
            continue
        members = {unit: {"unit_id": unit, "genus": genus, "species": name, "assigned_by": "species",
                          "nearest_unit": "", "identity": "", "group": place.get(name)}
                   for unit, name in species[genus].items()}
        known = sorted(u for u, m in members.items() if m["group"] is not None)
        others = sorted(u for u, m in members.items() if m["group"] is None)
        hits = nearest(others, known) if others else {}
        best: dict[str, str] = {}  # per species the synthesis does not hold, its BIN with the best hit
        for unit in others:
            name = members[unit]["species"]
            if name and unit in hits and (name not in best or hits[unit][1] > hits[best[name]][1]):
                best[name] = unit
        for unit in others:
            m = members[unit]
            source = best.get(m["species"], unit) if m["species"] else unit
            if source in hits:
                near, identity = hits[source]
                m.update(group=members[near]["group"], assigned_by="neighbour", nearest_unit=near,
                         identity=f"{identity:.4f}")
        sizes = Counter(m["group"] for m in members.values() if m["group"] is not None)
        groups = sorted(sizes, key=lambda g: (-sizes[g], min(s for s, p in place.items() if p == g)))
        for m in members.values():
            if m["group"] is None:
                m.update(group=groups[0], assigned_by="default")
        name_of = {g: genus if i == 0 else f"{genus}{MARK}{i + 1}" for i, g in enumerate(groups)}
        # every species of the genus in the synthesis goes with its unit: TimeTree is asked about those only
        ott = defaultdict(list)
        for uid, _ in taxonomy.species.get(genus, []):
            node = synth.index.get(f"ott{uid}")
            if node is not None and smallest(node) in name_of:
                ott[smallest(node)].append(uid)
        for g in groups:
            how = Counter(m["assigned_by"] for m in members.values() if m["group"] == g)
            label = synth.label[g] if g >= 0 else ""
            unit_rows.append({
                "graft_unit": name_of[g], "genus": genus, "evidence_node": label,
                "supported_by": counts[label]["supported_by"] if label else "", "n_units": sum(how.values()),
                "n_by_species": how["species"], "n_by_neighbour": how["neighbour"], "n_by_default": how["default"],
                "species": _names(m["species"] for m in members.values() if m["group"] == g),
                "placed_species": _names(s for s, p in place.items() if p == g),
                "ott_species": ";".join(map(str, sorted(ott[g])))})
        member_rows.extend({**{k: m[k] for k in MEMBER_COLUMNS if k != "graft_unit"}, "graft_unit": name_of[m["group"]]}
                           for _, m in sorted(members.items()))
    return unit_rows, member_rows


def _names(found: Iterable[str]) -> str:
    """Species names as one text; one with a semicolon in it is no name that a taxonomy could know."""
    return ";".join(sorted({s for s in found if s and ";" not in s}))


def rename(records: Iterable[Mapping[str, str]], members: Iterable[Mapping[str, str]]) -> Iterable[dict]:
    """The records with the graft unit in place of the genus, for the BINs in ``members``.

    Only a BIN's records of its own genus change, so its records agree on a genus as much as they did before.
    """
    unit_of = {(m["unit_id"], m["genus"]): m["graft_unit"] for m in members}
    for r in records:
        yield {**r, "genus": unit_of.get((r["unit_id"], r["genus"]), r["genus"])}


def check(units: Iterable[Mapping[str, str]], genus_of: Mapping[str, str]) -> None:
    """Refuse a table of graft units that is not that of the BINs: ``genus_of`` gives the genus, or graft unit, of
    every BIN in ``units/representatives.tsv``, and each unit of the table must hold as many as the table says."""
    listed = {r["graft_unit"]: int(r["n_units"]) for r in units}
    held = Counter(genus_of.values())
    wrong = sorted({g for g in held if MARK in g} - set(listed)) + sorted(g for g, n in listed.items() if held[g] != n)
    if wrong:
        raise ValueError(f"units/graft_units.tsv and the representatives are not of the same run: {len(wrong)} graft "
                         f"units differ, e.g. {', '.join(wrong[:3])}")


def own_species(sampled: dict[str, set[str]], units: Iterable[Mapping[str, str]], taxonomy,
                ncbi: Mapping[str, int] | None = None) -> None:
    """Give each graft unit in ``sampled`` (species names per genus) the species of its BINs, and no other.

    All BINs of one species are in one unit, so no species is in two. A name that is not the species of any BIN, only
    of some of its records, is left out: it says that the BIN or the record is misidentified, not where the species
    belongs. ``ncbi`` gives NCBI ids of species that ``taxonomy`` may not know, e.g. from COL. Two names, in two units,
    can have one NCBI id. It stays with the unit whose clade in the synthesis holds it, and with neither if no clade
    does or the clades of two units do, so TimeTree is never asked about one species for two units. ``taxonomy`` has
    the units (:func:`expand`).
    """
    ids = {**taxonomy.species_ncbi, **{name: i for name, i in (ncbi or {}).items() if i}}
    by_genus: dict[str, list[str]] = defaultdict(list)
    for row in units:
        by_genus[row["genus"]].append(row["graft_unit"])
        sampled[row["graft_unit"]] = set(row["species"].split(";")) - {""}
    for genus, parts in by_genus.items():
        shared = taxonomy.shared_ncbi.get(genus, set())
        clade_of = {i: part for part in parts for _, i in taxonomy.species[part] if i}
        holders: dict[int, set[str]] = defaultdict(set)
        for part in parts:
            for name in sampled[part]:
                if ids.get(name):
                    holders[ids[name]].add(part)
        for part in parts:
            sampled[part] = {name for name in sampled[part] if not ids.get(name) or ids[name] not in shared
                             and clade_of.get(ids[name], part) == part
                             and (len(holders[ids[name]]) == 1 or ids[name] in clade_of)}


def known_crowns(table: Mapping[str, dict], genera: Iterable[str]) -> dict[str, dict]:
    """The user's crown ages without those of genera divided in ``genera``: they are of the genus as a whole."""
    split = {genus_name(g) for g in genera if MARK in g} & set(table)
    if split:
        logging.getLogger(__name__).warning("crown ages of the table not used, as the genus is divided into graft "
                                            "units: %s", ", ".join(sorted(split)))
    return {g: entry for g, entry in table.items() if g not in split}


def expand(taxonomy, units: Iterable[Mapping[str, str]]) -> set[str]:
    """Give ``taxonomy`` (:class:`timegraft.otol_static.Taxonomy`) every graft unit as if it were a genus.

    A unit has the lineage of its genus, but only its own species, and not the NCBI id of the genus: that stands for
    all units together. Two OTT species in different units can have one NCBI id. Both keep their place in the synthesis,
    but the id says nothing about which of the two TimeTree would date, so it is taken from both and listed in
    ``taxonomy.shared_ncbi``: neither the stem nor the crown of any unit is then asked with it. Returns the names of the
    units.
    """
    by_genus: dict[str, list] = defaultdict(list)
    for row in units:
        by_genus[row["genus"]].append(row)
    names = set()
    for genus, rows in by_genus.items():
        species, info = dict(taxonomy.species.get(genus, [])), taxonomy.match_info.get(genus, {})
        match = {**taxonomy.genus[genus], "ncbi_id": None}
        held = Counter(i for row in rows
                       for i in {species.get(int(u)) for u in row["ott_species"].split(";") if u} if i)
        shared = {i for i, n in held.items() if n > 1}
        if shared:
            taxonomy.shared_ncbi[genus] = shared
        for row in rows:
            name = row["graft_unit"]
            names.add(name)
            taxonomy.genus[name], taxonomy.match_info[name] = dict(match), dict(info)
            uids = [int(u) for u in row["ott_species"].split(";") if u]
            taxonomy.species[name] = [(u, None if species.get(u) in shared else species.get(u)) for u in uids]
            taxonomy.species_named.pop(name, None)
    if names:
        logging.getLogger(__name__).info("%d genera split into %d graft units", len(by_genus), len(names))
    return names
