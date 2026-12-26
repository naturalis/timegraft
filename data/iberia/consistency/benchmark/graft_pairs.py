"""Which parts of a genus correspond between two runs, for the release gate with divided genera (#151, #257).

With ``backbone_build.graft_units`` a genus can be several tips of the backbone: ``Genus``, ``Genus~2`` and so on. The
other run of a comparison may have it as one tip, or divided in another way. Pairing by name would then compare a part
with the whole genus and leave every other part out. Here the three levels are kept apart:

- the *biological genus*, the name before any division;
- its *graft units* in a run, one for a genus that is not divided;
- the *BINs* of each graft unit, from ``units/representatives.tsv``.

Graft units of two runs correspond where they share a BIN. :class:`Units` reads and checks the units of one run, and
:func:`pairs` gives the correspondence. ``data/gates/gate-1b/GATE.md`` says how every metric uses it.
"""

from collections import defaultdict
from pathlib import Path

from benchlib import factor, read
from timegraft.graftunits import MARK, check, genus_name


class Units:
    """The genera of a run, their graft units and the BINs in them. Refuses tables that do not belong together."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.leaf = {r["unit_id"]: r["genus"] for r in read(self.folder / "representatives.tsv")}
        parts = defaultdict(lambda: defaultdict(set))
        for unit, name in self.leaf.items():
            if name:
                parts[genus_name(name)][name].add(unit)
        #: per biological genus, its graft units with their BINs
        self.parts = {g: {name: frozenset(own) for name, own in sorted(p.items())} for g, p in parts.items()}
        table = self.folder / "graft_units.tsv"
        rows = read(table) if table.exists() else []
        try:
            check(rows, self.leaf)
        except ValueError as error:
            raise SystemExit(f"{self.folder}: {error}")
        self.divided = {r["genus"] for r in rows}
        wrong = [r["graft_unit"] for r in rows if genus_name(r["graft_unit"]) != r["genus"]]
        members = read(self.folder / "graft_unit_members.tsv") if rows else []
        listed = {r["unit_id"]: (r["genus"], r["graft_unit"]) for r in members}
        held = {u: (g, name) for g in self.divided for name, own in self.parts.get(g, {}).items() for u in own}
        if wrong or len(listed) != len(members) or listed != held:
            raise SystemExit(f"{self.folder}: graft_units.tsv, graft_unit_members.tsv and representatives.tsv do not "
                             f"give every BIN of a divided genus one and the same graft unit")

    def names(self):
        """All graft units, those of genera that are not divided included."""
        return {name for parts in self.parts.values() for name in parts}

    def same_division(self, other, genus):
        return self.parts.get(genus) == other.parts.get(genus)

    def check_backbone(self, folder):
        """Refuse a backbone that was not built from these units."""
        names = {r["genus"] for r in read(Path(folder) / "genera.tsv")}
        if names != self.names():
            some = sorted(names ^ self.names())[:3]
            raise SystemExit(f"{folder} was not built from the units in {self.folder}: "
                             f"they differ in {', '.join(some)}")

    def require_whole(self, what):
        if self.divided:
            raise SystemExit(f"{what} ({self.folder}) has divided genera; it has to be run with whole genera")


def pairs(a, b, genus):
    """The corresponding graft units of a genus in two :class:`Units`, as (name in a, name in b); empty if either run
    does not have the genus. A graft unit without a BIN in common with any of the other run is paired with None."""
    pa, pb = a.parts.get(genus, {}), b.parts.get(genus, {})
    if not pa or not pb:
        return []
    if len(pa) == 1 or len(pb) == 1:  # one of the two is the whole genus
        return [(x, y) for x in pa for y in pb]
    found = [(x, y) for x in pa for y in pb if pa[x] & pb[y]]
    found += [(x, None) for x in pa if x not in {p[0] for p in found}]
    return found + [(None, y) for y in pb if y not in {p[1] for p in found}]


def worst_stem(bb_a, bb_b, found):
    """The largest factor between the stem ages of corresponding graft units (``found``, from :func:`pairs`).

    A part that only one backbone has counts as infinitely far, also where the genus has lost all its parts. What is
    in neither is not compared, and None is returned if that is all of it. A genus that is whole in both runs is only
    compared if both backbones have it, as before there were graft units.
    """
    ages = [(bb_a.stem_age(x) if x in bb_a.leaf else None, bb_b.stem_age(y) if y in bb_b.leaf else None)
            for x, y in found]
    if len(found) == 1 and not divided(found):
        ages = [pair for pair in ages if None not in pair]
    return max((float("inf") if None in pair else factor(*pair) for pair in ages if pair != (None, None)),
               default=None)


def divided(found):
    """Whether either run has the genus of these pairs in parts."""
    return len(found) > 1 or any(name is None or MARK in name for pair in found for name in pair)


def company(bb, label):
    """The tips of other genera in the smallest clade that holds the tip and one of another genus. Another part of its
    own genus is no company: it says nothing about where the genus is."""
    genus, node = genus_name(label), bb.parent.get(bb.leaf[label])
    while node is not None:
        others = {t for t in bb.tips[node] if genus_name(t) != genus}
        if others:
            return others
        node = bb.parent.get(node)
    return set()


def crowns(folder):
    """The crown age of every genus subtree of a run, per graft unit."""
    return {r["genus"]: float(r["crown_age"]) for r in read(Path(folder) / "provenance.tsv")
            if r.get("status") == "subtree" and r.get("crown_age")}


class CrownPairs:
    """Crown ages of the same genus in two runs.

    A genus divided in the same way in both, or in neither, is compared part by part. Otherwise no two subtrees hold
    the same BINs, so the ages compared are those of the most recent common ancestor, in ``grafted.tre`` of either
    run, of all BINs of the genus that both trees hold (as metric G2.3 of Gate 2 treats divided genera).
    """

    def __init__(self, folder_a, units_a, folder_b, units_b):
        self.folders, self.units = (Path(folder_a), Path(folder_b)), (units_a, units_b)
        self.crowns = crowns(folder_a), crowns(folder_b)
        self._trees = None

    def of(self, genus):
        """The pairs of crown ages (a, b); one per part with a subtree in both runs."""
        a, b = self.units
        if a.same_division(b, genus) or MARK not in "".join([*a.parts.get(genus, {}), *b.parts.get(genus, {})]):
            names = sorted(set(a.parts.get(genus, {})) & set(b.parts.get(genus, {})))
            return [(self.crowns[0][n], self.crowns[1][n]) for n in names
                    if n in self.crowns[0] and n in self.crowns[1]]
        if self._trees is None:
            from benchlib import Backbone
            self._trees = [Backbone(f / "grafted.tre") for f in self.folders]
        shared = {u for own in a.parts.get(genus, {}).values() for u in own}
        shared &= {u for own in b.parts.get(genus, {}).values() for u in own}
        shared &= set(self._trees[0].leaf) & set(self._trees[1].leaf)
        if len(shared) < 2:
            return []
        return [tuple(t.mrca_age(shared) for t in self._trees)]

    def factor(self, genus):
        """The largest factor over the parts of the genus, or None without a crown age in both runs."""
        found = [factor(y, x) for x, y in self.of(genus) if x > 0 and y > 0]
        return max(found, default=None)
