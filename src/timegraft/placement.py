"""Matching metabarcoding sequences (ASVs) to reference units, and placing the rest.

Search uses VSEARCH global alignment, which handles ASVs that cover only part
of the reference barcode (e.g. the Leray fragment of COI-5P).

Per ASV:
- ``matched``: best hit at or above ``match_identity``; the ASV counts as that unit.
- ``matched_ambiguous``: equally good best hits in several units; the ASV is
  attached at the most recent common ancestor of those units.
- ``placed``: best hit below ``match_identity`` but at or above
  ``place_identity``; the ASV is attached on the path from its nearest unit
  to the root, at the age implied by its distance to that unit.
- ``unplaced``: no hit at or above ``place_identity``.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import warnings
from collections import defaultdict
from pathlib import Path

import dendropy

from .seqio import write_fasta

PLACEMENT_COLUMNS = ("asv_id", "status", "tip", "unit_id", "genus", "identity", "attach_age")


def vsearch_search(
    queries: list[tuple[str, str]],
    refs: list[tuple[str, str]],
    min_identity: float,
    query_cov: float = 0.9,
    maxaccepts: int = 20,
    threads: int = 1,
    fields: tuple[str, ...] = (),
):
    """Run a VSEARCH global search; yield (query id, reference id, identity in 0..1, *fields).

    ``fields`` are extra VSEARCH user fields (e.g. ``qilo``, ``qrow``, ``trow``),
    returned as strings in the order given.
    """
    if shutil.which("vsearch") is None:
        raise RuntimeError("vsearch not found on PATH")
    if not queries or not refs:
        return
    with tempfile.TemporaryDirectory() as tmp:
        q, r, out = Path(tmp) / "q.fasta", Path(tmp) / "r.fasta", Path(tmp) / "hits.tsv"
        # neutral names: identifiers such as BOLD:AAA0001 are kept out of the FASTA headers
        write_fasta(q, [(f"q{i}", s.replace("-", "")) for i, (_, s) in enumerate(queries)])
        write_fasta(r, [(f"r{i}", s.replace("-", "")) for i, (_, s) in enumerate(refs)])
        subprocess.run(
            [
                "vsearch", "--usearch_global", str(q), "--db", str(r),
                "--id", str(min_identity), "--query_cov", str(query_cov),
                "--maxaccepts", str(maxaccepts), "--maxrejects", "64",
                "--userout", str(out), "--userfields", "+".join(("query", "target", "id") + tuple(fields)),
                "--threads", str(threads), "--quiet",
            ],
            check=True,
        )
        with open(out) as handle:
            for line in handle:
                qi, ri, ident, *extra = line.rstrip("\n").split("\t")
                yield (queries[int(qi[1:])][0], refs[int(ri[1:])][0], float(ident) / 100.0, *extra)


def vsearch_hits(
    queries: list[tuple[str, str]],
    refs: list[tuple[str, str]],
    min_identity: float,
    query_cov: float = 0.9,
    maxaccepts: int = 20,
    threads: int = 1,
) -> dict[str, list[tuple[str, float]]]:
    """Hits per query as (reference id, identity in 0..1), best first."""
    hits: dict[str, list[tuple[str, float]]] = defaultdict(list)
    for query, ref, ident in vsearch_search(queries, refs, min_identity, query_cov, maxaccepts, threads):
        hits[query].append((ref, ident))
    for key in hits:
        hits[key].sort(key=lambda h: -h[1])
    return hits


def classify(
    hits: dict[str, list[tuple[str, float]]],
    asv_ids: list[str],
    record_unit: dict[str, str],
    unit_genus: dict[str, str],
    in_tree: set[str],
    match_identity: float,
    tie: float = 1e-6,
) -> list[dict]:
    """Decide per ASV whether it matches a unit, is to be placed, or neither.

    Only units that are tips of the tree count.
    """
    rows = []
    for asv in asv_ids:
        usable = [(record_unit[r], ident) for r, ident in hits.get(asv, []) if record_unit.get(r) in in_tree]
        if not usable:
            rows.append({"asv_id": asv, "status": "unplaced", "units": [], "identity": None})
            continue
        best = usable[0][1]
        units = sorted({u for u, ident in usable if best - ident <= tie})
        if best >= match_identity:
            status = "matched" if len(units) == 1 else "matched_ambiguous"
        else:
            status = "placed"
        genera = sorted({unit_genus.get(u, "") for u in units})
        rows.append(
            {"asv_id": asv, "status": status, "units": units, "identity": best,
             "genus": ";".join(g for g in genera if g)}
        )
    return rows


class TreeIndex:
    """The leaves of a tree by label, kept current as tips are attached through it.

    Placement looks up units by label for every tip it attaches. dendropy's ``find_node_with_taxon_label`` scans
    the tree for each lookup and ``require_taxon`` the namespace, so without the index the time grows with the
    number of tips attached times the size of the tree. Shared by the point placement (``place_all``,
    ``attach_to_genus_stem``) and its replay on the replicates (``treeset.place_replicate``). Tips added to the
    tree in any other way are not seen. A label that is already in the tree's namespace keeps its taxon, as
    ``require_taxon`` did (case-insensitively unless the namespace is case-sensitive), and the index keeps
    pointing at the first tip with that label; a warning names the duplicate.
    """

    def __init__(self, tree: dendropy.Tree):
        self.tree = tree
        self.leaf: dict[str, dendropy.Node] = {}
        self._joints: dict[int, dendropy.Node] = {}  # nodes made by _pair (#213), by id (kept, so ids stay unique)
        for leaf in tree.leaf_node_iter():
            self.leaf.setdefault(leaf.taxon.label, leaf)
        namespace = tree.taxon_namespace
        self._case_sensitive = getattr(namespace, "is_case_sensitive", False)
        self.taxon: dict[str, dendropy.Taxon] = {}
        for taxon in namespace:
            self.taxon.setdefault(self._key(taxon.label), taxon)

    def _key(self, label: str | None) -> str | None:
        return label if self._case_sensitive or label is None else label.lower()

    def _require_taxon(self, label: str) -> dendropy.Taxon:
        """The namespace's taxon for ``label``, made if there is none: ``require_taxon`` without its scan."""
        taxon = self.taxon.get(self._key(label))
        if taxon is None:
            taxon = dendropy.Taxon(label=label)
            self.tree.taxon_namespace.add_taxon(taxon)
            self.taxon[self._key(label)] = taxon
        return taxon

    @staticmethod
    def age(node: dendropy.Node) -> float:
        age = 0.0
        while not node.is_leaf():
            node = node.child_nodes()[0]
            age += node.edge.length or 0.0
        return age

    def mrca(self, labels: list[str]) -> dendropy.Node | None:
        """The most recent common ancestor of the labels that are in the tree (one label: its tip), or None."""
        nodes = [self.leaf[label] for label in labels if label in self.leaf]
        if not nodes:
            return None
        if len(nodes) == 1:
            return nodes[0]
        path = []
        node = nodes[0]
        while node is not None:
            path.append(node)
            node = node.parent_node
        rank = {id(n): i for i, n in enumerate(path)}
        deepest = 0
        for node in nodes[1:]:
            while id(node) not in rank:
                node = node.parent_node
            deepest = max(deepest, rank[id(node)])
        return path[deepest]

    def attach(self, label: str, anchor: dendropy.Node, age: float) -> float:
        """Add tip ``label`` joining the path from ``anchor`` to the root at ``age``.

        If ``age`` is not above the anchor's own age, the tip joins the anchor
        directly (a polytomy). Returns the age at which it was attached.

        An anchor that is a tip is never given a child, which would turn it into an internal node and drop it
        from everything that works on tips (#213). Its own age is 0, so this happens for an age of 0: a placed
        unit at identity 1.0 with ``height: rate``, or a zero-length terminal edge with ``height: terminal``.
        A new node then takes the tip's place, with the tip and the new unit as its children on edges of length
        0: both stay tips, the tree stays ultrametric, and their shared branch is counted once.
        """
        if self._key(label) in self.taxon:
            warnings.warn(f"placement: {label} is already in the tree's namespace; the new tip shares its taxon")
        tip = dendropy.Node(taxon=self._require_taxon(label))
        self.leaf.setdefault(label, tip)
        node, node_age = anchor, self.age(anchor)
        if age <= node_age and anchor.is_leaf():
            self._pair(anchor, tip)
            return node_age
        if age <= node_age:
            node.add_child(tip)
            tip.edge.length = node_age
            return node_age
        while node.parent_node is not None:
            parent_age = node_age + (node.edge.length or 0.0)
            if age < parent_age:
                parent = node.parent_node
                joint = dendropy.Node()
                parent.remove_child(node)
                parent.add_child(joint)
                joint.edge.length = parent_age - age
                joint.add_child(node)
                node.edge.length = age - node_age
                joint.add_child(tip)
                tip.edge.length = age
                return age
            node, node_age = node.parent_node, parent_age
        # older than the root: join at the root; a root that is a tip (a tree of one tip) is paired, as the age
        # of a tip is 0 however much older the age asked for (#213)
        if node.is_leaf():
            self._pair(node, tip)
            return node_age
        node.add_child(tip)
        tip.edge.length = node_age
        return node_age

    def genus_stem(self, genus_units: list[str]) -> tuple[dendropy.Node, float, float] | None:
        """The crown of a genus, its age and its stem age, for a unit placed on the genus's stem; None if no unit
        of the genus is in the tree or the crown is the root. Shared by the point placement
        (:func:`attach_to_genus_stem`) and its replay on the replicates (``treeset.place_replicate``).

        The crown is the most recent common ancestor of the genus's units in the tree (a single one: its tip).
        A tip that :meth:`attach` paired with a unit at its own age (#213) has handed its edge to the new node
        above it and kept an edge of length 0, so its genus's stem is that node's edge: the crown is taken up
        through such nodes, which are at the tip's age. A zero-length edge that was in the tree from the start
        is the stem itself, and gives a stem age equal to the crown age.
        """
        crown = self.mrca(genus_units)
        if crown is None:
            return None
        while crown.parent_node is not None and id(crown.parent_node) in self._joints:
            crown = crown.parent_node
        if crown.parent_node is None:
            return None
        crown_age = self.age(crown)
        return crown, crown_age, crown_age + (crown.edge.length or 0.0)

    def _pair(self, leaf: dendropy.Node, tip: dendropy.Node) -> None:
        """Put a new node where ``leaf`` is, with ``leaf`` and ``tip`` as its children on edges of length 0."""
        joint = dendropy.Node()
        self._joints[id(joint)] = joint
        parent = leaf.parent_node
        if parent is None:  # a tree of one tip
            self.tree.seed_node = joint
        else:
            position = parent.child_nodes().index(leaf)  # keep the order of the children, and so the Newick
            parent.remove_child(leaf)
            parent.insert_child(position, joint)
            joint.edge.length = leaf.edge.length
        joint.add_child(leaf)
        leaf.edge.length = 0.0
        joint.add_child(tip)
        tip.edge.length = 0.0


def attach(tree: dendropy.Tree, label: str, anchor: dendropy.Node, age: float) -> float:
    """:meth:`TreeIndex.attach` for a single tip. To attach many, make one index and use it throughout."""
    return TreeIndex(tree).attach(label, anchor, age)


def placement_rate(marker_cfg: dict) -> float | None:
    """The rate that turns a placed sequence's raw identity into an age (``height: rate``): ``placement.rate``,
    which is per lineage on p-distance (1 - identity), and where that is not set ``crown_age.rate``, as before
    #220. The two are kept apart because crown ages come from fitted branch lengths, whose scale depends on
    ``ml.lengths``, and identity is the same whatever that is: recalibrating the crown rate for model-based
    lengths must not move placement heights (#222 review)."""
    rate = (marker_cfg.get("placement") or {}).get("rate")
    if rate in (None, ""):
        rate = (marker_cfg.get("crown_age") or {}).get("rate")
    return float(rate) if rate not in (None, "") else None


def place_all(
    tree: dendropy.Tree,
    rows: list[dict],
    height: str = "rate",
    rate: float | None = None,
    terminal_fraction: float = 0.5,
    index: TreeIndex | None = None,
) -> list[dict]:
    """Attach placed and ambiguous ASVs to ``tree`` in place; return placement rows.

    ``height``: ``rate`` turns the distance to the nearest unit into an age
    with the per-lineage substitution rate (age = (1 - identity) / (2 * rate));
    ``terminal`` attaches at ``terminal_fraction`` of the nearest unit's
    terminal edge, for markers without a usable rate.

    ``index``: the index of ``tree``, to share it with later calls; made here if not given.
    """
    index = index or TreeIndex(tree)
    out = []
    for row in rows:
        record = {k: row.get(k) for k in ("asv_id", "status", "genus")}
        record["identity"] = f"{row['identity']:.4f}" if row["identity"] is not None else ""
        record["unit_id"] = ";".join(row["units"])
        record["tip"], record["attach_age"] = "", ""
        if row["status"] == "matched":
            record["tip"] = row["units"][0]
        elif row["status"] == "matched_ambiguous":
            anchor = index.mrca(row["units"])
            record["tip"] = row["asv_id"]
            record["attach_age"] = f"{index.attach(row['asv_id'], anchor, 0.0):.4f}"
        elif row["status"] == "placed":
            anchor = index.mrca(row["units"])
            if height == "rate":
                if not rate:
                    raise ValueError("placement height 'rate' needs a rate")
                age = (1.0 - row["identity"]) / (2.0 * rate)
            else:
                age = index.age(anchor) + terminal_fraction * (anchor.edge.length or 0.0)
            record["tip"] = row["asv_id"]
            record["attach_age"] = f"{index.attach(row['asv_id'], anchor, age):.4f}"
        out.append(record)
    return out


def attach_to_genus_stem(
    tree: dendropy.Tree,
    label: str,
    genus_units: list[str],
    fraction: float = 0.5,
    index: TreeIndex | None = None,
) -> float | None:
    """Add tip ``label`` on the stem of a genus, at ``fraction`` of the way from its crown to its stem node.

    For units set aside as isolated within their genus (issue #38) that match
    nothing well enough to be placed elsewhere: they stay with their genus,
    as its earliest branch, but at an age set by the genus's crown and stem
    ages and not by their own distance. ``genus_units`` are the genus's units;
    those in the tree define the crown (a single one: its tip). Returns the
    attachment age, or None if no unit of the genus is in the tree. ``index`` as
    in :func:`place_all`.
    """
    index = index or TreeIndex(tree)
    stem = index.genus_stem(genus_units)
    if stem is None:
        return None
    crown, crown_age, stem_age = stem
    return index.attach(label, crown, crown_age + fraction * (stem_age - crown_age))
