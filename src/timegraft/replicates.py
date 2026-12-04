"""Tree sets: a replicate dimension on top of the point tree (#142, epic #129).

A run with ``replicates.n`` > 0 writes, beside the point tree, ``n`` replicate trees. Each replicate is one draw
from the uncertainty that timegraft otherwise collapses to a single value. The sources of uncertainty (TimeTree's
times, interpolated backbone ages, crown ages within their bounds, genus roots and topologies, ...) are added by
#143 and #144; this module is the machinery they plug into:

- **seeds** derived from the run seed per replicate and per scope (the backbone, or one genus), so that one genus
  can be redrawn without changing any other, and a replicate does not depend on the order genera are processed;
- **sources**, registered by name, each switched on or off in the configuration, so that #146 can switch on one
  source at a time; a source that is off returns the central value and records nothing;
- **draws**, recorded per replicate, scope and source (``replicates/draws/``), with the seed they came from;
- **storage by parts**: a backbone per replicate (``replicates/backbone/<r>.tre``) and the genus subtrees of all
  replicates per shard (``replicates/genus/shard_<i>.tsv.gz``), because whole trees for a million tips times 100
  replicates are too large to store and ship;
- **assembly** of a whole replicate tree, or of the subtree for a list of taxa, from those parts (``assemble``).

The point tree stays the default output, built from the central value of every draw. With ``replicates.n: 0``
nothing here runs, and every output is as before.

Expensive inputs are computed once, for the point tree, and reused by every replicate: alignments, distance
matrices and genus trees (in the point shard tables), VSEARCH hits and TimeTree answers (in the backbone tables).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import random
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Iterable

if TYPE_CHECKING:  # imported where used, so that the Snakefile can read the settings without DendroPy
    import dendropy

# Sources of uncertainty that can be sampled, by name, with what they draw. Filled by #143 (backbone) and #144
# (genus); a name in the configuration that is not here is refused, so that a typo cannot switch nothing on.
SOURCES: dict[str, str] = {}

DRAW_COLUMNS = ("replicate", "scope", "source", "quantity", "central", "value", "seed")
GENUS_COLUMNS = ("replicate", "genus", "seed", "crown_age", "newick")
SEED_COLUMNS = ("replicate", "seed")


def register_source(name: str, description: str) -> None:
    """Make a source of uncertainty known, so that the configuration may switch it on."""
    if name in SOURCES and SOURCES[name] != description:
        raise ValueError(f"source {name!r} is already registered")
    SOURCES[name] = description


def derive_seed(*parts) -> int:
    """A 63-bit seed from the run seed and any number of labels, stable across runs, platforms and orders.

    ``derive_seed(run_seed, r)`` is the seed of replicate ``r``; ``derive_seed(run_seed, r, "genus", "Alpha")``
    that of genus Alpha in it. Python's ``hash`` is salted per process and so cannot be used.
    """
    text = "\x1f".join(str(p) for p in parts).encode()
    return int.from_bytes(hashlib.sha256(text).digest()[:8], "big") >> 1


def label(r: int, n: int) -> str:
    """The file name part of replicate ``r``: zero-padded to the width of ``n``, at least 3 digits."""
    return f"{r:0{max(3, len(str(n)))}d}"


@dataclass
class Settings:
    """The ``replicates`` block of the configuration."""

    n: int = 0
    seed: int = 1
    sources: dict[str, bool] = field(default_factory=dict)

    @classmethod
    def from_config(cls, block: dict | None) -> "Settings":
        block = dict(block or {})
        n = _whole(block.get("n", 0), "replicates.n")
        seed = _whole(block.get("seed", 1), "replicates.seed")
        if n < 0:
            raise ValueError(f"replicates.n must be at least 0, not {n}")
        sources = dict(block.get("sources") or {})
        unknown = sorted(set(sources) - set(SOURCES))
        if unknown:
            known = ", ".join(sorted(SOURCES)) or "none yet"
            raise ValueError(f"unknown replicates.sources: {', '.join(unknown)} (known: {known})")
        return cls(n=n, seed=seed, sources={k: _switch(v, f"replicates.sources.{k}") for k, v in sources.items()})

    @property
    def enabled(self) -> bool:
        return self.n > 0

    def on(self, source: str) -> bool:
        if source not in SOURCES:
            raise KeyError(f"unknown source {source!r}")
        return bool(self.sources.get(source, False))

    def replicates(self) -> range:
        return range(1, self.n + 1)


def _whole(value, name: str) -> int:
    """A whole number; text such as "2" is accepted, as Snakemake's --config passes values as text."""
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a whole number, not {value!r}")
    if isinstance(value, str) and value.strip().lstrip("-").isdigit():
        return int(value)
    if isinstance(value, int):
        return value
    raise ValueError(f"{name} must be a whole number, not {value!r}")


def _switch(value, name: str) -> bool:
    """true or false; the text "true" and "false" are accepted, as for _whole."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.strip().lower() in ("true", "false"):
        return value.strip().lower() == "true"
    raise ValueError(f"{name} must be true or false, not {value!r}")


class Draws:
    """Draws of one scope (the backbone, or one genus) in one replicate, recorded as they are made."""

    def __init__(self, settings: Settings, replicate: int, scope: str):
        self.settings, self.replicate, self.scope = settings, replicate, scope
        self.seed = derive_seed(settings.seed, replicate, scope)
        self.rng = random.Random(self.seed)
        self.rows: list[dict] = []

    def draw(self, source: str, quantity: str, central: float, sample: Callable[[random.Random], float]) -> float:
        """``central`` if ``source`` is off, else ``sample(rng)``, recorded with the seed of this scope."""
        if not self.settings.on(source):
            return central
        value = sample(self.rng)
        self.rows.append({"replicate": self.replicate, "scope": self.scope, "source": source, "quantity": quantity,
                          "central": central, "value": value, "seed": self.seed})
        return value


def replicate_genus(settings: Settings, replicate: int, genus: str, newick: str, crown_age: float) -> tuple[dict, list[dict]]:
    """One genus subtree in one replicate, from its point subtree, and the draws made for it.

    With no genus source switched on (and none registered before #144) the replicate is the point subtree.
    """
    draws = Draws(settings, replicate, f"genus:{genus}")
    # #144 adds its draws here: crown age within its bounds, root, topology, stem.
    row = {"replicate": replicate, "genus": genus, "seed": draws.seed, "crown_age": crown_age, "newick": newick}
    return row, draws.rows


def replicate_backbone(settings: Settings, replicate: int, backbone: dendropy.Tree) -> tuple[dendropy.Tree, list[dict]]:
    """The backbone of one replicate, from the point backbone, and the draws made for it.

    With no backbone source switched on (and none registered before #143) the replicate is the point backbone.
    """
    draws = Draws(settings, replicate, "backbone")
    tree = backbone.clone(depth=1)
    # #143 adds its draws here: TimeTree times, interpolated ages, polytomies.
    return tree, draws.rows


def write_rows(path: str | Path, rows: Iterable[dict], columns: Iterable[str]) -> None:
    """A table, gzipped if the name ends in .gz; floats with 6 decimals so that replicates compare exactly."""
    columns = list(columns)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", newline="") as h:
        h.write("\t".join(columns) + "\n")
        for row in rows:
            h.write("\t".join(_fmt(row.get(c, "")) for c in columns) + "\n")


def read_rows(path: str | Path) -> list[dict[str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as h:
        header = h.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in h if line.strip()]


def _fmt(value) -> str:
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def assemble(backbone_path: str | Path, genus_tables: Iterable[str | Path], singles_path: str | Path,
             replicate: int, prune_empty: bool = True, taxa: Iterable[str] | None = None) -> dendropy.Tree:
    """The whole tree of one replicate, grafted from its parts; or, with ``taxa``, the subtree spanning them.

    ``backbone_path`` is the replicate's backbone, ``genus_tables`` the replicate genus tables of all shards,
    ``singles_path`` the single-unit genera (``genera/singles.tsv``). Units placed after grafting (set aside, or
    without a genus) are not in the parts and so not in the assembled tree; they are placed per replicate by
    later steps (#146, #163). ``taxa`` may name units or genera; a genus stands for all its units.
    """
    from timegraft.backbone import read_backbone
    from timegraft.graft import graft
    from timegraft.seqio import read_tsv

    backbone = read_backbone(backbone_path)
    subtrees = {}
    for path in genus_tables:
        for row in read_rows(path):
            if int(row["replicate"]) == replicate:
                subtrees[row["genus"]] = (row["newick"], float(row["crown_age"]))
    singles = {r["genus"]: r["unit_id"] for r in read_tsv(singles_path)}
    tree, _ = graft(backbone, subtrees, singles, prune_empty=prune_empty)
    if taxa is not None:
        tree = _span(tree, set(taxa), subtrees, singles)
    return tree


def _span(tree: dendropy.Tree, wanted: set[str], subtrees: dict, singles: dict) -> dendropy.Tree:
    """Keep the tips named in ``wanted``, or belonging to a genus named in it; prune the rest."""
    import dendropy

    units_of = {}
    for genus, (newick, _) in subtrees.items():
        sub = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-rooted")
        units_of[genus] = {leaf.taxon.label for leaf in sub.leaf_node_iter()}
    for genus, unit in singles.items():
        units_of.setdefault(genus, set()).add(unit)
    keep = set()
    for name in wanted:
        keep |= units_of.get(name, {name})
    tips = {leaf.taxon.label for leaf in tree.leaf_node_iter()}
    missing = sorted(keep - tips)
    if missing and not keep & tips:
        raise ValueError(f"none of the taxa are in the tree (for example {missing[0]})")
    drop = [leaf.taxon for leaf in tree.leaf_node_iter() if leaf.taxon.label not in keep]
    if drop:
        tree.prune_taxa(drop, suppress_unifurcations=True)
    return tree


def newick(tree: dendropy.Tree) -> str:
    """As the point tree is written (``workflow/scripts/graft.py``)."""
    return tree.as_string(schema="newick", suppress_rooting=True, preserve_spaces=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Assemble a replicate tree from its parts (#142).")
    parser.add_argument("outdir", type=Path, help="the output folder of a run with replicates.n > 0")
    parser.add_argument("replicate", type=int, help="replicate number, from 1")
    parser.add_argument("-o", "--output", type=Path, help="tree file to write (default: standard output)")
    parser.add_argument("--taxa", type=Path, help="file with one unit or genus per line: write only their subtree")
    parser.add_argument("--keep-empty", action="store_true", help="keep backbone genera without units")
    args = parser.parse_args(argv)
    backbones = sorted((args.outdir / "replicates" / "backbone").glob("*.tre"))
    backbone = next((b for b in backbones if int(b.stem) == args.replicate), None)
    if backbone is None:
        parser.error(f"no backbone for replicate {args.replicate} in {args.outdir / 'replicates' / 'backbone'}")
    tables = sorted((args.outdir / "replicates" / "genus").glob("shard_*.tsv.gz"))
    taxa = None
    if args.taxa:
        taxa = [line.strip() for line in args.taxa.read_text().splitlines() if line.strip()]
    tree = assemble(backbone, tables, args.outdir / "genera" / "singles.tsv", args.replicate,
                    prune_empty=not args.keep_empty, taxa=taxa)
    text = newick(tree)
    if args.output:
        args.output.write_text(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
