"""Maximum-likelihood genus trees with IQ-TREE (#149).

One genus alignment (its units and outgroup units) goes to IQ-TREE with ModelFinder and ultrafast
bootstrap (UFBoot). The ML tree takes the place of the BioNJ tree: it is rooted and dated as the BioNJ tree
is. The bootstrap trees, with branch lengths, are kept for tree sets (``genus_topologies``).

Branch lengths (``lengths``): ``k2p``, the default (#148), refits the lengths of the ML tree and its bootstrap
trees by least squares to K2P distances in timegraft itself (:mod:`timegraft.edgefit`), the scale the crown age
settings were set on. ``ml`` keeps IQ-TREE's lengths under the model it searched with (by default the best-fit
model of ModelFinder). A model name such as ``K80`` has IQ-TREE fit the lengths of the ML topology and of the
kept bootstrap trees again under that model, with the topologies fixed (``-te`` with ``-n 0``, and ``-z`` for
the bootstrap trees; #210). ``best`` (#220) puts every genus tree in substitutions per site under a ModelFinder
model: ML trees keep IQ-TREE's lengths, as with ``ml``, and BioNJ trees (too few or too many sequences for an ML
search) get theirs from IQ-TREE on their own topology under the same ``ml.model`` (and ``ml.mset``)
(:func:`fixed_lengths`). No model keeps
the K2P scale: tree lengths grow with the units of a genus (the node-density effect; #220).
"""

from __future__ import annotations

import functools
import math
import re
import shutil
import subprocess
import tempfile
import time
import zlib
from dataclasses import dataclass, field
from pathlib import Path

import dendropy

from .seqio import write_fasta

EXECUTABLES = ("iqtree3", "iqtree2", "iqtree")
# UFBoot needs at least four sequences; with fewer there is a single unrooted tree and nothing to bootstrap
MIN_SEQUENCES = 4
DEFAULTS = {
    "executable": None,       # None: the first of EXECUTABLES on PATH
    "model": "MFP",           # ModelFinder Plus: the best-fit model by BIC, with rate heterogeneity
    "mset": None,             # restrict ModelFinder to these base models (IQ-TREE -mset), e.g. "HKY,GTR"
    "bootstrap": 1000,        # UFBoot replicates (IQ-TREE requires at least 1000)
    "bootstrap_trees": 100,   # how many of them are kept, rooted and dated, for tree sets
    "threads": 1,             # per genus; genera run in parallel across shards
    "seed": 1,                # combined with the genus name, so a genus gets the same tree in every run
    "lengths": "k2p",         # k2p: least squares to K2P distances (#148), the scale the crown age settings
                              # were set on; a model: IQ-TREE fits the lengths of the fixed topologies under it
                              # (#210); ml: IQ-TREE's own lengths; best: every tree under the search's model
    "model_sample": 100,      # best, ModelFinder on a larger BioNJ genus: the model is chosen on this many of
                              # its sequences, evenly spread, then fitted on the whole tree (#222 review)
    "experimental": False,    # true: allow untested combinations of lengths: best, such as tree sets (#220)
}


@dataclass
class MLResult:
    tree: dendropy.Tree                  # unrooted ML tree, labels as given
    model: str                           # the model ModelFinder chose (or the one given)
    seconds: float                       # wall time of IQ-TREE
    bootstrap: list[dendropy.Tree] = field(default_factory=list)  # with branch lengths, labels as given
    lengths_model: str = ""              # the model the lengths were fitted under again, if they were (#210)
    lengths_seconds: float = 0.0         # wall time of that fit


def settings(marker_cfg: dict) -> dict:
    """The ``ml`` block of a marker, with defaults filled in and checked."""
    cfg = {**DEFAULTS, **(marker_cfg.get("ml") or {})}
    for key in ("bootstrap", "bootstrap_trees", "threads", "seed", "model_sample"):
        if isinstance(cfg[key], bool) or not isinstance(cfg[key], int) or cfg[key] < 0:
            raise ValueError(f"ml.{key} must be a whole number of at least 0, not {cfg[key]!r}")
    if cfg["bootstrap"] and cfg["bootstrap"] < 1000:
        raise ValueError(f"ml.bootstrap must be 0 (none) or at least 1000 (an IQ-TREE limit), not {cfg['bootstrap']}")
    if cfg["bootstrap_trees"] > cfg["bootstrap"]:
        raise ValueError(f"ml.bootstrap_trees ({cfg['bootstrap_trees']}) cannot exceed ml.bootstrap "
                         f"({cfg['bootstrap']})")
    if not isinstance(cfg["lengths"], str) or not re.fullmatch(r"[A-Za-z0-9+{}.,/_-]+", cfg["lengths"]):
        raise ValueError(f"ml.lengths must be k2p, ml, best or an IQ-TREE model such as K80, not {cfg['lengths']!r}")
    if cfg["threads"] < 1:
        raise ValueError("ml.threads must be at least 1")
    return cfg


def executable(name: str | None = None) -> str:
    """The IQ-TREE program to run: ``name`` if given, else the first of :data:`EXECUTABLES` on PATH."""
    for candidate in ([name] if name else EXECUTABLES):
        found = shutil.which(candidate)
        if found:
            return found
    raise RuntimeError(f"IQ-TREE not found on PATH (looked for {name or ', '.join(EXECUTABLES)}); install it "
                       "(bioconda iqtree) or set the marker's tree: bionj")


def genus_seed(genus: str, seed: int) -> int:
    """A seed for one genus that does not depend on which shard or run it is in."""
    return (zlib.crc32(genus.encode()) + 1_000_003 * int(seed)) % 2_147_483_647 or 1


def ml_tree(genus: str, items: list[tuple[str, str]], cfg: dict) -> MLResult:
    """The ML tree of aligned ``items`` (name, sequence) and its bootstrap trees.

    ``cfg`` is the output of :func:`settings`. Names are replaced by neutral ones for IQ-TREE, which rewrites
    characters it does not accept, and restored afterwards. Identical sequences are kept (``--keep-ident``),
    so every tree has every unit.
    """
    if len(items) < MIN_SEQUENCES:
        raise ValueError(f"{genus}: an ML tree needs at least {MIN_SEQUENCES} sequences, not {len(items)}")
    lengths = {len(seq) for _, seq in items}
    if len(lengths) > 1:
        raise ValueError(f"{genus}: tree: ml needs aligned sequences; set the marker's align: mafft")
    program = executable(cfg.get("executable"))
    names = {f"s{i}": name for i, (name, _) in enumerate(items)}
    with tempfile.TemporaryDirectory() as tmp:
        aln = Path(tmp) / "aln.fasta"
        write_fasta(aln, [(f"s{i}", seq) for i, (_, seq) in enumerate(items)])
        prefix = Path(tmp) / "ml"
        command = [program, "-s", str(aln), "-m", str(cfg["model"]), "--prefix", str(prefix),
                   "-T", str(cfg["threads"]), "--seed", str(genus_seed(genus, cfg["seed"])),
                   "--keep-ident", "--quiet", "-redo"]
        if cfg.get("mset"):
            command += ["-mset", str(cfg["mset"])]
        if cfg["bootstrap"]:
            command += ["-B", str(cfg["bootstrap"]), "--wbtl"]
        start = time.perf_counter()
        result = subprocess.run(command, capture_output=True, text=True)
        seconds = time.perf_counter() - start
        if result.returncode != 0:
            log = Path(f"{prefix}.log")
            tail = log.read_text()[-2000:] if log.exists() else result.stderr[-2000:]
            raise RuntimeError(f"{genus}: IQ-TREE failed ({result.returncode}):\n{tail}")
        tree = _read(Path(f"{prefix}.treefile").read_text(), names)
        model = _model(Path(f"{prefix}.iqtree"), cfg["model"])
        kept = []
        if cfg["bootstrap"] and cfg["bootstrap_trees"]:
            lines = [line for line in Path(f"{prefix}.ufboot").read_text().splitlines() if line.strip()]
            kept = lines[: cfg["bootstrap_trees"]]
        refit, fit_seconds = "", 0.0
        if cfg["lengths"] not in ("k2p", "ml", "best"):
            treefile, kept, fit_seconds = _refit(program, aln, Path(f"{prefix}.treefile"), kept, cfg, genus, tmp)
            tree, refit = _read(treefile, names), cfg["lengths"]
        bootstrap = [_read(line, names) for line in kept]
    return MLResult(tree=tree, model=model, seconds=seconds, bootstrap=bootstrap, lengths_model=refit,
                    lengths_seconds=fit_seconds)


def _refit(program: str, aln: Path, treefile: Path, bootstrap: list[str], cfg: dict, genus: str,
           tmp: str) -> tuple[str, list[str], float]:
    """The ML tree and the bootstrap trees with their branch lengths fitted again under ``cfg["lengths"]``, the
    topologies fixed: ``-te`` with no tree search (``-n 0``), and ``-z`` for the bootstrap trees, which IQ-TREE
    writes back in the same order with their lengths optimised (``.trees``)."""
    prefix = Path(tmp) / "fit"
    command = [program, "-s", str(aln), "-m", str(cfg["lengths"]), "-te", str(treefile), "-n", "0",
               "--prefix", str(prefix), "-T", str(cfg["threads"]), "--keep-ident", "--quiet", "-redo"]
    if bootstrap:
        boot = Path(tmp) / "bootstrap.tre"
        boot.write_text("\n".join(bootstrap) + "\n")
        command += ["-z", str(boot)]
    start = time.perf_counter()
    result = subprocess.run(command, capture_output=True, text=True)
    seconds = time.perf_counter() - start
    if result.returncode != 0:
        log = Path(f"{prefix}.log")
        tail = log.read_text()[-2000:] if log.exists() else result.stderr[-2000:]
        raise RuntimeError(f"{genus}: IQ-TREE could not fit {cfg['lengths']} branch lengths ({result.returncode}):"
                           f"\n{tail}")
    fitted = []
    if bootstrap:
        # each line: "[ tree k lh=... ]" and the tree
        fitted = [re.sub(r"^\[[^\]]*\]\s*", "", line) for line in Path(f"{prefix}.trees").read_text().splitlines()
                  if line.strip()]
        if len(fitted) != len(bootstrap):
            raise RuntimeError(f"{genus}: IQ-TREE fitted {len(fitted)} of {len(bootstrap)} bootstrap trees")
    return Path(f"{prefix}.treefile").read_text(), fitted, seconds


SELECTION = ("MFP", "MF", "TEST", "TESTONLY", "TESTNEW", "TESTNEWONLY", "TESTMERGE", "TESTNEWMERGE")


def is_selection(model: str) -> bool:
    """Whether ``model`` has IQ-TREE choose the model (ModelFinder) rather than name one."""
    return str(model).split("+")[0].upper() in SELECTION


@functools.lru_cache(maxsize=None)
def version(program: str) -> str:
    """IQ-TREE's version line, e.g. ``IQ-TREE multicore version 2.0.7``, for the provenance (#220 review)."""
    try:
        out = subprocess.run([program, "--version"], capture_output=True, text=True, timeout=60).stdout
    except (OSError, subprocess.SubprocessError):
        return ""
    line = next((l for l in out.splitlines() if "version" in l.lower()), "")
    return re.sub(r"\s+for\s.*$", "", line.strip())


def _splits(tree: dendropy.Tree) -> set[frozenset[str]]:
    """The splits of an unrooted tree, each as the side without the first tip by name."""
    tips = sorted(l.taxon.label for l in tree.leaf_node_iter())
    out = set()
    for node in tree.postorder_node_iter():
        if node.is_leaf() or node is tree.seed_node:
            continue
        below = frozenset(l.taxon.label for l in node.leaf_iter())
        side = below if tips[0] not in below else frozenset(tips) - below
        if 1 < len(side) < len(tips) - 1:
            out.add(side)
    return out


def fixed_lengths(genus: str, items: list[tuple[str, str]], tree: dendropy.Tree, cfg: dict
                  ) -> tuple[dendropy.Tree, str, float]:
    """``tree`` (unrooted, labelled by the names of ``items``) with its branch lengths fitted by IQ-TREE on
    aligned ``items``, its topology fixed (``-te``, ``-n 0``), under the model the ML search uses: ``ml.model``,
    with ``ml.mset`` where that is a ModelFinder setting (MFP, by default). So ``lengths: best`` means the same
    on every route: lengths under the model ``ml.model`` names or ModelFinder chooses (#220 review). The genus's
    seed is passed as in the search. The fit is checked: the same tips and splits as ``tree``, and every length
    finite and not negative; otherwise ``RuntimeError``. With ModelFinder and more than ``ml.model_sample``
    sequences, the model is chosen on that many of them (evenly spaced in input order: an approximation of
    model choice on the whole alignment) and only it is fitted on the whole tree:
    ModelFinder on a fixed tree of 1,000 tips takes about 7 hours on one thread, this about 5 minutes (#222
    review). Returns the fitted tree, the model used and the seconds
    taken, model choice included; a ``RuntimeError`` carries the seconds spent in ``seconds``. IQ-TREE needs at least three sequences."""
    if len(items) < 3:
        raise ValueError(f"{genus}: IQ-TREE fits branch lengths of at least 3 sequences, not {len(items)}")
    if len({len(seq) for _, seq in items}) > 1:
        raise ValueError(f"{genus}: fitting branch lengths needs aligned sequences")
    model = str(cfg["model"])
    program = executable(cfg.get("executable"))
    codes = {name: f"s{i}" for i, (name, _) in enumerate(items)}
    names = {code: name for name, code in codes.items()}
    copy = dendropy.Tree(tree)
    for leaf in copy.leaf_node_iter():
        leaf.taxon = dendropy.Taxon(codes[leaf.taxon.label])
    began = time.perf_counter()  # all of it: choosing a model on a sample, fitting, and a fit that fails
    try:
        return _fixed_lengths(genus, items, tree, cfg, model, program, codes, names, copy)
    except RuntimeError as err:
        err.seconds = time.perf_counter() - began  # so that tree_seconds keeps the time a failed fit took
        raise


def _fixed_lengths(genus, items, tree, cfg, model, program, codes, names, copy):
    """:func:`fixed_lengths` once its inputs are checked."""
    began = time.perf_counter()
    with tempfile.TemporaryDirectory() as tmp:
        aln, start_tree, prefix = Path(tmp) / "aln.fasta", Path(tmp) / "start.tre", Path(tmp) / "fit"
        write_fasta(aln, [(codes[name], seq) for name, seq in items])
        start_tree.write_text(copy.as_string(schema="newick", suppress_rooting=True,
                                             suppress_internal_node_labels=True))
        sample = int(cfg.get("model_sample") or 0)
        chosen_on = ""
        if is_selection(model) and sample >= 4 and len(items) > sample:
            # ModelFinder on a fixed tree of thousands of tips takes hours: choose the model on an even spread
            # of the sequences, then fit only that model on the whole tree
            model, chosen_on = _choose_model(program, items, codes, model, cfg, genus, sample, Path(tmp)), \
                f" (chosen on {sample} of {len(items)})"
        command = [program, "-s", str(aln), "-m", model, "-te", str(start_tree), "-n", "0",
                   "--prefix", str(prefix), "-T", str(cfg["threads"]), "--seed", str(genus_seed(genus, cfg["seed"])),
                   "--keep-ident", "--quiet", "-redo"]
        if is_selection(model) and cfg.get("mset"):
            command += ["-mset", str(cfg["mset"])]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            log = Path(f"{prefix}.log")
            tail = log.read_text()[-2000:] if log.exists() else result.stderr[-2000:]
            raise RuntimeError(f"{genus}: IQ-TREE could not fit {model} branch lengths ({result.returncode}):\n{tail}")
        fitted = _read(Path(f"{prefix}.treefile").read_text(), names)
        used = _model(Path(f"{prefix}.iqtree"), model) + chosen_on
    seconds = time.perf_counter() - began  # with the model choice on a sample
    tips = sorted(l.taxon.label for l in tree.leaf_node_iter())
    if sorted(l.taxon.label for l in fitted.leaf_node_iter()) != tips:
        raise RuntimeError(f"{genus}: IQ-TREE's fitted tree does not have the tips it was given")
    if _splits(fitted) != _splits(tree):
        raise RuntimeError(f"{genus}: IQ-TREE's fitted tree does not have the topology it was given")
    lengths = [n.edge.length for n in fitted.preorder_node_iter() if n is not fitted.seed_node]
    if not all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0 for x in lengths):
        raise RuntimeError(f"{genus}: IQ-TREE's fitted lengths are not all finite and not negative")
    return fitted, used, seconds


def _choose_model(program: str, items: list[tuple[str, str]], codes: dict[str, str], model: str, cfg: dict,
                  genus: str, sample: int, tmp: Path) -> str:
    """The model ModelFinder (``-m MF`` with ``ml.mset``) chooses on ``sample`` of ``items``, evenly spaced in the
    order given (every len/sample-th), with the genus's seed. That is a spread over the input, not a sample
    shown to represent the genus's phylogeny: an approximation of model choice on the whole alignment."""
    step = len(items) / sample
    chosen = [items[int(i * step)] for i in range(sample)]
    aln, prefix = tmp / "sample.fasta", tmp / "sample"
    write_fasta(aln, [(codes[name], seq) for name, seq in chosen])
    command = [program, "-s", str(aln), "-m", "MF", "--prefix", str(prefix), "-T", str(cfg["threads"]),
               "--seed", str(genus_seed(genus, cfg["seed"])), "--keep-ident", "--quiet", "-redo"]
    if cfg.get("mset"):
        command += ["-mset", str(cfg["mset"])]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"{genus}: ModelFinder failed on {sample} sequences ({result.returncode})")
    found = _model(Path(f"{prefix}.iqtree"), "")
    if not found:
        raise RuntimeError(f"{genus}: ModelFinder named no model on {sample} sequences")
    return found


def _read(newick: str, names: dict[str, str]) -> dendropy.Tree:
    tree = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True, rooting="force-unrooted")
    for leaf in tree.leaf_node_iter():
        leaf.taxon.label = names[leaf.taxon.label]
    for node in tree.preorder_node_iter():
        if node.edge.length is None and node is not tree.seed_node:
            node.edge.length = 0.0
        if not node.is_leaf():
            node.label = None  # UFBoot support values; not used by rooting or dating
    return tree


def _model(report: Path, given: str) -> str:
    """The model IQ-TREE used, from its report (``Best-fit model according to BIC`` or ``Model of substitution``)."""
    if report.exists():
        for line in report.read_text().splitlines():
            if line.startswith("Best-fit model according to BIC:") or line.startswith("Model of substitution:"):
                return line.split(":", 1)[1].strip()
    return str(given)
