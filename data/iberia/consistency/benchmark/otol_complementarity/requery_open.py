"""Ask TimeTree again about the open nodes of #206, with picks from inside each clade.

The open nodes are the phylogeny-supported Open Tree nodes that go beyond NCBI (``refines`` or ``conflict`` in
``crosstab.tsv``) whose TimeTree outcome did not settle whether TimeTree has the clade:

- ``no answer``: in the run of #108, three rounds of picks (2 genera per child clade, each with up to 3 species)
  and the ``higher_taxa`` fallback never gave TimeTree taxa it recognised on two sides;
- ``unchecked``: a lineage was missing, or no probe could be made;
- ``wider (enclosing query)``: the answer came from a query holding an NCBI taxon that encloses genera outside
  the node, which forces a wider answer.

Every query here is made only of ids inside the node: NCBI species of the run's genera, and a genus id only where
NCBI has no species for it. Genus ids are avoided because TimeTree's MRCA endpoint can drop a genus id sent with
other ids, together with that genus's own species (for example ``13675+75033+94948``, Scomber with Pomatomus
and its species P. saltatrix, finds only Scomber, while ``13675+94948`` finds both). Per child clade, attempt 0
to 2 take up to 8 genera spread over the clade, each with 3 species (the next 3 in each attempt, lowest NCBI ids
first, which tend to be the well-studied species); attempt 3 takes up to 25 genera with their first species. The first attempt with recognised ids from two child clades is used.

The answer is then checked as the backbone build does (#108, ``timegraft.ttcheck``): ``check`` against the
reported or common NCBI ancestor, outside probes for an unnamed ``wider``, coverage probes for an unnamed
``match`` or ``probed_outside`` (3 probes each). Lineages come from the local NCBI taxdump, not ChecklistBank.
If no attempt reaches two child clades, every NCBI species of each child clade (up to 2,000 per clade) is asked in
chunks of 40, then each genus id on its own, each with one id recognised in another clade, to find ids TimeTree
recognises; up to 3 per clade are then asked together (attempt ``exhaustive``). If a clade with no recognised id
has more species than were searched, the node is ``unchecked (search truncated)``, not ``no taxa on two sides``. A node where even that does not reach two child
clades is ``no taxa on two sides``: TimeTree recognises none of the clade's genera or their NCBI species on one
side, so it has no data to resolve it.

usage (from the repository root, with src on PYTHONPATH):
    python3 requery_open.py BACKBONE_DIR GENERA_TSV CROSSTAB_TSV NCBI_DIR CACHE_JSON OUT_TSV
"""
import csv
import sys
from collections import Counter, defaultdict

import dendropy

from timegraft import ttcheck
from timegraft.timetree import TimeTree
from timegraft.webapi import JsonCache

bdir, genera_tsv, crosstab_tsv, ncbidir, cache_path, out = sys.argv[1:7]
OPEN = ("no answer", "unchecked", "wider (enclosing query)")
PER_SIDE, PER_GENUS, ATTEMPTS, WIDE_SIDE = 8, 3, 3, 25
EXHAUSTIVE, CHUNK = 2000, 40

# NCBI
npar, nrank = {}, {}
with open(f"{ncbidir}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t", 3)
        npar[int(f[0])] = int(f[1])
        nrank[int(f[0])] = f[2]
merged = {}
with open(f"{ncbidir}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[int(f[0])] = int(f[1].split("\t")[0])


def lineage(taxon):
    t = merged.get(int(taxon), int(taxon))
    if t not in npar:
        return None
    path = [str(t)]
    while t != 1:
        t = npar[t]
        path.append(str(t))
    return path[::-1]


genus_ids = {}
for r in csv.DictReader(open(genera_tsv), delimiter="\t"):
    i = r.get("ncbi_id") or ""
    if i.isdigit():
        t = merged.get(int(i), int(i))
        if t in npar:
            genus_ids[r["genus"]] = t
run_genus_ids = set(genus_ids.values())
species_of = defaultdict(list)
for t, rank in nrank.items():
    if rank != "species":
        continue
    u = npar[t]
    for _ in range(4):  # through a subgenus or species group
        if u in run_genus_ids:
            species_of[u].append(t)
            break
        if nrank.get(u) == "genus" or u == 1:
            break
        u = npar[u]
for v in species_of.values():
    v.sort()

tree = dendropy.Tree.get(path=f"{bdir}/backbone.tre", schema="newick", preserve_underscores=True,
                         rooting="force-rooted")
nodes = {f"n{k}": nd for k, nd in enumerate(tree.preorder_node_iter())}
rows = [r for r in csv.DictReader(open(crosstab_tsv), delimiter="\t")
        if r["otol"] == "phylogeny" and r["ncbi"] in ("refines", "conflict") and r["timetree"] in OPEN]
for r in rows:  # the crosstab numbers nodes in the same preorder
    assert len(nodes[r["node"]].leaf_nodes()) == int(r["n_genera"]), r["node"]


def side(child, attempt):
    genera = sorted(l.taxon.label for l in child.leaf_iter() if l.taxon.label in genus_ids)
    if not genera:
        return []
    if attempt < ATTEMPTS:
        if len(genera) > PER_SIDE:
            step = len(genera) / PER_SIDE
            genera = sorted({genera[(int(i * step) + attempt) % len(genera)] for i in range(PER_SIDE)})
        window = slice(attempt * PER_GENUS, (attempt + 1) * PER_GENUS)
    else:
        if len(genera) > WIDE_SIDE:
            step = len(genera) / WIDE_SIDE
            genera = sorted({genera[int(i * step)] for i in range(WIDE_SIDE)})
        window = slice(0, 1)
    ids = []
    for g in genera:
        gid = genus_ids[g]
        # species only: a genus id sent with other ids can make TimeTree drop it and its own species
        ids += species_of.get(gid, [])[window] or ([gid] if attempt == 0 and not species_of.get(gid) else [])
    return ids


cache = JsonCache(cache_path)
tt = TimeTree(cache)
tt.prefetch([sorted({i for c in nodes[r["node"]].child_node_iter() for i in side(c, 0)}) for r in rows], workers=4)
cache.save()

known = ttcheck.genus_lineages(genus_ids, lineage)
results = []
for k, r in enumerate(rows):
    node = nodes[r["node"]]
    genera = {l.taxon.label for l in node.leaf_iter()}
    used, attempt_used = None, ""
    for attempt in range(ATTEMPTS + 1):
        sides = [s for s in (side(c, attempt) for c in node.child_node_iter()) if s]
        if len(sides) < 2:
            break
        ids = sorted({i for s in sides for i in s})
        entry = tt._query(ids)
        found = set(entry.get("found") or [])
        if sum(1 for s in sides if found & set(s)) >= 2:
            used, attempt_used = ids, str(attempt)
            break
    if used is None:
        # exhaustive: every genus and NCBI species of each child clade (up to EXHAUSTIVE ids per clade), asked in
        # chunks together with one id recognised elsewhere, to find any id TimeTree recognises in each clade
        pools = []
        for c in node.child_node_iter():
            gs = sorted(l.taxon.label for l in c.leaf_iter() if l.taxon.label in genus_ids)
            pool = [i for g in gs for i in species_of.get(genus_ids[g], [])]
            pools.append((pool[:EXHAUSTIVE], [genus_ids[g] for g in gs], len(pool) > EXHAUSTIVE))
        recognised = [[] for _ in pools]
        for j, (pool, gids, _) in enumerate(pools):
            # species in chunks, then each genus id on its own with the anchor
            for chunk in [pool[k:k + CHUNK] for k in range(0, len(pool), CHUNK)] + [[g] for g in gids]:
                if recognised[j]:
                    break
                anchor = next((x[0] for i, x in enumerate(recognised) if i != j and x), None)
                entry = tt._query(chunk + ([anchor] if anchor else []))
                hits = [i for i in chunk if i in set(entry.get("found") or [])]
                if hits:
                    recognised[j] = hits[:PER_GENUS]
        sides = [x for x in recognised if x]
        if len(sides) >= 2:
            ids = sorted({i for x in sides for i in x})
            found = set(tt._query(ids).get("found") or [])
            if sum(1 for x in sides if found & set(x)) >= 2:
                used, attempt_used = ids, "exhaustive"
    row = {"node": r["node"], "n_genera": r["n_genera"], "example_genera": r["example_genera"], "ncbi": r["ncbi"],
           "old_timetree": r["timetree"], "attempt": attempt_used}
    if used is None:
        # a clade whose search was cut off at EXHAUSTIVE species may hold a species TimeTree knows
        cut = any(trunc and not recognised[j] for j, (_, _, trunc) in enumerate(pools))
        row.update(timetree="unchecked (search truncated)" if cut else "no taxa on two sides")
    else:
        entry = tt._query(used)
        found, reported, ttid = entry.get("found") or [], entry.get("mrca_ncbi") or 0, entry.get("mrca_ttid")
        result = ttcheck.check(found, genera, known, lineage, reported)
        tried = []
        if not reported and result["outcome"] == "wider":
            within = {g for g, path in known.items() if result["ancestor"] in path}
            outcome, tried = ttcheck.probe(used, ttid, ttcheck.nearest_outside(node, within), genus_ids,
                                           tt._query, 3, stop_when_inside=True)
            result["outcome"] = {"wider": "wider", "passed": "probed_outside"}.get(outcome, "unchecked")
        if not reported and result["outcome"] in ("match", "probed_outside"):
            stood_for = ttcheck.represented(found, genera, genus_ids, lineage)
            candidates = [g for g in ttcheck.interleave(node) if g not in stood_for]
            outcome, more = ttcheck.probe(used, ttid, candidates, genus_ids, tt._query, 3, stop_when_inside=False)
            tried += more
            if outcome == "narrower":
                result["outcome"] = "narrower"
        row.update(timetree=result["outcome"], named="yes" if reported else "no", mrca_ncbi=reported or "",
                   timetree_age=entry.get("age") or "", query_ids="+".join(map(str, used)),
                   found_ids="+".join(map(str, sorted(found))),
                   probes=";".join(f"{g}:{'in' if i else 'out'}" for g, i in tried))
    results.append(row)
    if k % 10 == 9:
        cache.save()
cache.save()

fields = ["node", "n_genera", "example_genera", "ncbi", "old_timetree", "attempt", "timetree", "named", "mrca_ncbi",
          "timetree_age", "query_ids", "found_ids", "probes"]
with open(out, "w") as h:
    w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", restval="")
    w.writeheader()
    w.writerows(results)

outcomes = ["match", "probed_outside", "wider", "narrower", "unchecked", "unchecked (search truncated)", "no taxa on two sides"]
print(f"{len(results)} open nodes asked again")
for n in ("refines", "conflict"):
    for old in OPEN:
        c = Counter(x["timetree"] for x in results if x["ncbi"] == n and x["old_timetree"] == old)
        if c:
            print(f"{n:9s} {old:24s} " + "  ".join(f"{o} {c[o]}" for o in outcomes if c[o]) + f"  (total {sum(c.values())})")
