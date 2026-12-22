"""Cross-tabulate the Iberian backbone nodes by
  - Open Tree support (synth_supported_by > 0, from node_ages.tsv),
  - relation to the NCBI taxonomy restricted to the backbone's genera
    (equal to a taxon / refines NCBI / conflicts with NCBI),
  - the #108 TimeTree node check (match, wider, narrower, probed_outside,
    unchecked; 'no answer' for nodes TimeTree gave no age for). A 'wider'
    answer is marked 'wider (enclosing query)' when an id TimeTree recognised
    is an NCBI taxon holding backbone genera outside the node: such a query
    forces a wider answer whether or not TimeTree has the clade, so it does
    not show that the clade is absent.

usage: python3 -I iberia_crosstab.py BACKBONE_DIR GENERA_TSV NODE_CHECK_TSV NCBI_DIR OUT_TSV

BACKBONE_DIR holds backbone.tre and node_ages.tsv; GENERA_TSV gives the NCBI id per genus.
"""
import csv, sys, re, collections

bdir, genera_path, nc_path, ncbidir, out = sys.argv[1:6]

npar = {}
with open(f"{ncbidir}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t", 2)
        npar[int(f[0])] = int(f[1])
merged = {}
with open(f"{ncbidir}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[int(f[0])] = int(f[1].split("\t")[0])
def path(t):
    p = [t]
    while t != 1:
        t = npar[t]; p.append(t)
    return p[::-1]  # root first

gen_ncbi = {}
for r in csv.DictReader(open(genera_path), delimiter="\t"):
    i = r.get("ncbi_id") or ""
    if i.isdigit():
        t = merged.get(int(i), int(i))
        if t in npar:
            gen_ncbi[r["genus"]] = t
gpath = {g: path(t) for g, t in gen_ncbi.items()}
under = collections.defaultdict(set)  # NCBI taxon -> backbone genera beneath
for g, p in gpath.items():
    for t in p:
        under[t].add(g)

# backbone tree, preorder numbering as dendropy's preorder_node_iter
s = open(f"{bdir}/backbone.tre").read().strip().rstrip(";")
parent, label, children = [-1], [""], [[]]
cur, i = 0, 0
tok = re.compile(r"[^(),;:]+")
while i < len(s):
    c = s[i]
    if c in "(,":
        if c == ",": cur = parent[cur]
        parent.append(cur); label.append(""); children.append([])
        children[cur].append(len(parent) - 1); cur = len(parent) - 1; i += 1
    elif c == ")":
        cur = parent[cur]; i += 1
    elif c == ":":
        i += 1
        while i < len(s) and s[i] not in "(),;": i += 1
    else:
        m = tok.match(s, i); label[cur] = m.group(0).strip("'"); i = m.end()
order = []
stack = [0]
while stack:
    v = stack.pop(); order.append(v)
    stack.extend(reversed(children[v]))
leaves = {}
for v in reversed(order):
    leaves[v] = {label[v]} if not children[v] else set().union(*(leaves[c] for c in children[v]))
pre = {v: f"n{k}" for k, v in enumerate(order)}

def ncbi_class(gs):
    known = [g for g in gs if g in gpath]
    if len(known) < 2:
        return "no NCBI ids"
    ps = [gpath[g] for g in known]
    d = 0
    while all(len(p) > d + 1 for p in ps) and len({p[d + 1] for p in ps}) == 1:
        d += 1
    lca = ps[0][d]
    if set(known) == under[lca]:
        return "equal"
    touched = {p[d + 1] for p in ps if len(p) > d + 1}
    if any(len(p) == d + 1 for p in ps):  # a genus is the LCA itself
        return "conflict"
    cover = set().union(*(under[t] for t in touched))
    return "refines" if cover == set(known) else "conflict"

ages = {r["node"]: r for r in csv.DictReader(open(f"{bdir}/node_ages.tsv"), delimiter="\t")}
check = {(r["n_genera"], r["example_genera"]): r["timetree_node_check"]
         for r in csv.DictReader(open(nc_path), delimiter="\t")}

rows = []
for v in order:
    if not children[v]:
        continue
    node = pre[v]
    a = ages.get(node)
    if a is None:
        continue
    sup = a.get("synth_supported_by") or "0"
    otol = "phylogeny" if sup.isdigit() and int(sup) > 0 else "taxonomy only"
    tt = check.get((a["n_genera"], a["example_genera"]), "no answer")
    found = [merged.get(int(t), int(t)) for t in (a.get("timetree_found_ids") or "").split("+") if t.isdigit()]
    enclosing = [t for t in found if t in under and not under[t] <= leaves[v]]
    if tt == "wider" and enclosing:
        tt = "wider (enclosing query)"
    rows.append({"node": node, "n_genera": a["n_genera"], "example_genera": a["example_genera"],
                 "otol": otol, "ncbi": ncbi_class(leaves[v]), "timetree": tt,
                 "timetree_attempt": a.get("timetree_attempt", ""),
                 "enclosing_query_ids": "+".join(map(str, enclosing))})
with open(out, "w") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)

print(f"{len(rows)} internal nodes; genera with NCBI id {len(gen_ncbi)}")
tts = ["match", "probed_outside", "wider", "wider (enclosing query)", "narrower", "unchecked", "no answer"]
print(f"{'otol':14s} {'ncbi':12s} " + " ".join(f"{t:>23s}" for t in tts) + "   total")
tab = collections.Counter((r["otol"], r["ncbi"], r["timetree"]) for r in rows)
for o in ("phylogeny", "taxonomy only"):
    for n in ("equal", "refines", "conflict", "no NCBI ids"):
        vals = [tab[(o, n, t)] for t in tts]
        if sum(vals):
            print(f"{o:14s} {n:12s} " + " ".join(f"{x:>23d}" for x in vals) + f"   {sum(vals):5d}")
