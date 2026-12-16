"""Upper bound on what Open Tree can add to a tree whose default topology is
the NCBI taxonomy (as TimeTree's is). For the Open Tree synthesis induced on
tips that map to NCBI species, each internal node is classed as:
  equal    - same tip set as an NCBI taxon (a taxonomy scaffold has it already)
  refines  - compatible with NCBI but not a taxon (resolves an NCBI polytomy)
  conflict - incompatible with the NCBI hierarchy
split by whether the node is supported by a source phylogeny in Open Tree.

usage: python3 -I otol_vs_ncbi.py <synth_dir> <ott_dir> <ncbi_dir>
"""
import sys, json, re, collections

synth, ottdir, ncbidir = sys.argv[1:4]
ann = json.load(open(f"{synth}/annotations.json"))["nodes"]
def phylo(lbl):
    a = ann.get(lbl)
    return bool(a) and any(not k.startswith("ott") for k in a.get("supported_by", {}))

# NCBI
npar, nrank = {}, {}
with open(f"{ncbidir}/nodes.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t", 3)
        npar[int(f[0])] = int(f[1]); nrank[int(f[0])] = f[2]
merged = {}
with open(f"{ncbidir}/merged.dmp") as fh:
    for line in fh:
        f = line.split("\t|\t")
        merged[int(f[0])] = int(f[1].split("\t")[0])
depth = {1: 0}
def dep(t):
    path = []
    while t not in depth:
        path.append(t); t = npar[t]
    d = depth[t]
    for u in reversed(path):
        d += 1; depth[u] = d
    return depth[path[0]] if path else depth[t]
def genus(t):
    while t != 1:
        if nrank[t] == "genus": return t
        t = npar[t]
    return None

# OTT species -> NCBI
ott2ncbi = {}
with open(f"{ottdir}/taxonomy.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.split("\t|\t")
        if f[3] != "species": continue
        m = re.search(r"ncbi:(\d+)", f[4])
        if m:
            t = int(m.group(1)); t = merged.get(t, t)
            if t in npar: ott2ncbi["ott" + f[0]] = t

# Open Tree newick
s = open(f"{synth}/labelled_supertree/labelled_supertree.tre").read().strip().rstrip(";")
parent, label, children = [-1], [""], [[]]
cur, i, n = 0, 0, len(s)
tok = re.compile(r"[^(),;]+")
while i < n:
    c = s[i]
    if c in "(,":
        if c == ",": cur = parent[cur]
        parent.append(cur); label.append(""); children.append([])
        children[cur].append(len(parent) - 1); cur = len(parent) - 1; i += 1
    elif c == ")":
        cur = parent[cur]; i += 1
    else:
        m = tok.match(s, i); label[cur] = m.group(0).strip("'"); i = m.end()
N = len(parent)

# kept tips: NCBI species, one tip per NCBI id
tipid, seen = {}, set()
for v in range(N):
    if not children[v] and label[v] in ott2ncbi:
        t = ott2ncbi[label[v]]
        if t not in seen:
            seen.add(t); tipid[v] = t
ncnt = collections.Counter()
for t in tipid.values():
    dep(t); u = t
    while True:
        ncnt[u] += 1
        if u == 1: break
        u = npar[u]

def anc_at(t, d):
    while depth[t] > d: t = npar[t]
    return t
def lca(a, b):
    while depth[a] > depth[b]: a = npar[a]
    while depth[b] > depth[a]: b = npar[b]
    while a != b: a, b = npar[a], npar[b]
    return a

cnt = [0] * N; L = [None] * N; touched = [None] * N; whole = [False] * N
sup = [False] * N; res = []
for v in range(N - 1, -1, -1):  # children have larger indices
    if not children[v]:
        if v in tipid:
            cnt[v] = 1; L[v] = tipid[v]; whole[v] = True; sup[v] = False
        continue
    kids = [c for c in children[v] if cnt[c]]
    if not kids: continue
    cnt[v] = sum(cnt[c] for c in kids)
    if len(kids) == 1:  # unary in induced tree: pass through
        c = kids[0]; L[v], touched[v], whole[v] = L[c], touched[c], whole[c]
        sup[v] = sup[c] or phylo(label[v])
        continue
    l = L[kids[0]]
    for c in kids[1:]: l = lca(l, L[c])
    d = depth[l]; tset = set(); wh = False
    for c in kids:
        if L[c] == l:
            if whole[c]: wh = True
            else: tset |= touched[c]
        else:
            tset.add(anc_at(L[c], d + 1))
    L[v], touched[v], whole[v] = l, tset, wh
    sup[v] = phylo(label[v])
    if wh or cnt[v] == ncnt[l]:
        cls = "equal" if cnt[v] == ncnt[l] else "conflict"
    else:
        cls = "refines" if sum(ncnt[t] for t in tset) == cnt[v] else "conflict"
    res.append((v, cls, l))
# a collapsed chain (nodes with the same kept tips) is one induced node,
# supported if any node in it is: pass support up, then down to the
# branching node that represents the chain in res
for v in range(N - 1, 0, -1):
    p = parent[v]
    if cnt[v] and cnt[p] == cnt[v] and sup[v]:
        sup[p] = True
for v in range(1, N):
    p = parent[v]
    if cnt[v] and cnt[p] == cnt[v] and sup[p]:
        sup[v] = True

def table(rows, title):
    t = collections.Counter((("phylogeny" if sup[v] else "taxonomy only"), c) for v, c, _ in rows)
    tot = len(rows)
    print(f"\n== {title}: {tot:,} internal nodes")
    for s_ in ("phylogeny", "taxonomy only"):
        row = [t[(s_, c)] for c in ("equal", "refines", "conflict")]
        print(f"{s_:14s} equal {row[0]:>8,}  refines {row[1]:>8,}  conflict {row[2]:>8,}  total {sum(row):>8,}")
print(f"tips: {len(tipid):,} NCBI species")
table(res, "all nodes")
above = [r for r in res if genus(r[2]) is None and nrank.get(r[2]) != "species"]
table(above, "above genus (LCA in NCBI not inside a genus)")
