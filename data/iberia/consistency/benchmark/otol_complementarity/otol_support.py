"""Count phylogeny-supported vs taxonomy-only internal nodes in an Open Tree
synthesis, for the whole tree and for the tree induced on tips that map to
NCBI species (rank species, ncbi: in OTT sourceinfo).

usage: python3 -I otol_support.py <synth_dir> <ott_dir>
"""
import sys, json, re, collections

synth, ottdir = sys.argv[1], sys.argv[2]
ann = json.load(open(f"{synth}/annotations.json"))["nodes"]

def phylo_supported(label):
    a = ann.get(label)
    if not a:
        return False
    return any(not k.startswith("ott") for k in a.get("supported_by", {}))

# taxonomy: ott id -> (rank, ncbi id)
ncbi_species = {}
ncbi_any = {}
with open(f"{ottdir}/taxonomy.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.split("\t|\t")
        uid, rank, src = f[0], f[3], f[4]
        m = re.search(r"ncbi:(\d+)", src)
        if m:
            ncbi_any["ott" + uid] = m.group(1)
            if rank == "species":
                ncbi_species["ott" + uid] = m.group(1)

# parse newick iteratively: build parent array and labels
s = open(f"{synth}/labelled_supertree/labelled_supertree.tre").read().strip().rstrip(";")
parent, label, children = [-1], [""], [[]]
cur = 0
i, n = 0, len(s)
tok = re.compile(r"[^(),;]+")
while i < n:
    c = s[i]
    if c == "(":
        parent.append(cur); label.append(""); children.append([])
        children[cur].append(len(parent) - 1)
        cur = len(parent) - 1
        i += 1
    elif c == ",":
        cur = parent[cur]
        parent.append(cur); label.append(""); children.append([])
        children[cur].append(len(parent) - 1)
        cur = len(parent) - 1
        i += 1
    elif c == ")":
        cur = parent[cur]
        i += 1
    else:
        m = tok.match(s, i)
        label[cur] = m.group(0).strip("'")
        i = m.end()

N = len(parent)
tips = [v for v in range(N) if not children[v]]
internal = [v for v in range(N) if children[v]]
sup = [phylo_supported(label[v]) for v in range(N)]
is_taxon = [bool(re.fullmatch(r"ott\d+", label[v])) for v in range(N)]

def report(name, ntips, nodes):
    nodes = list(nodes)
    k = len(nodes)
    ps = sum(1 for v, s_ in nodes if s_)
    print(f"\n== {name}")
    print(f"tips {ntips:,}; internal nodes {k:,} (max possible {ntips-1:,})")
    print(f"resolution (all internal / n-1): {k/(ntips-1):.3%}")
    print(f"phylogeny-supported internal nodes: {ps:,} ({ps/k:.1%} of internal); "
          f"resolution from phylogeny alone: {ps/(ntips-1):.3%}")
    print(f"taxonomy-only internal nodes: {k-ps:,}")

report("whole synthesis 16.1", len(tips), ((v, sup[v]) for v in internal))
print("internal nodes that are named taxa:", sum(is_taxon[v] for v in internal))
print("internal nodes that are named taxa AND phylo-supported:",
      sum(1 for v in internal if is_taxon[v] and sup[v]))
print("tips in a source tree (terminal/supported):",
      sum(1 for v in tips if label[v] in ann))

# induced tree on NCBI species tips
order = list(range(N))  # parents precede children in creation order
def induced(keep):
    cnt = [0] * N
    for v in tips:
        if keep(label[v]):
            cnt[v] = 1
    for v in reversed(order):
        if parent[v] >= 0:
            cnt[parent[v]] += cnt[v]
    # an induced node = maximal chain of original nodes with identical kept
    # leaf set; it is a real node if >=2 children have cnt>0.
    # support of the induced cluster = any node in its chain supported.
    chain_sup = [False] * N
    nodes = []
    for v in order:  # top-down
        if cnt[v] == 0 or not children[v]:
            continue
        p = parent[v]
        inherit = p >= 0 and cnt[p] == cnt[v]
        chain_sup[v] = sup[v] or (inherit and chain_sup[p])
    # supported if any node in chain (above or below) supported: do bottom-up
    up = chain_sup[:]
    for v in reversed(order):
        p = parent[v]
        if p >= 0 and cnt[p] == cnt[v] and cnt[v] > 0 and children[v]:
            up[p] = up[p] or up[v]
    for v in internal:
        if cnt[v] > 0 and sum(1 for c in children[v] if cnt[c] > 0) >= 2:
            nodes.append((v, up[v]))
    return cnt[0], nodes

nt, nodes = induced(lambda l: l in ncbi_species)
report("induced on tips that are NCBI-mapped species", nt, nodes)
nt2, nodes2 = induced(lambda l: l in ncbi_any)
report("induced on tips with any NCBI mapping", nt2, nodes2)

# above-genus view: induced on NCBI species; keep induced nodes whose kept
# tips span >=2 OTT genera
par, rank = {}, {}
with open(f"{ottdir}/taxonomy.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.split("\t|\t")
        par[f[0]] = f[1]; rank[f[0]] = f[3]
def genus_of(ott):
    u = ott[3:]
    for _ in range(60):
        if rank.get(u) == "genus":
            return u
        u = par.get(u)
        if not u:
            return None
    return None
gen = {}
for v in tips:
    if label[v] in ncbi_species:
        g = genus_of(label[v])
        if g: gen[v] = g
gsets = [None] * N
for v in reversed(order):
    if v in gen:
        gsets[v] = {gen[v]}
    elif children[v]:
        acc = set()
        for c in children[v]:
            if gsets[c]:
                acc |= gsets[c] if len(acc) < 2 else set(list(gsets[c])[:1])
            if len(acc) >= 2: break
        gsets[v] = acc
nt, nodes = induced(lambda l: l in ncbi_species)
above = [(v, s_) for v, s_ in nodes if gsets[v] and len(gsets[v]) >= 2]
ng = len({g for g in gen.values()})
k = len(above); ps = sum(1 for _, s_ in above if s_)
print(f"\n== above genus level (NCBI species tips, {ng:,} genera)")
print(f"internal nodes spanning >=2 genera: {k:,} (max possible ~{ng-1:,})")
print(f"phylogeny-supported: {ps:,} ({ps/k:.1%}); taxonomy-only: {k-ps:,}")
print(f"resolution vs genus count: all {k/(ng-1):.1%}, phylogeny-only {ps/(ng-1):.1%}")
