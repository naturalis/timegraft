"""Compare each reference tree's calibrations with TimeTree's age for the same node.

Usage: python3 -I calibration_overlap.py VALIDATION_DIR CACHE.json BEAST_XML_DIR

Run from the repository root. BEAST_XML_DIR holds the BEAST 2 input files of
the trees calibrated in BEAST, named <id>.xml (they are large, so they are read
from the download cache rather than committed). Writes
VALIDATION_DIR/calibrations/<id>.tsv per tree and calibrations/summary.tsv.

For every calibrated node:

- the calibration as stated (MCMCTree bounds in the input tree, or the BEAST
  MRCA prior) and its central 95% window in Ma;
- the age the published tree gives the node (posterior mean or MCC height),
  where a dated tree is deposited;
- TimeTree's age and interval for the split at that node, and the number of
  studies and estimates behind it, from the two child clades of the node in
  the reference tree. The clades are sent as NCBI ids of their genera (of
  their species when both sides fall in one genus), found through COL XR as in
  the pipeline.

What this can and cannot show: TimeTree's age falling inside a calibration
window means that the calibration and TimeTree agree, not that they share a
fossil; TimeTree does not report which fossils its studies used. A shared
fossil is established only from the papers. What the table does show is
where the reference tree's age at a node is pinned by a calibration that
also matches TimeTree, so that agreement between timegraft (which uses
TimeTree) and the reference tree at that node is weak evidence.
"""
from __future__ import annotations

import csv
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, 'src')
sys.path.insert(0, str(Path(__file__).parent))
import dendropy  # noqa: E402

import map_tips  # noqa: E402
from timegraft.col import ChecklistBank, resolve_name  # noqa: E402
from timegraft.timetree import TimeTree  # noqa: E402
from timegraft.webapi import JsonCache  # noqa: E402

Z = 1.959964

# Trees whose calibrations are in deposited files. unit: multiply ages in the files by this for Ma.
def crinoid(label):
    """Crinoid tips: binomials with specimen codes, plus transcriptome codes (META), family names and TBA."""
    first = label.split('_')[0]
    if first.isupper() or re.search(r'(idae|inae)[A-Z]?$', first):
        return '', 'unparsed'
    return map_tips.generic(label)


# COL lineage a resolved name must have to be used (guards against homonyms such as Meta, a spider genus)
LINEAGE_CHECK = {
    'cand03': {'family': {'Staphylinidae'}},
    'cand15': {'class': {'Crinoidea'}},
    'cand08': {'family': {'Apidae'}},
    'cand16': {'order': {'Gobiiformes', 'Apogoniformes', 'Kurtiformes', 'Beryciformes', 'Holocentriformes'}},
    'cand17': {'order': {'Characiformes'}},
}

CALIBRATED = {
    'cand03': dict(kind='mcmctree', calib='cand03/lathrobium_dating.rooted.nwk', unit=100,
                   dated='cand03/lathrobium_dated_r1.nwk', dated_schema='newick', dated_unit=100),
    'cand15': dict(kind='mcmctree', calib='cand15/crinoid_MCMCtree_final_uniform.tre', unit=100,
                   dated=None, parse=crinoid, kingdom='Animalia',
                   context={'class': 'Crinoidea', 'phylum': 'Echinodermata'}),
    'cand08': dict(kind='beast', dated='cand08/BEAST_2_tree_for_BioGeoBEARS.newick', dated_schema='newick',
                   dated_unit=1),
    'cand16': dict(kind='beast', dated='cand16/Gobiiformes270UCE10combined.con', dated_schema='nexus',
                   dated_unit=1),
    'cand17': dict(kind='beast', dated='cand17/alestidae-MCC.tre', dated_schema='nexus', dated_unit=1),
}

COLUMNS = ('calibration', 'prior', 'window_low', 'window_high', 'tree_age', 'n_tips', 'side_a', 'side_b',
           'query_rank', 'tt_age', 'tt_ci_low', 'tt_ci_high', 'tt_studies', 'tt_estimates',
           'tt_in_window', 'tree_minus_tt', 'note')


# --- calibrations -------------------------------------------------------------------------------------

def mcmctree_bounds(label: str, unit: float):
    """(prior text, low, high) in Ma from an MCMCTree node label such as B(0.943,0.997,0.025,0.025)."""
    m = re.match(r"\s*'?\s*([BLU])\s*\(([^)]*)\)", label or '')
    if not m:
        return None
    kind, args = m.group(1), [float(x) for x in m.group(2).split(',') if x.strip()]
    if kind == 'B':
        return f'B({",".join(map(str, args))})', args[0] * unit, args[1] * unit
    if kind == 'L':
        return f'L({",".join(map(str, args))})', args[0] * unit, None
    return f'U({",".join(map(str, args))})', None, args[0] * unit


def mcmctree_tree(path: Path):
    """The tree of an MCMCTree input file, which starts with a header line such as '85 1'."""
    newick = next(line for line in path.read_text().splitlines() if line.lstrip().startswith('('))
    return dendropy.Tree.get(data=newick, schema='newick', preserve_underscores=True,
                             suppress_internal_node_taxa=True)


def mcmctree_calibrations(path: Path, unit: float):
    tree = mcmctree_tree(path)
    out = []
    for node in tree.preorder_internal_node_iter():
        b = mcmctree_bounds(node.label or '', unit)
        if b:
            out.append(dict(name=node.label.strip("'"), prior=b[0], low=b[1], high=b[2],
                            taxa={leaf.taxon.label for leaf in node.leaf_iter()}))
    return out


def _param(el, *names):
    for p in el.iter('parameter'):
        if p.get('name') in names:
            return float(p.text)
    for n in names:
        if el.get(n) is not None:
            return float(el.get(n))
    return None


def beast_window(dist):
    """(prior text, low, high) for the central 95% of a BEAST 2 distribution element."""
    tag = dist.tag
    off = float(dist.get('offset') or 0)
    if tag == 'LogNormal':
        m, s = _param(dist, 'M'), _param(dist, 'S')
        real = (dist.get('meanInRealSpace') or 'false').lower() == 'true'
        mu = math.log(m) - s * s / 2 if real else m
        return (f'LogNormal(M={m}, S={s}{", real space" if real else ""}, offset={off})',
                off + math.exp(mu - Z * s), off + math.exp(mu + Z * s))
    if tag == 'Normal':
        mean, sd = _param(dist, 'mean'), _param(dist, 'sigma')
        return f'Normal(mean={mean}, sigma={sd}, offset={off})', off + mean - Z * sd, off + mean + Z * sd
    if tag == 'Uniform':
        lo, hi = float(dist.get('lower') or 0), float(dist.get('upper') or 'inf')
        return f'Uniform({lo}, {hi})', lo, hi
    if tag == 'Exponential':
        mean = _param(dist, 'mean')
        return f'Exponential(mean={mean}, offset={off})', off - mean * math.log(0.975), off - mean * math.log(0.025)
    return f'{tag} (not summarised)', None, None


def beast_calibrations(path: Path):
    root = ET.parse(path).getroot()
    taxonsets = {}
    for ts in root.iter('taxonset'):
        if ts.get('id'):
            taxonsets[ts.get('id')] = ts
    out = []
    for d in root.iter('distribution'):
        if 'MRCAPrior' not in (d.get('spec') or ''):
            continue
        ts = d.find('taxonset')
        if ts is not None and ts.get('idref'):
            ts = taxonsets.get(ts.get('idref'))
        if ts is None:
            continue
        taxa = {t.get('idref') or t.get('id') for t in ts.iter('taxon')} - {None}
        dist = next((c for c in d if c.tag not in ('taxonset',)), None)
        if dist is None:
            out.append(dict(name=d.get('id'), prior='topology constraint only', low=None, high=None, taxa=taxa))
            continue
        prior, lo, hi = beast_window(dist)
        out.append(dict(name=d.get('id'), prior=prior, low=lo, high=hi, taxa=taxa))
    return out


# --- trees --------------------------------------------------------------------------------------------

def load(path: Path, schema: str):
    text = path.read_text(errors='replace')
    if schema == 'nexus':
        text = re.sub(r'\bUTREE\b', 'TREE', text)
    tree = dendropy.Tree.get(data=text, schema=schema, preserve_underscores=True)
    tree.calc_node_ages(is_force_max_age=True, ultrametricity_precision=1e-2)
    return tree


def mrca(tree, taxa):
    """MRCA of the calibration taxa in the tree; taxa absent under their own label are tried without a
    leading voucher prefix (BEAST files label CMNTO_005_Triepeolus_kathrynae, the tree Triepeolus_kathrynae)."""
    labels = set()
    for t in taxa:
        for cand in (t, re.sub(r'^[A-Za-z]+_\d+_', '', t)):
            if tree.taxon_namespace.get_taxon(label=cand) is not None:
                labels.add(cand)
                break
    labels = sorted(labels)
    if len(labels) < 2:
        return None, labels
    return tree.mrca(taxon_labels=labels), labels


# --- TimeTree -----------------------------------------------------------------------------------------

class Resolver:
    def __init__(self, cache, check=None):
        self.clb = ChecklistBank(map_tips.COL_RELEASE, cache)
        self.memo = {}
        self.check = check or {}
        self.rejected = []

    def ncbi(self, name, rank, kingdom, context):
        key = (name, rank)
        if key not in self.memo:
            row = resolve_name(self.clb, name, rank, dict(context), kingdom, ott=False)
            ok = all(row.get(f'col_{r}') in allowed for r, allowed in self.check.items())
            if row.get('col_id') and not ok:
                self.rejected.append(f'{name} ({";".join(row.get(f"col_{r}") or "?" for r in self.check)})')
            self.memo[key] = int(row['col_ncbi_id']) if row.get('col_ncbi_id') and ok else None
        return self.memo[key]


def side_names(labels, parse):
    names = []
    for lab in labels:
        name, rank = parse(lab)
        if rank in ('species', 'genus') and name:
            names.append(name)
    return names


def query_sides(a, b, parse, resolver, kingdom, context):
    sa, sb = side_names(a, parse), side_names(b, parse)
    ga, gb = {n.split()[0] for n in sa}, {n.split()[0] for n in sb}
    rank = 'species' if (ga & gb or not (ga and gb)) else 'genus'
    if rank == 'genus':
        ia = [resolver.ncbi(g, 'genus', kingdom, context) for g in sorted(ga)]
        ib = [resolver.ncbi(g, 'genus', kingdom, context) for g in sorted(gb)]
    else:
        ia = [resolver.ncbi(n, 'species', kingdom, context) for n in sorted(set(sa)) if ' ' in n]
        ib = [resolver.ncbi(n, 'species', kingdom, context) for n in sorted(set(sb)) if ' ' in n]
    ia, ib = [i for i in ia if i], [i for i in ib if i]
    label = lambda s: ';'.join(sorted({n.split()[0] for n in s}))[:120]  # noqa: E731
    return rank, ia[:20], ib[:20], label(sa), label(sb)


def main():
    base = Path(sys.argv[1])
    cache = JsonCache(sys.argv[2])
    xml_dir = Path(sys.argv[3])
    map_tips.TREES_DIR = base / 'trees'
    tt = TimeTree(cache)
    out = base / 'calibrations'
    out.mkdir(exist_ok=True)
    summary = []
    for cid, spec in CALIBRATED.items():
        tspec = map_tips.TREES.get(cid, {})
        parse = spec.get('parse') or tspec['parse']
        kingdom = spec.get('kingdom') or tspec['kingdom']
        context = spec.get('context') or tspec['context']
        resolver = Resolver(cache, LINEAGE_CHECK.get(cid))
        if spec['kind'] == 'mcmctree':
            cals = mcmctree_calibrations(base / 'trees' / spec['calib'], spec['unit'])
            topo = mcmctree_tree(base / 'trees' / spec['calib'])
        else:
            cals = beast_calibrations(xml_dir / f'{cid}.xml')
            topo = None
        dated = load(base / 'trees' / spec['dated'], spec['dated_schema']) if spec.get('dated') else None
        reference = dated or topo
        rows = []
        for cal in cals:
            row = dict.fromkeys(COLUMNS, '')
            row.update(calibration=cal['name'], prior=cal['prior'],
                       window_low=f'{cal["low"]:.2f}' if cal['low'] is not None else '',
                       window_high=f'{cal["high"]:.2f}' if cal['high'] is not None else '')
            node, present = mrca(reference, cal['taxa'])
            row['n_tips'] = len(present)
            if node is None:
                row['note'] = 'calibration taxa not found in the reference tree'
                rows.append(row)
                continue
            if dated is not None:
                row['tree_age'] = f'{node.age * spec["dated_unit"]:.2f}'
            kids = node.child_nodes()
            if len(kids) < 2:
                row['note'] = 'calibrated node has a single child'
                rows.append(row)
                continue
            a = [lf.taxon.label for lf in kids[0].leaf_iter()]
            b = [lf.taxon.label for k in kids[1:] for lf in k.leaf_iter()]
            rank, ia, ib, la, lb = query_sides(a, b, parse, resolver, kingdom, context)
            row.update(side_a=la, side_b=lb, query_rank=rank)
            if not ia or not ib:
                row['note'] = 'no NCBI ids for one side of the node'
                rows.append(row)
                continue
            age = tt.split_age([ia, ib])
            ev = tt.evidence(ia + ib)
            cache.save()
            if age is None:
                row['note'] = 'TimeTree has no age for this split'
                rows.append(row)
                continue
            row.update(tt_age=f'{age:.2f}', tt_ci_low=ev.get('ci_low', ''), tt_ci_high=ev.get('ci_high', ''),
                       tt_studies=ev.get('n_studies', ''), tt_estimates=ev.get('n_estimates', ''))
            lo, hi = cal['low'], cal['high']
            if lo is not None or hi is not None:
                inside = (lo is None or age >= lo) and (hi is None or age <= hi)
                row['tt_in_window'] = 'yes' if inside else 'no'
            if row['tree_age']:
                row['tree_minus_tt'] = f'{float(row["tree_age"]) - age:.2f}'
            rows.append(row)
        with open(out / f'{cid}.tsv', 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
        dated_cals = [r for r in rows if r['tt_age']]
        summary.append(dict(id=cid, calibrations=len(rows), with_timetree=len(dated_cals),
                            tt_in_window=sum(r['tt_in_window'] == 'yes' for r in rows),
                            tt_outside=sum(r['tt_in_window'] == 'no' for r in rows),
                            rejected_names=';'.join(sorted(set(resolver.rejected)))[:300]))
        print(f'{cid}: {len(rows)} calibrations, {len(dated_cals)} with a TimeTree age, '
              f'{summary[-1]["tt_in_window"]} inside the window, {summary[-1]["tt_outside"]} outside', flush=True)
    with open(out / 'summary.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(summary)


if __name__ == '__main__':
    main()
