"""Compare each reference tree's calibrations with TimeTree's age for the same node.

Usage: python3 -I calibration_overlap.py VALIDATION_DIR CACHE.json BEAST_XML_DIR [--only ID,ID,...]

Run from the repository root. With --only, just the trees named are rerun and their rows in
calibrations/summary.tsv replaced; the other rows are kept. BEAST_XML_DIR holds the BEAST 2 input files of
the trees calibrated in BEAST, named <id>.xml (they are large, so they are read
from the download cache rather than committed). Writes
VALIDATION_DIR/calibrations/<id>.tsv per tree and calibrations/summary.tsv.

For every calibrated node:

- the calibration as stated (MCMCTree bounds in the input tree, the BEAST MRCA
  prior, or a row of trees/<id>/calibrations.tsv transcribed from the paper or a
  deposited input file) and its central 95% window in Ma;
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
def cucujiformia(label):
    """'Cle_Byt_ochraceus' (family, abbreviated genus, epithet): the genus is taken from the 134-tip tree
    in Ma, whose tips run genus and epithet together ('Byturusochraceus')."""
    parts = label.split('_')
    if len(parts) < 3:
        return '', 'unparsed'
    if not _CUCUJ:
        for lab in map_tips.tips(map_tips.TREES_DIR / 'cand49/Cucujiformia_134tips_dated_tree_Ma.nwk', 'newick'):
            _CUCUJ.append(lab.rstrip('.'))
    ep, abbr = parts[-1].lower(), parts[1].lower()
    if ep in ('sp', 'sp.'):
        hits = [lab[:-2] for lab in _CUCUJ if lab.lower().endswith('sp') and lab.lower().startswith(abbr)]
        return (hits[0], 'genus') if len(hits) == 1 else ('', 'unparsed')
    hits = [lab[:-len(ep)] for lab in _CUCUJ if lab.lower().endswith(ep) and lab.lower().startswith(abbr)
            and len(lab) > len(ep)]
    return (f'{hits[0]} {ep}', 'species') if len(set(hits)) == 1 else ('', 'unparsed')


_CUCUJ = []


LINEAGE_CHECK = {
    'cand03': {'family': {'Staphylinidae'}},
    'cand15': {'class': {'Crinoidea'}},
    'cand08': {'family': {'Apidae'}},
    'cand16': {'order': {'Gobiiformes', 'Apogoniformes', 'Kurtiformes', 'Beryciformes', 'Holocentriformes'}},
    'cand17': {'order': {'Characiformes'}},
    'cand33': {'order': {'Odonata', 'Ephemeroptera'}},
    'cand36': {'phylum': {'Cnidaria'}},
    'cand56': {'class': {'Gastropoda'}},
    'cand37': {'class': {'Ophiuroidea', 'Asteroidea', 'Echinoidea', 'Holothuroidea', 'Crinoidea'}},
    'cand43': {'order': {'Diptera'}},
    'cand45': {'order': {'Lepidoptera'}},
    'cand46': {'order': {'Lepidoptera'}},
    'cand48': {'order': {'Coleoptera'}},
    'cand49': {'order': {'Coleoptera'}},
    'cand50': {'order': {'Squamata'}},
    'cand29': {'family': {'Cicadidae'}},
    'cand44': {'order': {'Diptera'}},
    'cand39': {'class': {'Arachnida', 'Merostomata'}},
    'cand10': {'order': {'Hymenoptera'}},
    'cand02': {'order': {'Coleoptera'}},
    'cand47': {'family': {'Formicidae'}},
    'cand31': {'order': {'Decapoda'}},
    'cand41': {'class': {'Insecta'}},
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
    # repository scan (2 December 2026)
    'cand30': dict(kind='mcmctree', calib='cand30/RootedNucleotideDatingTree.nobrlens.tre', unit=100,
                   dated='cand30/Acer_FigTree_Long.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand33': dict(kind='mcmctree', calib='cand33/MCMCinput_withFossilCalibrations.newick', unit=100,
                   dated='cand33/FigTree_DivergenceTimes.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand37': dict(kind='beast', dated='cand37/Ophiojura_79taxa_BEAST_MCCtree.tre', dated_schema='nexus',
                   dated_unit=1),
    'cand40': dict(kind='mcmctree', calib='cand40/Orthoptera_calibrations.tre', unit=100,
                   dated='cand40/FigTree_C80_run1.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand43': dict(kind='mcmctree', calib='cand43/NER_TIME_input.tre', unit=100,
                   dated='cand43/NER_TIME_output.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand45': dict(kind='mcmctree', calib='cand45/mcmctree_calibrated_tree.tre', unit=1,
                   dated='cand45/mcmctree_dated_tree.tre', dated_schema='nexus-utree', dated_unit=1),
    'cand46': dict(kind='mcmctree', calib='cand46/Nt_partitions_123.newick', unit=100,
                   dated='cand46/mcmctree_nt123_125M.nex', dated_schema='nexus-utree', dated_unit=100,
                   tip_key='cand46/input_to_dated_tips.tsv'),
    'cand48': dict(kind='mcmctree', calib='cand48/matrix50.mfp.uniform.nwk', unit=100,
                   dated='cand48/FigTree.uniform01.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand49': dict(kind='mcmctree', calib='cand49/mcmc-input-cucujoidea-10.11.txt', unit=100,
                   dated='cand49/FigTree_run1.tre', dated_schema='nexus-utree', dated_unit=100,
                   parse=cucujiformia),
    'cand50': dict(kind='beast', dated='cand50/50RELEC_50UCE_BEAST2_50mil_10burn.tre', dated_schema='nexus',
                   dated_unit=1),
    # calibrations transcribed from the papers or from deposited input files into trees/<id>/calibrations.tsv
    # (#176, 3 December 2026); the dated tree is the one map_tips.py maps unless a row names its own
    'cand21': dict(kind='paper', dated='cand21/default.timetree.tree.combined', dated_schema='nexus', dated_unit=1),
    'cand29': dict(kind='paper', dated=None, dated_schema='nexus', dated_unit=1),
    'cand35': dict(kind='paper', dated='cand35/75-noHap-allsites-chain1.chronogram.tre', dated_schema='newick',
                   dated_unit=1),
    'cand41': dict(kind='paper', dated='cand41/Phas_beast.61.all.me.reduced.tre', dated_schema='nexus', dated_unit=1),
    'cand52': dict(kind='paper', dated='cand52/Lutzoni_fungi_timetree.nex', dated_schema='nexus', dated_unit=1),
    # BEAST priors on sample codes (ANT13a), transcribed to tip names by the monophyletic clades they define (#179)
    'cand36': dict(kind='paper', dated='cand36/MCC.withlabs.final.nex', dated_schema='nexus', dated_unit=1),
    # MCMCTree input with B() bounds on sample codes; dated tips add a batch digit and the name (#179)
    'cand56': dict(kind='mcmctree', calib='cand56/SData6.3_topology_w_calibrations.tre', unit=1,
                   dated='cand56/SData6.5_Final_Neo900_mcmctree_dated.tre', dated_schema='nexus-utree', dated_unit=1,
                   tip_key='cand56/input_to_dated_tips.tsv'),
    # input tree of the IQ2MC/MCMCTree run AA_Sub_RF_Mixture/BSS_1, with rootBBB skew-t priors (#176)
    'cand44': dict(kind='mcmctree', calib='cand44/mcmctree_input_AA_BSS1.nwk', unit=1,
                   dated='cand44/FigTree_AA_BSS1.tre', dated_schema='nexus-utree', dated_unit=1),
    'cand39': dict(kind='paper', dated='cand39/mcmc_correlated.tre', dated_schema='nexus-utree', dated_unit=100),
    # genome-scale chronogram; tips are JGI genome codes, named through trees/cand53/tip_key.tsv (#176)
    'cand53': dict(kind='mcmctree', calib='cand53/Genome_MolClock_mcmctree_input_tree.tree', unit=100,
                   dated='cand53/Genome_MolClock_mcmctree_FigTree.tre', dated_schema='nexus-utree', dated_unit=100),
    # BEAST 2 input of the UCE-50-best-CP run, from SequenceDataMatrices.zip on Dryad (#176)
    'cand47': dict(kind='beast', dated='cand47/UCE-50-best-CP_MCC_tree.tre', dated_schema='nexus', dated_unit=1),
    'cand02': dict(kind='paper', dated='cand02/Manticorini_time_tree.tre', dated_schema='nexus', dated_unit=1),
    'cand10': dict(kind='paper', dated='cand10/Figtree_run1.tre', dated_schema='nexus-utree', dated_unit=100),
    'cand31': dict(kind='paper', dated='cand31/BI_reduced90.tre', dated_schema='nexus', dated_unit=1),
    'cand42': dict(kind='paper', dated='cand42/dating_analyses_1.tre', dated_schema='nexus-utree', dated_unit=100),
}

COLUMNS = ('calibration', 'prior', 'window_kind', 'window_low', 'window_high', 'tree_age', 'n_tips', 'side_a', 'side_b',
           'query_rank', 'tt_age', 'tt_ci_low', 'tt_ci_high', 'tt_studies', 'tt_estimates',
           'tt_in_window', 'tree_minus_tt', 'note')


# --- calibrations -------------------------------------------------------------------------------------

def mcmctree_bounds(label: str, unit: float):
    """(prior text, low, high) in Ma from an MCMCTree node label: B(0.943,0.997,0.025,0.025), L(), U(), or
    the shorthand '>0.281<3.199', '>0.48', '<4.06' (also in typographic quotes, as some files have them)."""
    label = (label or '').strip().strip("'\u2018\u2019")
    m = re.fullmatch(r'\s*(?:>\s*([0-9.]+))?\s*(?:<\s*([0-9.]+))?\s*', label)
    if m and (m.group(1) or m.group(2)):
        lo = float(m.group(1)) * unit if m.group(1) else None
        hi = float(m.group(2)) * unit if m.group(2) else None
        return label, lo, hi
    m = re.match(r"\s*(ST|SN)\s*\(([^)]*)\)", label)
    if m:
        # skew-t ST(location, scale, shape, df) or skew-normal SN(location, scale, shape), as made by
        # data-driven priors (rootBBB); central 95% by simulation with a fixed seed
        args = [float(x) for x in m.group(2).split(',') if x.strip()]
        lo, hi = skew_window(*args)
        return f'{m.group(1)}({",".join(map(str, args))})', lo * unit, hi * unit
    m = re.match(r"\s*([BLU])\s*\(([^)]*)\)", label)
    if not m:
        return None
    kind, args = m.group(1), [float(x) for x in m.group(2).split(',') if x.strip()]
    if kind == 'B':
        return f'B({",".join(map(str, args))})', args[0] * unit, args[1] * unit
    if kind == 'L':
        return f'L({",".join(map(str, args))})', args[0] * unit, None
    return f'U({",".join(map(str, args))})', None, args[0] * unit


def skew_window(xi, omega, alpha, df=None, n=1_000_000):
    """2.5% and 97.5% quantiles of Azzalini's skew-normal, or skew-t with df degrees of freedom."""
    import numpy as np
    rng = np.random.default_rng(176)
    delta = alpha / math.sqrt(1 + alpha * alpha)
    z = delta * np.abs(rng.standard_normal(n)) + math.sqrt(1 - delta * delta) * rng.standard_normal(n)
    if df:
        z = z / np.sqrt(rng.chisquare(df, n) / df)
    lo, hi = np.percentile(xi + omega * z, [2.5, 97.5])
    return float(lo), float(hi)


def mcmctree_tree(path: Path):
    """The tree of an MCMCTree input file, which may start with a header line such as '85 1'.
    Typographic quotes around calibrations are made plain."""
    text = path.read_text(errors='replace').replace('\u2019', "'").replace('\u2018', "'")
    body = ' '.join(text.splitlines())
    body = body[body.index('('):]  # skip a header such as '85 1', on its own line or not
    newick = body[:body.index(';') + 1] if ';' in body else body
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
        # useOriginate="true" puts the prior on the stem: the parent of the taxa's MRCA (#176)
        stem = (d.get('useOriginate') or '').lower() == 'true'
        out.append(dict(name=d.get('id'), prior=prior + (' on the stem (useOriginate)' if stem else ''),
                        low=lo, high=hi, taxa=taxa, stem=stem))
    return out


def paper_calibrations(path: Path):
    """Rows of trees/<id>/calibrations.tsv. Columns: calibration; node (crown: the MRCA of the taxa or clade,
    stem: its parent, root: the root of the tree, origin or unplaced: not a node of the tree); taxa (tip
    labels, ';'); clade (a COL rank and value from mappings/<id>.tsv such as col_order=Boletales, values
    joined by '|', '+tip=LABEL' to add a tip and '+-tip=LABEL' to leave one out); tree (a dated tree other than the default); kind; fossil;
    prior; low and high in Ma; source."""
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            out.append(dict(name=r['calibration'], prior=r['prior'],
                            low=float(r['low']) if r['low'] else None, high=float(r['high']) if r['high'] else None,
                            taxa=[t for t in r['taxa'].split(';') if t], clade=r['clade'], node=r['node'],
                            tree=r['tree'], kind=r['kind'], fossil=r['fossil']))
    return out


def clade_taxa(base: Path, cid: str, spec: str):
    """Tip labels for a clade given as 'col_order=A|B+tip=X+tip=Y', from the tree's tip mapping."""
    parts = spec.split('+')
    rank, values = parts[0].split('=', 1)
    values = set(values.split('|'))
    with open(base / 'mappings' / f'{cid}.tsv') as fh:
        taxa = [r['tip'] for r in csv.DictReader(fh, delimiter='\t') if r.get(rank) in values]
    drop = {p.split('=', 1)[1] for p in parts[1:] if p.startswith('-tip=')}
    return [t for t in taxa if t not in drop] + [p.split('=', 1)[1] for p in parts[1:] if p.startswith('tip=')]


# --- trees --------------------------------------------------------------------------------------------

def load(path: Path, schema: str):
    if schema == 'nexus-utree':
        tree = map_tips.read_tree(path, schema)
    else:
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
    if not hasattr(tree, '_by_voucher'):
        # input trees sometimes shorten the rest of a label but keep the leading voucher
        # ('GEODE7708_Lib_Plathemis_subornata' for 'GEODE7708_Libellulidae_Plathemis_subornata')
        first = {}
        for tx in tree.taxon_namespace:
            first.setdefault(tx.label.split('_')[0], []).append(tx.label)
        tree._by_voucher = {k: v[0] for k, v in first.items() if len(v) == 1 and re.search(r'\d', k)}
    for t in taxa:
        for cand in (t, re.sub(r'^[A-Za-z]+_\d+_', '', t), tree._by_voucher.get(t.split('_')[0], '')):
            if cand and tree.taxon_namespace.get_taxon(label=cand) is not None:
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
    only = set(sys.argv[sys.argv.index('--only') + 1].split(',')) if '--only' in sys.argv else None
    tt = TimeTree(cache)
    out = base / 'calibrations'
    out.mkdir(exist_ok=True)
    summary = []
    for cid, spec in CALIBRATED.items():
        if only and cid not in only:
            continue
        tspec = map_tips.TREES.get(cid, {})
        parse = spec.get('parse') or tspec['parse']
        kingdom = spec.get('kingdom') or tspec['kingdom']
        context = spec.get('context') or tspec['context']
        resolver = Resolver(cache, LINEAGE_CHECK.get(cid))
        if spec['kind'] == 'mcmctree':
            cals = mcmctree_calibrations(base / 'trees' / spec['calib'], spec['unit'])
            topo = mcmctree_tree(base / 'trees' / spec['calib'])
            if spec.get('tip_key'):
                # input and dated trees label the same specimens differently: translate by an explicit key
                with open(base / 'trees' / spec['tip_key']) as fh:
                    key = {r['input_tree_tip']: r['dated_tree_tip'] for r in csv.DictReader(fh, delimiter='\t')}
                for cal in cals:
                    cal['taxa'] = [key.get(t, t) for t in cal['taxa']]
        elif spec['kind'] == 'paper':
            cals = paper_calibrations(base / 'trees' / cid / 'calibrations.tsv')
            topo = None
        else:
            cals = beast_calibrations(xml_dir / f'{cid}.xml')
            topo = None
        dated = load(base / 'trees' / spec['dated'], spec['dated_schema']) if spec.get('dated') else None
        reference = dated or topo
        trees = {}
        rows = []
        for cal in cals:
            row = dict.fromkeys(COLUMNS, '')
            row.update(calibration=cal['name'], prior=cal['prior'],
                       window_low=f'{cal["low"]:.2f}' if cal['low'] is not None else '',
                       window_high=f'{cal["high"]:.2f}' if cal['high'] is not None else '',
                       window_kind=('two-sided' if cal['low'] is not None and cal['high'] is not None else
                                    'minimum' if cal['low'] is not None else
                                    'maximum' if cal['high'] is not None else 'none'))
            if spec['kind'] == 'paper':
                if cal['fossil']:
                    row['note'] = f'{cal["kind"]}: {cal["fossil"]}'
                if cal['node'] in ('origin', 'unplaced'):
                    row['note'] = '; '.join(filter(None, [row['note'], 'origin prior, not a node of the dated tree'
                                                          if cal['node'] == 'origin' else 'node not identified']))
                    rows.append(row)
                    continue
                if cal['tree']:
                    if cal['tree'] not in trees:
                        trees[cal['tree']] = load(base / 'trees' / cal['tree'], spec['dated_schema'])
                    dated = trees[cal['tree']]
                taxa = cal['taxa'] + (clade_taxa(base, cid, cal['clade']) if cal['clade'] else [])
                if cal['node'] == 'root':
                    node, present = dated.seed_node, [lf.taxon.label for lf in dated.leaf_node_iter()]
                elif len(taxa) == 1:
                    leaf = dated.find_node_with_taxon_label(taxa[0])
                    node, present = (leaf, taxa) if leaf is not None else (None, [])
                    if node is not None and cal['node'] == 'stem':
                        node = node.parent_node
                else:
                    node, present = mrca(dated, taxa)
                    if node is not None and cal['node'] == 'stem':
                        node = node.parent_node
                    missing = sorted(set(taxa) - set(present))
                    if missing:
                        row['note'] = '; '.join(filter(None, [row['note'], f'not in the tree: {";".join(missing)[:80]}']))
            else:
                node, present = mrca(reference, cal['taxa'])
                if node is not None and cal.get('stem'):
                    node = node.parent_node
            row['n_tips'] = len(present)
            if node is None:
                row['note'] = 'calibration taxa not found in the reference tree'
                rows.append(row)
                continue
            if dated is not None:
                row['tree_age'] = f'{node.age * spec["dated_unit"]:.2f}'
            kids = node.child_nodes()
            if len(kids) < 2:
                row['note'] = '; '.join(filter(None, [row['note'], 'calibrated node has a single child']))
                rows.append(row)
                continue
            a = [lf.taxon.label for lf in kids[0].leaf_iter()]
            b = [lf.taxon.label for k in kids[1:] for lf in k.leaf_iter()]
            rank, ia, ib, la, lb = query_sides(a, b, parse, resolver, kingdom, context)
            row.update(side_a=la, side_b=lb, query_rank=rank)
            if not ia or not ib:
                row['note'] = '; '.join(filter(None, [row['note'], 'no NCBI ids for one side of the node']))
                rows.append(row)
                continue
            age = tt.split_age([ia, ib])
            ev = tt.evidence(ia + ib)
            cache.save()
            if age is None:
                row['note'] = '; '.join(filter(None, [row['note'], 'TimeTree has no age for this split']))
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
                            two_sided=sum(r['window_kind'] == 'two-sided' for r in rows),
                            tt_in_two_sided=sum(r['tt_in_window'] == 'yes' and r['window_kind'] == 'two-sided'
                                                for r in rows),
                            rejected_names=';'.join(sorted(set(resolver.rejected)))[:300]))
        print(f'{cid}: {len(rows)} calibrations, {len(dated_cals)} with a TimeTree age, '
              f'{summary[-1]["tt_in_window"]} inside the window, {summary[-1]["tt_outside"]} outside', flush=True)
    if only and (out / 'summary.tsv').exists():
        with open(out / 'summary.tsv') as fh:
            kept = [r for r in csv.DictReader(fh, delimiter='\t') if r['id'] not in only]
        summary = sorted(kept + summary, key=lambda r: r['id'])
    with open(out / 'summary.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(summary)


if __name__ == '__main__':
    main()
