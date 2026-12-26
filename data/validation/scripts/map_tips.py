"""Map the tips of the committed reference trees to species, COL XR, and BINs or UNITE SHs.

Usage: python3 -I map_tips.py VALIDATION_DIR CACHE.json [--only cand02,cand10] [--bcdm BOLD_Public.tsv|.parquet]

Run from the repository root (``src`` is put on the path for ``timegraft.col``).
Writes VALIDATION_DIR/mappings/<id>.tsv per tree and mappings/summary.tsv.

Steps per tip:

1. Label to name, by the tree's own rule (TREES below): voucher codes and
   specimen numbers are dropped, abbreviated genera expanded, code tables
   applied. A tip named only to genus (``sp``, ``sp1``, a bare genus) is kept
   at genus rank and is not mapped further.
2. Name to COL XR, with ``timegraft.col.resolve_name`` against the release the
   pipeline uses (config col.release), with the tree's context (family, order,
   class, phylum) and kingdom.
3. COL name (the accepted name where COL gives a synonym) to GBIF's backbone,
   exact species matches only, then
   - COI trees: BINs of GBIF's copy of the BOLD public records (dataset
     iBOL, 040c5662-da76-4782-a48e-cdea1892d14c). GBIF files these records
     under their BIN (``taxonConceptID``) and drops the species from its
     interpreted fields; BOLD's own identification survives only in
     ``verbatimIdentification``, which cannot be filtered on. So all records of
     the genus are read once (cached as identification/BIN pairs), and a tip's
     BINs are those of records identified as the tip name or COL's accepted
     name; counted per BIN;
   - ITS trees: species hypotheses under the species in GBIF's copy of the
     UNITE checklist (61a5f178-b5fb-4484-b6d8-9b129739e59d).

   With ``--bcdm``, BINs come instead from a BOLD data package (BCDM TSV or
   Parquet, COI-5P records), the same source the pipeline reads. This is the
   proper source: GBIF's iBOL dataset is a subset of BOLD's public records, so
   rates from it are lower bounds.

A tip counts as mapped if it reaches at least one BIN or SH. Several BINs for
one species are kept and counted; how to use them (largest BIN, all BINs) is a
decision for the scoring (#132), not for this table.
"""
from __future__ import annotations

import csv
import json
import re
import sys
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path[:0] = ['src', str(Path(__file__).resolve().parent)]
import dendropy  # noqa: E402
from scoring_inventory import read as read_table, sha256  # noqa: E402

from timegraft.col import ChecklistBank, resolve_name  # noqa: E402
from timegraft.webapi import ApiError, JsonCache, request_json  # noqa: E402

COL_RELEASE = 316691  # COL26.10 XR, as in config/config.yaml
IBOL = '040c5662-da76-4782-a48e-cdea1892d14c'
UNITE = '61a5f178-b5fb-4484-b6d8-9b129739e59d'
GBIF = 'https://api.gbif.org/v1'
VOUCHER = re.compile(r'^([A-Z]{2,4}\d+|gca|SR[RS]\d+|LA\d+|bm\d+|\d+|[a-z]{1,2}\d{3})$', re.I)
OPEN_NAME = re.compile(r'^sp\d*$|^cf$|^aff$', re.I)


def _cap(s):
    return s[:1].upper() + s[1:].lower()


def binomial(tokens):
    """(name, rank) from label tokens, voucher tokens already removed."""
    if not tokens:
        return '', ''
    genus = _cap(tokens[0])
    if len(tokens) == 1 or OPEN_NAME.match(tokens[1]):
        return genus, 'genus'
    return f'{genus} {tokens[1].lower()}', 'species'


def generic(label):
    """'CBX0151_manticora_tuberculata', 'Gobius_niger_LA123', 'alestes_dentex_236882'."""
    tokens = [t for t in label.split('_') if t and not VOUCHER.match(t)]
    return binomial(tokens)


LATHROBIUM_PREFIX = {'l': 'Lathrobium'}


def lathrobium(label):
    """'l_geminum_d221_0' (phased allele suffix _0, specimen code d221)."""
    tokens = label.split('_')
    if tokens and tokens[-1] == '0':
        tokens = tokens[:-1]
    tokens = [t for t in tokens if not VOUCHER.match(t)]
    if tokens and tokens[0] in LATHROBIUM_PREFIX:
        rest = tokens[1:]
        if not rest or OPEN_NAME.match(rest[0]):
            return 'Lathrobium', 'genus'
        if not re.fullmatch(r'[a-z]+', rest[0]) or len(rest[0]) <= 3:
            return '', 'unparsed'  # e.g. l_mbe_sibiricum: abbreviation not explained in the deposit
        return f'Lathrobium {rest[0]}', 'species'
    if tokens and len(tokens[0]) <= 4 and len(tokens) > 1:
        return '', 'unparsed'  # e.g. synl_, o_: abbreviated genera not explained in the deposit
    return binomial(tokens)


def respelled(parse, fixes):
    """parse(), after correcting misspelt tip labels (label -> label), as listed in the tree's SOURCE.md."""
    def run(label):
        return parse(fixes.get(label, label))
    return run


def neogastropod(label):
    """'IM-2019-38703_Capulidae_Capulus_danieli': voucher with batch digit, family, genus, epithet (cand56)."""
    parts = label.split('_')
    return strict('_'.join(parts[2:])) if len(parts) > 2 else ('', 'unparsed')


CAND36_FIXES = {  # misspellings in the deposited tip labels (#179)
    'Alicia_sansibaransis': 'Alicia_sansibarensis', 'Sagartia_troglodites': 'Sagartia_troglodytes',
    'Porites_divaracata': 'Porites_divaricata', 'Siderastrea_siderans': 'Siderastrea_siderea',
    'Agaricia_lamarki': 'Agaricia_lamarcki', 'Meandrina_menadrites': 'Meandrina_meandrites',
    'Pocillipora_damicornis': 'Pocillopora_damicornis', 'Discosoma_santahelenae': 'Discosoma_sanctaehelenae',
    'Cerianthemorphe_brasiliensis': 'Ceriantheomorphe_brasiliensis',
    'Telestula_n._sp.': 'Telestula_sp.', 'Anthomastinae_n._sp.': 'Anthomastinae_sp.',  # undescribed
    'cf._Thecopsammia_sp.': 'Thecopsammia_sp.',
}


def strict(label):
    """generic(), but undescribed taxa stay at genus: an epithet that is not plain lower-case letters
    ('Pseliastis_PhebaliumAusWA') or a placeholder genus ('genus13_MelaleucaAusSA') is not a species.
    Subspecies joined with a dot ('vivipara.capensis') keep the species part."""
    tokens = [t for t in label.split('_') if t and not VOUCHER.match(t)]
    if not tokens or re.match(r'(?i)genus\d', tokens[0]) or re.search(r'[A-Z]', tokens[0][1:]):
        return '', 'unparsed'  # placeholder genera and sample codes ('INSfrgTBBRAAPEI')
    if len(tokens) > 1:
        tokens[1] = tokens[1].split('.')[0]
        if re.fullmatch(r'[a-z][A-Za-z]*', tokens[1]):
            tokens[1] = tokens[1].lower()  # stray capitals: 'substrangulATA'
        elif not OPEN_NAME.match(tokens[1]):
            return _cap(tokens[0]), 'genus'
    return binomial(tokens)


def after_family(label):
    """'OD81_Synlestidae_Synlestes_weyersii', 'Keroplatidae_Macrocera_sp_T_decont': the binomial
    follows the first token ending in -idae; labels without one are read by strict()."""
    tokens = label.split('_')
    for i, tok in enumerate(tokens):
        if tok.endswith('idae') and tok[:1].isupper():
            return strict('_'.join(tokens[i + 1:i + 3]))
    return strict(label)


def cicada(label):
    """'I7059_Cicadidae_Cicadettinae_Lamotialnini_Tryella_willsi_Australia': voucher, family,
    subfamily, tribe, genus, epithet, country."""
    tokens = label.split('_')
    if len(tokens) < 6:
        return strict(label)
    return strict(f'{tokens[-3]}_{tokens[-2]}')


def table(path, key_col, name_col, pad=None):
    rows = {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            parts = [p.strip() for p in line.rstrip('\r\n').split('\t')]
            if len(parts) < 2 or parts[key_col].lower() in ('annotation', 'rename'):
                continue
            key, name = parts[key_col], parts[name_col]
            if pad:
                key = pad(key)
            rows[key] = name.replace('_', ' ')
    return rows


TREES_DIR = Path('.')


def coded(path, key_col, name_col, pad=None):
    """Parser for trees whose tips are codes, with a table in the tree's folder (relative to TREES_DIR)."""
    codes = {}

    def parse(label):
        if not codes:
            codes.update(table(TREES_DIR / path, key_col, name_col, pad))
        name = codes.get(label)
        if not name:
            return '', 'unparsed'
        return binomial(name.split())
    return parse


def joined(key_tree, key_schema='nexus-utree'):
    """Tips that run genus and epithet together ('Byturusochraceus'), keyed by a second tree of the
    same study whose tips keep the epithet apart ('Cle_Byt_ochraceus'): the epithet is the last token,
    the genus the rest of the joined label."""
    key = {}

    def parse(label):
        if not key:
            for k in tips(TREES_DIR / key_tree, key_schema):
                parts = k.split('_')
                if len(parts) < 3:
                    continue
                key.setdefault(parts[-1].lower().rstrip('.'), []).append(parts[1].lower())
        base = label.rstrip('.')
        low = base.lower()
        if low.endswith('sp'):
            return _cap(base[:-2]), 'genus'
        for ep in sorted(key, key=len, reverse=True):
            if low.endswith(ep) and len(low) > len(ep):
                genus = label[:len(label) - len(ep)]
                if any(genus.lower().startswith(a) for a in key[ep]):
                    return f'{_cap(genus)} {ep}', 'species'
        return '', 'unparsed'
    return parse


def vespid_pad(code):
    m = re.fullmatch(r'G(\d+)', code)
    return f'G{int(m.group(1)):02d}' if m else code


CARABID_OUTGROUPS = {'Bembidion', 'Brachinus', 'Calosoma', 'Carabus', 'Chlaenius', 'Clinidium', 'Elaphrus',
                      'Lionepha', 'Nebria', 'Omoglymmius', 'Pasimachus', 'Pterostichus', 'Trachypachus'}
EPEOLINI = {'Triepeolus', 'Epeolus', 'Doeringiella', 'Pseudepeolus', 'Rhinepeolus', 'Rhogepeolus', 'Thalestria'}
FUNGAL_PHYLA = {'Ascomycota', 'Basidiomycota', 'Mucoromycota', 'Glomeromycota', 'Mortierellomycota',
                'Zoopagomycota', 'Kickxellomycota', 'Entomophthoromycota', 'Basidiobolomycota',
                'Calcarisporiellomycota', 'Chytridiomycota', 'Monoblepharomycota', 'Neocallimastigomycota',
                'Blastocladiomycota', 'Olpidiomycota', 'Sanchytriomycota', 'Rozellomycota', 'Cryptomycota',
                'Microsporidia', 'Aphelidiomycota'}


NERIOIDEA = {'Micropezidae', 'Neriidae', 'Cypselosomatidae', 'Pseudopomyzidae'}
BIBIONOMORPHA = {'Bibionidae', 'Sciaridae', 'Mycetophilidae', 'Keroplatidae', 'Bolitophilidae', 'Diadocidiidae',
                 'Ditomyiidae', 'Lygistorrhinidae', 'Rangomaramidae', 'Cecidomyiidae', 'Hesperinidae', 'Pachyneuridae',
                 'Anisopodidae', 'Scatopsidae', 'Canthyloscelidae', 'Perissommatidae'}
PARANEOPTERA = {'Hemiptera', 'Thysanoptera', 'Psocodea', 'Psocoptera', 'Phthiraptera'}


def _genus(row):
    return (row['name'] or '').split(' ')[0]


# Ingroup per tree: a test on a row, or ('clade', test) for the smallest clade holding every row that passes.
INGROUP = {
    'cand02': lambda r: _genus(r) not in CARABID_OUTGROUPS,
    'cand03': lambda r: r['tip'].startswith('l_'),
    'cand08': lambda r: _genus(r) in EPEOLINI,
    'cand10': lambda r: r['col_family'] not in ('Apidae', 'Andrenidae', 'Megachilidae'),
    'cand16': lambda r: r['col_order'] not in ('Beryciformes', 'Holocentriformes'),
    'cand17': lambda r: _genus(r) != 'Hepsetus',
    'cand21': ('clade', lambda r: r['col_phylum'] in FUNGAL_PHYLA),
    'cand29': lambda r: '_Cicadidae_' in r['tip'],
    'cand30': ('clade', lambda r: r['col_order'] in PARANEOPTERA),
    'cand31': ('clade', lambda r: r['col_family'] == 'Atyidae'),
    'cand33': ('clade', lambda r: r['col_order'] == 'Odonata'),
    'cand35': ('clade', lambda r: r['col_order'] in ('Crassiclitellata', 'Opisthopora')),
    'cand37': ('clade', lambda r: r['col_class'] == 'Ophiuroidea'),
    'cand39': ('clade', lambda r: r['col_order'] == 'Scorpiones'),
    'cand40': ('clade', lambda r: r['col_order'] == 'Orthoptera'),
    'cand41': ('clade', lambda r: r['col_order'] in ('Phasmida', 'Phasmatodea')),
    'cand42': ('clade', lambda r: r['col_order'] == 'Mantodea'),
    'cand43': ('clade', lambda r: r['col_family'] in NERIOIDEA),
    'cand44': ('clade', lambda r: r['col_family'] in BIBIONOMORPHA),
    'cand45': ('clade', lambda r: r['col_family'] == 'Sphingidae'),
    # not the clade rule: Plesiozela is sister to the other Heliozelidae, so their smallest clade takes in the
    # Adelidae and Incurvaria outgroups; the study's seven outgroup tips (six genera) are listed instead
    'cand46': lambda r: r['tip'].split('_')[0] not in {'Andesiana', 'Tegeticula', 'Incurvaria', 'Nemophora',
                                                       'Ceromitia', 'Nematopogon'},
    'cand48': ('clade', lambda r: r['col_family'] == 'Lucanidae'),
    'cand50': ('clade', lambda r: r['col_family'] == 'Agamidae'),
    'cand52': ('clade', lambda r: r['col_phylum'] in FUNGAL_PHYLA),
    'cand53': ('clade', lambda r: r['col_class'] == 'Agaricomycetes'),
    'cand36': ('clade', lambda r: r['col_class'] in ('Anthozoa', 'Octocorallia', 'Hexacorallia')),
    'cand56': ('clade', lambda r: r['col_order'] == 'Neogastropoda'),
}


TREES = {
    'cand02': dict(tree='cand02/Manticorini_time_tree.tre', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'order': 'Coleoptera', 'class': 'Insecta'}, parse=generic),
    'cand03': dict(tree='cand03/lathrobium_dated_r1.nwk', schema='newick', marker='COI', kingdom='Animalia',
                   context={'family': 'Staphylinidae', 'order': 'Coleoptera'}, parse=lathrobium),
    'cand08': dict(tree='cand08/BEAST_2_tree_for_BioGeoBEARS.newick', schema='newick', marker='COI',
                   kingdom='Animalia', context={'family': 'Apidae', 'order': 'Hymenoptera'}, parse=generic),
    'cand10': dict(tree='cand10/Figtree_run1.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'order': 'Hymenoptera', 'class': 'Insecta'},
                   parse=coded('cand10/species_names_USCOs.txt', 0, 1, vespid_pad)),
    'cand16': dict(tree='cand16/Gobiiformes270UCE10combined.con', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'order': 'Gobiiformes'}, parse=generic),
    'cand17': dict(tree='cand17/alestidae-MCC.tre', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'order': 'Characiformes'}, parse=generic),
    'cand21': dict(tree='cand21/default.timetree.tree.combined', schema='nexus', marker='ITS', kingdom='Fungi',
                   context={}, parse=coded('cand21/short_toFull_speciesNames.tsv', 1, 0)),
    # repository scan (2 December 2026)
    'cand29': dict(tree=[f'cand29/{s}.tree' for s in ('backbone_div_fbd', 'cicadettinae', 'other_cicadinae',
                                                      'tacuini', 'tettigomyiinae', 'tibicininae')],
                   schema='nexus', marker='COI', kingdom='Animalia',
                   context={'family': 'Cicadidae', 'order': 'Hemiptera'}, parse=cicada),
    'cand30': dict(tree='cand30/Acer_FigTree_Long.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'class': 'Insecta'}, parse=strict),
    'cand31': dict(tree='cand31/BI_reduced90.tre', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'order': 'Decapoda'}, parse=strict),
    'cand33': dict(tree='cand33/FigTree_DivergenceTimes.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'class': 'Insecta'}, parse=after_family),
    'cand35': dict(tree='cand35/75-noHap-allsites-chain1.chronogram.tre', schema='newick', marker='COI',
                   kingdom='Animalia', context={'class': 'Clitellata'}, parse=strict),
    'cand37': dict(tree='cand37/Ophiojura_79taxa_BEAST_MCCtree.tre', schema='nexus', marker='COI',
                   kingdom='Animalia', context={'class': 'Ophiuroidea'}, parse=strict),
    # tips abbreviate the names ('Sboyerae'); key from the article's Table S1 (Dryad version 2), see SOURCE.md
    'cand39': dict(tree='cand39/mcmc_correlated.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'class': 'Arachnida'}, parse=coded('cand39/tip_key.tsv', 0, 1)),
    # 51 of 60 tips are 1KITE library identifiers; key from the article's Supplementary Data 1, see SOURCE.md
    'cand40': dict(tree='cand40/FigTree_C80_run1.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'class': 'Insecta'}, parse=coded('cand40/tip_key.tsv', 0, 1)),
    'cand41': dict(tree='cand41/Phas_beast.61.all.me.reduced.tre', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'class': 'Insecta'}, parse=strict),
    'cand42': dict(tree='cand42/dating_analyses_1.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'class': 'Insecta'}, parse=strict),
    'cand43': dict(tree='cand43/NER_TIME_output.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'order': 'Diptera'}, parse=strict),
    'cand44': dict(tree='cand44/FigTree_AA_BSS1.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'order': 'Diptera'}, parse=after_family),
    'cand45': dict(tree='cand45/mcmctree_dated_tree_tips_renamed.tre', schema='nexus-utree', marker='COI',
                   kingdom='Animalia', context={'order': 'Lepidoptera'}, parse=strict),
    'cand46': dict(tree='cand46/mcmctree_nt123_125M.nex', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'order': 'Lepidoptera'}, parse=strict),
    'cand47': dict(tree='cand47/UCE-50-best-CP_MCC_tree.tre', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'family': 'Formicidae'}, parse=strict),
    'cand48': dict(tree='cand48/FigTree.skewnormal.01.tre', schema='nexus-utree', marker='COI', kingdom='Animalia',
                   context={'order': 'Coleoptera'}, parse=strict),
    'cand49': dict(tree='cand49/Cucujiformia_134tips_dated_tree_Ma.nwk', schema='newick', marker='COI',
                   kingdom='Animalia', context={'order': 'Coleoptera'}, parse=joined('cand49/FigTree_run1.tre')),
    'cand50': dict(tree='cand50/50RELEC_50UCE_BEAST2_50mil_10burn.tre', schema='nexus', marker='COI',
                   kingdom='Animalia', context={'order': 'Squamata'}, parse=strict),
    'cand52': dict(tree='cand52/Lutzoni_fungi_timetree.nex', schema='nexus', marker='ITS', kingdom='Fungi',
                   context={}, parse=strict),
    # the genome-scale chronogram, the tree to score: JGI genome codes ('Copmar1'), key from the article's
    # Supplementary Table 1 and Methods, see SOURCE.md
    'cand53': dict(tree='cand53/Genome_MolClock_mcmctree_FigTree.tre', schema='nexus-utree', marker='ITS',
                   kingdom='Fungi', context={'class': 'Agaricomycetes'}, parse=coded('cand53/tip_key.tsv', 0, 1)),
    # dated tree found through the article's own supplement (#179, 4 December 2026)
    'cand36': dict(tree='cand36/MCC.withlabs.final.nex', schema='nexus', marker='COI', kingdom='Animalia',
                   context={'phylum': 'Cnidaria'}, parse=respelled(strict, CAND36_FIXES)),
    # third-phylum search (#179, 4 December 2026): the 900-locus chronogram, the one the article reports first
    'cand56': dict(tree='cand56/SData6.5_Final_Neo900_mcmctree_dated.tre', schema='nexus-utree', marker='COI',
                   kingdom='Animalia', context={'order': 'Neogastropoda', 'class': 'Gastropoda'}, parse=neogastropod),
}

COLUMNS = ('tip', 'name', 'name_rank', 'col_id', 'col_name', 'col_status', 'col_match_type', 'col_confidence',
           'col_family', 'col_order', 'col_class', 'col_phylum', 'query_name', 'gbif_key', 'units', 'n_units',
           'n_records', 'mapped', 'ingroup')


def read_tree(path, schema):
    """A dendropy tree; MCMCTree's 'UTREE 1 =' files with '[&95%...]' annotations are read as bare newick."""
    text = Path(path).read_text(errors='replace')
    if schema == 'nexus-utree':
        clean = re.sub(r'\[[^\]]*\]', '', text)
        m = re.search(r'\(.*\)\s*(?::\s*[0-9.eE+-]+)?\s*;', clean, re.S)
        return dendropy.Tree.get(data=m.group(0), schema='newick', preserve_underscores=True)
    return dendropy.Tree.get(data=text, schema=schema, preserve_underscores=True)


def tips(path, schema):
    """Tip labels of one tree, or of several (a list of paths), in order and without repeats."""
    paths = path if isinstance(path, list) else [path]
    seen = {}
    for p in paths:
        for leaf in read_tree(p, schema).leaf_nodes():
            seen.setdefault(leaf.taxon.label, None)
    return list(seen)


class Gbif:
    def __init__(self, cache: JsonCache):
        self.cache = cache

    def get(self, path, params):
        url = f'{GBIF}{path}?{urllib.parse.urlencode(params)}'
        key = 'gbif:' + url
        if key not in self.cache:
            try:
                self.cache.set(key, request_json(url))
            except ApiError as err:
                if err.status >= 500:
                    raise
                self.cache.set(key, None)
        return self.cache.get(key)

    def species_key(self, name, kingdom):
        r = self.get('/species/match', {'name': name, 'kingdom': kingdom, 'rank': 'SPECIES', 'strict': 'true'}) or {}
        if r.get('matchType') == 'EXACT' and r.get('rank') == 'SPECIES':
            return r.get('acceptedUsageKey') or r.get('usageKey')
        return None

    def genus_key(self, genus, kingdom):
        r = self.get('/species/match', {'name': genus, 'kingdom': kingdom, 'rank': 'GENUS', 'strict': 'true'}) or {}
        if r.get('matchType') == 'EXACT' and r.get('rank') == 'GENUS':
            return r.get('acceptedUsageKey') or r.get('usageKey')
        return None

    def genus_records(self, key, cap=30000):
        """(identification, BIN) pairs of all iBOL records under a GBIF genus key, cached compactly."""
        ckey = f'ibol-genus:{key}'
        if ckey in self.cache:
            return self.cache.get(ckey)
        pairs, offset = [], 0
        while offset < cap:
            url = f'{GBIF}/occurrence/search?' + urllib.parse.urlencode(
                {'datasetKey': IBOL, 'taxonKey': key, 'limit': 300, 'offset': offset})
            page = request_json(url)
            for r in page.get('results') or []:
                m = re.search(r'bold:([a-z]{3}\d{4})', r.get('taxonConceptID') or '', re.I)
                ident = ' '.join((r.get('verbatimIdentification') or '').split()[:2])
                if m and ident:
                    pairs.append([ident, f'BOLD:{m.group(1).upper()}'])
            offset += 300
            if page.get('endOfRecords') or not page.get('results'):
                break
        self.cache.set(ckey, pairs)
        return pairs

    def bins(self, names, kingdom):
        """BINs, with record counts, of records identified as any of ``names``."""
        from collections import Counter
        counts, keys = Counter(), []
        for genus in sorted({n.split()[0] for n in names}):
            key = self.genus_key(genus, kingdom)
            if not key:
                continue
            keys.append(str(key))
            for ident, b in self.genus_records(key):
                if ident in names:
                    counts[b] += 1
        return sorted(counts.items(), key=lambda x: (-x[1], x[0])), keys

    def shs(self, name):
        r = self.get('/species/search', {'datasetKey': UNITE, 'q': name, 'rank': 'SPECIES', 'limit': 20}) or {}
        out = set()
        for u in r.get('results') or []:
            if (u.get('canonicalName') or u.get('species')) != name or u.get('rank') != 'SPECIES':
                continue
            kids = self.get(f'/species/{u["key"]}/children', {'limit': 1000}) or {}
            out.update(k['scientificName'] for k in kids.get('results') or [] if
                       re.match(r'SH\d+\.\d+FU', k.get('scientificName') or ''))
        return sorted(out)


class BcdmBins:
    """BINs per identification from a BOLD data package, read once for the names needed."""

    def __init__(self, path):
        self.path = Path(path)
        self.index = None

    def load(self, wanted):
        from collections import Counter, defaultdict
        index = defaultdict(Counter)
        if self.path.suffix == '.parquet':
            import duckdb
            con = duckdb.connect()
            con.execute('CREATE TEMP TABLE wanted(name VARCHAR)')
            con.executemany('INSERT INTO wanted VALUES (?)', [[n] for n in sorted(wanted)])
            rows = con.execute(
                'SELECT species, bin_uri, count(*) FROM read_parquet(?) '
                "WHERE marker_code = 'COI-5P' AND bin_uri IS NOT NULL AND species IN (SELECT name FROM wanted) "
                'GROUP BY species, bin_uri', [str(self.path)]).fetchall()
            for sp, b, n in rows:
                index[sp][b] += n
        else:
            csv.field_size_limit(1 << 30)
            with open(self.path, newline='', encoding='utf-8', errors='replace') as fh:
                reader = csv.DictReader(fh, delimiter='\t')
                lower = {c.lower(): c for c in reader.fieldnames}
                sp_c, bin_c = lower['species'], lower.get('bin_uri') or lower['bin']
                mk_c = lower.get('marker_code') or lower.get('markercode')
                for r in reader:
                    sp = (r.get(sp_c) or '').strip()
                    if sp in wanted and (not mk_c or r.get(mk_c) == 'COI-5P'):
                        b = (r.get(bin_c) or '').strip()
                        if b and b.lower() not in ('none', 'na'):
                            index[sp][b] += 1
        self.index = index

    def bins(self, names, kingdom):
        from collections import Counter
        counts = Counter()
        for n in names:
            counts.update(self.index.get(n, {}))
        return sorted(counts.items(), key=lambda x: (-x[1], x[0])), ['bcdm']


def _paths(base, spec):
    t = spec['tree']
    return [base / 'trees' / x for x in t] if isinstance(t, list) else base / 'trees' / t


def species_part(name):
    """Genus and epithet of a scientific name; a subgenus in brackets is neither."""
    return ' '.join(re.sub(r'\([^)]*\)', ' ', name).split()[:2])


def query_name(clb, name, col):
    """The name to look a tip up by besides its own: that of its species in COL, or of the accepted species if COL has
    the name as a synonym."""
    if not col['col_id']:
        return species_part(name)
    query = col['col_name']
    if col['col_status'] not in ('accepted', 'provisionally accepted') and col['col_accepted_id']:
        acc = clb._get(f'col:{clb.key}:usage:{col["col_accepted_id"]}',
                       f'/dataset/{clb.key}/nameusage/{col["col_accepted_id"]}', default={}) or {}
        query = (acc.get('name') or {}).get('scientificName') or name
    return species_part(query)


def map_tree(cid, spec, base, clb, gbif, bins_source):
    labels = tips(_paths(base, spec), spec['schema'])
    spec['parse'](labels[0])  # load any code table before the threads start

    def resolve(label):
        row = dict.fromkeys(COLUMNS, '')
        row['tip'] = label
        name, rank = spec['parse'](label)
        row['name'], row['name_rank'] = name, rank
        if rank != 'species':
            row['mapped'] = 'no'
            return row
        col = resolve_name(clb, name, 'species', dict(spec['context']), spec['kingdom'], ott=False)
        row.update(col_id=col['col_id'], col_name=col['col_name'], col_status=col['col_status'],
                   col_match_type=col['col_match_type'], col_confidence=col['col_confidence'],
                   col_family=col['col_family'], col_order=col['col_order'], col_class=col['col_class'],
                   col_phylum=col['col_phylum'])
        row['query_name'] = query_name(clb, name, col)
        return row

    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(resolve, labels))
    if spec['marker'] == 'COI' and isinstance(bins_source, BcdmBins) and bins_source.index is None:
        raise RuntimeError('BcdmBins must be loaded before mapping')

    def units(row):
        if row['name_rank'] != 'species':
            return row
        if spec['marker'] == 'COI':
            found, keys = bins_source.bins({row['query_name'], row['name']}, spec['kingdom'])
            row['gbif_key'] = ';'.join(keys)
            row['units'] = ';'.join(f'{b}({n})' for b, n in found)
            row['n_units'] = len(found)
            row['n_records'] = sum(n for _, n in found)
        else:
            found = gbif.shs(row['query_name'])
            row['units'] = ';'.join(found)
            row['n_units'] = len(found)
        row['mapped'] = 'yes' if found else 'no'
        return row

    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(units, rows))
    rule = INGROUP.get(cid, lambda r: True)
    if isinstance(rule, tuple):
        clade = set()
        paths = _paths(base, spec)
        for p in (paths if isinstance(paths, list) else [paths]):
            tree = read_tree(p, spec['schema'])
            present = {lf.taxon.label for lf in tree.leaf_nodes()}
            core = [r['tip'] for r in rows if rule[1](r) and r['tip'] in present]
            if len(core) > 1:
                clade |= {lf.taxon.label for lf in tree.mrca(taxon_labels=core).leaf_iter()}
            else:
                clade |= set(core)
        for r in rows:
            r['ingroup'] = 'yes' if r['tip'] in clade else 'no'
    else:
        for r in rows:
            r['ingroup'] = 'yes' if rule(r) else 'no'
    return rows


def write_whole(path, fields, rows):
    """A table that is there whole or not at all: an interrupted run leaves the old file."""
    part = path.with_suffix('.part')
    with open(part, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    part.replace(path)


def write_mapping(out, rows, about):
    """Write a mapping and then its row ``about`` in ``summary.tsv``, with the checksum of the mapping: after an
    interruption between the two, the checksum shows that the row is of an earlier mapping."""
    path = out / f"{about['id']}.tsv"
    write_whole(path, COLUMNS, rows)
    summary = out / 'summary.tsv'
    old = {r['id']: r for r in read_table(summary)} if summary.exists() else {}
    old[about['id']] = {**about, 'mapping_sha256': sha256(path)}
    write_whole(summary, [*about, 'mapping_sha256'], [old[k] for k in sorted(old)])


def main():
    global TREES_DIR
    base = Path(sys.argv[1])
    TREES_DIR = base / 'trees'
    cache = JsonCache(sys.argv[2])
    only = set(sys.argv[sys.argv.index('--only') + 1].split(',')) if '--only' in sys.argv else None
    bcdm = sys.argv[sys.argv.index('--bcdm') + 1] if '--bcdm' in sys.argv else None
    clb = ChecklistBank(COL_RELEASE, cache)
    gbif = Gbif(cache)
    out = base / 'mappings'
    out.mkdir(exist_ok=True)
    chosen = {cid: spec for cid, spec in TREES.items() if not only or cid in only}
    if bcdm:
        # names are only known after the COL step, so resolve first, then read the package once
        source = BcdmBins(bcdm)
        wanted = set()
        for cid, spec in chosen.items():
            if spec['marker'] != 'COI':
                continue
            for label in tips(_paths(base, spec), spec['schema']):
                name, rank = spec['parse'](label)
                if rank == 'species':
                    wanted.add(name)
                    col = resolve_name(clb, name, 'species', dict(spec['context']), spec['kingdom'], ott=False)
                    wanted.add(query_name(clb, name, col))
        cache.save()
        source.load(wanted)
        digest = sha256(Path(bcdm))
        label = f'BOLD data package {Path(bcdm).name}'
    else:
        source, digest = gbif, ''
        label = 'GBIF iBOL dataset (subset of BOLD public records; lower bound)'
    for cid, spec in chosen.items():
        rows = map_tree(cid, spec, base, clb, gbif, source)
        cache.save()
        n = len(rows)
        sp = sum(r['name_rank'] == 'species' for r in rows)
        col = sum(bool(r['col_id']) for r in rows)
        mapped = sum(r['mapped'] == 'yes' for r in rows)
        single = sum(r['n_units'] == 1 for r in rows)
        ing = [r for r in rows if r['ingroup'] == 'yes']
        ing_mapped = sum(r['mapped'] == 'yes' for r in ing)
        write_mapping(out, rows, dict(
            id=cid, marker=spec['marker'], tips=n, species_tips=sp, col_resolved=col,
            mapped=mapped, single_unit=single, mapping_rate=f'{mapped / n:.2f}',
            ingroup_tips=len(ing), ingroup_mapped=ing_mapped,
            ingroup_rate=f'{ing_mapped / len(ing):.2f}' if ing else '',
            col_release=clb.key,
            unit_source=label if spec['marker'] == 'COI' else 'GBIF UNITE checklist (UNITE 10 SHs)',
            unit_source_sha256=digest if spec['marker'] == 'COI' else ''))
        print(f'{cid}: {n} tips, {sp} named to species, {col} in COL XR, {mapped} with a '
              f'{"BIN" if spec["marker"] == "COI" else "SH"} ({single} with exactly one)', flush=True)


if __name__ == '__main__':
    main()
