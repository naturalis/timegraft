"""Screen harvested deposits: dating evidence, duplicates, known candidates.

Usage: python3 -I screen.py deposits.jsonl candidates.tsv OUT.tsv

Writes a candidates-like TSV (id, doi, title, first_author, year, published,
plus screening flags) for check_fresh.py.
"""
import csv
import json
import re
import sys

DATING = re.compile(r'divergence[- ]time|time[- ]calibrat|time[- ]tree|timetree|chronogram|'
                    r'molecular clock|relaxed clock|\bbeast\b|mcmctree|treepl|reltime|'
                    r'fossil[- ]calibrat|fossili[sz]ed birth|dated (phylogen|tree)|'
                    r'divergence (date|dating|estimate)|crown age|stem age|\bmya\b|million years',
                    re.I)
GENOMIC = re.compile(r'phylogenom|transcriptom|\buce\b|ultraconserved|anchored|\bahe\b|'
                     r'exon capture|target capture|target enrichment|busco|single[- ]copy|'
                     r'orthol|whole[- ]genome|genome[- ]scale|rad[- ]?seq|ddrad|hundreds of loci|'
                     r'nuclear (genes|loci|markers)|multi[- ]?locus', re.I)
COI = re.compile(r'\bcoi\b|\bcox1\b|\bco1\b|cytochrome c oxidase|mitochondrial|mitogenom|'
                 r'\bmtdna\b|barcod', re.I)
ITS = re.compile(r'\bits\b|\bits1\b|\bits2\b|internal transcribed spacer|nrdna|\brdna\b', re.I)


def clean_title(t):
    t = re.sub(r'<[^>]+>', '', t or '')
    t = re.sub(r'^\s*(data|dataset|supplementary (data|material)|data and code|code and data)'
               r'( for| from)?\s*[:\-]?\s*', '', t, flags=re.I)
    return re.sub(r'\s+', ' ', t).strip().strip('"')


def norm_doi(d):
    d = (d or '').strip().lower()
    return re.sub(r'^(https?://(dx\.)?doi\.org/|doi:)', '', d)


def main():
    deps = [json.loads(l) for l in open(sys.argv[1])]
    known = {norm_doi(r['doi']) for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
    known_titles = {re.sub(r'\W', '', r['title'].lower())[:60]
                    for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
    out, seen = [], {}
    for d in deps:
        text = ' '.join([d['title'], ' '.join(d.get('keywords') or []), d.get('abstract', ''),
                         d.get('methods', '')])
        if not DATING.search(text):
            continue
        art = norm_doi(d['article'][0]) if d.get('article') else ''
        if art.startswith('10.5061/') or art.startswith('10.5281/'):
            art = ''  # a link to another deposit, not an article
        title = clean_title(d['title'])
        tkey = re.sub(r'\W', '', title.lower())[:60]
        if (art and art in known) or tkey in known_titles:  # known holds '' for candidates without a DOI
            continue
        key = art or tkey
        if key in seen:
            seen[key]['repos'].add(f"{d['repo']}:{d['id']}")
            continue
        r = {'key': key, 'doi': art, 'title': title,
             'first_author': (d.get('authors') or [''])[0], 'year': (d.get('date') or '')[:4],
             'published': d.get('date') or '', 'repos': {f"{d['repo']}:{d['id']}"},
             'genomic': bool(GENOMIC.search(text)), 'coi_mention': bool(COI.search(text)),
             'its_mention': bool(ITS.search(text)), 'size': d.get('size') or '',
             'queries': ';'.join(sorted(set(q.split('|')[0] for q in d.get('queries', []))))}
        seen[key] = r
        out.append(r)
    with open(sys.argv[3], 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['id', 'doi', 'title', 'first_author', 'year', 'published', 'deposits',
                    'genomic', 'coi_mention', 'its_mention', 'size', 'groups'])
        for i, r in enumerate(out, 1):
            w.writerow([f'scan{i:04d}', r['doi'], r['title'], r['first_author'], r['year'],
                        r['published'], ' '.join(sorted(r['repos'])), int(r['genomic']),
                        int(r['coi_mention']), int(r['its_mention']), r['size'], r['queries']])
    print(len(deps), 'deposits,', len(out), 'after screening', file=sys.stderr)


if __name__ == '__main__':
    main()
