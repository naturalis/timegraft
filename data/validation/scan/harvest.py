"""Harvest repository deposits that may hold dated trees.

Usage: python3 -I harvest.py OUT.jsonl CACHE.json

Queries Dryad, Zenodo and figshare with group x dating-term queries and writes
one JSON line per deposit: repo, deposit id, title, date, article DOI (when
the deposit links one), query hits.
"""
import json
import sys
import time
import urllib.parse
import urllib.request

GROUPS = [
    # COI gaps and thin groups
    'Hemiptera', 'Heteroptera', 'Auchenorrhyncha', 'Sternorrhyncha', 'Aphididae', 'Cicadidae',
    'Psyllidae', 'Coccoidea', 'Crustacea', 'Decapoda', 'Amphipoda', 'Isopoda', 'Copepoda',
    'Ostracoda', 'Branchiopoda', 'Trichoptera', 'Ephemeroptera', 'Odonata', 'Plecoptera',
    'Orthoptera', 'Blattodea', 'Mantodea', 'Phasmatodea', 'Neuroptera', 'Psocodea',
    'Thysanoptera', 'Collembola', 'Myriapoda', 'Diplopoda', 'Chilopoda', 'Opiliones',
    'Acari', 'Pseudoscorpiones', 'Scorpiones', 'Annelida', 'Polychaeta', 'Clitellata',
    'Oligochaeta', 'Cnidaria', 'Anthozoa', 'Scleractinia', 'Octocorallia', 'Hydrozoa',
    'Bryozoa', 'Platyhelminthes', 'Nemertea', 'Porifera', 'Gastropoda', 'Bivalvia',
    'Cephalopoda', 'Echinodermata', 'Echinoidea', 'Asteroidea', 'Holothuroidea',
    'Ophiuroidea', 'Tunicata', 'Lepidoptera', 'Diptera', 'Hymenoptera', 'Coleoptera',
    'Amphibia', 'Squamata', 'Aves', 'Mammalia', 'Actinopterygii', 'Chondrichthyes',
    # fungi
    'Fungi', 'Ascomycota', 'Basidiomycota', 'Agaricales', 'Boletales', 'Russulales',
    'Polyporales', 'Hymenochaetales', 'Cantharellales', 'Lecanoromycetes', 'lichen',
    'Pezizomycotina', 'Dothideomycetes', 'Sordariomycetes', 'Eurotiomycetes',
    'Leotiomycetes', 'Glomeromycota', 'Mucoromycota', 'Cortinarius', 'Inocybe', 'Amanita',
    'Russula', 'Lactarius', 'Tricholoma', 'Mycena', 'Ganoderma', 'Cladonia', 'mushroom',
]
TERMS = ['divergence time', 'dated phylogeny', 'molecular clock', 'chronogram',
         'time-calibrated', 'fossil calibration', 'MCMCTree', 'BEAST divergence',
         'phylogenomics divergence', 'timetree']


class Cache:
    def __init__(self, path):
        self.path = path
        try:
            self.d = json.load(open(path))
        except FileNotFoundError:
            self.d = {}
        self.n = 0

    def get(self, key, fn):
        if key not in self.d:
            for attempt in range(4):
                try:
                    self.d[key] = fn()
                    break
                except Exception as e:  # network hiccups and rate limits
                    if attempt == 3:
                        print('failed', key, e, file=sys.stderr)
                        return None
                    time.sleep(5 * (attempt + 1))
            self.n += 1
            if self.n % 25 == 0:
                self.save()
        return self.d[key]

    def save(self):
        json.dump(self.d, open(self.path, 'w'))


def fetch(url, data=None, headers=None):
    req = urllib.request.Request(url, data=data, headers=headers or {})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def dryad(q):
    out = []
    for page in range(1, 4):
        u = 'https://datadryad.org/api/v2/search?' + urllib.parse.urlencode(
            {'q': q, 'per_page': 100, 'page': page})
        d = fetch(u)
        items = d.get('_embedded', {}).get('stash:datasets', [])
        for x in items:
            art = [r['identifier'] for r in x.get('relatedWorks', [])
                   if r.get('relationship') in ('primary_article', 'article')]
            pre = [r['identifier'] for r in x.get('relatedWorks', [])
                   if r.get('relationship') == 'preprint']
            out.append({'repo': 'dryad', 'id': x['identifier'], 'title': x.get('title', ''),
                        'date': x.get('publicationDate', ''), 'article': art[:1],
                        'preprint': pre[:1], 'keywords': x.get('keywords', []),
                        'size': x.get('storageSize'),
                        'authors': [a.get('lastName', '') for a in x.get('authors', [])][:3],
                        'abstract': (x.get('abstract') or '')[:3000],
                        'methods': (x.get('methods') or '')[:3000]})
        if len(items) < 100:
            break
        time.sleep(0.5)
    return out


def zenodo(q):
    hits = []
    for page in range(1, 2):  # anonymous requests are limited to 25 per page; deposits are rare
        u = 'https://zenodo.org/api/records?' + urllib.parse.urlencode(
            {'q': q, 'size': 25, 'page': page})
        h = fetch(u)['hits']['hits']
        hits += h
        if len(h) < 25:
            break
        time.sleep(0.5)
    out = []
    for x in hits:
        m = x.get('metadata', {})
        # Plazi treatments and figures swamp the results; keep deposits only
        if m.get('resource_type', {}).get('type') not in ('dataset', 'other', 'software'):
            continue
        art = [r['identifier'] for r in m.get('related_identifiers', [])
               if r.get('relation') in ('isSupplementTo', 'isCitedBy', 'isReferencedBy')
               and r.get('scheme') == 'doi']
        out.append({'repo': 'zenodo', 'id': x.get('doi') or str(x['id']), 'title': m.get('title', ''),
                    'date': m.get('publication_date', ''), 'article': art[:1], 'preprint': [],
                    'keywords': m.get('keywords', []), 'size': None,
                    'authors': [c.get('name', '').split(',')[0] for c in m.get('creators', [])][:3],
                    'abstract': (m.get('description') or '')[:3000], 'methods': ''})
    return out


def figshare(q):
    body = json.dumps({'search_for': q, 'page_size': 100}).encode()
    d = fetch('https://api.figshare.com/v2/articles/search', data=body,
              headers={'Content-Type': 'application/json'})
    return [{'repo': 'figshare', 'id': x.get('doi') or str(x['id']), 'title': x.get('title', ''),
             'date': (x.get('published_date') or '')[:10],
             'article': [x['resource_doi']] if x.get('resource_doi') else [], 'preprint': [],
             'keywords': [], 'size': None, 'authors': [], 'abstract': '', 'methods': ''}
            for x in d]


def main():
    from concurrent.futures import ThreadPoolExecutor
    import threading
    out, cache = sys.argv[1], Cache(sys.argv[2])
    lock = threading.Lock()
    jobs = []
    for g in GROUPS:
        for t in TERMS:
            jobs += [(g, t, 'dryad', dryad, f'{t} {g}'),
                     (g, t, 'zenodo', zenodo, f'"{t}" AND {g}'),
                     (g, t, 'figshare', figshare, f'{t} {g}')]
    done = [0]

    def run(job):
        g, t, name, fn, q = job
        key = f'{name}|{q}'
        if key in cache.d:
            return job, cache.d[key]
        res = None
        for attempt in range(4):
            try:
                res = fn(q)
                break
            except Exception as e:
                if attempt == 3:
                    print('failed', key, e, file=sys.stderr)
                time.sleep(5 * (attempt + 1))
        with lock:
            if res is not None:
                cache.d[key] = res
            done[0] += 1
            if done[0] % 100 == 0:
                cache.save()
                print(done[0], 'queries', file=sys.stderr, flush=True)
        return job, res or []

    seen = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        for (g, t, name, fn, q), res in ex.map(run, jobs):
            for r in res:
                k = (r['repo'], r['id'])
                if k not in seen:
                    seen[k] = dict(r, queries=[])
                seen[k]['queries'].append(f'{g}|{t}')
    cache.save()
    with open(out, 'w') as fh:
        for r in seen.values():
            fh.write(json.dumps(r) + '\n')
    print(len(seen), 'deposits from', len(jobs), 'queries', file=sys.stderr)


if __name__ == '__main__':
    main()
