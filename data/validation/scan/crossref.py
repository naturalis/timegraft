"""Replace deposit titles, authors and years with the article's, from Crossref.

Usage: python3 -I crossref.py IN.tsv OUT.tsv CACHE.json
"""
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

inp, out, cache_path = sys.argv[1:4]
try:
    cache = json.load(open(cache_path))
except FileNotFoundError:
    cache = {}
rows = list(csv.DictReader(open(inp), delimiter='\t'))
for i, r in enumerate(rows):
    d = r['doi']
    if not d:
        continue
    if d not in cache:
        u = 'https://api.crossref.org/works/' + urllib.parse.quote(d)
        req = urllib.request.Request(u, headers={'User-Agent': 'timegraft-validation-scan'})
        for a in range(3):
            try:
                with urllib.request.urlopen(req, timeout=30) as h:
                    m = json.load(h)['message']
                parts = ((m.get('published') or m.get('issued') or {}).get('date-parts') or [[None]])[0]
                cache[d] = {'title': (m.get('title') or [''])[0],
                            'author': ((m.get('author') or [{}])[0]).get('family', ''),
                            'date': '-'.join(f'{x:02d}' if j else str(x)
                                             for j, x in enumerate(parts) if x),
                            'type': m.get('type', ''),
                            'journal': (m.get('container-title') or [''])[0]}
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    cache[d] = None
                    break
                time.sleep(3 * (a + 1))
            except Exception:
                time.sleep(3 * (a + 1))
        time.sleep(0.3)
        if i % 25 == 0:
            json.dump(cache, open(cache_path, 'w'))
    m = cache.get(d)
    if m and m['title']:
        r['title'], r['first_author'] = m['title'], m['author'] or r['first_author']
        r['published'], r['year'] = m['date'], m['date'][:4]
        r['journal'] = m['journal']
json.dump(cache, open(cache_path, 'w'))
cols = list(rows[0].keys()) + (['journal'] if 'journal' not in rows[0] else [])
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n', restval='')
    w.writeheader()
    w.writerows(rows)
print(sum(1 for r in rows if r.get('journal')), 'of', len(rows), 'enriched', file=sys.stderr)
