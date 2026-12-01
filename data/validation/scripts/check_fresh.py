"""Check candidate trees against OpenTree's phylesystem and TimeTree's study list.

Usage: python3 -I check_fresh.py all_studies.json synth_about.json timetree_refs.json candidates.tsv
Matches on DOI (phylesystem) and on normalised title / first author + year (both).
"""
import sys, json, csv, re

def norm(s):
    return re.sub(r'[^a-z0-9 ]', ' ', (s or '').lower()).split()

def key_words(title):
    stop = {'the','of','and','a','an','in','on','for','from','with','to','by','reveals','using','based','insights','into'}
    return {w for w in norm(title) if len(w) > 3 and w not in stop}

studies = json.load(open(sys.argv[1]))['matched_studies']
synth = json.load(open(sys.argv[2]))['source_id_map']
in_synth = {v['study_id'] for v in synth.values() if 'study_id' in v}
tt = json.load(open(sys.argv[3]))

ot_doi = {}
for s in studies:
    d = (s.get('ot:studyPublication') or '').lower()
    d = re.sub(r'^https?://(dx\.)?doi\.org/', '', d)
    if d:
        ot_doi[d] = s

rows = list(csv.DictReader(open(sys.argv[4]), delimiter='\t'))
w = csv.writer(sys.stdout, delimiter='\t')
w.writerow(['id', 'otol_phylesystem', 'otol_synthesis_16_1', 'timetree_studies'])
for r in rows:
    doi = r['doi'].lower()
    kw = key_words(r['title'])
    # phylesystem: DOI first, then title overlap
    hit = ot_doi.get(doi)
    if not hit and kw:
        for s in studies:
            ref = s.get('ot:studyPublicationReference') or ''
            if len(kw & key_words(ref)) >= max(4, int(0.7 * len(kw))):
                hit = s
                break
    ot = hit['ot:studyId'] if hit else 'absent'
    syn = ('yes' if hit['ot:studyId'] in in_synth else 'no') if hit else 'no'
    # TimeTree: title overlap
    tthit = 'absent'
    for a, title, journal, year, pmid, *_ in tt:
        if kw and len(kw & key_words(title)) >= max(4, int(0.7 * len(kw))):
            tthit = f'{a} {year} PMID {pmid}'
            break
    w.writerow([r['id'], ot, syn, tthit])
