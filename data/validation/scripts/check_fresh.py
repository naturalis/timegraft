"""Check candidate trees against OpenTree's phylesystem and TimeTree's study list.

Usage: python3 -I check_fresh.py all_studies.json synth_about.json timetree_refs.json candidates.tsv

Uses the candidate columns doi, title, first_author and year. For each candidate
and each list, reports one of:

  <id or reference>             match: same DOI (phylesystem only), or titles
                                 share at least 70% of the candidate's content
                                 words (and at least 4) AND the first author or
                                 the year (within one) agrees
  possible: <id or reference>   needs a look by hand: the title test passes but
                                 neither author nor year agrees, or first author
                                 and year agree and titles share at least 40% of
                                 content words (at least 3), as after a retitling
  absent                        neither of the above

A candidate is fresh only if both lists say "absent". The script exits with
status 1 if any source list is empty, so a failed download cannot pass as
"absent everywhere".
"""
import csv
import json
import re
import sys
import unicodedata

STOP = {'the', 'of', 'and', 'a', 'an', 'in', 'on', 'for', 'from', 'with', 'to', 'by',
        'reveals', 'using', 'based', 'insights', 'into'}


def fold(s):
    s = unicodedata.normalize('NFKD', s or '')
    return ''.join(c for c in s if not unicodedata.combining(c)).lower()


def key_words(title):
    words = re.sub(r'[^a-z0-9 ]', ' ', fold(title)).split()
    return {w for w in words if len(w) > 3 and w not in STOP}


def surname(s):
    """First author's surname: 'Beza-Beza, C. F., ...' or 'Beza-Beza' -> 'bezabeza'."""
    first = re.split(r'[,;]| and ', fold(s), maxsplit=1)[0]
    parts = first.split()
    return re.sub(r'[^a-z]', '', parts[0] if parts else '')


def year_of(s):
    m = re.search(r'(19|20)\d\d', str(s or ''))
    return int(m.group(0)) if m else None


def overlap(kw, other):
    return len(kw & key_words(other)) / len(kw) if kw else 0.0, len(kw & key_words(other))


def classify(cand, title, author, year):
    """Return 'match', 'possible' or None for one candidate against one study."""
    frac, n = overlap(cand['kw'], title)
    same_author = bool(cand['author']) and cand['author'] == surname(author)
    same_year = cand['year'] is not None and year is not None and abs(cand['year'] - year) <= 1
    if frac >= 0.7 and n >= 4:
        return 'match' if (same_author or same_year) else 'possible'
    if same_author and same_year and frac >= 0.4 and n >= 3:
        return 'possible'
    return None


def best(cand, studies):
    """studies: iterable of (label, title, author, year). Match beats possible."""
    possible = None
    for label, title, author, year in studies:
        c = classify(cand, title, author, year)
        if c == 'match':
            return label
        if c == 'possible' and possible is None:
            possible = 'possible: ' + label
    return possible or 'absent'


def main():
    studies = json.load(open(sys.argv[1]))['matched_studies']
    synth = json.load(open(sys.argv[2]))['source_id_map']
    tt = json.load(open(sys.argv[3]))
    if not studies or not synth or not tt:
        sys.exit('empty source list: refetch with fetch_source_lists.sh')
    in_synth = {v['study_id'] for v in synth.values() if 'study_id' in v}

    ot_doi, ot_studies = {}, []
    for s in studies:
        d = re.sub(r'^https?://(dx\.)?doi\.org/', '', (s.get('ot:studyPublication') or '').lower())
        if d:
            ot_doi[d] = s
        ref = s.get('ot:studyPublicationReference') or ''
        # the reference string holds authors, year and title; use it whole for
        # the title test and its start for the first author
        ot_studies.append((s['ot:studyId'], ref, ref, year_of(s.get('ot:studyYear')) or year_of(ref)))

    tt_studies = []
    for row in tt:
        if len(row) < 2:
            continue
        author, title = row[0], row[1]
        year = year_of(row[3]) if len(row) > 3 else None
        pmid = row[4] if len(row) > 4 else ''
        tt_studies.append((f'{author} {year or ""} PMID {pmid}'.strip(), title, author, year))

    w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    w.writerow(['id', 'otol_phylesystem', 'otol_synthesis_16_1', 'timetree_studies'])
    for r in csv.DictReader(open(sys.argv[4]), delimiter='\t'):
        cand = {'kw': key_words(r['title']),
                'author': '' if r.get('first_author', '').startswith('unverified') else surname(r.get('first_author')),
                'year': year_of(r.get('year'))}
        hit = ot_doi.get(r['doi'].lower())
        ot = hit['ot:studyId'] if hit else best(cand, ot_studies)
        sid = ot.split(': ')[-1]
        syn = 'yes' if sid in in_synth and ot != 'absent' else 'no'
        if ot.startswith('possible') and syn == 'yes':
            syn = 'possible'
        w.writerow([r['id'], ot, syn, best(cand, tt_studies)])


if __name__ == '__main__':
    main()
