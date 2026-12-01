"""Refresh references.bib from the publishers' metadata, by DOI.

Usage: python3 -I refresh_bib.py references.bib [--all]

For every entry with a doi field (by default only those with
x-check = {incomplete}), asks doi.org for BibTeX through content negotiation
and replaces the entry's fields with it, but only if the record has an
author, title and year; otherwise the old entry is kept and reported. The citation key and the fields
keywords, x-check and x-todo are kept; x-check becomes {complete} and x-todo
is dropped once a record came back. Entries without a DOI are left alone and
listed at the end, so their DOI can be added by hand first.

The original file is kept as references.bib.bak.
"""
import re
import shutil
import sys
import time
import urllib.request

KEEP = ('keywords',)
# an entry is only marked complete when the fetched record has all of these
REQUIRED = ('author', 'title', 'year')


def split_entries(text):
    """Return (preamble, [(key, type, body)], trailer) for a simple .bib file."""
    entries = []
    pos = 0
    out_text = []
    for m in re.finditer(r'@(\w+)\{([^,]+),', text):
        if m.start() < pos:
            continue
        depth, i = 0, m.end() - len(m.group(0)) + m.group(0).index('{')
        for j in range(i, len(text)):
            if text[j] == '{':
                depth += 1
            elif text[j] == '}':
                depth -= 1
                if depth == 0:
                    break
        out_text.append(text[pos:m.start()])
        entries.append((m.group(2).strip(), m.group(1), text[m.end():j]))
        out_text.append(None)
        pos = j + 1
    out_text.append(text[pos:])
    return out_text, entries


def fields(body):
    """Parse name = {value} or name = "value" or name = bare pairs, counting braces."""
    out, i, n = {}, 0, len(body)
    while i < n:
        m = re.compile(r'\s*,?\s*([\w-]+)\s*=\s*').match(body, i)
        if not m:
            break
        name, i = m.group(1).lower(), m.end()
        if i < n and body[i] == '{':
            depth, j = 0, i
            while j < n:
                depth += {'{': 1, '}': -1}.get(body[j], 0)
                if depth == 0:
                    break
                j += 1
            out[name], i = body[i + 1:j], j + 1
        elif i < n and body[i] == '"':
            # a quoted value ends at the first unescaped " outside braces
            depth, j = 0, i + 1
            while j < n:
                c = body[j]
                if c == '\\':
                    j += 2
                    continue
                if c == '{':
                    depth += 1
                elif c == '}':
                    depth -= 1
                elif c == '"' and depth == 0:
                    break
                j += 1
            if j >= n:
                raise ValueError(f'unterminated quoted value for {name}')
            out[name], i = body[i + 1:j], j + 1
        else:
            m2 = re.compile(r'[^,}\s]+').match(body, i)
            out[name], i = m2.group(0), m2.end()
    return out


def fetch(doi):
    req = urllib.request.Request('https://doi.org/' + doi,
                                 headers={'Accept': 'application/x-bibtex; charset=utf-8',
                                          'User-Agent': 'timegraft-refresh-bib (naturalis/timegraft)'})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read().decode('utf-8')


def render(etype, key, fdict):
    width = max(len(k) for k in fdict)
    lines = [f'  {k.ljust(width)} = {{{v}}}' for k, v in fdict.items()]
    return f'@{etype}{{{key},\n' + ',\n'.join(lines) + '\n}'


def main():
    path = sys.argv[1]
    refresh_all = '--all' in sys.argv
    text = open(path, encoding='utf-8').read()
    chunks, entries = split_entries(text)
    no_doi, failed, done = [], [], []
    rendered = []
    for key, etype, body in entries:
        f = fields(body)
        if not refresh_all and f.get('x-check') != 'incomplete':
            rendered.append(f'@{etype}{{{key},{body}}}')
            continue
        if 'doi' not in f:
            no_doi.append(key)
            rendered.append(f'@{etype}{{{key},{body}}}')
            continue
        try:
            got = fetch(f['doi'])
            gm = re.match(r'\s*@(\w+)\{[^,]*,(.*)\}\s*$', got, flags=re.S)
            new = fields(gm.group(2))
            missing = [k for k in REQUIRED if not new.get(k, '').strip()]
            if missing:
                raise ValueError('record lacks ' + ', '.join(missing))
            new['doi'] = f['doi']
            for k in KEEP:
                if k in f:
                    new[k] = f[k]
            new['x-check'] = 'complete'
            rendered.append(render(gm.group(1).lower(), key, new))
            done.append(key)
        except Exception as e:  # keep the old entry on any failure
            failed.append(f'{key} ({e})')
            rendered.append(f'@{etype}{{{key},{body}}}')
        time.sleep(1)
    out, it = [], iter(rendered)
    for c in chunks:
        out.append(next(it) if c is None else c)
    shutil.copy(path, path + '.bak')
    open(path, 'w', encoding='utf-8').write(''.join(out))
    print(f'refreshed {len(done)}: {", ".join(done)}')
    print(f'no DOI, left as is {len(no_doi)}: {", ".join(no_doi)}')
    print(f'failed {len(failed)}: {"; ".join(failed)}')


if __name__ == '__main__':
    main()
