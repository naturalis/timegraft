"""Count Gate 0 metrics 1a and 1b (COI) and 2a and 2b (ITS) from the records in this directory.

Usage: python3 -I gate0_metric1.py VALIDATION_DIR

A tree qualifies (data/gates/gate-0/GATE.md, conditions 1 to 5) when:

- it is tier A or B (tier P for 2b) in candidates.tsv;
- its dated tree is in hand: a mapping in mappings/<id>.tsv, made from trees/<id>/;
- its independence record is complete: the calibration check was run or its absence explained,
  which candidates.tsv records by a calibration_check that does not start with 'not done';
- it is not dropped in split.tsv;
- for COI, at least 20 ingroup tips map to a BIN, counted per order, with BINs from a BOLD data package
  (`unit_source` in mappings/summary.tsv; a mapping from GBIF's partial iBOL copy does not count); for
  ITS, at least 20 ingroup tips map to UNITE species hypotheses.

An order counts once, however many trees cover it. Trees that would count but for an incomplete record are
listed apart, with the orders they would add.
"""
from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

MIN_TIPS = 20


def read(path: Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def orders(base: Path, cid: str) -> dict[tuple[str, str], int]:
    n = Counter()
    for r in read(base / 'mappings' / f'{cid}.tsv'):
        if r['ingroup'] == 'yes' and r['mapped'] == 'yes' and r['col_order']:
            n[(r['col_phylum'], r['col_order'])] += 1
    return {k: v for k, v in n.items() if v >= MIN_TIPS}


def main():
    base = Path(sys.argv[1])
    cands = {r['id']: r for r in read(base / 'candidates.tsv')}
    split = {r['id']: r for r in read(base / 'split.tsv')}
    mapped = {r['id']: r for r in read(base / 'mappings' / 'summary.tsv')}
    counted, pending = defaultdict(list), defaultdict(list)
    its = defaultdict(list)
    for cid, m in sorted(mapped.items()):
        c = cands[cid]
        dropped = split.get(cid, {}).get('status') == 'dropped'
        complete = not c['calibration_check'].startswith('not done')
        if dropped:
            continue
        if m['marker'] == 'ITS':
            metric = '2a' if c['tier'] in ('A', 'B') else '2b' if c['tier'] == 'P' else None
            if metric and int(m['ingroup_mapped'] or 0) >= MIN_TIPS:
                its[metric].append((cid, complete))
            continue
        if c['tier'] not in ('A', 'B'):
            continue
        if not m['unit_source'].startswith('BOLD data package'):
            print(f'{cid}: COI mapping not from a BOLD data package ({m["unit_source"]}); not counted')
            continue
        for key, n in orders(base, cid).items():
            target = counted if complete else pending
            target[key].append((cid, n, split.get(cid, {}).get('set', '')))
    test = {k for k, v in counted.items() if any(s == 'test' for _, _, s in v)}
    print('Metric 1a (calibration and test sets):', len(counted), 'orders in',
          len({p for p, _ in counted}), 'phyla')
    for (phylum, order), trees in sorted(counted.items()):
        print(f'  {phylum}\t{order}\t' + ', '.join(f'{c} ({n} tips, {s})' for c, n, s in trees))
    print('Metric 1b (test set alone):', len(test), 'orders in', len({p for p, _ in test}), 'phyla')
    extra = {k: v for k, v in pending.items() if k not in counted}
    print('Waiting on an incomplete record (orders not yet counted):', len(extra))
    for (phylum, order), trees in sorted(extra.items()):
        print(f'  {phylum}\t{order}\t' + ', '.join(f'{c} ({n} tips)' for c, n, _ in trees))
    for metric in ('2a', '2b'):
        trees = its.get(metric, [])
        print(f'Metric {metric}:', sum(ok for _, ok in trees), 'qualifying of', len(trees), 'in hand:',
              ', '.join(f'{c}{"" if ok else " (record incomplete)"}' for c, ok in trees))


if __name__ == '__main__':
    main()
