#!/usr/bin/env bash
# Fetch the lists that the freshness check compares candidate trees against.
# Writes into the directory given as $1 (default: ./sources). Not committed:
# TimeTree's terms do not allow redistribution, and both lists change over time.
set -euo pipefail
# -f makes curl fail on HTTP errors, so an error page is never parsed as a list
out="${1:-sources}"
mkdir -p "$out"
# Every study in OpenTree's phylesystem (stricter than the synthesis alone)
curl -fsS -X POST https://api.opentreeoflife.org/v3/studies/find_studies \
  -H 'content-type: application/json' -d '{"verbose":true}' -o "$out/all_studies.json"
# The studies behind the current synthesis, and its id and build date. The API
# serves only the current synthesis, so the version is checked below: the
# checker's otol_synthesis_16_1 column must not silently describe another one.
EXPECTED_SYNTH="${EXPECTED_SYNTH:-opentree16.1}"
curl -fsS -X POST https://api.opentreeoflife.org/v3/tree_of_life/about \
  -H 'content-type: application/json' -d '{"include_source_list":true}' -o "$out/synth_about.json"
# TimeTree's list of studies used
curl -fsS https://timetree.org/references -o "$out/timetree_references.html"
python3 -I - "$out/timetree_references.html" "$out/timetree_refs.json" <<'PY'
import sys, re, html, json
t = open(sys.argv[1], encoding='utf-8', errors='ignore').read()
rows = []
for r in re.findall(r'<tr.*?</tr>', t, flags=re.S):
    tds = [html.unescape(re.sub('<[^>]+>', '', x)).strip()
           for x in re.findall(r'<td[^>]*>(.*?)</td>', r, flags=re.S)]
    # a study record: a year in the fourth cell, and an author or a title
    # (some records lack the author; some titles are a single word)
    if (len(tds) >= 4 and (tds[0] or tds[1])
            and re.fullmatch(r'(19|20)\d\d', tds[3].strip())):
        rows.append(tds[:6])
# TimeTree lists thousands of studies; far fewer means a header-only,
# status or truncated page, which must not pass as "absent everywhere"
MIN_STUDIES = 1000
if len(rows) < MIN_STUDIES:
    sys.exit(f'only {len(rows)} study records parsed from the TimeTree page '
             f'(expected at least {MIN_STUDIES}): its layout may have changed')
json.dump(rows, open(sys.argv[2], 'w'))
print(f'{len(rows)} TimeTree studies', file=sys.stderr)
PY
# only reached when every download and the parse succeeded
python3 -I -c 'import json,sys; d=json.load(open(sys.argv[1])); s=json.load(open(sys.argv[2])); assert d.get("matched_studies") and s.get("source_id_map"), "empty OpenTree list"' \
  "$out/all_studies.json" "$out/synth_about.json"
python3 -I -c 'import json,sys; got=json.load(open(sys.argv[1])).get("synth_id"); sys.exit(0 if got == sys.argv[2] else f"OpenTree serves synthesis {got}, expected {sys.argv[2]}: the pipeline and check_fresh.py assume {sys.argv[2]}; update both before rerunning")' \
  "$out/synth_about.json" "$EXPECTED_SYNTH"
date -u +%Y-%m-%dT%H:%MZ > "$out/FETCHED"
