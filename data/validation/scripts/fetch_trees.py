"""Download the deposited files of the reference trees listed in trees/manifest.tsv.

Usage: python3 -I fetch_trees.py trees/manifest.tsv CACHE_DIR [--only cand10,cand11]

Files go to CACHE_DIR/<id>/<file> (not committed), with a SHA-256 printed for
each. Archives are not unpacked: inspect them, copy the dated tree files into
trees/<id>/, and record them in that folder's SOURCE.md.

Sources:
  zenodo    record id; public API, no account needed
  figshare  article id; public API, but files are served from Cloudflare R2
            storage (*.r2.cloudflarestorage.com), which must be reachable
  dryad     dataset DOI; Dryad's API serves files only to authenticated
            clients. Set DRYAD_CLIENT_ID and DRYAD_CLIENT_SECRET (an API
            account, requested from Dryad) to use it. Without them the
            Dryad rows are skipped and listed, to be downloaded by hand from
            https://doi.org/<DOI> and placed in CACHE_DIR/<id>/.
"""
import csv
import hashlib
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

UA = {'User-Agent': 'timegraft-fetch-trees (https://github.com/naturalis/timegraft)'}


def get(url, headers=None, data=None):
    req = urllib.request.Request(url, data=data, headers={**UA, **(headers or {})})
    return urllib.request.urlopen(req, timeout=600)


def save(resp, path):
    h = hashlib.sha256()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.part', 'wb') as out:
        while chunk := resp.read(1 << 20):
            h.update(chunk)
            out.write(chunk)
    os.replace(path + '.part', path)
    return h.hexdigest()


def zenodo(record, name):
    return get(f'https://zenodo.org/api/records/{record}/files/{urllib.parse.quote(name)}/content')


def figshare(article, name):
    meta = json.load(get(f'https://api.figshare.com/v2/articles/{article}'))
    for f in meta['files']:
        if f['name'] == name:
            return get(f['download_url'])
    raise FileNotFoundError(name)


_dryad_token = None


def dryad(doi, name):
    global _dryad_token
    if _dryad_token is None:
        cid, secret = os.environ.get('DRYAD_CLIENT_ID'), os.environ.get('DRYAD_CLIENT_SECRET')
        if not (cid and secret):
            raise PermissionError('no Dryad API credentials')
        body = urllib.parse.urlencode({'grant_type': 'client_credentials',
                                       'client_id': cid, 'client_secret': secret}).encode()
        _dryad_token = json.load(get('https://datadryad.org/oauth/token', data=body))['access_token']
    auth = {'Authorization': f'Bearer {_dryad_token}'}
    ds = json.load(get('https://datadryad.org/api/v2/datasets/' + urllib.parse.quote('doi:' + doi, safe=''), auth))
    files = json.load(get('https://datadryad.org' + ds['_links']['stash:version']['href'] + '/files?per_page=100', auth))
    for f in files['_embedded']['stash:files']:
        if f['path'] == name:
            # Dryad answers with a redirect to a presigned S3 link; S3 rejects a
            # request that also carries the bearer token, so follow it bare
            req = urllib.request.Request('https://datadryad.org' + f['_links']['stash:download']['href'],
                                         headers={**UA, **auth})
            try:
                return urllib.request.build_opener(_NoRedirect).open(req, timeout=600)
            except urllib.error.HTTPError as e:
                if e.code in (301, 302, 303, 307, 308) and e.headers.get('Location'):
                    return get(e.headers['Location'])
                raise
    raise FileNotFoundError(name)


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def main():
    manifest, cache = sys.argv[1], sys.argv[2]
    only = None
    if '--only' in sys.argv:
        only = set(sys.argv[sys.argv.index('--only') + 1].split(','))
    skipped, failed = [], []
    for row in csv.DictReader(open(manifest), delimiter='\t'):
        if only and row['id'] not in only:
            continue
        path = os.path.join(cache, row['id'], row['file'])
        if os.path.exists(path):
            print(f'{row["id"]}\t{row["file"]}\talready in cache')
            continue
        try:
            resp = {'zenodo': zenodo, 'figshare': figshare, 'dryad': dryad}[row['source']](row['record'], row['file'])
            print(f'{row["id"]}\t{row["file"]}\t{save(resp, path)}')
        except PermissionError:
            skipped.append(f'{row["id"]} {row["file"]} (https://doi.org/{row["record"]})')
        except Exception as e:
            failed.append(f'{row["id"]} {row["file"]}: {e}')
    if skipped:
        print('\nDryad, no credentials; download by hand into the cache:\n  ' + '\n  '.join(skipped))
    if failed:
        print('\nFailed:\n  ' + '\n  '.join(failed))
        sys.exit(1)


if __name__ == '__main__':
    main()
