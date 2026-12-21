#!/usr/bin/env bash
# The #220/#222 calibration pair on the node, guarded (#222 review): both arms on one pinned revision and one
# realised set of upstream inputs (records, representatives, screening, backbone, TimeTree crowns, genus
# shards), so that the only difference between them is ml.lengths.
#
#   bash data/compute/run222.sh [CORES]
#
# 1. Refuses to start on uncommitted changes, or if an output directory exists already.
# 2. Writes a manifest: commit, tool versions, the hash of the conda environment, of every configuration file
#    and of the cache snapshot.
# 3. Arm k2p up to the genus shards (--until shard_genera). The cache snapshot is then made read-only, and
#    that output directory is copied (cp -a) to arm best's, so both arms start from the same upstream files.
# 4. A dry run of each arm must plan no upstream job (only build_shard and what follows); otherwise it stops.
# 5. The two full runs, one after the other. With pipefail, a failed Snakemake run stops the script even
#    though its output goes through tee.
# 6. The upstream files of both arms are hashed again and must equal those of step 3; the hashes are in the
#    manifest.
#
# Settings for a test run (defaults are the node's): BASE, K_YAML, B_YAML, OUTK, OUTB, CACHE_SRC, CACHE, RUN,
# ALLOW_DIRTY=1.
set -euo pipefail

CORES=${1:-96}
BASE=${BASE:-"config/config.yaml config/iberia.yaml data/compute/node.yaml"}
K_YAML=${K_YAML:-data/compute/rerun222k2p.yaml}
B_YAML=${B_YAML:-data/compute/rerun222best.yaml}
OUTK=${OUTK:-results/compute222k}
OUTB=${OUTB:-results/compute222b}
CACHE_SRC=${CACHE_SRC:-resources/api_cache.json}
CACHE=${CACHE:-resources/api_cache_222.json}
RUN=${RUN:-$HOME/data/timegraft/run222}
UPSTREAM_DIRS="units genera backbone"
DOWNSTREAM_RULES="build_shard graft place_units place_asvs diversity validate replicate_backbone replicate_genus assemble_replicate treeset_diversity build_lsd2 all"

fail() { echo "run222: $*" >&2; exit 1; }
say() { echo "run222: $*"; }

mkdir -p "$RUN"
MAN="$RUN/manifest.txt"

# 1. a pinned revision and fresh outputs
if [ -z "${ALLOW_DIRTY:-}" ] && [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    fail "uncommitted changes in the checkout; commit or stash them first"
fi
for d in "$OUTK" "$OUTB"; do
    [ ! -e "$d" ] || fail "$d exists already; move it away (fresh outputs only)"
done
[ -e "$CACHE" ] && fail "$CACHE exists already; move it away (the snapshot is made from $CACHE_SRC)"
# the arms may differ only in ml.lengths and their outdir
python - "$K_YAML" "$B_YAML" <<'PY' || fail "the two arms differ in more than ml.lengths and outdir"
import sys, yaml
def flat(d, pre=""):
    out = {}
    for k, v in (d or {}).items():
        key = f"{pre}{k}"
        out.update(flat(v, key + ".") if isinstance(v, dict) else {key: v})
    return out
a, b = (flat(yaml.safe_load(open(f))) for f in sys.argv[1:3])
allowed = {"outdir", "markers.coi.ml.lengths"}
diff = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k) and k not in allowed)
if diff:
    sys.exit("differ in: " + ", ".join(diff))
PY
for y in "$K_YAML" "$B_YAML"; do
    grep -q "cache: $CACHE\$" "$y" || fail "$y does not use the cache snapshot $CACHE"
done

# 2. the manifest
if [ -e "$CACHE_SRC" ]; then cp -a "$CACHE_SRC" "$CACHE"; else echo '{}' > "$CACHE"; fi
# The first line a tool prints about its version; whole output is read first,
# so that pipefail does not see a SIGPIPE from head.
first_line() {
    local out
    if [ -z "$1" ] || ! command -v "$1" >/dev/null; then echo none; return; fi
    out=$("$@" 2>&1 || true)
    printf '%s\n' "$out" | grep -m1 -i -e version -e '^v' || printf '%s\n' "$out" | sed -n 1p
}
iq=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || echo "")
{
    echo "started	$(date -Is)"
    echo "commit	$(git rev-parse HEAD)"
    echo "branch	$(git branch --show-current)"
    echo "cores	$CORES"
    echo "snakemake	$(snakemake --version)"
    echo "python	$(python --version 2>&1)"
    echo "iqtree	$(first_line "$iq" --version)"
    echo "mafft	$(first_line mafft --version)"
    echo "vsearch	$(first_line vsearch --version)"
    echo "conda_env	$( (conda list --export 2>/dev/null || pip freeze) | sha256sum | cut -d' ' -f1)"
    for f in $BASE "$K_YAML" "$B_YAML"; do echo "config	$f	$(sha256sum "$f" | cut -d' ' -f1)"; done
    echo "cache	$CACHE	$(sha256sum "$CACHE" | cut -d' ' -f1)"
} > "$MAN"
say "manifest in $MAN"

snake() {  # arm yaml, outdir, extra arguments
    local yaml=$1 out=$2; shift 2
    # shellcheck disable=SC2086
    snakemake --cores "$CORES" --configfile $BASE "$yaml" --config "outdir=$out" "$@"
}

hashes() {  # the upstream files of an output directory, relative paths and hashes
    (cd "$1" && for d in $UPSTREAM_DIRS; do if [ -d "$d" ]; then find "$d" -type f; fi; done | LC_ALL=C sort \
        | xargs -r sha256sum)
}

# 3. the common upstream inputs, once
say "arm k2p up to the genus shards"
snake "$K_YAML" "$OUTK" --until shard_genera 2>&1 | tee "$RUN/upstream.log"
chmod a-w "$CACHE"
cp -a "$OUTK" "$OUTB"
hashes "$OUTK" > "$RUN/upstream.sha256"
[ -s "$RUN/upstream.sha256" ] || fail "no upstream files under $OUTK"
echo "upstream	$(sha256sum "$RUN/upstream.sha256" | cut -d' ' -f1)	$(wc -l < "$RUN/upstream.sha256") files" >> "$MAN"

# 4. neither arm may plan an upstream job
for arm in k2p best; do
    if [ $arm = k2p ]; then yaml=$K_YAML; out=$OUTK; else yaml=$B_YAML; out=$OUTB; fi
    snake "$yaml" "$out" --dry-run --quiet rules > "$RUN/plan_$arm.txt" 2>&1 || { cat "$RUN/plan_$arm.txt"; fail "dry run of arm $arm failed"; }
    planned=$(awk '/^Job stats/{s=1; next} s && NF==2 && $1!="job" && $1!="total" && $1!~/^-/ {print $1}' \
        "$RUN/plan_$arm.txt" | sort -u)
    for rule in $planned; do
        case " $DOWNSTREAM_RULES " in *" $rule "*) ;; *) fail "arm $arm would run $rule again; see $RUN/plan_$arm.txt";; esac
    done
    echo "plan_$arm	$(echo $planned)" >> "$MAN"
done
say "both arms start from the same upstream files"

# 5. the two full runs
for arm in k2p best; do
    if [ $arm = k2p ]; then yaml=$K_YAML; out=$OUTK; else yaml=$B_YAML; out=$OUTB; fi
    say "arm $arm"
    snake "$yaml" "$out" --keep-going 2>&1 | tee "$RUN/$arm.log"
    echo "finished_$arm	$(date -Is)" >> "$MAN"
done

# 6. the upstream files are still the ones both arms started from
for out in "$OUTK" "$OUTB"; do
    hashes "$out" > "$RUN/after.sha256"
    cmp -s "$RUN/upstream.sha256" "$RUN/after.sha256" || fail "upstream files under $out changed during the run; see $RUN/after.sha256"
done
echo "upstream_unchanged	yes" >> "$MAN"
say "done; both arms ran on the same upstream files ($MAN)"
