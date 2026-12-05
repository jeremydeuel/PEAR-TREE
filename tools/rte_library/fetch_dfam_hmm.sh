#!/bin/bash
# =============================================================================
# tools/rte_library/fetch_dfam_hmm.sh — the curated Dfam HMM library of one species' lineage.
#
#   bash tools/rte_library/fetch_dfam_hmm.sh <NCBI taxid> <out.hmm>    # 10090 = Mus musculus
#
# Every curated Dfam family whose clade is the species or one of its ancestors (the set
# annotate_v2's dfamscan.pl expects in CONFIG['annotate']['hmm']; the human library is the 9606
# equivalent, Dfam-curated_only-hs.hmm). The Dfam REST API's bulk HMM download is asynchronous
# (HTTP 202 "Working..."), so this lists the accessions and fetches one HMM per family, 4 at a
# time (~1,360 families for mouse, ~45 min from a laptop), then retries what Dfam refused. Writes <out.hmm> when
# at most 1% of the families are still missing (named on stderr); hmmpress it afterwards
# (cluster/install.sh setup-mouse does).
# =============================================================================
set -euo pipefail
TAXID="${1:?usage: fetch_dfam_hmm.sh <taxid> <out.hmm>}"
OUT="${2:?usage: fetch_dfam_hmm.sh <taxid> <out.hmm>}"
API="${DFAM_API:-https://dfam.org/api/families}"
PAR="${DFAM_PAR:-4}"

work="$(mktemp -d "${OUT}.work.XXXXXX")"
trap 'rm -rf "$work"' EXIT
curl -fsSL --retry 5 -m 300 "$API?format=summary&clade=$TAXID&clade_relatives=ancestors&limit=5000" > "$work/list.json"
python3 - "$work/list.json" > "$work/acc.txt" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
assert d["total_count"] == len(d["results"]), "Dfam listing truncated"
for r in d["results"]:
    print(r["accession"])
PY
n="$(wc -l < "$work/acc.txt" | tr -d ' ')"
[ "$n" -gt 100 ] || { echo "fetch_dfam_hmm: only $n families listed for taxid $TAXID" >&2; exit 1; }
echo "fetch_dfam_hmm: $n curated families for taxid $TAXID" >&2
mkdir -p "$work/hmm"
xargs -P "$PAR" -I{} sh -c 'curl -fsSL --retry 5 -m 300 "$1/$2/hmm?format=hmm" -o "$3/$2.hmm.part" && mv "$3/$2.hmm.part" "$3/$2.hmm"' \
    _ "$API" {} "$work/hmm" < "$work/acc.txt" || true
have() { [ -s "$work/hmm/$1.hmm" ] && grep -q '^//' "$work/hmm/$1.hmm"; }
# Dfam answers HTTP 500 for a few families at a time (2026-12-05: 5 of 1,362 after curl's own
# retries): up to 3 slower sequential passes over what is still missing
for pass in 1 2 3; do
    left=0
    while read -r a; do
        have "$a" && continue
        sleep 5
        curl -fsSL --retry 5 --retry-delay 10 -m 300 "$API/$a/hmm?format=hmm" -o "$work/hmm/$a.hmm.part" \
            && mv "$work/hmm/$a.hmm.part" "$work/hmm/$a.hmm" || left=$((left + 1))
    done < "$work/acc.txt"
    [ "$left" -eq 0 ] && break
    echo "fetch_dfam_hmm: retry pass $pass left $left families" >&2
done
missing=0
while read -r a; do
    have "$a" || { echo "  missing: $a" >&2; missing=$((missing + 1)); }
done < "$work/acc.txt"
# a handful of families Dfam will not serve must not block the run (dfamscan simply has no model
# for them); more than 1% means something else is wrong
if [ "$missing" -gt 0 ] && [ $((missing * 100)) -gt "$n" ]; then
    echo "fetch_dfam_hmm: $missing of $n HMMs did not download -- rerun" >&2; exit 1
fi
[ "$missing" -eq 0 ] || echo "fetch_dfam_hmm: WARNING $missing of $n families left out (listed above)" >&2
while read -r a; do if have "$a"; then cat "$work/hmm/$a.hmm"; fi; done < "$work/acc.txt" > "$OUT.part"
mv -f "$OUT.part" "$OUT"
echo "fetch_dfam_hmm: $((n - missing)) HMMs -> $OUT ($(grep -c '^//' "$OUT") records)" >&2
