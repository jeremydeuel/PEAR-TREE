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
# time (~1,360 families for mouse, a few minutes). Writes <out.hmm> only when every family
# arrived; hmmpress it afterwards (cluster/install.sh setup-mouse does).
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
missing=0
while read -r a; do
    if ! [ -s "$work/hmm/$a.hmm" ] || ! grep -q '^//' "$work/hmm/$a.hmm"; then
        echo "  missing: $a" >&2; missing=$((missing + 1))
    fi
done < "$work/acc.txt"
[ "$missing" -eq 0 ] || { echo "fetch_dfam_hmm: $missing of $n HMMs did not download -- rerun" >&2; exit 1; }
while read -r a; do cat "$work/hmm/$a.hmm"; done < "$work/acc.txt" > "$OUT.part"
mv -f "$OUT.part" "$OUT"
echo "fetch_dfam_hmm: $n HMMs -> $OUT ($(grep -c '^//' "$OUT") records)" >&2
