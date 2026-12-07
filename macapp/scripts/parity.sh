#!/bin/bash
# Parity of the native importer (ptreview, release build) with the Python app's gold JSON.
#   macapp/scripts/parity.sh [--genome-map] [P ...]        (default: PD57332 PD42191)
# --genome-map runs the minimap2 batch (~9 GB RAM for the index: never run two at once) and compares the
# genome-wide placements too; without it the importer runs with --no-genome-map and those keys are ignored.
# Output: $OUT (default $TMPDIR/ptreview-parity)/<P>/{<P>.peartree, import.json, time.txt, *.json, reviews.tsv, report.json}
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
MACAPP="$(dirname "$HERE")"
MAP=0
RUNS=()
for a in "$@"; do
  case "$a" in
    --genome-map) MAP=1 ;;
    *) RUNS+=("$a") ;;
  esac
done
[ ${#RUNS[@]} -eq 0 ] && RUNS=(PD57332 PD42191)
OUT="${OUT:-${TMPDIR:-/tmp}/ptreview-parity}"
mkdir -p "$OUT"
cd "$MACAPP"
swift build -c release --product ptreview --scratch-path .build-PTLocus >/dev/null
BIN="$MACAPP/.build-PTLocus/release/ptreview"
status=0
for P in "${RUNS[@]}"; do
  RUN="$MACAPP/.fixtures/runs/$P"
  GOLD="$MACAPP/.fixtures/gold/$P"
  D="$OUT/$P"
  rm -rf "$D"; mkdir -p "$D"
  DOC="$D/$P.peartree"
  # the run folder must stay untouched: compare its listing before/after
  BEFORE="$(cd "$RUN" && find . -exec stat -f '%N %z %m' {} \; | sort)"
  FLAGS=()
  [ "$MAP" = 1 ] || FLAGS+=(--no-genome-map)
  /usr/bin/time -l "$BIN" import "$RUN" "$DOC" ${FLAGS[@]+"${FLAGS[@]}"} >"$D/import.json" 2>"$D/time.txt"
  AFTER="$(cd "$RUN" && find . -exec stat -f '%N %z %m' {} \; | sort)"
  [ "$BEFORE" = "$AFTER" ] || { echo "$P: run folder was modified by the import!"; status=1; }
  "$BIN" dump locus "$DOC" >"$D/locus.json"
  "$BIN" dump reconstruct "$DOC" >"$D/reconstruct.json" || echo '{}' >"$D/reconstruct.json"
  "$BIN" dump loci "$DOC" >"$D/loci.json"
  "$BIN" dump tree "$DOC" --verdicts TP,pending,unsure,FP >"$D/tree.json"
  "$BIN" export-reviews "$DOC" >"$D/reviews.tsv"
  "$BIN" dump evidence "$DOC" >"$D/evidence.json"
  echo "== $P  ($(grep -E 'maximum resident set size' "$D/time.txt" | awk '{printf "peak RSS %.0f MB", $1/1048576}'))"
  cat "$D/import.json"
  CMP=(python3 "$HERE/parity_compare.py" "$GOLD" "$D" --json "$D/report.json")
  [ "$MAP" = 1 ] && CMP+=(--genome-map)
  "${CMP[@]}" || status=1
done
exit $status
