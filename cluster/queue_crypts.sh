#!/bin/bash
# =============================================================================
# cluster/queue_crypts.sh — farm22 head node: append every not-yet-run healthy-colon crypt donor
# (patients/colorectum/*) to the END of the running hsc_direct chain.
#
#   1. cluster/inventory_crypts.sh (read-only) -> $INV/colonies/<donor>.tsv: one WGS BAM per tree tip,
#      one assembly per donor (GRCh38, or hs37d5 for Lee-Six-era donors). Skipped when INVENTORY=0
#      and $INV/colonies already exists.
#   2. per donor folder: skip if $HSC_ROOT/<donor>/jobids.tsv exists (already queued/run); install the
#      proposed colonies.tsv into THIS checkout only when the folder's colonies.tsv has no rows yet;
#      skip donors with no proposal or fewer than MIN_FRAC of their tree tips covered (naming problem
#      -> look at $INV/unmatched.tsv).
#   3. chain tail = the gate of the last submitted unit of the newest $HSC_ROOT/chain.*.tsv; if that
#      gate is still PEND/RUN the first crypt waits on it (HSC_CHAIN_AFTER), else no wait.
#   4. hsc_chain.sh <donors...> with RESULTS_ROOT=~/results/hsc_direct and %60 array throttles
#      (the 2026-12-01 hsc_direct setting).
#
# Env: HSC_ROOT (default $JD/hsc_direct), INV (inventory dir), INVENTORY=0 (reuse inventory),
#      MIN_FRAC (default 0.5), DRY=1 (install nothing, HSC_CHAIN_DRY=1).
# Note: step 2 edits tracked files patients/colorectum/*/colonies.tsv in this checkout. Commit the
# same files from the Mac afterwards; before the next `git pull` here run
#   git checkout -- patients/colorectum
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PT_ROOT="$(cd "$HERE/.." && pwd)"
CRC="$PT_ROOT/patients/colorectum"
JD="${JD:-/lustre/scratch126/casm/teams/team273/users/jd43}"
export HSC_ROOT="${HSC_ROOT:-$JD/hsc_direct}"
INV="${INV:-$JD/crypt_inventory}"
MIN_FRAC="${MIN_FRAC:-0.5}"
DRY="${DRY:-0}"
note() { echo "[$(date +%H:%M:%S)] $*" >&2; }
die()  { echo "queue_crypts: $*" >&2; exit 1; }
[ -d "$HSC_ROOT" ] || die "no $HSC_ROOT"

# ---- 1. inventory ----
if [ "${INVENTORY:-1}" = 1 ] || [ ! -d "$INV/colonies" ]; then
    OUT="$INV" bash "$HERE/inventory_crypts.sh" || die "inventory_crypts.sh failed"
fi

# ---- 2. which donors, install colonies.tsv ----
has_rows() { awk '!/^#/ && NF && ++n > 1 { f=1; exit } END { exit !f }' "$1"; }
ntips()   { cat "$1"/*.tree | grep -oE '[(,][A-Za-z0-9][A-Za-z0-9._-]*:' | sort -u | wc -l; }
queue=(); printf '%-9s %5s %5s  %s\n' donor tips cols action >&2
for d in "$CRC"/*/; do
    U="$(basename "$d")"; n="$(ntips "$d")"
    if [ -s "$HSC_ROOT/$U/jobids.tsv" ]; then printf '%-9s %5s %5s  %s\n' "$U" "$n" - "already in $HSC_ROOT -- skip" >&2; continue; fi
    p="$INV/colonies/$U.tsv"
    old=0; has_rows "$d/colonies.tsv" && old="$(awk '!/^#/ && NF' "$d/colonies.tsv" | tail -n +2 | wc -l)"
    new=0; [ -s "$p" ] && new="$(tail -n +3 "$p" | wc -l)"
    if [ "$old" -gt 0 ] && [ "$old" -ge "$new" ]; then
        c="$old"; act="queue (existing colonies.tsv)"
    else
        # an existing colonies.tsv for an OLDER, smaller tree (PD34200 5 -> 49 tips) is replaced, kept as .bak
        if [ "$old" -gt 0 ] && [ "$DRY" != 1 ]; then cp "$d/colonies.tsv" "$d/colonies.tsv.bak.$(date +%Y%m%d%H%M%S)"; fi
        if [ ! -s "$p" ]; then printf '%-9s %5s %5s  %s\n' "$U" "$n" 0 "NO WGS BAM found -- skip" >&2; continue; fi
        c="$(tail -n +3 "$p" | wc -l)"
        if awk -v c="$c" -v n="$n" -v f="$MIN_FRAC" 'BEGIN { exit !(c < f * n) }'; then
            printf '%-9s %5s %5s  %s\n' "$U" "$n" "$c" "only $c/$n tips have a BAM -- skip (see $INV/unmatched.tsv)" >&2; continue
        fi
        [ "$DRY" = 1 ] || cp "$p" "$d/colonies.tsv"
        act="queue ($(awk -F'\t' 'NR==3 {print $6}' "$p"), colonies.tsv installed)"
        [ "$old" -gt 0 ] && act="$act, replaces the old $old-row one"
    fi
    printf '%-9s %5s %5s  %s\n' "$U" "$n" "$c" "$act" >&2
    queue+=("$U")
done
[ "${#queue[@]}" -gt 0 ] || die "nothing to queue"

# ---- 3. chain tail: the live gate that NO unit's stage array waits on ----
# (not "last row of the newest chain table": in-place resubmits like AX001 write a newer table for a
# MID-chain unit). TAIL_GATE=<jobid> overrides.
after="${TAIL_GATE:-}"
if [ -z "$after" ]; then
    live=(); deps=""
    for J in "$HSC_ROOT"/*/jobids.tsv; do
        u="$(basename "$(dirname "$J")")"
        g="$(awk -F'\t' '$1 ~ /^gate[0-9]*$/ {j=$2} END {print j}' "$J")"
        sd="$(awk -F'\t' '$1=="sd" {j=$2} END {print j}' "$J")"
        [ -n "$sd" ] && deps="$deps $(bjobs -a -noheader -o 'dependency' "$sd" 2>/dev/null | tr -c '0-9\n' ' ')"
        [ -n "$g" ] || continue
        case "$(bjobs -a -noheader -o stat "$g" 2>/dev/null | head -1 | tr -d ' ')" in
            PEND|RUN|PSUSP|USUSP|SSUSP|WAIT) live+=("$u:$g") ;; esac
    done
    # + every gate a chain table recorded as waited on (covers sd jobs mbatchd has already purged)
    deps="$deps $(awk -F'\t' 'FNR>1 {print $5}' "$HSC_ROOT"/chain.*.tsv 2>/dev/null | tr -c '0-9\n' ' ')"
    tails=()
    for x in ${live[@]+"${live[@]}"}; do
        grep -qw "${x#*:}" <<<"$deps" || tails+=("$x")
    done
    case "${#tails[@]}" in
        0) note "no live gate in $HSC_ROOT -- crypts start without a wait" ;;
        1) after="${tails[0]#*:}"; note "chain tail: ${tails[0]%%:*} gate $after (no stage array waits on it)" ;;
        *) die "several live gates nobody waits on: ${tails[*]} -- set TAIL_GATE=<jobid>" ;;
    esac
fi

# ---- 4. submit ----
note "queueing ${#queue[@]} donors: ${queue[*]}"
HSC_CHAIN_AFTER="$after" HSC_CHAIN_DRY="$DRY" RESULTS_ROOT="${RESULTS_ROOT:-$HOME/results/hsc_direct}" \
    STAGE_THROTTLE="${STAGE_THROTTLE:-60}" GT_THROTTLE="${GT_THROTTLE:-60}" \
    bash "$HERE/hsc_chain.sh" "${queue[@]}"
