#!/bin/bash
# =============================================================================
# cluster/fetch_hsc_results.sh — run on the Mac: pull finished hsc runs from the farm's NFS results
# dir into ~/Documents/hsc_results, and print what is still missing.
#
#   bash cluster/fetch_hsc_results.sh            # copy every finished unit not yet local
#   FETCH_DRY=1 bash cluster/fetch_hsc_results.sh   # report only
#   FETCH_UNITS="PD48402 PD43974" bash cluster/fetch_hsc_results.sh   # just these units
#   FETCH_ZIP=1 bash cluster/fetch_hsc_results.sh   # ONLY <U>.review.zip (cluster/review_bundle.sh, a few MB
#                                                   # each) into $ZIP_ROOT; import with the review app or
#                                                   # `ptreview import <U>.review.zip <U>.peartree`
#
# "Finished" = <U>.somatic.xlsx exists in $REMOTE_ROOT/<U> (the report step's last copy).
# A unit already present locally is re-copied only if the farm's somatic.xlsx is newer.
# Roster = run_unit column of patients/run_tracker.tsv.
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PT_ROOT="$(cd "$HERE/.." && pwd)"
FARM_USER="${FARM_USER:-jd43}"
FARM_HOST="${FARM_HOST:-farm22-head1}"
# 2026-12-01: old results moved off the 50G NFS home to Lustre (results_nfs_archive_20261201); only hsc_direct stays on NFS
# 2026-12-05: finished hsc_direct units moved on to results_nfs_archive_20261205 (NFS 21G free with 80 units queued)
# 2026-12-12: the mouse GRCm38 units were submitted without RESULTS_ROOT -> hsc_run.sh default ~/results/hsc
REMOTE_ROOTS="${REMOTE_ROOTS:-/nfs/users/nfs_j/jd43/results/hsc_direct /nfs/users/nfs_j/jd43/results/hsc /lustre/scratch126/casm/teams/team273/users/jd43/results_nfs_archive_20261205/results/hsc_direct /lustre/scratch126/casm/teams/team273/users/jd43/results_nfs_archive_20261201/results/hsc_rediscover /lustre/scratch126/casm/teams/team273/users/jd43/results_nfs_archive_20261201/results/hsc_foldback2 /lustre/scratch126/casm/teams/team273/users/jd43/results_nfs_archive_20261201/results/hsc}"
LOCAL_ROOT="${LOCAL_ROOT:-$HOME/Documents/hsc_results}"
TSH="${TSH:-tsh}"

units=$(awk -F'\t' '!/^#/ && $1!="pd" && $6!="" {print $6}' "$PT_ROOT/patients/run_tracker.tsv" | sort -u)
# FETCH_UNITS="PD48402 PD43974": only these units (still must be in the roster)
[ -n "${FETCH_UNITS:-}" ] && units=$(printf '%s\n' $units | grep -xF -f <(printf '%s\n' $FETCH_UNITS))

# --- FETCH_ZIP=1: just the review bundles ---------------------------------------------------------------------
if [ "${FETCH_ZIP:-0}" = 1 ]; then
    ZIP_ROOT="${ZIP_ROOT:-$HOME/Documents/hsc_review_zips}"
    mkdir -p "$ZIP_ROOT"
    listing=$("$TSH" ssh "$FARM_USER@$FARM_HOST" "for r in $REMOTE_ROOTS; do for u in $(echo $units); do
        f=\$r/\$u/\$u.review.zip; [ -s \$f ] && printf '%s\t%s\t%s\n' \$r \$u \$(stat -c %Y \$f); done; done; true")
    printf '%-28s %-10s %s\n' UNIT STATE SOURCE
    for u in $units; do
        line=$(printf '%s\n' "$listing" | awk -F'\t' -v u="$u" '$2==u' | sort -t$'\t' -k3,3n | tail -1)
        lz="$ZIP_ROOT/$u.review.zip"
        if [ -z "$line" ]; then
            [ -s "$lz" ] && printf '%-28s %-10s %s\n' "$u" local "(no zip on farm)" \
                         || printf '%-28s %-10s %s\n' "$u" MISSING "-"
            continue
        fi
        root=$(cut -f1 <<<"$line"); rt=$(cut -f3 <<<"$line")
        lt=$( [ -s "$lz" ] && stat -f %m "$lz" || echo 0)
        if [ "$lt" -ge "$rt" ]; then printf '%-28s %-10s %s\n' "$u" local "$root"; continue; fi
        printf '%-28s %-10s %s\n' "$u" "$([ "$lt" -eq 0 ] && echo NEW || echo UPDATED)" "$root"
        [ -n "${FETCH_DRY:-}" ] && continue
        # temp name + rename: an interrupted copy never looks like a finished zip
        "$TSH" scp "$FARM_USER@$FARM_HOST:$root/$u/$u.review.zip" "$lz.part" && mv -f "$lz.part" "$lz"
    done
    exit 0
fi

# one remote round-trip: "<root>\t<unit>\t<mtime epoch>" for every somatic.xlsx
listing=$("$TSH" ssh "$FARM_USER@$FARM_HOST" "for r in $REMOTE_ROOTS; do for u in $(echo $units); do
    f=\$r/\$u/\$u.somatic.xlsx; [ -s \$f ] && printf '%s\t%s\t%s\n' \$r \$u \$(stat -c %Y \$f); done; done; true")

printf '%-28s %-10s %s\n' UNIT STATE SOURCE
for u in $units; do
    # newest remote copy across roots
    line=$(printf '%s\n' "$listing" | awk -F'\t' -v u="$u" '$2==u' | sort -t$'\t' -k3,3n | tail -1)
    lx="$LOCAL_ROOT/$u/$u.somatic.xlsx"
    if [ -z "$line" ]; then
        [ -s "$lx" ] && printf '%-28s %-10s %s\n' "$u" local "(not on farm NFS)" \
                     || printf '%-28s %-10s %s\n' "$u" MISSING "-"
        continue
    fi
    root=$(cut -f1 <<<"$line"); rt=$(cut -f3 <<<"$line")
    lt=$( [ -s "$lx" ] && stat -f %m "$lx" || echo 0)
    if [ "$lt" -ge "$rt" ]; then
        printf '%-28s %-10s %s\n' "$u" local "$root"
        continue
    fi
    state=$([ "$lt" -eq 0 ] && echo NEW || echo UPDATED)
    printf '%-28s %-10s %s\n' "$u" "$state" "$root"
    [ -n "${FETCH_DRY:-}" ] && continue
    "$TSH" scp -r "$FARM_USER@$FARM_HOST:$root/$u" "$LOCAL_ROOT/"
done
