#!/bin/bash
# =============================================================================
# cluster/slim_review_folder.sh — farm22 head node: make a small copy of finished hsc run folders that holds
# only what the review app's importer (macapp `ptreview import`) reads, restricted to the somatic loci.
#
#   bash cluster/slim_review_folder.sh PD43974 PD48402
#
# The importer keeps only loci listed in <U>.somatic.xlsx (sheet "somatic", column "locus"), so the two big files
# it scans can be cut to those loci without changing the document:
#   <U>.insertions.reads.fa.gz   (headers ">locus|side|...")   2-3 GB -> a few MB
#   <U>.joint.tsv                (column 1 = locus)            ~0.8 GB -> < 1 MB
#   <U>.insertions.evidence.tsv.gz, <U>.combined.txt.gz (fastq, "@locus:L|R")   ~40 MB -> < 1 MB
# Not copied (the importer never reads them): insertions.genotype_reads.fa.gz, members.tsv.gz, fq.gz.
# Everything else is copied as is. Output: $SLIM_ROOT/<U>/ (+ somatic_loci.txt); fetch it to the Mac with
#   REMOTE_ROOTS=$SLIM_ROOT FETCH_UNITS="..." bash cluster/fetch_hsc_results.sh
# =============================================================================
set -euo pipefail
RES="${RES:-/nfs/users/nfs_j/jd43/results/hsc_direct}"
HSC_ROOT="${HSC_ROOT:-/lustre/scratch126/casm/teams/team273/users/jd43/hsc_direct}"
SLIM_ROOT="${SLIM_ROOT:-/lustre/scratch126/casm/teams/team273/users/jd43/review_slim}"

for U in "$@"; do
    src="$RES/$U"; d="$SLIM_ROOT/$U"
    [ -s "$src/$U.somatic.xlsx" ] || { echo "$U: no $src/$U.somatic.xlsx (report not finished) -- skipped"; continue; }
    rm -rf "$d"; mkdir -p "$d"
    py="${PY:-$(. "$HSC_ROOT/$U/$U/run.env" && echo "$VENV")/bin/python}"
    "$py" - "$src/$U.somatic.xlsx" > "$d/somatic_loci.txt" <<'PY'
import sys, openpyxl
ws = openpyxl.load_workbook(sys.argv[1], read_only=True)["somatic"]
it = ws.iter_rows(values_only=True)
hdr = list(next(it)); i = hdr.index("locus")
seen = set()
for r in it:
    v = r[i] if i < len(r) else None
    if v in (None, "", 0) or v in seen: continue
    seen.add(v); print(v)
PY
    for f in "$src"/*; do
        [ -f "$f" ] || continue
        case "$f" in
            *.insertions.reads.fa.gz|*.insertions.genotype_reads.fa.gz|*.joint.tsv|*.members.tsv.gz|*.fq.gz|*.somatic.xlsx|*.pre-local-rearr) ;;
            *.insertions.evidence.tsv.gz|*.combined.txt.gz) ;;
            *) cp -p "$f" "$d/" ;;
        esac
    done
    zcat "$src/$U.insertions.reads.fa.gz" \
        | awk 'NR==FNR {k[$1]=1; next} /^>/ {split(substr($0,2), a, "|"); keep = (a[1] in k)} keep' "$d/somatic_loci.txt" - \
        | gzip -c > "$d/$U.insertions.reads.fa.gz"
    awk -F'\t' 'NR==FNR {k[$1]=1; next} FNR==1 || ($1 in k)' "$d/somatic_loci.txt" "$src/$U.joint.tsv" > "$d/$U.joint.tsv"
    zcat "$src/$U.insertions.evidence.tsv.gz" \
        | awk -F'\t' 'NR==FNR {k[$1]=1; next} FNR==1 || ($1 in k)' "$d/somatic_loci.txt" - | gzip -c > "$d/$U.insertions.evidence.tsv.gz"
    zcat "$src/$U.combined.txt.gz" \
        | awk 'NR==FNR {k[$1]=1; next} FNR%4==1 {h=substr($0,2); sub(/:[^:]*$/,"",h); keep=(h in k)} keep' "$d/somatic_loci.txt" - \
        | gzip -c > "$d/$U.combined.txt.gz"
    cp -p "$src/$U.somatic.xlsx" "$d/"        # last: fetch_hsc_results.sh treats the xlsx as "unit complete"
    printf '%s: %d somatic loci, reads %d records, joint %d rows, folder %s (full %s)\n' "$U" \
        "$(wc -l < "$d/somatic_loci.txt")" "$(zcat "$d/$U.insertions.reads.fa.gz" | grep -c '^>')" \
        "$(($(wc -l < "$d/$U.joint.tsv")-1))" "$(du -sh "$d" | cut -f1)" "$(du -sh "$src" | cut -f1)"
done
