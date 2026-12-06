#!/bin/bash
# Quick SNP identity check: are these colonies the same individual as the rest of the donor?
#
#   bash cluster/snp_identity.sh <outdir> <proj:suspect,proj:suspect,...> <proj:control,...>
#
# Piles up 22 x 150 kb autosomal windows (3.3 Mb, ~3,000 germline variant sites) across the
# suspects and >= 4 control colonies of the same donor, straight off the /nfs iRODS mounts
# (small INDEXED region reads only -- no staging, no reference fasta, no bcftools), then
# cluster/snp_identity.py scores every sample against the pooled controls.
# Result: <outdir>/identity.tsv (controls are scored leave-one-out = the null distribution).
# GRCh38 (chr-prefixed) BAMs; set SNP_REGIONS to a file of regions for another assembly.
set -euo pipefail
OUT="${1:?usage: snp_identity.sh <outdir> <suspects,comma> <controls,comma>}"
SUS="${2:?suspect samples (comma-separated)}"; CON="${3:?control samples (comma-separated)}"
HERE="$(cd "$(dirname "$0")" && pwd)"
IRODS_NFS_PREFIX="${IRODS_NFS_PREFIX:-/nfs}"
module load samtools-1.19/python-3.12.0 2>/dev/null || true
command -v samtools >/dev/null || { echo "samtools not on PATH" >&2; exit 1; }
PY="$(command -v python3 || true)"; [ -n "$PY" ] || { echo "python3 not on PATH" >&2; exit 1; }

mkdir -p "$OUT/bams"
: > "$OUT/samples.tsv"; : > "$OUT/bams.fofn"
link() {    # <sample> <role>: symlink BAM + index (they live on DIFFERENT iRODS servers) side by side
    # the project is NAMED, never globbed: intproj/* over every mount walks thousands of NFS dirs (hung 20 min)
    local s="${1#*:}" proj="${1%%:*}" role="$2" b i
    [ "$proj" != "$1" ] || { echo "sample '$1' needs its project: <project>:<sample>" >&2; exit 1; }
    b=$(ls "$IRODS_NFS_PREFIX"/irods-cgp-*/intproj/"$proj"/sample/"$s"/"$s".v*.sample.dupmarked.bam 2>/dev/null | head -1 || true)
    [ -n "$b" ] || { echo "no mounted BAM for $s in project $proj" >&2; exit 1; }
    local rel="${b#*/intproj/}"
    i=$(ls "$IRODS_NFS_PREFIX"/irods-cgp-*/intproj/"$rel".bai "$IRODS_NFS_PREFIX"/irods-cgp-*/intproj/"$rel".csi 2>/dev/null | head -1 || true)
    [ -n "$i" ] || { echo "no mounted index for $s ($b)" >&2; exit 1; }
    ln -sf "$b" "$OUT/bams/$s.bam"; ln -sf "$i" "$OUT/bams/$s.bam.${i##*.}"
    printf '%s\t%s\n' "$s" "$role" >> "$OUT/samples.tsv"
    printf '%s\n' "$OUT/bams/$s.bam" >> "$OUT/bams.fofn"
    echo "  $role  $s  $b" >&2
}
for s in ${SUS//,/ }; do link "$s" suspect; done
for s in ${CON//,/ }; do link "$s" control; done

# one 150 kb window per autosome, clear of centromeres / acrocentric arms / HLA
if [ -n "${SNP_REGIONS:-}" ]; then REGIONS=$(cat "$SNP_REGIONS"); else
    REGIONS=""
    for c in 1 2 3 4 5 6 7 8 9 10 11 12 13 14; do REGIONS="$REGIONS chr$c:100000001-100150000"; done
    REGIONS="$REGIONS chr15:45000001-45150000 chr16:60000001-60150000 chr17:50000001-50150000"
    REGIONS="$REGIONS chr18:45000001-45150000 chr19:45000001-45150000 chr20:45000001-45150000"
    REGIONS="$REGIONS chr21:40000001-40150000 chr22:40000001-40150000"
fi
: > "$OUT/pileup.txt"
for r in $REGIONS; do
    samtools mpileup -r "$r" -q 30 -Q 20 -B -d 250 -b "$OUT/bams.fofn" 2>> "$OUT/mpileup.err" >> "$OUT/pileup.txt"
    echo "  $r  $(wc -l < "$OUT/pileup.txt") sites so far" >&2
done
"$PY" "$HERE/snp_identity.py" "$OUT/pileup.txt" "$OUT/samples.tsv" > "$OUT/identity.tsv"
cat "$OUT/identity.tsv"
