#!/bin/bash
# =============================================================================
# cluster/inventory_crypts.sh — farm22 head node, READ-ONLY. Nothing is submitted or changed.
#
# For every patient folder under patients/colorectum/ (75 healthy-colon crypt donors, see
# cluster/trees/marshall2026colibactin/README.md), take the TREE TIPS, find each tip's BAM
# copies in iRODS (/cgp, by DATA_NAME), read each readable copy's header over /nfs
# (assembly from @SQ, assay from @RG DS) plus the first reads (read length), and write
#   $OUT/inventory.tsv               one row per BAM copy of a tree tip
#   $OUT/unmatched.tsv               tips with NO BAM object at all, + example object names
#                                    under the same PD prefix (to spot naming mismatches)
#   $OUT/colonies/<donor>.tsv        proposed colonies.tsv: one WGS copy per tip in ONE assembly
#                                    per donor (GRCh38, or hs37d5 when that covers more tips;
#                                    highest project id if several), only when one exists
# and prints a per-donor summary.
#
# Why iRODS + /nfs and not nst_links: nst_links is gone on head2 and never linked many
# of these donors; iquest by DATA_NAME is a complete index of /cgp (see memory
# irods-cgp-zone-limits / direct-nfs-bam). Assay is per-BAM: Lee-Six donors also have
# 75bp TARGETED releases under the same sample names — select by DS, never by name.
#
# Lee-Six screening patients (O132, OO13, ...) have no PD id of their own: their crypts sit
# under shared batch PDs (PD36813 = 12 people). The donor here is the FOLDER name; samples
# are matched by tip name, so the shared prefix is harmless.
#
# Usage (farm22, from the repo checkout that has patients/colorectum):
#   bash cluster/inventory_crypts.sh                 # all 75 donors
#   bash cluster/inventory_crypts.sh PD34201 O132    # just these folders
# Env: OUT (default below), NFS_PREFIX (default /nfs; only changed for local testing).
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"
CRC="$REPO/patients/colorectum"
OUT="${OUT:-/lustre/scratch126/casm/teams/team273/users/jd43/crypt_inventory}"
NFS="${NFS_PREFIX:-/nfs}"
module load IRODS samtools-1.19 >/dev/null 2>&1 || true
command -v iquest >/dev/null || { echo "iquest not found (module load IRODS failed?)" >&2; exit 1; }
command -v samtools >/dev/null || { echo "samtools not found" >&2; exit 1; }
mkdir -p "$OUT/colonies"; cd "$OUT" || exit 1

# ---- 1. wanted tips: donor <TAB> tip, from the tree file(s) in each patient folder ----
if [ $# -gt 0 ]; then donors=("$@"); else
    donors=(); for d in "$CRC"/*/; do donors+=("$(basename "$d")"); done; fi
: > wanted.tsv
for d in "${donors[@]}"; do
    ls "$CRC/$d"/*.tree >/dev/null 2>&1 || { echo "WARN: no tree in $CRC/$d" >&2; continue; }
    cat "$CRC/$d"/*.tree | grep -oE '[(,][A-Za-z0-9][A-Za-z0-9._-]*:' | sed 's/^.//; s/:$//' \
        | awk -v d="$d" '{print d "\t" $0}'
done | sort -u > wanted.tsv
echo "wanted: $(wc -l < wanted.tsv) tips across $(cut -f1 wanted.tsv | sort -u | wc -l) donors"
declare -A want                                     # tip -> donor
while IFS=$'\t' read -r d t; do want[$t]="$d"; done < wanted.tsv

# ---- 2. iRODS objects, one query per sample-name prefix (PDnnnnn, or HLS) ----
cut -f2 wanted.tsv | sed -E 's/^(PD[0-9]+|HLS).*/\1/' | sort -u > prefixes.txt
echo "querying iRODS for $(wc -l < prefixes.txt) name prefixes ..."
: > irods.tsv
while read -r pre; do
    iquest --no-page $'%s\t%s\t%s\t%s' \
        "SELECT COLL_NAME, DATA_NAME, DATA_REPL_STATUS, DATA_PATH WHERE DATA_NAME like '$pre%.sample.dupmarked.bam'" \
        2>/dev/null | awk -F'\t' 'NF==4' >> irods.tsv
done < prefixes.txt
sort -u irods.tsv -o irods.tsv
echo "  $(wc -l < irods.tsv) BAM replicas under those prefixes"

# ---- 3. header + first reads of every readable copy of a wanted tip ----
printf 'donor\tsample\tproj\tassembly\tds\treadlen\tnfs_path\n' > inventory.tsv
declare -A seen hasobj
while IFS=$'\t' read -r coll name st path; do
    s="${name%.sample.dupmarked.bam}"; s="$(sed -E 's/\.v[0-9]+$//' <<<"$s")"   # <sample>.v<N>.sample.dupmarked.bam
    d="${want[$s]:-}"; [ -n "$d" ] || continue
    hasobj[$s]=1
    k="$coll/$name"; [ -n "${seen[$k]:-}" ] && continue        # 2 replicas per object: use the first readable one
    [ "$st" = 1 ] && [ -r "$NFS$path" ] || continue                # ig* replicas are not mounted
    seen[$k]=1
    p="$(cut -d/ -f4 <<<"$coll")"                                   # /cgp/intproj/<PROJECT>/sample/<SAMPLE>
    h="$(samtools view -H "$NFS$path" 2>/dev/null)"
    c1="$(awk '/^@SQ/{sn="";ln="";for(i=2;i<=NF;i++){if($i~/^SN:/)sn=substr($i,4);if($i~/^LN:/)ln=substr($i,4)} if(sn=="chr1"||sn=="1"){print sn":"ln;exit}}' <<<"$h")"
    case "$c1" in
        chr1:248956422) a=GRCh38 ;;
        1:249250621)    if grep -q 'SN:hs37d5' <<<"$h"; then a=hs37d5_GRCh37; else a=GRCh37; fi ;;
        chr1:249250621) a=hg19 ;;
        "")             a=UNREADABLE ;;
        *)              a=other ;;
    esac
    ds="$(grep -m1 '^@RG' <<<"$h" | tr '\t' '\n' | sed -n 's/^DS://p' | head -1)"
    rl="$(samtools view "$NFS$path" 2>/dev/null | head -200 | awk '{l=length($10); if (l>m) m=l} END {print m+0}')"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$d" "$s" "$p" "$a" "${ds:-NA}" "$rl" "$NFS$path" >> inventory.tsv
done < irods.tsv

# ---- 4. tips with no object at all + what IS there under the same prefix ----
printf 'donor\ttip\texample_objects_same_prefix\n' > unmatched.tsv
while IFS=$'\t' read -r d t; do
    [ -n "${hasobj[$t]:-}" ] && continue
    pre="$(sed -E 's/^(PD[0-9]+|HLS).*/\1/' <<<"$t")"
    ex="$(awk -F'\t' -v p="$pre" 'index($2,p)==1 {sub(/(\.v[0-9]+)?\.sample\.dupmarked\.bam$/,"",$2); print $2}' irods.tsv | sort -u | head -4 | paste -sd, -)"
    printf '%s\t%s\t%s\n' "$d" "$t" "${ex:-none}" >> unmatched.tsv
done < wanted.tsv

# ---- 5. proposed colonies.tsv per donor: ONE assembly per donor (hsc_run.sh refuses mixed), WGS DS,
#      highest project. GRCh38 unless more tips have an hs37d5 WGS copy (Lee-Six 2019 era); plain
#      GRCh37/hg19 copies are never proposed (the GRCh37 discovery config needs hs37d5 contig names).
rm -f colonies/*.tsv
awk -F'\t' -v today="$(date +%F)" 'NR>1 && $5 ~ /^WGS/ && ($4=="GRCh38" || $4=="hs37d5_GRCh37") {
        k=$1"\t"$2"\t"$4; if (!(k in p) || $3+0 > p[k]+0) {p[k]=$3; ds[k]=$5; rl[k]=$6} }
    END { for (k in p) { split(k, a, "\t"); n[a[1]"\t"a[3]]++ }
          for (k in p) { split(k, a, "\t"); d=a[1]
            pick = (n[d"\tGRCh38"]+0 >= n[d"\ths37d5_GRCh37"]+0) ? "GRCh38" : "hs37d5_GRCh37"
            if (a[3] != pick) continue
            f="colonies/" d ".tsv"
            if (!(f in hdr)) { hdr[f]=1
              print "donor\tproj\tds\treadlen\tmapped\tassembly\tsample" > f
              print "# built " today " by cluster/inventory_crypts.sh: one " pick " WGS BAM per tree tip (iRODS + /nfs header reads; readlen = max of first 200 reads)." > f }
            print d "\t" p[k] "\t" ds[k] "\t" rl[k] "\tNA\t" a[3] "\t" a[2] > f } }' inventory.tsv
for f in colonies/*.tsv; do [ -e "$f" ] || continue; { head -2 "$f"; tail -n +3 "$f" | sort -k7,7; } > "$f.s" && mv "$f.s" "$f"; done

# ---- 6. summary ----
echo
echo "== BAM copies by project / assembly / DS / readlen (all donors) =="
awk -F'\t' 'NR>1 {c[$3"\t"$4"\t"$5"\t"$6]++} END {for (k in c) print "  " c[k] "\t" k}' inventory.tsv | sort -k2,2n -k3,3
echo
echo "== per donor: tips | GRCh38 WGS | only GRCh37-family WGS | other assay only | no readable BAM | no object | WGS readlen =="
awk -F'\t' '
    FILENAME=="wanted.tsv" {n[$1]++; tip[$1"\t"$2]=1; next}
    FILENAME=="unmatched.tsv" {if (FNR>1) noobj[$1]++; miss[$1"\t"$2]=1; next}
    FNR>1 { k=$1"\t"$2
            if ($5 ~ /^WGS/) { if ($4=="GRCh38") g38[k]=1; else if ($4 ~ /GRCh37|hg19/) g37[k]=1; rls[$1]=rls[$1] " " $6 }
            else oth[k]=1 }
    END { for (k in tip) { split(k,a,"\t"); d=a[1]
            if (k in g38) G[d]++; else if (k in g37) H[d]++; else if (k in oth) O[d]++; else if (!(k in miss)) U[d]++ }
          for (d in n) { split(rls[d], r, " "); delete u; s=""; for (i in r) if (!(r[i] in u)) {u[r[i]]=1; s=s (s?",":"") r[i]}
            printf "  %-9s %4d | %4d | %4d | %4d | %4d | %4d | %s\n", d, n[d], G[d]+0, H[d]+0, O[d]+0, U[d]+0, noobj[d]+0, (s?s:"-") } }' \
    wanted.tsv unmatched.tsv inventory.tsv | sort -k1,1
echo
echo "totals: $(wc -l < wanted.tsv) tips; $(awk -F'\t' 'FNR>2' colonies/*.tsv 2>/dev/null | wc -l) in a proposed colonies.tsv ($(awk -F'\t' 'FNR>2 && $6=="GRCh38"' colonies/*.tsv 2>/dev/null | wc -l) GRCh38, $(awk -F'\t' 'FNR>2 && $6!="GRCh38"' colonies/*.tsv 2>/dev/null | wc -l) hs37d5); $(($(wc -l < unmatched.tsv)-1)) with no iRODS object"
echo "== first unmatched tips (name mismatch?) =="; head -12 unmatched.tsv | column -t -s $'\t'
echo
echo "files: $OUT/inventory.tsv  $OUT/unmatched.tsv  $OUT/colonies/<donor>.tsv"
