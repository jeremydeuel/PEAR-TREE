#!/bin/bash
# =============================================================================
# patients/peripheral_blood/AX001/inventory_hsc.sh — farm22 head node, read-only.
#
# Resolves every AX001 sample marked use=yes|check in hsc_samples.tsv (same folder) to its
# iRODS BAM copies, reads each readable copy's header over /nfs (assembly, @RG DS), and writes
#   $OUT/inventory.tsv      one row per BAM copy
#   $OUT/colonies.hsc.tsv   proposed colonies.tsv (one GRCh38 WGS copy per use=yes sample)
#   $OUT/p3837_avus.txt     iRODS metadata of project-3837 BAMs (cell type is not in the workbook)
# and prints a summary. Nothing is submitted or changed.
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${OUT:-/lustre/scratch126/casm/teams/team273/users/jd43/ax001_hsc}"
mkdir -p "$OUT"; cd "$OUT"; rm -f p3837_header.txt
module load IRODS samtools-1.19 >/dev/null 2>&1

awk -F'\t' '!/^#/ && $1!="sample" && ($5=="yes" || $5=="check") {print $1"\t"$5"\t"$2}' "$HERE/hsc_samples.tsv" | sort -u > wanted.tsv
echo "wanted: $(awk -F'\t' '$2=="yes"' wanted.tsv | wc -l) HSC (use=yes) + $(awk -F'\t' '$2=="check"' wanted.tsv | wc -l) project-3837 (use=check)"

# all BAM objects whose name could belong to AX001 (a few pattern queries instead of ~930 single ones)
: > irods.tsv
for pat in 'BMH%' 'BMP%' 'PD43976%'; do
    iquest --no-page $'%s\t%s\t%s\t%s' \
        "SELECT COLL_NAME, DATA_NAME, DATA_REPL_STATUS, DATA_PATH WHERE DATA_NAME like '$pat.sample.dupmarked.bam'" \
        | awk -F'\t' 'NF==4' >> irods.tsv
done
sort -u irods.tsv -o irods.tsv

printf 'sample\tuse\tstudy\tproj\tassembly\tds\tnfs_path\n' > inventory.tsv
declare -A seen
while IFS=$'\t' read -r coll name st path; do
    s="${name%.sample.dupmarked.bam}"; s="$(sed -E 's/\.v[0-9]+$//' <<<"$s")"   # objects are <sample>.v<N>.sample.dupmarked.bam
    u="$(awk -F'\t' -v s="$s" '$1==s {print $2"\t"$3; exit}' wanted.tsv)"; [ -n "$u" ] || continue
    k="$coll/$name"; [ -n "${seen[$k]:-}" ] && continue
    [ "$st" = 1 ] && [ -r "/nfs$path" ] || continue
    seen[$k]=1
    p="$(cut -d/ -f4 <<<"$coll")"
    h="$(samtools view -H "/nfs$path" 2>/dev/null)"
    c1="$(awk '/^@SQ/{sn="";ln="";for(i=2;i<=NF;i++){if($i~/^SN:/)sn=substr($i,4);if($i~/^LN:/)ln=substr($i,4)} if(sn=="chr1"||sn=="1"){print sn":"ln;exit}}' <<<"$h")"
    case "$c1" in
        chr1:248956422) a=GRCh38 ;;
        1:249250621) if grep -q 'SN:hs37d5' <<<"$h"; then a=hs37d5_GRCh37; else a=GRCh37; fi ;;
        "") a=UNREADABLE ;;
        *) a=other ;;
    esac
    ds="$(grep -m1 '^@RG' <<<"$h" | tr '\t' '\n' | sed -n 's/^DS://p' | head -1)"
    printf '%s\t%s\t%s\t%s\t%s\t/nfs%s\n' "$s" "$u" "$p" "$a" "${ds:-NA}" "$path" >> inventory.tsv
    [ "$p" = 3837 ] && [ ! -s p3837_header.txt ] && { echo "### /nfs$path"; grep -E '^@(RG|CO)' <<<"$h" | head -5; } > p3837_header.txt
done < irods.tsv

# proposed colonies.tsv: per use=yes sample one GRCh38 WGS copy (highest project id if several)
{ printf 'donor\tproj\tds\treadlen\tmapped\tassembly\tsample\n'
  printf '# built %s by patients/peripheral_blood/AX001/inventory_hsc.sh: all AX001 HSC colonies (hsc_samples.tsv use=yes), one GRCh38 WGS BAM each (iRODS + /nfs header reads).\n' "$(date +%F)"
  awk -F'\t' 'NR>1 && $2=="yes" && $5=="GRCh38" && $6 ~ /WGS/ {if (!($1 in p) || $4+0 > p[$1]+0) {p[$1]=$4; d[$1]=$6}}
      END {for (s in p) print "AX001\t" p[s] "\t" d[s] "\tNA\tNA\tGRCh38\t" s}' inventory.tsv | sort -k7,7
} > colonies.hsc.tsv

echo "== BAM copies by use / study / project / assembly / DS =="
awk -F'\t' 'NR>1 {c[$2"\t"$3"\t"$4"\t"$5"\t"$6]++} END {for (k in c) print c[k]"\t"k}' inventory.tsv | sort -k2,2 -k3,3 -k4,4n
echo "== HSC samples (use=yes) without a GRCh38 WGS copy =="
awk -F'\t' 'NR==FNR {if ($2=="yes" && $5=="GRCh38" && $6 ~ /WGS/) ok[$1]=1; if (FNR>1) any[$1]=$4"/"$5; next}
            $2=="yes" && !($1 in ok) {n++; print "  " $1 "\t" $3 "\t" ($1 in any ? any[$1] : "no readable BAM")} END {print "  total: " n+0}' inventory.tsv wanted.tsv
echo "== proposed colonies.tsv: $(($(wc -l < colonies.hsc.tsv)-2)) HSC colonies, by project =="
awk -F'\t' 'NR>2 {c[$2]++} END {for (k in c) print "  " k "\t" c[k]}' colonies.hsc.tsv | sort

# project 3837: what are these 188? dump the iRODS AVUs of the first two, then likely-useful fields for all
: > p3837_avus.txt
for c in $(awk -F'\t' '$1 ~ /\/3837\// {print $1}' irods.tsv | sort -u | head -2); do
    echo "### collection $c" >> p3837_avus.txt; imeta ls -C "$c" >> p3837_avus.txt 2>&1
done
for attr in sample_supplier_name sample_common_name sample_description sample_cohort; do
    iquest --no-page $'%s\t%s' "SELECT DATA_NAME, META_DATA_ATTR_VALUE WHERE COLL_NAME like '%/3837/%' AND DATA_NAME like '%.sample.dupmarked.bam' AND META_DATA_ATTR_NAME = '$attr'" 2>/dev/null \
        | awk -F'\t' -v a="$attr" 'NF==2 {print a "\t" $0}' >> p3837_avus.txt
done
echo "== project 3837 (use=check): sample metadata, value counts per attribute =="
awk -F'\t' 'NF==3 {v=$3; gsub(/_?[A-H][0-9]+$/, "_<well>", v); c[$1"\t"v]++} END {for (k in c) print "  " c[k] "\t" k}' p3837_avus.txt | sort -k2,2 -k1,1nr | head -40
echo "== first two 3837 sample collections, all AVUs =="; grep -E '^###|^attribute|^value' p3837_avus.txt | sed 's/^attribute: //; s/^value: /    = /' | head -60
echo "== one 3837 BAM header, @RG/@CO =="; cat p3837_header.txt 2>/dev/null
echo "files: $OUT/inventory.tsv  $OUT/colonies.hsc.tsv  $OUT/p3837_avus.txt"
