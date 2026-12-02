#!/bin/bash
# hsc_track.sh -- read-only progress + speed report for the hsc_direct chain (farm22 head node).
# Per unit: progress, step timeline (critical path sd -> retry -> combine wait -> combine -> gt), tier-1 discovery
# failures, and how the colonies pre-raised to 48 GB (BAM >= 60 GB, 2026-12-02) did.
H=/lustre/scratch126/casm/teams/team273/users/jd43/hsc_direct
RES=/nfs/users/nfs_j/jd43/results/hsc_direct
B=/lustre/scratch126/casm/teams/team273/users/jd43/hsc_direct_bigbams.tsv

# one line per LSF footer-carrying log: start_epoch end_epoch(0=running) run_s maxmem_MB status
foot() { awk '/^Started at/{s=substr($0,12)} /^Terminated at/{t=substr($0,15)} /Run time :/{r=$4} /Max Memory :/{m=$4}
              /^Successfully completed/{x="OK"} /^Exited with exit code/{x="exit"$5} /TERM_[A-Z]+/{if(match($0,/TERM_[A-Z]+/))x=substr($0,RSTART,RLENGTH)}
              END{if(s!="")print s"|"t"|"r+0"|"m+0"|"(x==""?"RUN":x)}' "$1" |
         while IFS='|' read -r s t r m x; do echo "$(date -d "$s" +%s) $([ -n "$t" ] && date -d "$t" +%s || echo 0) $r $m $x"; done; }
span() {   # span <logs...> -> "first_start last_end n running"
    for L in "$@"; do [ -s "$L" ] && foot "$L"; done | awk '{n++; if(!a||$1<a)a=$1; if($2>b)b=$2; if($2==0)r++} END{print a+0, b+0, n+0, r+0}'; }
hm() { [ "$1" -gt 0 ] 2>/dev/null && date -d "@$1" '+%d %H:%M' || echo "  -     "; }
hrs() { awk -v a="$1" -v b="$2" 'BEGIN{ if (a>0 && b>0) printf "%5.1f h", (b-a)/3600; else printf "    - " }'; }

echo "== $(date '+%F %H:%M') | jobs: $(bjobs -noheader -r 2>/dev/null | wc -l) running, $(bjobs -noheader -p 2>/dev/null | wc -l) pending =="
bjobs -noheader -r -o job_name 2>/dev/null | sed -E 's/\[[0-9]+\]$//' | sort | uniq -c | sed 's/^/  running: /'

echo
echo "== progress (submission order) =="
printf '  %-9s %4s %5s %5s %-6s %-6s %-5s %s\n' UNIT N sd_ok gt_ok annot xlsx fail1 flags
for J in $(ls -tr $H/*/jobids.tsv); do
  W=$(dirname $J); U=$(basename $W); D=$W/$U; [ -d $D/logs ] || continue
  n=$(wc -l < $D/samples.tsv)
  sdok=$(grep -l '^Successfully completed' $D/logs/sd.*.log 2>/dev/null | wc -l)
  gtok=$(grep -l '^Successfully completed' $D/logs/gt.*.log 2>/dev/null | wc -l)
  f1=$(for L in $D/logs/sd.*.log; do [ -s "$L" ] && grep -q '^Terminated at' "$L" && ! grep -q '^Successfully completed' "$L" && echo x; done 2>/dev/null | wc -l)
  a=-; ls $D/logs/annotate.*.log >/dev/null 2>&1 && { a=run; grep -q '^Successfully completed' $D/logs/annotate.*.log && a=done; }
  x=-; [ -s $RES/$U/$U.somatic.xlsx ] && x=done
  f=$(ls $W | grep -E '^CHAIN_FAILED$')
  [ "$sdok" -eq 0 ] && [ "$a" = - ] && ! ls $D/logs/sd.*.log >/dev/null 2>&1 && continue   # not started: skip
  printf '  %-9s %4s %5s %5s %-6s %-6s %-5s %s\n' $U $n $sdok $gtok $a $x $f1 "$f"
done
echo "  (units not listed have not started)"

echo
echo "== critical path per unit: sd -> sd retry -> [wait] -> combine -> gt -> cleanup (next unit starts at cleanup) =="
printf '  %-9s %-11s %8s | %-8s %8s | %8s | %-8s %8s %7s | %8s | %-11s %8s\n' UNIT sd_start sd retry_n retry wait ci_start ci ci_mem gt cleanup TOTAL
for J in $(ls -tr $H/*/jobids.tsv); do
  W=$(dirname $J); U=$(basename $W); D=$W/$U/logs; ls $D/sd.*.log >/dev/null 2>&1 || continue
  read -r s0 s1 sn sr <<<"$(span $D/sd.*.log)"
  read -r r0 r1 rn rr <<<"$(span $D/sd_r2.*.log)"
  read -r c0 c1 cn cr <<<"$(span $D/combine.*.log)"
  read -r g0 g1 gn gr <<<"$(span $D/gt.*.log)"
  read -r u0 u1 un ur <<<"$(span $D/cleanup.*.log)"
  cm=$(for L in $D/combine.*.log; do [ -s "$L" ] && foot "$L"; done | awk '{m=$4} END{if(m) printf "%.1fG", m/1024; else print "-"}')
  ready=$s1; [ "$rn" -gt 0 ] && ready=$r1
  [ "$sr" -gt 0 ] && s1=0
  printf '  %-9s %-11s %8s | %-8s %8s | %8s | %-8s %8s %7s | %8s | %-11s %8s\n' $U "$(hm $s0)" "$(hrs $s0 $s1)" "$rn" "$(hrs $s1 $r1)" \
     "$(hrs $ready $c0)" "$(hm $c0 | cut -c4-)" "$(hrs $c0 $c1)" "$cm" "$(hrs $g0 $g1)" "$(hm $u1)" "$(hrs $s0 $u1)"
done
echo "  wait = discovery (incl. retries) done -> combine started; before 2026-12-02 combine asked 64 GB x 8 cores"

echo
echo "== tier-1 discovery failures (all units) and their tier-2 retry =="
for J in $(ls -tr $H/*/jobids.tsv); do
  W=$(dirname $J); U=$(basename $W); D=$W/$U
  for L in $D/logs/sd.*.log; do
    [ -s "$L" ] && grep -q '^Terminated at' "$L" && ! grep -q '^Successfully completed' "$L" || continue
    i=$(basename $L | cut -d. -f2); s=$(sed -n "${i}p" $D/samples.tsv | cut -f1)
    g=$(awk -F'\t' -v u=$U -v i=$i '$1==u && $2==i {print $5" GB"}' $B 2>/dev/null)
    read -r _ _ rt m x <<<"$(foot $L | tail -1)"
    line="  $U #$i $s ${g:-?}: tier1 $x at ${m} MB after $((rt/60)) min"
    if [ -s $D/logs/sd_r2.$i.log ]; then read -r _ _ rt2 m2 x2 <<<"$(foot $D/logs/sd_r2.$i.log | tail -1)"; line="$line  -> tier2 $x2, ${m2} MB, $((rt2/60)) min"; fi
    echo "$line"
  done
done

echo
echo "== colonies pre-raised to 48 GB (BAM >= 60 GB): outcome so far =="
awk -F'\t' 'NR>1 && $5>=60 && $1!="PD40667" {print $1"\t"$2"\t"$3"\t"$5}' $B | while IFS=$'\t' read -r U i s g; do
  L=$H/$U/$U/logs/sd.$i.log
  if [ -s $L ] && grep -q '^Terminated at' $L; then read -r _ _ rt m x <<<"$(foot $L | tail -1)"; echo "$U $s $g $x $m $((rt/60))"
  else echo "$U $s $g waiting - -"; fi
done | awk '{u[$1]++; if($4=="waiting")w[$1]++; else if($4=="OK"){ok[$1]++; if($5>mx[$1])mx[$1]=$5; if($5>16000)over[$1]++} else bad[$1]++}
            END{for(k in u) printf "  %-9s %3d colonies: %3d waiting, %3d OK (max %5d MB, %d would have failed at 16 GB), %d failed\n", k, u[k], w[k]+0, ok[k]+0, mx[k]+0, over[k]+0, bad[k]+0}' | sort
