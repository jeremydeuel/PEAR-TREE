#!/bin/bash
# =============================================================================
# cluster/review_bundle.sh — turn a finished hsc run's results folder into ONE small zip that the native
# review app imports directly (macapp `ptreview import <U>.review.zip <U>.peartree`, or File > Import).
#
#   bash cluster/review_bundle.sh /nfs/users/nfs_j/jd43/results/hsc_direct/PD43974 [more unit dirs...]
#
# Output: <unit dir>/<U>.review.zip (OUT_DIR=... puts it elsewhere), written under a temp name and renamed
# into place. A unit whose zip is already newer than its <U>.somatic.xlsx is skipped (FORCE=1 rebuilds).
# Exit status: 0 when every unit has a zip, 1 when any failed (the others are still built).
#
# The importer keeps only the loci of <U>.somatic.xlsx (sheet "somatic", column "locus"), so every per-locus
# source is cut to those loci without changing the imported document:
#   <U>.insertions.reads.fa.gz      headers ">locus|side|..."             2-3 GB -> < 1 MB
#   <U>.joint.tsv                   column 1 = locus                       ~0.8 GB -> < 1 MB
#   <U>.insertions.evidence.tsv.gz  column 1 = locus
#   <U>.combined.txt.gz             fastq, "@locus:L|R"
#   <U>.genotypes.csv.gz            ";"-separated, field 1 = locus (header row kept: it lists the colonies)
#   <U>.combined.splice.tsv         column "insertion" = locus
#   <U>.bam, <U>.insertionsonly.bam read names "locus:L|R" (samtools; copied whole if samtools is missing)
# Copied whole: <U>.somatic.xlsx, <U>.annotated.csv.gz (its row order is stored in the document as annOrd).
# Not bundled (the importer never reads them): genotype_reads.fa.gz, members.tsv.gz, fq.gz, genotyping.txt.gz,
# joint.refbias.tsv, bam_stats.tsv, tree_fit_summary.md, *.pre-* backups.
# Added: <U>.tree (the patient's SNV tree, named so the importer finds it by name) and review_bundle.json
# (unit, assembly, tree source, source commit, somatic locus count, files).
#
# Tree: TREE=<file> if set; else PATIENT_TREE of the run's run.env ($HSC_ROOT/<U>/<U>/run.env, or
# $RUN_ENV); else the first patients/*/<U>/*.tree of the run's PT_ROOT (pipeline.sh patient_tree()).
# Needs: bash, gzip, awk, python3 >= 3.6 (stdlib only: the xlsx is read without openpyxl), samtools
# (module $SAMTOOLS_MODULE is loaded when `samtools` is not on PATH).
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HSC_ROOT="${HSC_ROOT:-/lustre/scratch126/casm/teams/team273/users/jd43/hsc_direct}"
SAMTOOLS_MODULE="${SAMTOOLS_MODULE:-samtools-1.19}"
PY="${PY:-python3}"

if ! command -v samtools >/dev/null 2>&1; then
    # a plain `bash script` in an LSF job may not have the `module` function yet
    if ! type module >/dev/null 2>&1; then
        for f in /etc/profile.d/modules.sh /usr/share/modules/init/bash /etc/profile.d/lmod.sh; do
            [ -r "$f" ] && { set +u; . "$f" >/dev/null 2>&1; set -u; break; }
        done
    fi
    { set +u; module load "$SAMTOOLS_MODULE"; set -u; } >/dev/null 2>&1 || true
    command -v samtools >/dev/null 2>&1 || echo "[review_bundle] samtools not found: BAMs are bundled whole (bigger zip)" >&2
fi
command -v "$PY" >/dev/null 2>&1 || { echo "review_bundle: no $PY" >&2; exit 1; }

say() { printf '[review_bundle %s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }

# keys file, then filters; each reads stdin (uncompressed) and writes stdout
f_prefix_fa()  { awk 'NR==FNR {k[$1]=1; next} /^>/ {split(substr($0,2), a, "|"); keep = (a[1] in k)} keep' "$1" -; }
f_col1_tab()   { awk -F'\t' 'NR==FNR {k[$1]=1; next} FNR==1 || ($1 in k)' "$1" -; }
f_col1_semi()  { awk -F';' 'NR==FNR {k[$1]=1; next} FNR==1 || ($1 in k)' "$1" -; }
f_fastq()      { awk 'NR==FNR {k[$1]=1; next} FNR%4==1 {h=substr($0,2); sub(/:[^:]*$/,"",h); keep=(h in k)} keep' "$1" -; }
f_named_col()  { awk -F'\t' -v col="$2" 'NR==FNR {k[$1]=1; next}
                    FNR==1 {c=1; for (i=1;i<=NF;i++) if ($i==col) c=i; print; next} ($c in k)' "$1" -; }
f_sam()        { awk -F'\t' 'NR==FNR {k[$1]=1; next} /^@/ {print; next} {q=$1; sub(/:[^:]*$/,"",q)} (q in k)' "$1" -; }

bundle_one() {
    local src="${1%/}" U; U="$(basename "$src")"
    local xlsx="$src/$U.somatic.xlsx"
    [ -s "$xlsx" ] || { say "$U: no $xlsx (report not finished) -- skipped"; return 0; }
    local outdir="${OUT_DIR:-$src}"
    local out="$outdir/$U.review.zip"
    if [ "${FORCE:-0}" != 1 ] && [ -s "$out" ] && [ "$out" -nt "$xlsx" ]; then
        say "$U: $out is newer than the xlsx -- kept (FORCE=1 rebuilds)"; return 0
    fi

    # run.env of the run (tree, assembly, commit); optional
    local envf="${RUN_ENV:-$HSC_ROOT/$U/$U/run.env}"
    local PATIENT_TREE="" PT_ROOT_RUN="" PT_COMMIT="" PT_ASSEMBLY=""
    if [ -r "$envf" ]; then
        # shellcheck disable=SC1090
        eval "$(. "$envf" >/dev/null 2>&1; printf 'PATIENT_TREE=%q PT_ROOT_RUN=%q PT_COMMIT=%q PT_ASSEMBLY=%q' \
                "${PATIENT_TREE:-}" "${PT_ROOT:-}" "${PT_COMMIT:-}" "${PT_ASSEMBLY:-}")"
    else
        envf=""
    fi
    local tree="${TREE:-$PATIENT_TREE}"
    if [ -z "$tree" ]; then
        local r
        for r in "$PT_ROOT_RUN" "$(cd "$HERE/.." && pwd)"; do
            [ -n "$r" ] || continue
            tree="$(ls "$r"/patients/*/"$U"/*.tree 2>/dev/null | head -1)"
            [ -n "$tree" ] && break
        done
    fi
    [ -n "$tree" ] && [ ! -s "$tree" ] && { say "$U: tree $tree missing -- bundled without a tree"; tree=""; }
    [ -z "$tree" ] && say "$U: no SNV tree found -- bundled without one (attach it in the app)"
    local commit="$PT_COMMIT"
    [ -z "$commit" ] && commit="$(git -C "$HERE/.." rev-parse --short HEAD 2>/dev/null || true)"

    local tmp; tmp="$(mktemp -d "${TMPDIR:-/tmp}/review_bundle.$U.XXXXXX")" || return 1
    local d="$tmp/$U" rc=0
    mkdir -p "$d"
    (
        set -e
        "$PY" - "$xlsx" > "$tmp/somatic_loci.txt" <<'PY'
# somatic.xlsx sheet "somatic", column "locus" -> one locus per line (stdlib only; python >= 3.6)
import sys, zipfile, re, posixpath
import xml.etree.ElementTree as ET
M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
z = zipfile.ZipFile(sys.argv[1])
wb = ET.fromstring(z.read("xl/workbook.xml"))
rid = None
for s in wb.iter(M + "sheet"):
    if s.get("name") == "somatic":
        rid = s.get(R + "id")
if rid is None:
    sys.exit("no sheet 'somatic' in " + sys.argv[1])
target = None
for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels")):
    if r.get("Id") == rid:
        target = r.get("Target")
target = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join("xl", target))
shared = []
if "xl/sharedStrings.xml" in z.namelist():
    for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(M + "si"):
        shared.append("".join(t.text or "" for t in si.iter(M + "t")))
def col(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n
def value(c):
    t = c.get("t")
    if t == "inlineStr":
        return "".join(x.text or "" for x in c.iter(M + "t"))
    v = c.find(M + "v")
    if v is None or v.text is None:
        return None
    return shared[int(v.text)] if t == "s" else v.text
ci = None
seen = set()
for row in ET.fromstring(z.read(target)).iter(M + "row"):
    cells = {col(c.get("r")): value(c) for c in row.iter(M + "c")}
    if ci is None:
        hits = [k for k, v in cells.items() if v == "locus"]
        if not hits:
            sys.exit("no column 'locus' in the first row of sheet 'somatic'")
        ci = hits[0]
        continue
    v = cells.get(ci)
    if v in (None, "", "0") or v in seen:
        continue
    seen.add(v)
    print(v)
PY
        keys="$tmp/somatic_loci.txt"
        gz_filter() {  # <name> <filter fn> [arg]: gz in, gz out; absent source -> skipped
            [ -s "$src/$U.$1" ] || return 0
            gzip -dc "$src/$U.$1" | "$2" "$keys" ${3:+"$3"} | gzip -c > "$d/$U.$1"
        }
        tab_filter() { [ -s "$src/$U.$1" ] || return 0; "$2" "$keys" ${3:+"$3"} < "$src/$U.$1" > "$d/$U.$1"; }
        gz_filter insertions.reads.fa.gz    f_prefix_fa
        gz_filter insertions.evidence.tsv.gz f_col1_tab
        gz_filter combined.txt.gz           f_fastq
        gz_filter genotypes.csv.gz          f_col1_semi
        tab_filter joint.tsv                f_col1_tab
        tab_filter combined.splice.tsv      f_named_col insertion
        for b in bam insertionsonly.bam; do
            [ -s "$src/$U.$b" ] || continue
            if command -v samtools >/dev/null 2>&1; then
                samtools view -h "$src/$U.$b" | f_sam "$keys" | samtools view -b -o "$d/$U.$b" -
            else
                cp -p "$src/$U.$b" "$d/$U.$b"
            fi
        done
        [ -s "$src/$U.annotated.csv.gz" ] && cp -p "$src/$U.annotated.csv.gz" "$d/"
        cp -p "$xlsx" "$d/"
        [ -n "$tree" ] && cp "$tree" "$d/$U.tree"
        exit 0
    ) || rc=$?
    if [ "$rc" -ne 0 ]; then
        say "$U: FAILED while filtering (exit $rc) -- no zip"; rm -rf "$tmp"; return 1
    fi

    mkdir -p "$outdir" || { rm -rf "$tmp"; return 1; }
    local part="$outdir/.$U.review.zip.part.$$"
    if ! "$PY" - "$d" "$part" "$U" "$src" "$tree" "${envf:-}" "$commit" "$PT_ASSEMBLY" "$tmp/somatic_loci.txt" <<'PY'
# manifest + zip ("<U>/<file>"); gz/bam/xlsx stored, text deflated
import sys, os, json, zipfile, time, socket
d, out, unit, src, tree, envf, commit, asm, keys = sys.argv[1:10]
loci = [l.strip() for l in open(keys) if l.strip()]
if not asm and loci:
    asm = "GRCh38" if all(l.startswith("chr") for l in loci[:200]) else "GRCh37"
files = sorted(f for f in os.listdir(d) if not f.startswith("."))
man = {
    "format": "peartree-review-bundle", "version": 1, "unit": unit, "assembly": asm or None,
    "somatic_loci": len(loci),
    "tree": (unit + ".tree") if os.path.exists(os.path.join(d, unit + ".tree")) else None,
    "tree_source": tree or None, "source_dir": src, "run_env": envf or None, "source_commit": commit or None,
    "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "host": socket.gethostname(),
    "files": {f: os.path.getsize(os.path.join(d, f)) for f in files},
}
with zipfile.ZipFile(out, "w") as z:
    z.writestr(unit + "/review_bundle.json", json.dumps(man, indent=1, sort_keys=True) + "\n", zipfile.ZIP_DEFLATED)
    for f in files:
        stored = f.endswith((".gz", ".bam", ".xlsx"))
        z.write(os.path.join(d, f), unit + "/" + f, zipfile.ZIP_STORED if stored else zipfile.ZIP_DEFLATED)
PY
    then
        say "$U: FAILED writing the zip"; rm -f "$part"; rm -rf "$tmp"; return 1
    fi
    mv -f "$part" "$out" || { rm -f "$part"; rm -rf "$tmp"; return 1; }
    say "$U: $(wc -l < "$tmp/somatic_loci.txt") somatic loci, tree $( [ -n "$tree" ] && echo "$tree" || echo none) -> $out ($(ls -lh "$out" | awk '{print $5}'))"
    rm -rf "$tmp"
    return 0
}

[ $# -ge 1 ] || { sed -n '2,32p' "$0"; exit 2; }
fail=0
for u in "$@"; do bundle_one "$u" || fail=1; done
exit "$fail"
