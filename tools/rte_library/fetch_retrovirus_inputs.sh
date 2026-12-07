#!/usr/bin/env bash
# Download every GenBank record the retroviral-integration panel is built from (a few hundred kB
# in total -- unlike fetch_inputs.sh, no genomes are involved). Usage:
#
#   bash tools/rte_library/fetch_retrovirus_inputs.sh /absolute/path/to/virus_inputs
#   python tools/rte_library/build_retrovirus_panel.py \
#       --inputs /absolute/path/to/virus_inputs \
#       --out resources/rte_library/retrovirus_panel.fa
#
# then point CONFIG['annotate']['retrovirus']['panel'] at the built panel.
#
# The accessions come from tools/rte_library/retrovirus_sources.tsv, so adding a virus means
# adding a row there -- not editing this script. Rows flagged verify=yes in that file have NOT
# been checked against the primary source; see its header.
set -euo pipefail
D="${1:?usage: fetch_retrovirus_inputs.sh OUTDIR}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/retrovirus_sources.tsv"
[ -s "$SRC" ] || { echo "missing $SRC" >&2; exit 1; }
mkdir -p "$D/gb"

EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
n=0
while IFS=$'\t' read -r id acc kind tsd tsd_source expect verify desc; do
  case "$id" in ''|\#*) continue ;; esac
  out="$D/gb/$acc.gb"
  if [ -s "$out" ]; then
    echo "have   $id ($acc)"
    continue
  fi
  echo "fetch  $id ($acc)"
  # GenBank flatfile: the builder needs the LTR feature table, not just the sequence, to find
  # the provirus termini -- so rettype=gb, not fasta.
  curl -fsSL --retry 3 -o "$out.tmp" \
    "$EUTILS?db=nuccore&id=$acc&rettype=gb&retmode=text"
  # NCBI returns 200 with an HTML/empty body for a bad accession; a real flatfile starts LOCUS
  if ! head -1 "$out.tmp" | grep -q '^LOCUS'; then
    echo "  !! $acc did not return a GenBank flatfile (bad accession?); see $out.tmp" >&2
    exit 1
  fi
  mv "$out.tmp" "$out"
  n=$((n+1))
  sleep 1          # NCBI E-utilities: <= 3 requests/s unencumbered, 1/s is polite
done < "$SRC"
echo "fetched $n new record(s) into $D/gb"
