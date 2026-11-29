# Insertion review app

Local Flask + vanilla-JS app: one page per insertion, ONE server for every patient run under a results root.
The interface contract (files, coordinate and strand conventions, JSON) is in [SPEC.md](SPEC.md).

```bash
cd /Users/jeremy/Documents/PEAR_TREE-review
venv/bin/python -m insertion_review prep-refs
venv/bin/python -m insertion_review serve --root /Users/jeremy/Documents/hsc_results --port 5055
```

Then open http://127.0.0.1:5055/: the patient list (every dir under `--root`, depth <= 2, holding a
`<P>.combined.txt.gz`; a nested `X/<P>/` run is listed as `X`, e.g. `PD45886_foldback2`). A run loads on
first open (`--open KEY ...` loads some at startup, `--open all` every run, including ones copied in later) and is served at `/p/<KEY>/`. Its first load builds
`<results>/.review/<P>.sqlite` (~30 s for PD51635, ~1 min for PD56961). Reviews (TP/FP/unsure + note) go to `<results>/.review/<P>.reviews.sqlite`,
which a rebuild never touches; the same file holds the reviewer annotation override (a class from the dropdown or
free text, plus a note) set in the locus header next to the read-only pipeline class. Overrides show as a dashed
`✎` pill (pipeline class struck through) in the list, header and tree; the nav `export` link downloads
`api/reviews.tsv` with pipeline and reviewer columns side by side. Pipeline output files are never modified. Keys: j/k or ←/→ = prev/next, 1/2/3 = TP/FP/unsure, 0 = clear, n = note,
l = list, ? = help. `?fixture=1` renders a mock locus without a backend.

References (hs1): `/Users/jeremy/Documents/insertion_review_refs/` holds hs1.2bit, hg38ToHs1 chain,
hs1.ncbiRefSeq.gtf.gz and `prepared/` (tabix rmsk + transcripts). The hg19ToHs1 chain is in ~/.pyliftover. RepeatMasker comes from
rates_and_mpn_trees/mpn_trees/annot_support. venv deps: flask pysam pyliftover py2bit edlib mappy numba numpy pandas.

Caveats:
- Genome-wide clip hits are the farm's `insertionsonly.bam` PRIMARY hit only. `-F 2308` dropped the
  secondaries, so we show MAPQ + AS/XS (unique / multi) and no hit counts. Only ~12k of 64k loci have one.
  Clips without a hit get no 20 kb window.
- Window placement of clips and mates, and the best-fitting RTE, are computed locally (numba Smith-Waterman).
- Orientation: `<P>.fq.gz` / insertionsonly `:L` sequences are the reverse complement of the combined clip.
  On a − strand hg38→hs1 chain, clip sides are relabelled by hs1 position (`discovery_side` keeps the original).

Somatic filter: list `somatic = all tiers / tier X` (or nav link / key `s`) shows only the rows of `<P>.somatic.xlsx`
(sheet `somatic`, in xlsx order), including combined-only loci; each page shows the tier and the full xlsx row.
Needs openpyxl in the venv.

Tree page (`#/tree`, nav link or key `t`): the patient tree (`patients/*/<P>/<P>.tree`) with every reviewed
insertion (TP by default; unsure/FP toggles) on the branch above its carriers' MRCA (joint.tsv carriers, else the
somatic xlsx), non-monophyletic carrier sets flagged, and the TP53 clades from ~/Documents/TP53_HSPC_trees/index.tsv shaded.

Tests: `venv/bin/python tests/test_genome.py`, `tests/test_align.py`, `tests/test_data.py`, `tests/test_tree.py`.

Insert reconstruction (`#/reconstruct/<id>`, button "reconstruct insert ▸" in the locus header or key `r`;
somatic loci only, `api/reconstruct/<id>`, insertion_review/reconstruct.py + static/reconstruct.js): assembles as
much of the inserted sequence as the reads allow and lays it out against the young-element consensuses
(L1HS, L1PA2, L1PA3, AluY/Ya5/Yb8, SVA_D/E/F from `resources/rte_library/consensus.fa`):
- junction contigs: R = up flank + R clip, L = L clip + down flank; the far end of each clip consensus is cut back to
  bases >= 2 reads support (never inside a poly-A/T), then extended base-by-base by column-majority over every read
  and mate that overlaps the contig end (>= 25 bp, >= 90 % identity outside homopolymers, >= 18 informative bp);
  contigs close on the far flank, merge on overlap, or meet inside the poly-A/T; contig bases that >= 3 reads
  contradict (>= 70 %) are polished.
- element: best total chain score (iterative local SW, both strands, poly-A masked); pieces the main element does not
  explain are chained against the other families (second element). An unclosed middle is filled from the consensus
  between the two facing segments (hatched, lower case; read-supported bases are upper-cased), else an N gap.
- segments: element (strand, consensus interval, per-base alignment), poly-A/T, unmatched pieces mapped near the
  site (+/- 5 kb, "local") or genome-wide (minimap2, "genomic"); events: inversion (strand switch, arm overlap/gap),
  tandem duplication / rearrangement / internal deletion (consensus jumps), 5' truncation, 3' end, 3' transduction
  candidate, contig conflicts; events across an unclosed middle say so.
- every read (clip, discordant anchor, mate) is aligned to the allele model on both strands: substitutions (coloured
  by base), insertions, deletions and unaligned ends (red) are drawn per read, pairs are drawn joined and checked
  (both +, span <= 1.2 kb); mates off the model are placed on the consensus and genome-wide.
- base-by-base panel: allele vs consensus mismatches, consensus bases missing, >= 30 % read-disagreement columns.
`IR_GENOME_MAP=0` skips loading the 9 GB minimap2 index (e.g. for a second test server next to the main one).
