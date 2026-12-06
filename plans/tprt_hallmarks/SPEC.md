# TPRT-hallmark overhaul — shared spec (branch `tprt-hallmarks`, base `PEAR-TREE2`)

This file is the **contract between parallel work packages**. If you need to deviate
from a format below, change this file in the same commit and say so in your report.

## Decisions already made by Jeremy (do not re-litigate)

- Base is `PEAR-TREE2`. Human only (mouse later). No UMIs, no hybcap.
- Discovery BAMs may be **GRCh38, hg19 or hs1**; we never lift BAMs. All *remapping*
  (combine/annotate bowtie2/minimap2) is against **hs1**. Libraries therefore need to be
  sequence-based, with coordinates recorded in hs1 (primary) and hg38 (documentation).
- New tools allowed: `minimap2`, `edlib`, `parasail` (and their Python bindings
  `mappy`, `edlib`, `parasail`). Keep bowtie2/HMMER where they already work.
- ">= 2 independent fragments per breakpoint" is enforced **after combine, pooled across all
  colonies of a patient**, and applies to **every junction including the poly-A/3' end**.
  Discovery must therefore pass single-fragment per-sample evidence through (configurable).
- **0x400 reads are dropped** (discovery honours markdup everywhere, incl. the poly-A path via
  `drop_dup_in_polya_path`); combine adds a second, more lenient dedup from the reads for the
  duplicates markdup missed. (Corrected by Jeremy 2026-10: "ignore dupmark" meant *also* dedup
  downstream, not *keep* flagged reads.)
- Always fetch the mate of every evidence read.
- Consensus building must be **indel-aware**, especially in homopolymers / poly-A
  (Illumina SBS gives poly-A length jitter; the 3'-beyond-poly-A sequence must survive).
- Translocation bridges / chimeric bridges (Zumalave 2026) are **out of scope** this round.
- Old analysis/ artefact data are gone; calibrate on the simulators + test/fullstack.

## Insertion-type vocabulary (used by docs, simulator truth, and annotate output)

`element`: `L1`, `ALU`, `SVA`, `PSEUDOGENE`, `POLYA_ONLY` (solitary poly(A/T)),
`ORPHAN_TD` (3' transduction with no element sequence), `NON_TPRT`, `UNKNOWN`.

`structure` (5' end of the element, needs 5' junction coverage, else `5P_UNRESOLVED`):
`FULL_LENGTH`, `TRUNCATED_5P`, `INVERTED_5P` (twin priming), `INVERTED_5P_SWITCH`
(twin priming + additional internal inversion/switch), `5P_UNRESOLVED`.

`tags` (comma list, any combination): `TD3P` (partnered 3' transduction), `TD5P` (SVA 5'
transduction), `TD3P_SOURCE=<source_id>`, `NOVEL_SOURCE`, `TEMPLATED_LOCAL` (short non-element
template from <=15 bp of the site embedded), `PREMRNA_COINSERT`, `TSD_DELETION` (target-site
deletion instead of duplication), `EN_INDEPENDENT` (no TSD, no poly-A, both ends truncated),
`L1_MED_DELETION`, `L1_MED_DUPLICATION`, `FOLDBACK_INVDUP_5P`, `CHIMERIC_ENDS` (5'/3' ends
from incompatible elements — artefact indicator), `EXON_JUNCTION` (pseudogene proof).

Literature catalogue (16 types) lives in `docs/insertion_types.html`; out-of-scope types are
shown there but marked.

## Data flow and new files

```
discovery (Rust, per sample)
   <sample>.txt.gz                (UNCHANGED format)
   <sample>.txt.gz.evidence.tsv.gz  NEW sidecar, one row per evidence read (incl. mates)
combine_insertions (Python, per patient)
   <patient>.combined.txt.gz      (UNCHANGED format; consensus now indel-aware)
   <patient>.genotyping.txt.gz    (UNCHANGED)
   <patient>.insertions.evidence.tsv.gz  NEW: per insertion junction pooled stats + consensus
   <patient>.insertions.reads.fa.gz      NEW: pooled reads+mates per insertion (for annotate)
annotate_v2 (+ new tools/rte/ package)
   existing table + new columns (see below)
```

### `<sample>.txt.gz.evidence.tsv.gz` (discovery → combine)

Header line, tab-separated, one row per read record:

| col | meaning |
|---|---|
| `locus` | the discovery locus id exactly as in the `.txt.gz` record name (`contig:L-R`) |
| `side` | `LEFT` / `RIGHT` |
| `role` | `CLIP` (junction-clipped read), `POLYA` (poly-A read placed by mate), `MATE` (mate of a CLIP/POLYA/DISC read), `DISC` (discordant anchor), `SHORT` (read crossing the junction by only 1..`short_overhang_max` bases: junction-side soft clip < 12 or aligned through; collected, judged by combine), `SPAN` |
| `frag` | 64-bit hash of qname (hex) — links a read to its mate; same fragment ⇒ same value |
| `r12` | 1 or 2 |
| `flag` | raw SAM flag (dup bit kept for diagnostics only) |
| `ref` / `pos` / `strand` | alignment of this record (0-based pos; `*`/-1 if unmapped) |
| `outer` | unclipped 5' end of this read on the reference (soft clips included) |
| `mref` / `mpos` / `mstrand` | mate alignment from the record (`*`/-1 if unmapped) |
| `tlen` | SAM TLEN |
| `mapq` | MAPQ |
| `cigar` | CIGAR |
| `clip_at` | read offset of the junction (CLIP only, else -1) |
| `seq` / `qual` | full read sequence in **reference-forward orientation** + phred+33 |

Caps: `max_mates_per_breakpoint` (default 50) and `max_evidence_reads_per_breakpoint`
(default 200) per side; when capped, keep a deterministic subset.

**As implemented (discovery worker, Rust) — read this before parsing the sidecar:**

- **Path**: `<out>.evidence.tsv.gz` next to the other sidecars, i.e.
  `<sample>.txt.gz.evidence.tsv.gz` (the wrappers rename `$TMP.<ext>` → `$OUT.<ext>`; a
  `<sample>.evidence.tsv.gz` name could not survive that rename). gzip, one header line.
- `frag`: FNV-1a 64-bit hash of the qname, 16 lowercase hex digits.
- `r12`: 1/2 from flag 0x40/0x80 (0 for unpaired input).
- `pos`/`outer`/`mpos`: 0-based. `outer` = 0-based *inclusive* coordinate of the read's 5'
  base incl. soft clips (hard clips skipped): `pos - leading_softclip` on `+`,
  `aln_end - 1 + trailing_softclip` on `-`. Unmapped record: `ref *`, `pos -1`, `strand *`,
  `outer -1` (its `seq`/`qual` are still written). Mate unmapped: `mref *`, `mpos -1`, `mstrand *`.
- `seq`/`qual`: exactly as stored in the BAM (= reference-forward for mapped records); `*` if absent.
- `clip_at`: offset of the junction in the stored `seq` (LEFT clip: leading soft-clip length;
  RIGHT clip: `len - trailing soft-clip length`); `-1` for non-CLIP rows.
- Rows per locus, LEFT then RIGHT; per breakpoint side `CLIP` rows, then `DISC`, then `SHORT`,
  then `MATE`.
  A poly-A end writes `POLYA` + its anchoring `MATE` for the paired poly-A read **and** every
  other poly-A read of the same clip side within `cluster_window` (pooled poly-A end).
- `CLIP` = every read of the clustered junction (incl. supplementary records and reads off the
  modal position), not only those that passed the consensus floor.
- `DISC` = primary, MAPQ ≥ `min_mapq`, non-proper pair whose mate is unmapped / on another
  contig / > `discordant_max_tlen` away / same strand, pointing into the insertion: a REVERSE
  anchor starting ≥ B−5 and ending ≤ B+`sidecar_disc_span` for a LEFT junction at B, a FORWARD
  anchor ending ≤ B+5 and starting ≥ B−`sidecar_disc_span` for a RIGHT junction. Independent of
  `discordant_anchor`. Fragments already present as CLIP are not repeated as DISC.
- `MATE` = the primary mate record (not supplementary). Without `fetch_all_mates`: mates of the
  legacy `has_mate` orientation only (LEFT reverse / RIGHT forward CLIP reads). With it: mates of
  every CLIP and DISC read. A mate already present as a primary CLIP record is not repeated.
- `SHORT` (`short_overhang_evidence`, default false; true in `.tprt`) = primary, MAPQ ≥
  `min_mapq`, non-0x400 reads of an emitted breakpoint side that (a) carry a junction-side soft clip
  of 1..11 bases whose alignment starts (LEFT) / ends (RIGHT) within ±`short_overhang_window` (3) of
  the breakpoint B, or (b) have no junction-side soft clip and are aligned 1..`short_overhang_max`
  (20) bases past B into the would-be clip side while still crossing B (far-side clips allowed).
  Fragments already present as CLIP (same frag + r12) are skipped. `clip_at` = read offset of the
  junction computed from B and the CIGAR (also for unclipped reads; `seq[:clip_at]` is the LEFT
  overhang, `seq[clip_at:]` the RIGHT one). Cap `max_short_per_breakpoint` (100), lowest
  (frag, flag). With `fetch_all_mates` their primary mates are added as `MATE` rows (separate cap
  `max_short_per_breakpoint`, so the CLIP/DISC mate subset is unchanged). Many SHORT rows are
  reference-allele reads (e.g. reads through a TSD); combine keeps only those whose overhang
  matches the insertion consensus and differs from the reference.
- `SPAN` is reserved but **not emitted yet** (needs the D2 fragment-spanning-pair work, not on
  this base).
- Caps per side: CLIP+DISC ≤ `max_evidence_reads_per_breakpoint` (CLIP first), MATE ≤
  `max_mates_per_breakpoint`; subset = lowest (frag, flag) / (frag, r12) — deterministic and
  independent of `--threads`.
- Extra key: `sidecar_disc_span` (500).
- Locus ids are exactly the `.txt.gz` record-name prefixes; the set of loci in the sidecar
  equals the set in the `.txt.gz` (sub-floor partners of the dormant Feature-A rescue carry
  CLIP rows but no MATE/DISC).
- `ignore_dup_flag = false` (default and `.tprt`): the clip path, mate pass, sidecar and every
  pairing mode drop 0x400; the low-MAPQ poly-A path never checked it (legacy, byte-identity)
  unless `drop_dup_in_polya_path = true` (`.tprt`), which applies the same drop rule there. With
  `ignore_dup_flag = true`, dups are kept everywhere (diagnostics only; not the pipeline mode).
- `min_evidence_fragments_per_sample`: distinct qname hashes among the reads supporting the
  modal position (± `evidence_window`); `adaptive_evidence` scales it like the read floor
  (`max(base, round(base·local/median))`). With floor ≤ 1 a single-read cluster takes the normal
  consensus path (not only the poly-A rescue). Also fixes the LEFT `n_reads` double count (only
  in this mode; the legacy value only feeds the off-by-default Feature-A rescue).

New discovery config keys (default values keep the current FASTQ output byte-identical):
`evidence_sidecar` (false), `fetch_all_mates` (false), `ignore_dup_flag` (false),
`min_evidence_fragments_per_sample` (unset ⇒ current read floor). `cluster/config.discovery.*`
for the new pipeline mode sets: sidecar=true, fetch_all_mates=true, ignore_dup_flag=false,
drop_dup_in_polya_path=true, min_evidence_fragments_per_sample=1, plus the pairing modes and
SHORT keys below. The poly-A single-read rescue stays in discovery (it is the pooled rule in
combine that enforces >=2).

### Pairing modes and locus names (discovery → combine → annotate)

The legacy pairing joins a LEFT and a RIGHT breakpoint only when `R − L` is a 2–40 bp TSD
(`tsd_min`/`tsd_max`), else tries a poly-A read. The TPRT modes run **after** that loop, per
contig, on the breakpoints it left unpaired (free, or only used in a Bp+polyA emission — a Bp+Bp
pair supersedes and removes that emission). Greedy one-to-one matching ordered by mode rank,
then |gap|, then position (deterministic); SPEC-8b applies to every pair. All keys off ⇒ output
byte-identical (verified md5 on test_data/test.bam and a val1 sim, default and `.tprt`-minus-modes
configs, incl. the evidence sidecar).

| mode (rank) | key | gap `R − L` | extra condition | locus name |
|---|---|---|---|---|
| target-site deletion | `max_target_site_deletion` (0=off; 30) | `[−max, −1]` | — | `contig:L-R` (L > R) |
| blunt / EN-independent | `allow_blunt_pairs` | `[0, tsd_min)` | — | `contig:L-R` |
| L1-mediated deletion | `max_l1_mediated_span` (0=off; 50000) | `[−span, −max_target_site_deletion−1]` | polarised | `contig:L-R` (L > R) |
| L1-mediated duplication | same | `(tsd_max, span]` | polarised | `contig:L-R` |
| one-sided | `one_sided_loci` | no partner | see below | `contig:L-oneside_L` / `contig:oneside_R-R` |

- **Polarised** = exactly one stored clip (junction-outward) starts with ≥ `l1_mediated_min_polya`
  (10) bases of ≥ 80 % T (the poly-A tail seen from the junction), and the other is a complex
  element clip (≥ 12 bp, no A/T-homopolymer start, not low-complexity).
- **One-sided** loci: a still-unpaired breakpoint with ≥ `one_sided_min_fragments` (2) distinct
  fragments in the sample, a poly-A/T-tail clip (`one_sided_require_polya`, `one_sided_min_polya`
  10), passing the SPEC-8 reference-tract slippage test **always** (whatever `slippage_filter`
  says) and a non-low-complexity flank. The missing end's token repeats the real coordinate
  (`oneside_<pos>`); it carries no reads. Solitary poly(A/T) is inherently one-sided: its 5'
  junction clip starts with poly-A in the non-TPRT orientation and is rejected at read level
  (`is_adapter` homopolymer rule), exactly the reference-tract slippage signature.
- Names stay numeric for every Bp+Bp mode; the mode is recoverable from `gap = R − L`
  (annotate: `gap < 0` and `|gap| ≤ 30` → `TSD_DELETION`; `gap < −30` → `L1_MED_DELETION`
  candidate; `gap ∈ {0, 1}` → blunt (`EN_INDEPENDENT` candidate if no poly-A); `gap > 40` →
  `L1_MED_DUPLICATION` candidate **or** a long-TSD artefact — identical geometry at discovery, so
  annotate must decide from element/poly-A/TSD-identity evidence). Far L1-mediated pairs are
  paired directly (not as two linked one-sided loci): on the simulator the only extra calls were
  the 4–5 `ART_LONG_TSD` loci, 0 stray pairs.
- `clip_slippage_junction_spare` (0=off; 20): SPEC-8b never rejects a pair whose stored clip starts
  with k structured bases (no homopolymer ≥ 8, ≥ 3 distinct bases). Short orphan-transduction tags
  followed by a long poly-A dragged the whole-clip entropy under 1.95 (the orphan TD misses).
- `foldback_filter` + `foldback_reference` (.2bit of the BAM's assembly) + `foldback_k` (20) +
  `foldback_min_short` (12) + `foldback_window` (50) — SPEC-9, on in both `.tprt2frag` deploy
  configs (2026-10-09). Cruciform hairpin fragments from enzymatic-fragmentation libraries (Ellis
  et al. 2021 Nat Protoc Fig. 3) carry a clip that is an inverted copy of the flank; their
  near-identical starts escape duplicate marking and so satisfy the ≥ 2-fragment rule. Verdict
  per clip breakpoint, in its STORED orientation (both sides read outward from the junction; the
  LEFT clip is reverse-complemented from `join` on): **clear** = the first `k` clip bases occur
  as an inverted copy within ±`window` bp → dropped; **possible** = a clip of
  `min_short`..`k`−1 bases wholly such a copy → dropped only when an opposite breakpoint it could
  pair with (RIGHT − LEFT in [−`max_target_site_deletion`, `tsd_max`]) is clear or possible.
  Low-complexity probes (entropy < 1.5 bits or a homopolymer ≥ 8) are never judged. Applied
  before pairing in `output`; the discordant rescue drops clear ones and refuses a pair of two
  possible ones. Discovery length-checks every contig shared by the BAM and the .2bit and exits
  on a mismatch. `stats.json` gains `foldback.rejected`. `--step foldback-scan --in <txt.gz>
  --config <cfg>` re-scores a finished discovery output without its BAM. PD45886 (27 colonies):
  353/489 private calls lose all discovery support, germline MEIs 2/2573.
- `.tprt` also turns on SENS-8 `short_polya_clip` (poly-A clip consensus shortened below 12 bp by
  SBS homopolymer jitter — the other orphan/partnered-TD miss mode).
- **combine**: `oneside_` tokens parse onto the Feature-A one-real-side types (`TYPE_*_DISC`,
  `Insertion.open_side` = `'LEFT'`/`'RIGHT'` names the end without evidence); intersect keeps them,
  one representative per name (longest real clip) with mates/files of all samples pooled; the
  real side goes through the clean-remap and clipped-remap filters and into combined.txt.gz; not
  genotyped yet (like Feature-A calls). Legacy Bp+polyA records stay parked unless
  `CONFIG['combine_insertions']['keep_polya_one_sided']` (False; can be switched on now that the gate
  skips the open side). **Done (integration worker):** `apply_evidence` skips `ins.open_side` (and
  Feature-A `TYPE_*_DISC` ends): only the real side is evaluated / written to the evidence TSV and
  it still needs ≥ `min_independent_fragments`. Short inserts: with
  `trim_far_flank_before_remap` (True in .tprt) the clip sent to the clipped-remap filter is cut
  where it runs into the OTHER junction's reference flank (RIGHT clip: first 20 bp of the LEFT
  record's aligned part; LEFT clip: rc of the last 20 bp of the RIGHT record's aligned part; cut
  only if ≥ 10 inserted bases precede it) — general, not only after a poly-A.

### Independence rule (combine)

**0x400 reads are dropped by discovery; combine applies a second, lenient dedup** (Jeremy,
2026-10-04 — supersedes "never from the 0x400 flag" for the discovery side: markdup's verdict is
trusted, combine only catches the PCR/optical copies markdup missed).

Per insertion junction, pooled over colonies **and over every discovery locus that
intersect_insertions merged into the insertion** (`Insertion.member_loci`, one
`(file, locus)` per merged record — colony A's `chr1:100-115` and colony B's `chr1:101-115`
pool when combine merged them):
1. Collapse records by (`sample`, `frag`) → one fragment (mates and supplementary of one
   template count once).
2. Lenient within-sample dedup. Same strand, read `outer` within ±`dup_coord_tolerance`
   (default 5 bp), junction (clip) position within ±tol for CLIP fragments, and then:
   * both mates placed: mate `outer`/`mpos` within ±tol on the same contig/strand **and** the
     sequences match leniently → duplicate (`n_dup_coord`);
   * neither mate placed: lenient clip-sequence match **and** lenient mate-sequence match
     (mate start may be shifted by up to tol bases) → duplicate (`n_dup_seq`);
   * exactly one mate placed → independent.
   Lenient sequence match = homopolymer-compressed sequences, cut right after the first A/T
   run ≥ `polya_min_len` (poly-A length jitter and the low-quality sequence 3' of a long poly-A
   never count), edit distance ≤ max(`dup_max_edit` (3), `dup_max_edit_frac` (0.02) × compared
   length). Compared: the outward junction clips for two CLIP fragments, else the full reads.
3. Fragments in different samples are independent libraries ⇒ independent, except exact
   identity of both outer coordinates AND sequence (flag as `cross_sample_identical`).
4. Junction supported iff `n_independent >= min_independent_fragments` (default 2).
   Applies to LEFT, RIGHT and the poly-A end. Config key under
   `CONFIG['combine_insertions']`.
5. SHORT overhang reads (sidecar role `SHORT`, `count_short_overhang`, default False, True in
   `.tprt`): a SHORT-only fragment counts for its junction only if (a) the junction has ≥ 1 full
   CLIP fragment (SHORT reads only ADD support, but may supply the second fragment), (b) its
   overhang (read bases past `clip_at`, outward) has ≥ `short_overhang_min_bases` (5) bases
   matching the junction-read clip consensus (built at depth ≥ 1, without SHORT reads),
   (c) ≥ `short_overhang_min_ref_mismatch` (2) overhang bases differ from the reference
   (`genome_2bit`) at the same positions and it matches the consensus better than the
   reference, (d) it is not a homopolymer continuing a reference homopolymer at the junction
   (≥ 80 % one base and ≥ 4 of the 6 adjacent reference bases on either side are that base).
   Used SHORT fragments then go through rules 1–3 like every fragment. SHORT reads never feed
   the consensus. Rejected SHORT fragments (and their mates) are dropped from all outputs.
6. Dedup refinements found in the E2E (`test/e2e`): a mate record with MAPQ < `dup_mate_min_mapq`
   (20) — a mate inside the element, multi-mapped onto a random paralog — is not a placement (the
   pair is judged by mate sequence); a read whose 5' end lies in the junction soft clip (LEFT clip on
   `+`, RIGHT clip on `-`) has a jittering `outer`, so 2 x tol applies there; a pair is also
   compared with one fragment seen from its other read (`Fragment.swapped`: one copy's CLIP read is
   the other copy's DISC/MATE read), so the within-sample loop no longer prunes by the primary's
   outer; full-read / mate sequences are compared allele-forward, the poly-A cut is tried from both
   ends (the junk after a long poly-A lies where the sequencer ended), and a pair is close when
   either the homopolymer-compressed OR the raw semi-global edit distance is within budget.
   E2E (qname truth): 14 duplicates missed, 217 false merges of 11,210 fragments, 0 artefacts kept.
7. SHORT reference test is indel-aware (edlib infix of the overhang in a reference window): a
   slipped homopolymer shows up as a deletion in an unclipped SHORT read and fooled the
   per-position test (157 SHORT-only junctions before, 18 after, in the E2E).
8. Sequence-only copy rules (PD41048, 2026-12-06: chr8:144027970-144027956, chr1:12648128-12648160,
   chr13:40684237-40684243 — one molecule counted as two fragments because the copies' OTHER reads
   could not be compared by placement). Tried after rule 2 and its refinements, both `n_dup_seq`:
   * failed mate (`_is_junk_mate_dup`): a mate record with < 1/3 of its bases outside low-complexity
     sequence (poly-G read 2) is neither a placement nor a sequence. The junction reads alone
     decide, strictly: same strand and junction, EXACTLY the same `outer`, whole read a copy.
   * template twin (`_is_template_twin`): the primaries are one read by placement (rule 2's strand /
     junction / `outer` test) and the mates are copies of one read BY SEQUENCE (`_copy_of`),
     wherever they were aligned. Tried for all four pairings of the two templates' reads. Covers an
     error-laden copy whose junction read was placed on the insert's source instead of being clipped
     (one copy a CLIP fragment, the other a DISC fragment), a mate unmapped in one copy only (was
     "exactly one mate placed → independent"), and a mate soft-clipped at a stutter indel.
   `_copy_of` = the two reads share an END (either orientation): ≤ 15 % mismatches at shift 0, or
   one indel ≤ 12 bp with ≥ 12 compared bases on each side, each side ≤ 15 % on its own and the first
   12 bases with ≤ 1 mismatch (inside a repeat a second molecule shifted by whole periods looks like
   a stutter copy everywhere but at its end). A read matching itself shifted by 1–6 bp (repeat,
   homopolymer) never qualifies. Thresholds are constants, not config keys. Not re-scored against
   the E2E qname truth (work dir gone); on the 43-junction parity fixture it adds one merge (a
   jittered copy whose mate was unmapped in one copy, byte-identical mate sequence).
   `cluster/somatic_table.py` `same_molecule` got the same two notions (`real_mate`, `stutter_copy`).

### Combine-level slippage / far-pair / fuzzy-merge filters (E2E problems #1, #3)

`src/combine_insertions_tprt_filters.py`, wired into `apply_evidence` / `intersect_insertions`;
every key defaults off in `src` (legacy and keys-off `.tprt` outputs byte-identical, verified),
on in `cluster/config.py.grch38.tprt`:

- `merge_tolerance_bp` (0; 8): intersect merges two-sided loci whose two breakpoints are both
  within tol of a heavier record's (most merged discovery records gives the name), if their clips
  agree shift-tolerantly; `oneside_` loci of the same real side within tol merge. Evidence of a
  member locus whose junction differs by d bp is re-anchored (`clip_at += d`). A surviving one-sided
  locus (discovery `oneside_` or split far pair) is folded into a surviving call with the same real
  junction (within tol) only AFTER the remap filters (`EvidencePool.absorb_one_sided`), its
  sidecar members restricted to that side (`Insertion.member_sides`).
- `polya_aware_clip_agreement` (False; True): the per-name clip agreement compares clips
  homopolymer-compressed and cut at their first A/T run >= 8 (poly-A length jitter and post-poly-A
  SBS junk dropped real loci).
- `slippage_reject` (False; True): a junction is reference-tract slippage when a homopolymer
  >= `slippage_min_ref_run_combine` (8) or period-2..6 repeat >= `slippage_min_str_len` (12) bp
  touches it and its junction-read clip consensus, after stripping the tract's continuation, has
  < `slippage_min_structured` (10) structured bases (`repeat_only`), is still >= 50 % the tract base
  (`repeat_junk`, post-homopolymer phasing junk) or continues with the outward reference
  (`repeat_shifted_reference`, first 12 bases); confirmed on the mate-extended consensus. The
  insertion is dropped (`fail_reason slippage:<side>(<why>)`) unless another, non-slipped junction
  carries element / transduction-source sequence (mappy, k=11, vs `rte_library` consensus.fa +
  flanks). One-sided loci have no other junction.
- `far_pair_strict` (False; True): gap < -30 or > 40 pairs need (a) a sense element hit on the
  complex clip (or >= 2 inside-element mates), (b) a poly-T-led clip on the other side that is not
  itself slippage, (c) no conflicting element class beyond the tail, (d) >= min_independent_fragments
  on both junctions, (e) consistent colonies (discovery breakpoints within tol: shared colony,
  symmetric difference <= max(1, 0.2 x union)). Failing pairs keep their poly-A junction as a
  one-sided locus (`far_pair_split`, True; `fail_reason split_from_far_pair:<why>`), else drop.
- `rte_library` ('resources/rte_library'): library for the element tests (combine section).

### `<patient>.insertions.evidence.tsv.gz` (combine → annotate)

One row per insertion junction: `insertion_id` (as in combined.txt.gz), `side`,
`n_reads`, `n_fragments`, `n_independent`, `n_samples`, `n_mates`, `supported` (0/1),
`clip_consensus` (indel-aware, lowercase clip / uppercase reference, same convention as
combined.txt.gz), `consensus_depth` (comma list per clip base), `polya_len_median`,
`polya_len_range`, `beyond_polya` (sequence 3' of the poly-A recovered by consensus, may be
empty), `beyond_polya_support` (independent fragments covering it).

Implementation notes (combine worker; `src/combine_insertions_evidence.py`, `src/indel_consensus.py`):
- Orientation: `clip_consensus`, `consensus_depth` (one value per lowercase clip base, same
  order) and `beyond_polya` are all **reference-forward**. "Beyond" = 3' of the poly-A in
  element sense: for a poly-A seen as an A-run going outward from the junction it is the
  sequence further out; for a T-run it is the sequence between junction and run (empty when
  the T-run starts at the junction). `polya_len_range` = `min-max` of trusted per-read runs.
- `supported` is `NA` when an input file contributing to the insertion has no sidecar
  (such insertions are never gated).
- `clip_consensus` here uses junction reads **and** overlapping mates (may extend through a
  short insertion into the far flank); the clip written to `combined.txt.gz`
  (`indel_aware_consensus=true`) uses junction reads only, so the clipped-remap filter is not
  fooled by flank sequence.
- Additive trailing columns (after the SPEC ones, order fixed): `polya_end` (0/1),
  `n_duplicates` (within-sample merges), `n_cross_sample_identical`, `fail_reason`,
  `consensus_stop` (`end`/`depth`/`disagreement`/`empty`), `n_dup_coord`, `n_dup_seq` (split of
  `n_duplicates`), `member_loci` (comma list of merged discovery loci when they differ from the
  insertion id, else `.`), `n_short_used`, `n_short_rejected`, `n_short_mate_inside` (used SHORT
  fragments whose mate is unmapped / elsewhere / MAPQ < 20), `n_independent_no_short`.
- Rows: surviving insertions first (combined.txt.gz order), then the ones slippage_reject /
  far_pair_strict dropped. **Pooled fragment gate off by default (2026-10-05):** discovery requires
  >= 2 distinct fragments per junction within one colony; `n_independent` / `supported` are reported,
  and drop a call only with `require_independent_fragments` = True. Combine evaluates in chunks from on-disk shards (`<stem>.evidence_shards/`, removed after)
  with `--threads` worker processes.
- Config (`CONFIG['combine_insertions']`): `require_independent_fragments` (False),
  `min_independent_fragments` (2; reported, consensus depth floor, gate threshold), `indel_aware_consensus`
  (False; True in .tprt), `dup_coord_tolerance` (5), `dup_max_edit` (3), `dup_max_edit_frac`
  (0.02), `polya_min_len` (8), `count_short_overhang` (False; diagnostic only),
  `short_overhang_min_bases` (5), `short_overhang_min_ref_mismatch` (2), `dup_mate_min_mapq` (20),
  `trim_far_flank_before_remap` (False; True in .tprt).

### `<patient>.insertions.reads.fa.gz` (combine → annotate)

FASTA, record name `insertion_id|side|role|sample|frag|r12`, sequence in reference-forward
orientation. Mates included. annotate builds the covered-element consensus from these.
As implemented: CLIP/DISC/SPAN/SHORT rows are written as stored (aligned at the site); MATE and
POLYA rows of paired reads are re-oriented to the allele from the pair geometry (FR pair:
opposite to the partner, whose strand is the 0x20 bit) — a mate stored on a paralogous element
copy or unmapped is otherwise in arbitrary orientation.

### Reference libraries — `resources/rte_library/` (committed; small) built by `tools/rte_library/build.py`

| file | content |
|---|---|
| `l1_intact.fa` / `.tsv` | L1Base hsflil1_8438 (146, GRCh38), oriented sense, with subfamily (rmsk), Ta/pre-Ta, hs1+hg38 coords |
| `alu_y_intact.fa` / `.tsv` | young near-full-length AluY* elements (rmsk filtered), sense |
| `sva_intact.fa` / `.tsv` | near-full-length SVA_A..F, sense |
| `consensus.fa` | per-class consensus built from the intact sets (`L1HS`, `L1PA2`, `L1PA3`, `ALU_Y`, `ALU_YA5`, `ALU_YB8`, `SVA_D`, `SVA_E`, `SVA_F`), sense, poly-A stripped; Dfam identities in `consensus_crosscheck.tsv`, Dfam sequences in `dfam_young.fa` |
| `consensus_landmarks.tsv` | `consensus feature start end note` (1-based incl.): L1 `5UTR ORF1 INTER_ORF ORF2 ORF2_EN ORF2_RT 3UTR POLYA_SIGNAL TA_DIAGNOSTIC`; Alu `A_BOX B_BOX LEFT_MONOMER A_RICH_LINKER RIGHT_MONOMER`; SVA `HEXAMER SINE_R POLYA_SIGNAL` |
| `active.tsv` | subset regarded as active/hot (L1HS-Ta, known hot sources) + per-element identity to class consensus |
| `transduction_sources.tsv` | source elements: id, class, hs1+hg38 coords, strand, reference/non-reference, evidence (paper), hotness, `origin` (last column: germline / somatic = a tumour-acquired insertion that became a source, Tubio 2014) |
| `flanks_3p.fa.gz` (+`.fai`/`.gzi`, bgzip) | 0–15 kb (L1) / 0–5 kb (SVA) downstream of each source (sense of the element), repeats soft-masked; record name = source id (`<id>/+`, `<id>/-` when the strand is unknown), description `hs1:chr:start-end(strand)` |
| `flanks_5p_sva.fa.gz` (+`.fai`/`.gzi`) | 5 kb upstream flanks of SVA sources (SVA 5' transductions), sense, ending at the SVA 5' end |
| `transduction_stats.tsv`, `manifest.tsv` | published transduction length distribution (+ Tubio 2014 S3 flank-validation hit rate); file sizes/md5 |
| `polymorphic_l1_candidates.tsv` | Tubio 2014 S7 TraFiC polymorphic L1 positions (hg19/hg38/hs1, carriers, status) — not sources; novel-source rule tier B input only |
| `README.md` | provenance, licences, rebuild command |

Documentation: `docs/transduction_sources.html` — includes how **novel sources** are accepted.

### Novel source rule (annotate)

A unique (non-repeat, MAPQ≥20 on hs1) inserted segment not in `flanks_3p.fa.gz` is a *credible
novel 3' transduction source* if, on hs1, it lies within 15 kb **downstream** (strand-aware)
of a reference L1 that is ≥5.5 kb and ≥ 95 % identical to the L1HS consensus (or of an L1
insertion called elsewhere in the same cohort), and the insertion carries TPRT hallmarks
(poly-A after the tag, TSD/EN). Report `TD3P_SOURCE=novel:<hs1 coords>` + `NOVEL_SOURCE` and the
source element's identity to consensus.

Refinement (rte_library worker, calibrated in `docs/transduction_sources.html`): identity =
`tools/rte_library/common.cons_identity(element, L1HS consensus)`. **Tier A** (credible) ≥ 0.98
(95 % of full-length L1HS ≥ 0.989; 95 % of published sources with daughters ≥ 0.991);
**tier B** (reasonably similar) 0.95–0.98 (L1PA2/young L1PA3; published minimum 0.966) — report,
but append to the library only with ≥ 2 independent daughters; < 0.95 → not a source. The tag
must be in source sense (poly-A after its distal end) and start within the window (flank offset
≥ 0); a distal end 10–35 bp past an AATAAA/ATTAAA in the flank (`pas_hexamers_3p`) is supporting.
Accepted sources are appended with `tools/rte_library/add_source.py`.

### annotate output — new columns

`element`, `structure`, `tags`, `covered_5p`, `covered_3p` (consensus coords of covered part),
`element_identity` (to nearest active element), `nearest_active`, `tsd_seq`, `tsd_len`,
`en_motif` (the 7-mer at the nick, strand-corrected), `en_mismatches`, `polya_len`,
`beyond_polya`, `tprt_score`, `tprt_points` (semicolon list `feature:+n`), `tprt_call`
(`TPRT` / `LIKELY_TPRT` / `UNCERTAIN` / `ARTEFACT_LIKE`), plus `rte_detail` (W3 addition:
`key=value;...` with consensus, covered intervals, strand, j5/j3 consensus positions, inversion
geometry `inv`/`fwd_start`/`inv_junction=del<n>|dup<n>`, `td_end` (transduction endpoint offset in
the source flank), templated distance, pre-mRNA hit, slippage note).

Conventions fixed by W3 (tools/rte): `tsd_len` > 0 duplication, < 0 target-site deletion (then
`tsd_seq` = `.`), 0 blunt. `en_motif` is the 7-mer at the nick in the `TTTTT/AA` frame (Flasch
2019), strand-corrected; `en_mismatches` counts mismatches to the PCAWG 5-mer `TTTT|R` (0–5,
bins 0–1/2/3/4–5). Novel sources are reported `TD3P_SOURCE=novel:<hs1 coords of the source L1>`.
Extra tag `PSEUDOGENE_CANDIDATE` (exon hits but no exon–exon junction read; element is then not
`PSEUDOGENE`). Columns appear only when `CONFIG['annotate']['rte_library']` is set; config keys
are documented in `tools/rte/annotator.py`.

### Format assumptions made by annotate (W3) on W2/W4 outputs

- `consensus_landmarks.tsv`: header `consensus feature start end`, **1-based inclusive** (as
  shipped in resources/rte_library; integration fix — W3 originally assumed 0-based half-open,
  the fixture was converted); optional. Feature names compare case-insensitively (SVA `HEXAMER`
  is used for FULL_LENGTH). Consensus sequences may end in a poly-A; the trailing A-run is
  excluded from the element.
- Young (active-subfamily) consensus = name matching `^(L1HS|L1PA[23]|ALU_?Y|SVA)` (config
  `young_consensus_regex`); other consensus records are treated as old/inactive controls.
- `active.tsv`, `transduction_sources.tsv`, `*_intact.tsv`: read by header, key column `id`.
  Source → intact element (for the "3' tag is the flank of the 5'-end element" bonus): column
  `intact_id` / `element_id`, else `l1base_id` (real library), else active.tsv `source_id`.
  active.tsv lists L1 only; for a class without active.tsv rows (Alu, SVA) every intact element
  counts as active (the intact sets are the youngest copies of the active subfamilies).
- `flanks_3p.fa(.gz)` / `flanks_5p_sva.fa(.gz)` records are named by source id (anything after
  `|`/whitespace ignored); `<id>/+` and `<id>/-` (strandless sources) map to `<id>`, the
  matching flank's strand is reported as `td_flank=source_strand=<s>` in rte_detail.
- `CONFIG['annotate']['rte_library']` may be relative (`resources/rte_library`): resolved against
  the working directory, else the repository root.
- Novel sources: tier A (≥ 0.98) scores `novel_source` (+1), tier B (0.95–0.98, or a
  `polymorphic_l1_candidates.tsv` position upstream, either orientation, when no reference L1
  qualifies) `novel_source_tier_b` (+0.5); tier in rte_detail `novel_tier`.
- Locus geometry → tags (gap = R − L of the numeric locus name, or the genome-located TSD):
  `[-rte_max_target_site_deletion (30), -1]` → `TSD_DELETION`; `< -30` → `L1_MED_DELETION`
  (element calls); `> 40` with an element + strand-consistent poly-A ≥ 10 (not both-sided, not
  chimeric) → `L1_MED_DUPLICATION`. Score: `tsd_gt50` is waived for `L1_MED_DUPLICATION` only with an
  EN motif ≤ 2 mismatches, no slippage and (gap > 150 or ≥ 2 colonies) — a long-TSD chimera
  (single molecule, modest overlap) keeps the penalty and the UNCERTAIN cap.
- evidence TSV: optional extra column `cross_sample_identical` (0/1); a `POLYA` side row is
  accepted and counted for `supported`.
- reads FASTA: every sequence, mates included, is in allele-forward (= reference-forward)
  orientation, so a mate's strand on the element consensus is the element strand.
- Annotate round 2 (E2E_REPORT "Annotate round 2"): `TD5P_SOURCE=<id>` is emitted with TD5P;
  ORPHAN_TD carries TD3P; an exon-exon junction read makes the element PSEUDOGENE even when an
  Alu/L1 piece sits in the mRNA (`rte_detail rte_in_mrna=`), structure from the 5' insert vs the
  spliced transcript; a local template <= 250 bp from a breakpoint is TEMPLATED_LOCAL, 250 bp -
  `rte_wide_window` (10 kb) PREMRNA_COINSERT (`premrna=local:...`, no gene model needed); a
  sense>anti switch read behind a sense 5' piece is INVERTED_5P_SWITCH; an inverted copy of the
  5' flank abutting the junction is FOLDBACK_INVDUP_5P. Tag evidence thresholds live in
  `tools/rte/structure.py` DEFAULTS (`td_*`, `templated_*`). New config keys:
  `rte_exon_annotation` (exon track on `remap_2bit` for the junction cores; default
  `exon_annotation`), `rte_wide_window`, `count_insertion_call` (annotate_v2 counts the
  genotyper's `insertion` call as a carrier; default = on iff `rte_library` is set).

### TPRT point system (annotate, `tools/rte/score.py`) — design targets

Additive, every feature reported. Positive: TSD 4–25 bp with sequence identity (strong) or
TSD_DELETION ≤ 20 bp (weak); poly-A ≥ 10 at the 3' junction on the strand-consistent side;
**covered 3'-beyond-poly-A sequence (consensus extends past the poly-A into flank/transduction
— extra points, more if ≥2 independent fragments)**; EN motif at the nick (TTTT/AA-like, by
mismatch bin 0–1 / 2 / 3); 5' and 3' junction element classes concordant (or the 3' tag is
the transduced flank of exactly the element at the 5' end); high identity to an active element;
twin-priming junction ≥ 590 bp into L1; exon–exon junction for pseudogenes; independent
fragment count and number of colonies. Negative (artefact): poly-A at both junctions / slippage
context; chimeric ends; TSD > 50 bp; old/inactive subfamily only; clip identical to the
adjacent reference (fold-back); recurrence across many unrelated loci; single-sample with
cross-sample-identical fragments. Calibrate thresholds on simulator truth (TP vs artefact).
