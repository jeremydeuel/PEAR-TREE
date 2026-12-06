# SVA end-signature prototype — report (2026-12-06)

Analysis only. Nothing in `tools/annotate_v2.py` or `rust/peartree-rte` was changed.

## Bottom line

- On the reviewed somatic loci the joint end-signature keeps **4 of 4** real class-SVA calls and
  rejects **10 of 10** SVA false positives, and it creates **0** new SVA calls among the 2,257
  other reviewed loci (1,019 TP, 1,238 FP) and the 5,720 unreviewed non-SVA loci.
- It recovers **no** additional somatic SVA. The two loci the reviewer labelled SVA under another
  class (PD56961 chr8:133067895, PD57334 chr18:6797643) have no SVA sequence in either clip; their
  SVA evidence is in the mates.
- **A much simpler rule does the same on this truth set:** every one of the 4 TPs has a poly-A
  (>= 15 bp) at one junction and none of the 10 FPs has one (max 3 bp). The data cannot show that
  the hexamer / SINE-R / strand logic adds anything beyond "an SVA call needs the poly-A".
- The truth set is 4 positives and 10 negatives. That is enough to say the current SVA FPs are
  poly-A-less RTE promotions; it is not enough to set thresholds or to claim a recall gain.
- Recommendation: do not port it as a hard gate. Port two small pieces (below), behind config
  flags, and decide on the gate only after a farm A/B on the 1kG germline set.

## What was built

`sva_signature.py` scores each locus on both junctions, for each strand hypothesis:

| part | test |
|---|---|
| 3' junction | poly-A >= 10 bp ending at the junction; the sequence just upstream aligns to the last 150 bp of SINE-R (SVA_D/E/F in `resources/rte_library/consensus.fa`), ending within 45 bp of the consensus end, not A/T-rich |
| 5' junction | (CCCTCT)n cap: SW vs a pure hexamer array, >= 18 bp, identity >= 0.85, within 10 bp of the junction, period-6 autocorrelation >= 0.65 and not a homopolymer; or MAST2 exon-1 cap (SVA_F1; `mast2_exon1_cap.fa`, hg38 chr1:45803673-45804072); or SVA body starting at the junction, >= 25 bp at >= 0.90, beating the best Alu/L1 alignment |
| consistency | both ends on one strand; no poly-A at the 5' junction; TSD 2–40 bp for single-end calls; veto when the reference flank is itself SVA; conflict when the 3' upstream sequence is positively Alu/L1 |

Call levels: `BOTH_ENDS` (SINE-R tail + poly-A and a 5' feature), `3P_TAIL` (tail + poly-A + TSD),
`5P_CAP` / `5P_BODY` (5' feature + poly-A at the other junction + TSD).

Two sequence sources are scored: `clip` (the clip consensus, what `conclusion()` sees) and `ext`
(clip or the review document's reconstructed junction contig, whichever scores better).

`germline_check.py` runs the clip-only signature on germline (`joint_best` ROOT) loci of six local
run folders, as a sensitivity and cross-family check. It has no independent truth.

Reproduce:

```bash
python3 tools/sva_signature/sva_signature.py --docs /Users/jeremy/Documents/peartree_documents --out analysis/sva_signature/out
```

```bash
python3 tools/sva_signature/germline_check.py --runs /Users/jeremy/Documents/hsc_results --patients PD40667,PD48402,PD45534,PD43294,PD45887,PD49227
```

Outputs go to `analysis/sva_signature/out/` (`analysis/` is gitignored: patient-derived, local
only): `numbers.md` (tables plus every SVA-set locus with clips and contigs),
`germline_numbers.md`, `loci_scored.tsv`, `germline_discordant.tsv`. A copy of this run's outputs
is in the session notes folder named in the hand-over note.

## Truth set, stated plainly

8,017 loci after de-duplicating `AX001.peartree` / `AX001.reimport.peartree`; 2,291 reviewed.

| label | n | definition |
|---|---|---|
| SVA_TP | 6 | verdict TP and (class SVA with no contrary reviewer class, or reviewer class SVA) |
| SVA_FP | 10 | verdict FP and class / conclusion / re-class mentions SVA |
| unsure | 1 | PD43294 20:60896842 (the poly-G minisatellite case) |
| class SVA, TP, but not an SVA | 1 | PD42191 7:45650399, reviewer class "SV (non-TPRT)" |
| unreviewed, class SVA or SVA mention | 6 | |

The briefing's "10 TP" becomes 6 because the two AX001 SVAs are in both AX001 documents and
PD42191 7:45650399 is a real event that the reviewer says is not an SVA. Of the 6, only 4 are
currently classed SVA. Four positives is the whole basis for any recall statement here.

## Confusion table (ext signature; cells = signature calls / loci)

| current class | SVA_TP | SVA_FP | unsure | other TP | other FP | unreviewed |
|---|---|---|---|---|---|---|
| class == SVA | 4 / 4 | 0 / 5 | 0 / 1 | 0 / 1 | – | 1 / 5 |
| SVA mentioned, other class | – | 0 / 5 | – | – | – | 0 / 1 |
| no SVA mention | 0 / 2 | – | 0 / 16 | 0 / 1,019 | 0 / 1,238 | 0 / 5,720 |

Clip-only gives the same calls except that it does not confirm the unreviewed
Pair41 21:37582952 (its SINE-R tail is only in the contig). Levels (ext): 2 `BOTH_ENDS`,
2 `5P_CAP` among the TPs; 1 `3P_TAIL` unreviewed.

For comparison, the current class SVA on reviewed loci is 4 TP, 5 FP, 1 unsure, 1 non-TPRT SV.

## Loci whose call would change if the signature gated the SVA class

Would lose class SVA (11). Clips and contigs for each are in `numbers.md`, section A.

| locus | verdict | current conclusion | why no signature |
|---|---|---|---|
| PD44706 1:228257993 | FP | unknown; RTE: SVA_E, 5' end unresolved | no poly-A, no end feature |
| PD45889 1:179105060 | FP | unmapped complex; RTE: SVA_D, 5'-truncated | VNTR clip, no poly-A, flank is SVA |
| PD5117 20:52454373 | FP | unknown; RTE: SVA_F, 5' end unresolved | (TCCC)n / (CTTT)n low-complexity clips, no poly-A at a junction |
| Pair31 7:99986363 | FP | templated; RTE: SVA_E | no poly-A, no end feature |
| Pair31 4:124605571 | FP | SVA (composite: right SVA 52b) | VNTR clip, no poly-A, flank is SVA |
| PD43294 20:60896842 | unsure | artefact; RTE: SVA_E, full-length | poly-G: hexamer test fails (homopolymer), no poly-A |
| PD42191 7:45650399 | TP, reviewer: SV (non-TPRT) | unknown; RTE: SVA_E | GAGGTGATGGTGGAGGTG minisatellite, no poly-A |
| Pair38 19:2165391 | unreviewed | SVA (composite: left SVA 60b) | 57 bp SINE-R body hit, but no poly-A and a 20 bp deletion at the site |
| Pair38 X:73630498 | unreviewed | SVA (composite: left SVA 33b) | no poly-A, no end feature |
| Pair41 3:9339579 | unreviewed | templated; RTE: SVA_D | no poly-A, no end feature |
| Pair41 4:154384488 | unreviewed | unknown; RTE: SVA_F | no poly-A, no end feature |

Would gain class SVA: none in the review documents.

Kept: AX001 chr17:65435349, AX001 chr13:46584009, PD40667 chr9:113650098 (hexamer cap + poly-A;
two also have the SINE-R tail in the contig), PD49227 11:73527403 (MAST2 cap + poly-A),
and unreviewed Pair41 21:37582952 (88 bp SINE-R tail at identity 1.0 + 55 bp poly-A + 25 bp TSD).

The other five SVA_FP loci are not class SVA today (class unknown / not annotated / ALU with an
SVA re-class); the signature does not call them either. Five of the ten FPs sit inside a
reference SVA (flank is SVA): VNTR slippage, not insertions.

## Does it separate the 10 FP from the TPs? Does it recover anything?

Yes for separation, no for recovery, with two caveats that matter more than the result:

1. Poly-A alone separates them identically (TP poly-A 15–91 bp; FP 0–3 bp). All five class-SVA FPs
   and the unsure locus entered the class through the RTE promotion (`...; RTE: SVA_x, ...`) or
   through `SVA (composite: right SVA 52b)` with no poly-A, i.e. the `sva_dominant and hex_any` /
   `sva_both` paths of `_sva_conclusion()` and the RTE override.
2. The MAST2 template was added because of PD49227 11:73527403, so that TP is not an independent
   test of the MAST2 arm.

## Germline cross-check (six local runs, clip-only, no independent truth)

Evaluable loci (both junctions have a parseable clip and flank): 41,006; 32,847 were not
evaluable from `insertions.evidence.tsv.gz` alone.

| class | n | signature calls |
|---|---|---|
| SVA | 1,180 | 154 (13.1%) |
| ALU | 7,350 | 4 |
| LINE1 | 2,568 | 0 |
| unknown | 7,430 | 13 |
| artefact | 975 | 1 |
| SV_DUPLICATION, microsatellite, templated, deletion, pseudogene, other | 21,503 | 0 |

Class-SVA loci by how they became SVA:

| source | tprt_call | n | signature calls |
|---|---|---|---|
| annotate composite rule | TPRT | 126 | 103 (82%) |
| annotate composite rule | LIKELY_TPRT / UNCERTAIN / ARTEFACT_LIKE | 81 | 6 |
| RTE-promoted | TPRT | 288 | 45 (16%) |
| RTE-promoted | LIKELY_TPRT | 685 | 0 (0%) |

Reading this:

- Cross-family specificity is good: 18 calls in 39,826 non-SVA germline loci (0.05%), and the ones
  inspected are SVAs the pipeline misses, not false SVAs: SVA_F1 elements with the MAST2 cap that
  are classed `unknown` (for example 19:42150225 in PD43294, PD45887 and PD49227), and an SVA 3'
  tail classed `AluSc` (chr15:45697481 in PD45534 = 15:45989679 in PD49227).
- 929 of the 1,026 uncalled class-SVA loci have no poly-A in either clip. Either most germline
  class-SVA loci are not SVA insertions (the `rte-lowcomplexity` work found RTE-assigned SVA
  falls from about 259–310 to 122–141 per patient with 1kG SVA recall unchanged at 41), or the
  clip consensus misses the poly-A. This check cannot tell which.
- 154 calls over six patients is about 26 per patient, against about 41 1kG SVAs per patient in the
  earlier A/B. A hard clip-only gate would therefore plausibly lose a third of true germline SVAs.

Three thresholds were adjusted after looking at germline class-SVA loci (not at the review
verdicts): the period-6 floor 0.75 -> 0.65 (real caps carry GGGAGACG interruptions), a second tail
criterion (>= 30 bp at >= 0.80, because clip-consensus far ends are low depth), and "conflict"
now requires a positive Alu/L1 match. An A/T-content cap on the tail was added because (AAATA)n
microsatellites matched the A-rich end of the SVA_F consensus. The somatic calls were the same
before and after, except PD49227 11:73527403 in ext mode.

## Side finding to check

PD49227 11:73527403-73527418, reviewed TP/TP as a private somatic SVA_F1 (1 carrier, 422
wild-type), is present at the identical coordinates as a germline locus in PD45887 (27 of 27
colonies, class `unknown`, element SVA, TRUNCATED_5P). An identical insertion in an unrelated
donor's germline points to a polymorphism reaching one PD49227 colony by contamination or index
hopping, or to a germline het missed in the other colonies, rather than a new somatic event. Not
investigated further here.

## Recommendation

Worth porting in part, not as specified.

1. **Add the MAST2 exon-1 cap to the RTE consensus library** (and an SVA_F1 entry). This is the one
   place the signature finds real elements the pipeline misses (germline SVA_F1 classed
   `unknown`), and it removes the "cap unmatched" display in the review app. Low risk.
2. **Make poly-A a requirement for the SVA class**, in both `_sva_conclusion()` (drop the
   `sva_both` and `sva_dominant and hex_any` no-poly-A paths, i.e. behave as
   `require_polya_hallmark` for SVA only) and in the RTE promotion to class SVA. On the review set
   this removes 5 of 5 class-SVA FPs and the unsure locus and keeps 4 of 4 TPs. It is simpler than
   the signature and is what the data actually support.
3. **Use the end-signature as evidence, not a gate**: an `sva_ends=BOTH_ENDS|3P_TAIL|5P_CAP|5P_BODY`
   tag and TPRT points. In the Rust RTE tool most inputs already exist (`j3`, `j5`,
   `j5_feature=HEXAMER`, strand, `covered`); the new parts are "j3 at the consensus end, adjacent
   to the poly-A", the period/homopolymer test on the hexamer (this alone rejects the PD43294
   poly-G case), and the reference-flank-is-SVA veto. It works better on assembled junction
   contigs than on clip consensus (2 of 4 TPs reach `BOTH_ENDS` only with the contig).
4. Not worth doing: a clip-only hard gate in `annotate_v2.py`. The clip is all poly-A at the 3'
   junction in most real SVAs, so the SINE-R tail is usually invisible there.

The two reviewer-SVA TPs that nothing recovers need mate evidence (PD56961: 9 SVA mates), which is
a different feature from this one.

## What a farm A/B on the 1kG germline set still has to show

- 1kG SVA recall (hs37d5 truth, per patient) with poly-A required for class SVA, against the
  current build: the number to hold is the about 41 class-SVA 1kG loci per patient. Report how
  many 1kG SVAs have no poly-A in either clip consensus, since those are what the rule loses.
- The same for the signature levels: what fraction of 1kG SVAs reach `BOTH_ENDS` / `3P_TAIL` /
  `5P_CAP` on clips and on RTE contigs, to decide whether the tag can carry TPRT points.
- Class-SVA loci outside 1kG, before and after: the expected effect is a large drop in
  RTE-promoted `LIKELY_TPRT` SVA (685 of 1,180 evaluable here, none with a signature).
- That 1kG ALU and LINE1 recall do not move, and how many 1kG SVAs currently classed ALU or
  `unknown` change class with the MAST2 cap and the SINE-R tail test.
- The 9x10 specificity set, for the FP side on GRCh38.
- Interaction with the unmerged `rte-lowcomplexity` branch (DUST and tandem gates), which targets
  the same poly-G / minisatellite FPs from the other direction; the A/B should run both ways.
