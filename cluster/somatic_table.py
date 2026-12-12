#!/usr/bin/env python3
"""Annotated Excel table of a patient's somatic insertion candidates (stdlib only, no openpyxl).

Candidates = loci the genotype2 joint step places on a tree branch below the root (clade or
private), plus the loci the legacy run's tree_fit calls private or phylo-consistent shared, plus
the known insertions. One row per locus with: the joint verdict and per-carrier reads (genotype2),
tree_fit's class on both genotypers, the annotate_v2 annotation (element class, TPRT call/score,
TSD, poly-A, insertion site), whether it is a known insertion, and a priority tier.

Artefact checks cap a call at tier D and say why in tier_note:
  * phylo_violating   tree_fit (genotype2) labels the locus phylo_violating
  * scattered alt     a private call with alt reads in more than --max-noncarrier-colonies other colonies
  * local origin      (--genome) every clip is reference sequence within --local-window bp and the
                      mates lie in the flanks: nothing was inserted (template switch between nearby
                      repeat copies, small del/dup) -- PD37580 lo0077's six L1 "insertions"
  * poly-A tract      (--genome) the "TSD" is a reference single-base run >= 10 bp (both breakpoints within
                      2 bp of its ends) and no clip is RTE sequence: read-through of a reference Alu's
                      poly-A, clipped into extra A's / post-homopolymer junk (the somatic "Alu-in-Alu"
                      FPs, 2026-10-20). Only ONE breakpoint on a tract end is noted as a flag, not capped
  * low allele frac.  the carriers' pooled alt/(alt+ref) rejects a heterozygote (one-sided
                      beta-binomial p < --het-alpha, expected b/(1+b) with the joint reference bias
                      b, overdispersion --het-rho): a colony is clonal, so a real event sits near
                      50 %. PD45886's private calls pooled 0.23 vs 0.52 for germline hets; the test
                      caps 1.2 % of germline carrier calls.
                      The counts are overdispersed (Pearson chi2/df = 1.16), so a plain binomial
                      (--het-rho 0) is anti-conservative where it has most power: on the 214
                      orthogonally validated somatic insertions of PD49229 it demotes 7.0 % of TRUE
                      insertions, rising with depth (1 % under 15 reads to 29 % over 40,
                      Cochran-Armitage P = 0.003) while their allele fraction stays flat.
                      --het-rho 0.005 restores the nominal rate (5.1 %) and releases only loci at
                      allele fraction >= 0.45 (4 in PD49229, all validated true insertions; 0 in
                      PD45886 / PD56961 / PD37580), leaving the 0.18-0.27 artefact band fully capped.
                      Note the measured expectation there was 0.616 vs the 0.648 the germline-het
                      refbias gives; that gap is NOT transferable -- a ~5 kb provirus is not an Alu --
                      so the fix is the dispersion term, not a new b
                      EXEMPT (flagged, not capped) when both clips are >= 50 bp AND the carriers pool
                      >= 5 alt reads: on the reviewed calls of 45 runs (2026-12-05) the test alone had
                      demoted 48 true insertions (22 validated vector insertions) with 224 FPs; the
                      exemption releases 29 of the 48 and 5 of the 224. A long clip on both ends with
                      >= 5 reads is not the 2-3-read artefact band the test was built for
  * short clip cap    (--insertions-dir) the SHORTER of the two clip consensuses decides (reviewed calls of 45
                      runs, 2026-12-05: 1203 FP, 860 vector TP, 132 other TP; of the 429 FPs then still in
                      tiers B/C these cap 215, with 2 of the 98 non-vector TPs and no vector insertion):
                        - < 15 bp, any class                                            (114 FP / 0 TP over all tiers)
                        - < 50 bp, <= 2 carriers, class unknown / not annotated / templated_insertion /
                          non_RTE_SV / artefact / microsatellite                        (600 FP / 3 TP)
                        - < 30 bp, <= 2 carriers, RTE class with no poly-A on either end (85 FP / 4 TP)
                      Clade calls (> 2 carriers) are only held to the first: the 3 TPs the second would
                      hit without that limit have 10-13 carriers. Vector insertions annotated before the
                      PROVIRUS_LTR class existed carry class `unknown` and 9 of them have a 37-46 bp clip
  * bp cluster        (--genome + --insertions-dir) a tier B/C call whose carrier colonies' reads show >= 2 OTHER
                      split-read breakpoints within 100 kb AND a clip consensus places 30 bp - 100 kb from the site
                      (or >= 2 mates place 1 - 100 kb away): one of several chimeric junctions of a library-prep
                      template switch, not an insertion (Pair28 1:174500422, 11:72881660, 3:21533929; 2026-12-05).
                      Reads are placed gaplessly, near-exactly and outside soft-masked repeats on the discovery
                      genome (breakpoint_cluster; needs a masked .2bit, else not judged). On 9 GRCh37 runs (2026-12-07,
                      all calls, any tier): 0/901 reviewed TP, 76/456 FP (the review-app version on hs1
                      minimap2 placements: 6 TP, 228 FP). --no-breakpoint-cluster turns it off
  * hemizygous a.f.   (--copy-number + --tree) every carrier sits inside a clade that LOST the locus' region
                      (copy_number.tsv event `loss`), so a real insertion is in every remaining copy -- whether
                      it arose before the loss (on the kept homolog) or after it -- and the pooled allele fraction
                      must be near 1: the low-allele-fraction test then runs against 0.95 (odds x b, same rho /
                      --het-alpha) INSTEAD of the heterozygote. PD42191 (all 10 colonies below a trunk with
                      5q / 6p / 18 / 20 losses): the matched-normal trunk calls at 0.5-0.7 on 6p (HLA) and 18
                      are capped, the 5q ones at ~1 kept. LOH / cnLOH are not used: an insertion after a
                      copy-neutral LOH sits in one of two copies (0.5)

  python cluster/somatic_table.py --patient PD37590 --joint bias3.joint.tsv \
      --genotype-dir V2_refbias/genotypes --fit-v2 V2_refbias/fit/phylo_fit.tsv \
      --fit-legacy C_rust/eval/fit/phylo_fit.tsv --annotation C_rust/PD37590/PD37590.annotated.csv.gz \
      --known patients/colorectum/PD37590/known_insertions.tsv --out PD37590.somatic.xlsx

Hard rules (Jeremy, 2026-10-08) EXCLUDE a candidate (moved to the `excluded` sheet with the reason):
  * site gap          |TSD / target-site deletion| > 120 bp (MAX_SITE_GAP)
  * junction support  (Jeremy, 2026-12-07) no colony with >= 2 INDEPENDENT, AGREEING fragments on BOTH ends,
                      and (Jeremy, 2026-12-09) none with >= LONE_END_STRONG = 3 on one end and >= 1 on the other.
                      CLIP / POLYA reads count, next to >= 1 such clip also a SHORT overhang; a
                      DISCORDANT pair never counts. Fragments of an end must AGREE on >= 12 clip bases at
                      the same distance from the junction (<= 2 mismatches / indels; poly-A bases count,
                      so two fragments reaching only into the poly-A tail agree; a clip shorter than 12
                      bases agrees when all of it, >= 5 bases, matches exactly). Templates that share a
                      molecule end, or whose read AND mate agree within 5 bp (allele-forward shift,
                      R1/R2 ignored), are one molecule. (A 2 + 1 variant with a poly-A-only end counted
                      once was tried the same day and dropped: MIN_OTHER_END_FRAGMENTS,
                      POLYA_ONLY_END_IS_ONE.) A lone fragment on one end is accepted only when the other
                      end carries >= LONE_END_STRONG = 3 -- measured over the six SCD gene-therapy donors'
                      1,218 validated provirus insertions (recovers 30 of the 38 the both-ends rule lost)
                      against the four transplant Pairs' 382 reviewed FPs (admits 4; a plain 2 + 1 admits 77,
                      73 of them 1 + 2).
  * short clips       (--genome) both clip consensuses <= SHORT_CLIP_BP and no MATE read of the locus
                      that is non-local (>= 30 bp of non-homopolymer sequence that does not place within
                      --local-window bp): no inserted sequence anywhere (Jeremy, 2026-10-09; PD45886:
                      180/489 private calls, 13/2573 germline MEIs)
  * fold-back         (--genome) BOTH clips begin, at the junction, with >= FOLDBACK_MIN_BP bp that are an
                      exact inverted copy of the reference within +-FOLDBACK_WINDOW bp: a hairpin fold-back at an
                      inverted repeat, nothing inserted. Judged on the junction-proximal bases only, so a clip
                      consensus that runs on into another read's bases, or a clip too short to map anywhere
                      ("unmapped" in the review app), is still caught; one such end alone is only flagged
                      (Jeremy, 2026-12-06; PD41048 chr2:124777237-124777233; local runs: 0/1522 tier A-C)
  * local rearr.      (--genome) every clip piece (split at homopolymers, >= 20 bp) is gapless reference within
                      20 kb at <= 1 % mismatch overall, one piece >= 100 bp from the site, poly-A < 40: a
                      template switch / fold-back onto a nearby, usually inverted, copy -- nothing inserted
                      and no colony with >= 4 junction fragments on both ends (a real local SV)
                      (Jeremy, 2026-11-29; Pair28 16:20071770; reviewed: 139/1054 FPs, 0/923 TPs)
  * Alu 3' end        (--genome) a breakpoint within 4 bp of an end of an A/T-rich reference tract (>= 12 bp,
                      >= 85 % one base, short interruptions allowed) whose 5' side aligns to the ALU_Y consensus
                      (>= 60 bp @ >= 75 %): read-through of a reference (or paralogous) Alu's poly-A, the clip
                      being that Alu's far side -- the RTE-clip exemption of the poly-A tract cap is NOT applied.
                      No support-based rescue (Jeremy, 2026-12-08: the well-supported hits were FPs too;
                      reviewed: 61 hit, 1 TP after re-review -- PD42191 9:138098950; 0/220 vectors)
  * unrelated partners annotate_v2 `partner_conflict`: both clips map UNIQUELY (one placement, MAPQ
                      >= 30, trustworthy clip, no Dfam hit) to loci that cannot be one inserted piece
                      (other contig / > 10 kb apart) -- two independent chimeras paired into a fake TSD
                      (PD45886b_lo0002 13:46537573-46537585: chr9 | chr5, 2026-10-10); multimapping
                      / repeat-placed clips are never judged, nor calls with an RTE class or a
                      TPRT / LIKELY_TPRT call (a 3' transduction has a unique source partner)
  * copy-number loss  (--copy-number + --tree) the locus lies in a loss / LOH listed for a clade and its
                      carriers are exactly the tips OUTSIDE the losing clade(s) (+-5 % of tips): a germline
                      heterozygous insertion on the lost homolog looks the same, so it cannot be called somatic
                      (Jeremy, 2026-10-18). copy_number.tsv: region (7 / 7p / 7q / 7:start-end), clade (tips
                      whose MRCA carries the event), event (loss / LOH / cnLOH; gains are ignored), source
  * matched normal    (--normal, repeatable) a genotype2 per-sample file of a NON-tree sample of the same
                      person (PD42191m = buccal WGS, Machado 2023): a candidate the normal carries (p_het + p_hom
                      >= genotype2_io.P_CARRIER) is germline (Jeremy, 2026-10-20). Buccal DNA carries blood
                      leukocytes, so a clone that dominates the blood can be "found" there too: the normal's
                      alt/ref/VAF is in the reason and in the normal_reads column to tell the two apart
  Known insertions (tier A) are kept and only flagged in tier_note.
Sheets: README, somatic (the table, sorted by tier), excluded (the rule failures), known (the known
insertions' rows), refbias (the b estimates, when --refbias is given).

Matched normal, the converse (--normal): a joint ROOT locus (in every colony, so read as germline) that
every normal is confidently WITHOUT (p_absent >= genotype2_io.P_ABSENT_ROW) becomes a candidate with
joint_class `trunk` and source `normal_absent`: a clone-wide somatic insertion, as in PD42191 where every
colony sits below the TP53 trunk. Its carriers are the colonies the joint step gives P >= --min-p, and it
is tiered and filtered like any clade call. This is probabilistic: germline_status gives the normal's
p_absent as P(non-germline), and a shallow normal can miss a germline het (P(no alt read | het) ~ 0.5^depth).
"""
import argparse
import collections
import csv
import gzip
import math
import os
import re
import sys
import zipfile
from xml.sax.saxutils import escape

RTE_CLASSES = {"LINE1", "ALU", "SVA", "RTE_other", "B1", "B2", "ERVK"}   # B1/B2/ERVK: mouse (annotate_v2 MOUSE)
TPRT_CALLS = {"TPRT", "LIKELY_TPRT"}
TIERS = {
    "A": "known insertion",
    "B": "genotype2 clade/private, every carrier P >= 0.9, RTE class or TPRT/LIKELY_TPRT call",
    "C": "genotype2 clade/private, every carrier P >= 0.9",
    "D": "genotype2 clade/private with a carrier P < 0.9, or only the legacy tree_fit supports it, "
         "or capped by an artefact check (tier_note)",
}
LOCAL_K_CLIP, LOCAL_K_MATE = 8, 15  # clip seeds short enough that one mismatch in 15 bp still seeds
LOCAL_MIN_CLIP = 15          # clip bp left after removing homopolymer runs >= 5
LOCAL_MATE_VOTES = 0.5       # fraction of a mate's 15-mers on one diagonal = it maps there (a paralog
                             # copy at ~90% identity keeps ~0.2-0.4; sequencing errors still leave >= 0.5)
LOCAL_MATE_FRAC = 0.7        # share of the locus' mates that must map inside the window
SHORT_CLIP_BP = 20           # short-clip rule: both clip consensuses at most this long ...
SHORT_MATE_MIN = 30          # ... and no mate with >= this many non-homopolymer bp off the local reference
TRACT_MIN = 10               # tract rule: reference single-base run of at least this many bp ...
TRACT_TOL = 2                # ... with a breakpoint within this many bp of its end
FOLDBACK_MIN_BP = 12         # fold-back rule: junction-proximal clip bases that are an inverted flank copy ...
FOLDBACK_WINDOW = 50         # ... within +- this of the junction (= discovery / combine foldback_min_short / _window),
FOLDBACK_MAX_BP = 60         # ... looked for up to this length,
FOLDBACK_MIN_ENTROPY = 1.0   # ... and never judged when low-complexity (bits; or a homopolymer run >= 8)
LR_WINDOW = 20000            # local-rearrangement rule: every clip piece is reference within +- this ...
LR_K = 12                    # ... seeded with this k-mer,
LR_PIECE_MIN = 20            # pieces = clip split at homopolymer runs >= 6, kept when >= this long,
LR_PIECE_MAX_MM = 0.05       # each piece gapless at <= 5 % mismatch,
LR_MAX_MM = 0.01             # all pieces together at <= 1 % (an artefact copies the reference exactly),
LR_MIN_BP = 30               # >= this many bp placed,
LR_MIN_DIST = 100            # one piece from >= this far (not just the flank / TSD at the junction),
LR_POLYA_MAX = 40            # and no poly-A this long (a real TPRT tail),
LR_MAX_FRAGMENTS = 3         # and no colony with more independent junction fragments on BOTH ends (a real local SV)
CLIP_MIN_BP = 15             # short-clip cap: the shorter clip under this, whatever the class;
CLIP_NONRTE_BP = 50          # under this when the class names no element (CLIP_NONRTE_CLASSES);
CLIP_RTE_NOPOLYA_BP = 30     # under this for an RTE class without a poly-A on either end;
CLIP_MAX_CARRIERS = 2        # the two class rules only judge calls with at most this many carriers
CLIP_NONRTE_CLASSES = {"", "unknown", "templated_insertion", "non_RTE_SV", "artefact", "microsatellite"}
HET_EXEMPT_CLIP_BP = 50      # low-allele-fraction test: flagged, not capped, when both clips are >= this ...
HET_EXEMPT_ALT = 5           # ... and the carriers pool >= this many alt reads
RTE_K = 11                 # tract-rule exemption: seed k-mer for the clip vs the RTE consensus library
RTE_CLIP_MIN, RTE_CLIP_COV, RTE_CLIP_ID = 25, 0.6, 0.85   # clip is RTE sequence: >= 25 bp, >= 60 % aligned at >= 85 %
ALU_TAIL_MIN = 12            # Alu-tail rule: an A- (or T-) rich reference tract of at least this many bp ...
ALU_TAIL_FRAC = 0.85         # ... at least this share one base, interruptions of <= ALU_TAIL_GAP bp allowed,
ALU_TAIL_GAP = 2
ALU_TAIL_SEED = 5            # ... grown from a pure run of >= this many bp near the site,
ALU_TAIL_TOL = 4             # ... with a breakpoint within this many bp of either tract end,
ALU_TAIL_UP = 150            # ... and the reference this many bp 5' of the tract (in the tract's sense) ...
ALU_TAIL_SPAN, ALU_TAIL_ID = 60, 0.75   # ... aligning over >= 60 bp at >= 75 % to the ALU_Y consensus
ALU_COL_W = 60               # Alu colinear-junction rule: this many bp of reference anchor + clip at a junction ...
ALU_COL_SIDE = 12            # ... align to an Alu consensus as ONE local alignment with >= this many bp on each
ALU_COL_ID = 0.75            # ... side of the breakpoint, each side at >= this identity on its own
ALU_COL_K = 8                # seed k-mer: the junction must share one with the consensus before aligning
HOMO_MIN = 10                # homopolymer-site rule: a reference single-base run with >= this many bp ...
HOMO_WINDOW = 15             # ... inside +- this many bp of either breakpoint, when the class names no element


# ------------------------------------------------------------------ input
def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def parse_locus(name):
    m = re.match(r"^([^:]+):(\d+)-(\d+)", name or "")
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


# ------------------------------------------------------------------ hard rules
MAX_SITE_GAP = 120            # bp, |TSD / target-site deletion| of a two-sided locus
MIN_JUNCTION_FRAGMENTS = 2    # independent, agreeing junction-crossing fragments on ONE end, in one colony ...
MIN_OTHER_END_FRAGMENTS = 2   # ... and on the other end of the same colony (1 = the 2 + 1 rule, tried 2026-12-07)
LONE_END_STRONG = 3           # ... or: a SINGLE fragment on one end is enough when the OTHER end carries
                              # this many (k, Jeremy 2026-12-09; 0 = off, the plain both-ends rule).
                              # Measured on the six SCD vector donors (1,218 validated provirus insertions)
                              # against the four transplant Pairs (382 reviewed FPs, ligation-artefact rich):
                              # k=2 +38 TP / +77 FP, k=3 +30 / +4, k=4 +22 / +1 -- 73 of the 77 FPs k=2 lets
                              # in are exactly 1 + 2, while the vector losses run 1+2 .. 1+12.
POLYA_ONLY_END_IS_ONE = False # True: an end whose clips show only poly-A counts 1 (belongs to the 2 + 1 rule)
AGREE12_BP = 12               # fragments of an end must agree on this many consecutive clip bases ...
FRAG_AGREE_EDITS = 2          # ... with at most this many mismatches / indels ...
CLIP_FLANK_ID = 0.85          # a read's flank part must match the record's flank at this identity to place its clip
SHORT_AGREE_MIN = 5           # a clip shorter than AGREE12_BP agrees when ALL of it (>= this many bases) matches exactly
END_INFO_BP = 6               # an end "shows more than poly-A" when a clip has this many bases outside low complexity
FRAGMENT_RULE = ((f"no colony with >= {MIN_JUNCTION_FRAGMENTS} agreeing independent junction fragments on one end "
                  f"and >= {MIN_OTHER_END_FRAGMENTS} on the other" if MIN_OTHER_END_FRAGMENTS != MIN_JUNCTION_FRAGMENTS else
                  f"no colony with >= {MIN_JUNCTION_FRAGMENTS} agreeing independent junction fragments on both ends")
                 + (f", nor >= {LONE_END_STRONG} on one end with >= 1 on the other" if LONE_END_STRONG else ""))
DUP_SHIFT = 5                 # bp: read and mate both within this shift = one molecule (= discovery/combine)
JUNCTION_ROLES = ("CLIP", "POLYA")
AGREE_MIN_BP = 25             # a DISC mate must share >= this many bp of a clip's insert ...
AGREE_MIN_ID = 0.9            # ... at >= this identity to count as a second fragment
AGREE_LC_WINDOW = 12          # low complexity: a base in any 12-bp window with <= 4 distinct 3-mers
AGREE_LC_MAX_TRIMERS = 4      # (poly-A/T, di-/tri-nucleotide repeats) never counts toward AGREE_MIN_BP


def site_gap(loc):
    p = parse_locus(loc)
    return None if p is None else p[2] - p[1]


def shift_match(a, b, tol=DUP_SHIFT, min_id=0.8):
    """True when b starts within tol bases of a (allele-forward, same orientation) -- the sequence-only
    stand-in for "same outer coordinate". Identity (>= min_id over the overlap) only LOCATES the offset:
    clipped tails of PCR duplicates carry many sequencing errors (low-quality poly-A/T), so it is lax."""
    if not a or not b:
        return False
    for d in range(-tol, tol + 1):
        x, y = (a[d:], b) if d >= 0 else (a, b[-d:])
        n = min(len(x), len(y))
        if n < 30:
            continue
        if sum(1 for i in range(n) if x[i] == y[i]) >= min_id * n:
            return True
    return False


DUP_END_BP = 50                # bp at a read's outer end compared when a homopolymer slipped (see same_read)


def same_read(a, b):
    """a and b are copies of one read: they shift-match over their whole length, or -- when a PCR copy
    slipped in a homopolymer (A17 vs A15: everything behind the tract is shifted, so the whole-read
    identity collapses) -- over DUP_END_BP at either end. Only called once the mates already shift-match:
    read end + mate end within DUP_SHIFT is the coordinate definition of a duplicate."""
    if shift_match(a, b):
        return True
    # an end inside the tract itself (poly-A clip of a 3' junction read) matches any other such read:
    # only an end with real sequence can stand in for the read
    return any(informative(x) and informative(y) and shift_match(x, y)
               for x, y in ((a[:DUP_END_BP], b[:DUP_END_BP]), (a[-DUP_END_BP:], b[-DUP_END_BP:])))


def informative(s):
    """s carries >= AGREE_MIN_BP outside low-complexity sequence (not a homopolymer / poly-G mate)"""
    return low_complexity_mask(s).count(False) >= AGREE_MIN_BP


MATE_MIN_INFORMATIVE = 3       # a mate needs >= 1/3 of its bases outside low complexity to be compared
STUTTER_MAX_GAP = 12           # bp: one indel between two copies of a read (STR stutter of a PCR copy)
STUTTER_FLANK = 12             # compared bases on each side of it; the first STUTTER_FLANK allow 1 mismatch
STUTTER_MAX_MISMATCH = 0.15    # ... and each side must match this well on its own


def real_mate(m):
    """m is a mate worth comparing: not missing, not a failed read. `informative` alone lets a poly-G
    read 2 through when its first bases still carry sequence (PD41048b_lo0090 chr8:144027970: 30 of
    151 bp), and one failed mate then made byte-identical junction reads two molecules."""
    return bool(m) and informative(m) and low_complexity_mask(m).count(False) * MATE_MIN_INFORMATIVE >= len(m)


def stutter_copy(a, b):
    """a and b are copies of one read that share an END and differ by one indel of <= STUTTER_MAX_GAP bp
    (= combine `_start_copy`, from either end): a PCR copy that slipped in a repeat next to the read's
    5' end is soft-clipped there instead of gapped, so the two copies neither share an outer coordinate
    nor shift-match (PD41048b_lo0169 chr1:12648128, an 8-bp (TTCC)n stutter). The shared end itself must
    agree (<= 1 mismatch in STUTTER_FLANK bp): inside a repeat, a second molecule shifted by whole
    periods looks like a stutter copy everywhere else."""
    f = STUTTER_FLANK
    for x, y in ((a, b), (a[::-1], b[::-1])):
        for g in range(1, STUTTER_MAX_GAP + 1):
            for s, l in ((x, y), (y, x)):              # s carries g extra bases after its first i
                m = min(len(s) - g, len(l))
                if m < 50:
                    continue
                pre = sum(1 for k in range(f) if s[k] != l[k])
                if pre > 1:
                    continue
                suf = sum(1 for k in range(f, m) if s[k + g] != l[k])
                i = f
                while True:
                    if pre <= STUTTER_MAX_MISMATCH * i and suf <= STUTTER_MAX_MISMATCH * (m - i):
                        return True
                    if i >= m - f:
                        break
                    pre += s[i] != l[i]
                    suf -= s[i + g] != l[i]
                    i += 1
    return False


END_BP = 40                    # bases at a read's end that stand for one end of the sequenced molecule
END_SHIFT = 0                  # bp: "the same base" for ONE shared end (two shared ends: DUP_SHIFT)
END_MIN_ID = 0.9               # identity over END_BP (sequencing errors of a copy)


def shared_end(a, b, tol=END_SHIFT):
    """reads a and b start, or end, at the same base (+- tol) with the same sequence there: they show
    the same END of a sequenced molecule. Only the END_BP at that end are compared, so what lies behind
    them may differ -- a PCR copy that switched template (chimera: same ends, another Alu copy inside),
    a read that failed half-way, a homopolymer that slipped. An end without real sequence (poly-A,
    poly-G, a microsatellite) matches any other such end and proves nothing."""
    if len(a) < END_BP or len(b) < END_BP:
        return False
    for x, y in ((a[:END_BP], b[:END_BP]), (a[-END_BP:], b[-END_BP:])):
        if informative(x) and informative(y) and shift_match(x, y, tol, END_MIN_ID):
            return True
    return False


def same_ends(ri, rj):
    """rows (kind, frag, read_seq, mate_seq) of one colony at one end share their molecule ends:
      * ONE end at the same base (+- END_SHIFT), whichever read of each fragment shows it. PCR copies keep
        the ends of the molecule they were copied from; two independent molecules that cover one junction
        start at the same base about once in a few hundred pairs. This is what is left of a copy whose
        other read failed, is missing, or was joined to another molecule in a late PCR cycle
        (Pair41 PD45812b_lo0130 14:89861549 LEFT: byte-identical junction reads, different mates);
      * or BOTH ends within DUP_SHIFT, read to read or crosswise, whatever lies between them
        (Pair41 PD45812b_lo0068 5:24911588 LEFT: the CLIP read and a DISC mate share their first 33 bp,
        their mates the last 70 bp, and the middle of the DISC mate is another Alu copy)."""
    (ai, mi), (aj, mj) = ri[2:4], rj[2:4]
    ends_i, ends_j = [x for x in (ai, mi) if x], [x for x in (aj, mj) if x]
    if any(shared_end(x, y) for x in ends_i for y in ends_j):
        return True
    if mi and mj:
        return ((shared_end(ai, aj, DUP_SHIFT) and shared_end(mi, mj, DUP_SHIFT))
                or (shared_end(ai, mj, DUP_SHIFT) and shared_end(mi, aj, DUP_SHIFT)))
    return False


def same_molecule(ri, rj):
    """rows (kind, frag, read_seq, mate_seq) of one colony at one end are PCR copies of one molecule:
      * read ~ read and mate ~ mate (a mate missing on either side is unknown, not evidence of a second
        molecule: the read alone decides, over its whole length);
      * or CROSSWISE, read ~ mate and mate ~ read: the same molecule is stored once as a CLIP fragment
        (read = junction read) and once as a DISC fragment (read = the anchor, mate = the junction read),
        e.g. when a sequencing error in one copy's poly-A changed how it aligned. Counting that DISC as
        "a second fragment whose inside mate agrees with the clip" counts the clip twice."""
    if same_ends(ri, rj):
        return True
    (ai, mi), (aj, mj) = ri[2:4], rj[2:4]
    # a mate without real sequence (poly-G of a failed read 2, a poly-A run) matches every other such
    # mate: it is unknown, like a missing one
    mi, mj = (m if real_mate(m) else "" for m in (mi, mj))
    if mi and mj:
        if (shift_match(mi, mj) or stutter_copy(mi, mj)) and same_read(ai, aj):
            return True
        return (shift_match(ai, mj) and same_read(mi, aj)) or (shift_match(mi, aj) and same_read(ai, mj))
    return same_read(ai, aj)


def _molecules(rows):
    """single-linkage PCR-duplicate collapse of rows (kind, frag, read_seq, mate_seq): one component per
    molecule (see same_molecule)"""
    n = len(rows)
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if same_molecule(rows[i], rows[j]):
                parent[root(j)] = root(i)
    comp = collections.defaultdict(list)
    for i in range(n):
        comp[root(i)].append(rows[i])
    return list(comp.values())


def insert_part(read, side, record):
    """the inserted (clipped) part of an allele-forward junction read, located with the combined record's
    reference flank (`:L` = clip + FLANK, `:R` = FLANK + clip); falls back to the record's clip"""
    clip = "".join(c for c in record if c.islower()).upper()
    flank = "".join(c for c in record if c.isupper())
    if len(flank) >= 15:
        if side == "L":
            k = read.find(flank[:15])
            if k > 0:
                return read[:k]
        else:
            k = read.find(flank[-15:])
            if k >= 0:
                return read[k + 15:]
    return clip


def low_complexity_mask(s):
    """True per base inside low-complexity sequence (= discovery model.rs `low_complexity_mask`)"""
    w = min(AGREE_LC_WINDOW, len(s))
    if w < 3:
        return [True] * len(s)
    mask = [False] * len(s)
    for st in range(len(s) - w + 1):
        win = s[st:st + w]
        if len({win[i:i + 3] for i in range(w - 2)}) <= AGREE_LC_MAX_TRIMERS:
            mask[st:st + w] = [True] * w
    return mask


def agrees(mate, insert, k=12):
    """mate and insert share >= AGREE_MIN_BP on one diagonal at >= AGREE_MIN_ID (same orientation:
    both allele-forward), i.e. they agree on what was inserted; >= AGREE_MIN_BP of the matching
    bases must lie outside low-complexity sequence (a shared poly-A is no agreement)"""
    if not mate or len(insert) < AGREE_MIN_BP:
        return False
    lc = low_complexity_mask(insert)
    if lc.count(False) < AGREE_MIN_BP:
        return False
    seeds = collections.defaultdict(list)
    for i in range(len(insert) - k + 1):
        seeds[insert[i:i + k]].append(i)
    tried = set()
    for j in range(len(mate) - k + 1):
        for i in seeds.get(mate[j:j + k], ()):
            d = j - i
            if d in tried:
                continue
            tried.add(d)
            lo, hi = max(0, -d), min(len(insert), len(mate) - d)
            n = hi - lo
            if n < AGREE_MIN_BP:
                continue
            hit = [x for x in range(lo, hi) if insert[x] == mate[x + d]]
            if len(hit) >= AGREE_MIN_ID * n and sum(not lc[x] for x in hit) >= AGREE_MIN_BP:
                return True
    return False


def _after_flank(read, flank):
    """read = ...FLANK + clip: the part of the read behind the flank's end, or None when the flank is not
    there. Candidate junctions come from the three 8-mers at the flank's end; the one at which the read in
    front of it matches the flank best, base by base and end-aligned, wins (>= CLIP_FLANK_ID over >= 15
    bases). So a sequencing error next to the junction does not hide it, and in a flank that is a tandem
    repeat the junction is the LAST copy, not an earlier one (OO13 chr20:62058926 RIGHT, a 60-bp repeat:
    locating the flank by its first exact 15-mer made 50 bp of REFERENCE the 'clip' of every read)"""
    best = None
    for shift in (0, 8, 16):
        seed = flank[len(flank) - shift - 8:len(flank) - shift]
        if len(seed) < 8:
            break
        k = read.find(seed)
        while k >= 0:
            end = k + 8 + shift
            if end <= len(read):
                n = min(end, len(flank))
                m = sum(x == y for x, y in zip(reversed(read[:end]), reversed(flank)))
                if n >= 15 and m >= CLIP_FLANK_ID * n and (best is None or (2 * m - n, end) > best):
                    best = (2 * m - n, end)
            k = read.find(seed, k + 1)
    return None if best is None else read[best[1]:]


def junction_clip(read, side, record):
    """the clipped (inserted) part of an allele-forward junction read, JUNCTION FIRST (an L clip is
    reversed), located with the combined record's reference flank (`:L` = clip + FLANK, `:R` = FLANK +
    clip; see _after_flank); None when the flank is not found in the read -- unlike insert_part there is
    no fallback to the consensus, which every read would 'agree' with"""
    flank = "".join(c for c in record if c.isupper())
    if len(flank) < 15:
        return None
    return _after_flank(read[::-1], flank[::-1]) if side == "L" else _after_flank(read, flank)


def _window_agrees(a, b, start_a, start_b):
    """a[start_a:] against b[start_b:], up to FRAG_AGREE_EDITS bases of offset between them (an indel in
    front of the window): AGREE12_BP consecutive bases with <= FRAG_AGREE_EDITS differences in all (offset
    + mismatches)"""
    for d in range(-FRAG_AGREE_EDITS, FRAG_AGREE_EDITS + 1):
        budget = FRAG_AGREE_EDITS - abs(d)
        lo = start_a + max(0, -d)
        n = min(len(a) - lo, len(b) - (start_b + (lo - start_a) + d))
        if n < AGREE12_BP:
            continue
        mm = [a[lo + i] != b[start_b + (lo - start_a) + d + i] for i in range(n)]
        bad = sum(mm[:AGREE12_BP])
        for i in range(n - AGREE12_BP + 1):
            if i:
                bad += mm[i + AGREE12_BP - 1] - mm[i - 1]
            if bad <= budget:
                return True
    return False


def _lc_prefix(mask):
    """length of the low-complexity run at the junction (the poly-A tail of a 3' end)"""
    n = 0
    while n < len(mask) and mask[n]:
        n += 1
    return n


def clips_agree(a, b):
    """two junction-first clips agree on what was inserted: AGREE12_BP bases at the same distance from the
    junction with <= FRAG_AGREE_EDITS mismatches / indels (Jeremy, 2026-12-07). Poly-A bases count (the
    poly-A-only end is handled by end_support). A poly-A tail between the junction and the sequence behind
    it may differ in length (PCR stutter): the clips are also compared from the first base behind it.
    A clip shorter than AGREE12_BP agrees when all of it (>= SHORT_AGREE_MIN bases) matches the other clip
    exactly from the junction on (Jeremy, 2026-12-07)"""
    if not a or not b:
        return False
    n = min(len(a), len(b))
    if n < AGREE12_BP:
        # a clip too short to show 12 bases agrees when the whole of it is the start of the other clip
        return n >= SHORT_AGREE_MIN and a[:n] == b[:n]
    if _window_agrees(a, b, 0, 0):
        return True
    pa, pb = _lc_prefix(low_complexity_mask(a)), _lc_prefix(low_complexity_mask(b))
    return pa != pb and _window_agrees(a, b, pa, pb)


def shows_more_than_polya(clip):
    """the clip carries >= END_INFO_BP bases outside low-complexity sequence"""
    return low_complexity_mask(clip).count(False) >= END_INFO_BP


def end_support(frags, side, record):
    """frags: {frag: (role, frag, read, mate)} of one colony at one end -> independent fragments that AGREE
    on the insert. Molecules = CLIP/POLYA (plus, next to >= 1 of them, SHORT) after the PCR-duplicate
    collapse; a DISC pair never counts. Only with POLYA_ONLY_END_IS_ONE: an end whose clips show
    only poly-A / poly-A-like sequence (no clip with END_INFO_BP informative bases) is ONE fragment. The
    count is the largest set of molecules whose clips agree with one of them (clips_agree, poly-A bases
    included); an end with junction reads but no two agreeing molecules counts 1"""
    rows = list(frags.values())
    if not any(r[0] in JUNCTION_ROLES for r in rows):
        return 0
    mols = _molecules([r for r in rows if r[0] in JUNCTION_ROLES or r[0] == "SHORT"])
    clips = [[c for c in (junction_clip(r[2], side, record) for r in m) if c] for m in mols]
    if POLYA_ONLY_END_IS_ONE and not any(shows_more_than_polya(c) for cs in clips for c in cs):
        return 1
    best = 1
    for i, ci in enumerate(clips):
        n = 1 + sum(1 for j, cj in enumerate(clips)
                    if j != i and any(clips_agree(x, y) for x in ci for y in cj))
        best = max(best, n)
    return best


def fragments_ok(left, right):
    """the junction-support rule on one colony's (L, R) counts: one end with >= MIN_JUNCTION_FRAGMENTS
    agreeing fragments, the other with >= MIN_OTHER_END_FRAGMENTS (both 2: Jeremy, 2026-12-07) --
    OR, with LONE_END_STRONG set, a SINGLE fragment on one end carried by >= LONE_END_STRONG on the
    other (k = 3: Jeremy, 2026-12-09)"""
    if max(left, right) >= MIN_JUNCTION_FRAGMENTS and min(left, right) >= MIN_OTHER_END_FRAGMENTS:
        return True
    return bool(LONE_END_STRONG) and max(left, right) >= LONE_END_STRONG and min(left, right) >= 1


def best_support(sup):
    """the colony that supports the call best: (sample, (L, R)) or None"""
    return max(sup.items(), key=lambda kv: (fragments_ok(*kv[1]), min(kv[1]), sum(kv[1])), default=None)


def junction_support(reads, cons=None, loc=None):
    """reads: [(side, role, sample, frag, r12, seq)] of one locus -> {sample: (L, R)} independent
    fragments per end (reads.fa LEFT/RIGHT -> L/R); cons = combined records {(locus, 'L'|'R'): seq}"""
    cons = cons or {}
    mates = {(r[0], r[2], r[3]): r[5] for r in reads if r[1] == "MATE"}
    per = collections.defaultdict(lambda: collections.defaultdict(dict))
    for side, role, sample, frag, r12, seq in reads:
        if role in JUNCTION_ROLES or role == "SHORT":
            s = {"LEFT": "L", "RIGHT": "R"}.get(side, side)
            per[sample][s].setdefault(frag, (role, frag, seq, mates.get((side, sample, frag), "")))
    return {smp: tuple(end_support(d.get(s, {}), s, cons.get((loc, s), "")) for s in ("L", "R"))
            for smp, d in per.items()}


def hard_rules(loc, reads_by, check_fragments, cons=None):
    """-> (violations, support text); support = the best colony's independent fragments per end"""
    bad = []
    g = site_gap(loc)
    if g is not None and abs(g) > MAX_SITE_GAP:
        bad.append(f"site gap {g} bp (|gap| > {MAX_SITE_GAP})")
    txt = ""
    if check_fragments:
        sup = junction_support(reads_by.get(loc, []), cons, loc)
        best = best_support(sup)
        if best:
            txt = f"{best[0]}: L{best[1][0]}/R{best[1][1]}"
        if not best or not fragments_ok(*best[1]):
            bad.append(FRAGMENT_RULE + (f" (best {txt})" if txt else " (no junction reads)"))
    return bad, txt


# ------------------------------------------------------------------ copy-number losses
CN_EVENTS = {"loss", "loh", "cnloh"}   # events that remove one homolog from a clade (gains never mask)
CN_TOLERANCE = 0.05                    # share of tips allowed to disagree with the masking pattern
CN_HEMI_EVENTS = {"loss"}              # one copy left: a real insertion there is in every remaining copy
CN_HEMI_AF = 0.95                      # expected carrier allele fraction there before reference bias


def read_centromeres(path, assembly):
    return {r["chrom"]: (int(r["cen_start"]), int(r["cen_end"]), int(r["length"]))
            for r in read_tsv(path) if r.get("assembly") == assembly}


def cn_region(region, cen):
    """'7' (whole chromosome), '7p' / '7q' (arm, centromere excluded), '7:1000-2000' -> (chrom, start, end)."""
    region = (region or "").strip()
    if region.lower().startswith("chr"):
        region = region[3:]
    m = re.match(r"^([0-9]+|X|Y)(?::(\d+)-(\d+)|([pq]))?$", region)
    if not m:
        raise ValueError(f"copy-number region '{region}': expected 7, 7p, 7q or 7:start-end")
    chrom, s, e, arm = m.groups()
    if s:
        return chrom, int(s), int(e)
    if chrom not in cen:
        raise ValueError(f"copy-number region '{region}': no centromere / length for chromosome {chrom}")
    cs, ce, length = cen[chrom]
    return (chrom, 0, cs) if arm == "p" else (chrom, ce, length) if arm == "q" else (chrom, 0, length)


def read_copy_number(path, tree_path, colonies, cen):
    """patients/<organ>/<P>/copy_number.tsv -> [(chrom, start, end, frozenset(clade tips), label, event)].

    `clade` lists tips whose most recent common ancestor in the patient tree carries the event
    (one tip = that tip alone); only events that remove a homolog (loss, LOH, cnLOH) are kept."""
    rows = [r for r in read_tsv(path) if (r.get("region") or "").strip()]
    if not rows:
        return []
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from tools.phylo.tree import read_newick
    root = read_newick(tree_path)
    parent, tips_below = {}, {}
    for n in root.preorder():
        tips_below[id(n)] = frozenset(t.name for t in n.tips()) & set(colonies)
        for c in n.children:
            parent[id(c)] = n
    leaf = {t.name: t for t in root.tips()}
    out = []
    for r in rows:
        if (r.get("event") or "").strip().lower() not in CN_EVENTS:
            continue
        names = [x.strip() for x in r.get("clade", "").split(",") if x.strip()]
        missing = [x for x in names if x not in leaf]
        if not names or missing:
            raise ValueError(f"copy-number {r['region']}: clade tips not in the tree: {missing or '(none given)'}")
        node = leaf[names[0]]
        while not {x for x in names} <= {t.name for t in node.tips()}:
            node = parent[id(node)]
        clade = tips_below[id(node)]
        chrom, s, e = cn_region(r["region"], cen)
        label = f"{r['event'].strip()} {r['region'].strip()} in {len(clade)} tips ({','.join(names)})"
        if r.get("source"):
            label += f" [{r['source'].strip()}]"
        out.append((chrom, s, e, clade, label, r["event"].strip().lower()))
    return out


def cn_masked(loc, carriers, colonies, events, tol=CN_TOLERANCE):
    """The carriers are what a GERMLINE insertion looks like once some clades lost its homolog:
    every tip outside the losing clades carries it and no tip inside them does. Returns the
    events that explain the pattern ('' if none). Clades whose tips all carry the insertion lost
    the OTHER homolog and are compatible; a clade must be uniformly carrier or non-carrier, and
    the remaining tips must all be carriers, each up to `tol` (dropout, missed carriers)."""
    p = parse_locus(loc)
    if p is None or not carriers:
        return ""
    chrom = p[0][3:] if p[0].lower().startswith("chr") else p[0]
    hits = [ev for ev in events if ev[0] == chrom and ev[1] < p[2] and p[1] < ev[2]]
    car, tips = set(carriers), set(colonies)
    lost, used = set(), []
    for ev in hits:
        clade = ev[3]
        if clade and len(clade - car) >= (1 - tol) * len(clade):
            lost |= clade
            used.append(ev[4])
    if not used:
        return ""
    expect = tips - lost
    if not expect or len(car ^ expect) > int(tol * len(expect)):   # exact below 1/tol tips
        return ""
    return "; ".join(used)


def cn_hemizygous(loc, carriers, events):
    """The carriers all sit inside a clade that LOST the locus' region (one copy left), so a real
    insertion there is hemizygous -- in every remaining copy, whether it arose before the loss (on
    the kept homolog) or after it -- and their pooled allele fraction must be near 1. Returns the
    events ('' if none). LOH / cnLOH do not count: after a copy-neutral LOH two copies remain, and
    an insertion arising after it sits in one of them (allele fraction 0.5)."""
    p = parse_locus(loc)
    if p is None or not carriers:
        return ""
    chrom = p[0][3:] if p[0].lower().startswith("chr") else p[0]
    car = set(carriers)
    return "; ".join(ev[4].split(" (")[0] for ev in events if ev[0] == chrom and ev[1] < p[2] and p[1] < ev[2]
                     and ev[5] in CN_HEMI_EVENTS and car <= ev[3])


def joint_class(r):
    b = r.get("best", "")
    if b in ("ROOT", "NOISE", "INDEP", ""):
        return b or "NA"
    try:
        n = int(r.get("n_carriers") or 0)
    except ValueError:
        n = 0
    return "clade" if n >= 2 else "private"


def fnum(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def match_known(locus, known, tol=30):
    p = parse_locus(locus)
    if not p:
        return None
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    for k in known:
        q = parse_locus(k["locus"])
        if q and q[0] == c and min(q[1], q[2]) - tol <= hi and lo <= max(q[1], q[2]) + tol:
            return k
    return None


# ------------------------------------------------------------------ local-origin check
_RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(_RC)[::-1]


def kmer_index(ref, k):
    idx = collections.defaultdict(list)
    for i in range(len(ref) - k + 1):
        idx[ref[i:i + k]].append(i)
    return idx


def place(q, idx, k):
    """best ungapped placement of q (either strand) in the indexed window:
    (votes / n_kmers, strand, ref offset of q[0]) or None"""
    best = None
    for strand, s in (("+", q), ("-", revcomp(q))):
        n = len(s) - k + 1
        if n <= 0:
            continue
        diag = collections.Counter()
        for i in range(n):
            for p in idx.get(s[i:i + k], ()):
                diag[p - i] += 1
        if diag:
            d, v = diag.most_common(1)[0]
            if best is None or v / n > best[0]:
                best = (v / n, strand, d)
    return best


def usable_clip(clip):
    """the clip with homopolymer runs >= 5 removed (poly-A tails, slippage) -- None when too short
    or low-complexity to place on its own"""
    core = re.sub(r"(A{5,}|C{5,}|G{5,}|T{5,})", "", clip)
    if len(core) < LOCAL_MIN_CLIP:
        return None
    if len({core[i:i + 4] for i in range(len(core) - 3)}) < 0.5 * (len(core) - 3):
        return None
    return clip


def local_origin(loc, evid, cons, reads_by, genome, window):
    """'' unless the clips are (near-)exact reference within +-window of the locus (<= 1 mismatch per
    20 bp, gapless; homopolymer / low-complexity clips are skipped, an unplaceable clip < 20 bp too
    once the other end placed), no end carries a poly-A >= 10, AND >= LOCAL_MATE_FRAC of the mates
    map inside the window; else a description. Mates are not held to
    a side: around a small del/dup they fall on either."""
    p = parse_locus(loc)
    if not p or genome is None:
        return ""
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    start = max(1, lo - window)
    ref = genome.fetch(c, start - 1, hi + window)          # 1-based position = index + start
    if not ref:
        return ""
    clips = []
    for side in ("L", "R"):
        # combine's consensus (combined.txt.gz) carries the clip in lower case; the evidence table's
        # clip_consensus sometimes has none (PD37580 13:23156430 LEFT)
        cl = ""
        for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
            cl = "".join(re.findall("[a-z]+", src)).upper()
            if cl:
                break
        if usable_clip(cl):
            clips.append((side, cl))
    if not clips:
        return ""
    # a TPRT insertion keeps its poly-A: never call that local (a young Alu clip can match a
    # reference Alu next door)
    if any(fnum(evid.get((loc, sd), {}).get("polya_len_median"), 0) >= 10 for sd in ("L", "R")):
        return ""
    idx = kmer_index(ref, LOCAL_K_CLIP)
    where, missed = [], []
    for side, cl in clips:
        hit = place(cl, idx, LOCAL_K_CLIP)
        mm = None
        if hit:
            _, strand, d = hit
            s = cl if strand == "+" else revcomp(cl)
            if 0 <= d and d + len(s) <= len(ref):
                mm = sum(x != y for x, y in zip(s, ref[d:d + len(s)]))
        if mm is None or mm > max(1, len(cl) // 20):
            missed.append(cl)
            continue
        pos = d + start
        dist = 0 if lo <= pos <= hi else min(abs(pos - lo), abs(pos - hi), abs(pos + len(s) - 1 - lo), abs(pos + len(s) - 1 - hi))
        where.append(f"{side} clip {len(cl)}bp = ref {c}:{pos}({strand}, {mm} mm, {dist} bp away)")
    # a clip < 20 bp that does not place (one mismatch can leave it without a seed) is no evidence
    # either way once the other end placed; a longer one is foreign sequence
    if not where or any(len(cl) >= 20 for cl in missed):
        return ""
    mates = [(r[0], r[5]) for r in reads_by.get(loc, []) if r[1] == "MATE"]
    if len(mates) < 2:
        return ""
    midx = kmer_index(ref, LOCAL_K_MATE)
    ok = 0
    for _, seq in mates:
        hit = place(seq.upper(), midx, LOCAL_K_MATE)
        if not hit or hit[0] < LOCAL_MATE_VOTES:
            continue
        ok += 1
    if ok < LOCAL_MATE_FRAC * len(mates):
        return ""
    return "local origin: " + "; ".join(where) + f"; {ok}/{len(mates)} mates within {window} bp"


def read_fasta(path):
    out, name = {}, None
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line.upper())
    return {k: "".join(v) for k, v in out.items()}


def rte_index(lib_dir):
    """the RTE consensus library (consensus.fa, each + a 30-bp poly-A) with an RTE_K-mer index per element"""
    lib = []
    for name, seq in read_fasta(os.path.join(lib_dir, "consensus.fa")).items():
        seq += "A" * 30
        lib.append((name, seq, kmer_index(seq, RTE_K)))
    return lib


def sw_local(q, r, ma=2, mm=-3, gap=-5):
    """Smith-Waterman, linear gaps: (score, query bp spanned, identity over the alignment columns)"""
    best, qs, qe, ident, _ = sw_local_span(q, r, ma, mm, gap)
    return best, qe - qs, ident


def sw_local_span(q, r, ma=2, mm=-3, gap=-5):
    """Smith-Waterman, linear gaps: (score, query start, query end (0-based, half-open), identity over the
    alignment columns, alignment columns as (query index or None, matched) pairs in query order)"""
    n = len(r)
    H = [[0] * (n + 1) for _ in range(len(q) + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, len(q) + 1):
        qi, Hi, Hp = q[i - 1], H[i], H[i - 1]
        for j in range(1, n + 1):
            h = max(0, Hp[j - 1] + (ma if qi == r[j - 1] else mm), Hp[j] + gap, Hi[j - 1] + gap)
            Hi[j] = h
            if h > best:
                best, bi, bj = h, i, j
    if not best:
        return 0, 0, 0, 0.0, []
    i, j, match, path = bi, bj, 0, []
    while i > 0 and j > 0 and H[i][j] > 0:
        h = H[i][j]
        if h == H[i - 1][j - 1] + (ma if q[i - 1] == r[j - 1] else mm):
            path.append((i - 1, q[i - 1] == r[j - 1]))
            match += q[i - 1] == r[j - 1]
            i, j = i - 1, j - 1
        elif h == H[i - 1][j] + gap:
            path.append((i - 1, False))
            i -= 1
        else:
            path.append((None, False))
            j -= 1
    return best, i, bi, match / len(path), path[::-1]


def rte_clip(clip, lib):
    """'' unless >= RTE_CLIP_COV of the clip (first 200 bp) aligns at >= RTE_CLIP_ID to one RTE consensus
    over >= RTE_CLIP_MIN bp; else '<element> <bp>bp@<identity>'. The best RTE_K-mer diagonal (either
    strand, any element) picks the consensus window, so the aligner only sees a clip-sized piece."""
    q = clip[:200]
    if len(q) < RTE_CLIP_MIN:
        return ""
    best = None
    for s in (q, revcomp(q)):
        for name, seq, idx in lib:
            diag = collections.Counter()
            for i in range(len(s) - RTE_K + 1):
                for p in idx.get(s[i:i + RTE_K], ()):
                    diag[p - i] += 1
            if diag:
                d, v = diag.most_common(1)[0]
                if best is None or v > best[0]:
                    best = (v, s, name, seq, d)
    if best is None:
        return ""
    _, s, name, seq, d = best
    _, span, ident = sw_local(s, seq[max(0, d - 30):d + len(s) + 30])
    if span >= RTE_CLIP_MIN and span >= RTE_CLIP_COV * len(q) and ident >= RTE_CLIP_ID:
        return f"{name} {span}bp@{ident:.2f}"
    return ""


def tract_tsd(loc, cons, evid, genome, lib):
    """poly-A tract read-through (2026-10-20, the somatic Alu-in-Alu FPs) -> ('cap' | 'flag' | '', note).
    'cap': the longest single-base run of the reference touching the site is >= TRACT_MIN bp and BOTH
    breakpoints lie within TRACT_TOL bp of its ends, i.e. the 'TSD' IS the tract (typically a reference
    Alu's poly-A): reads that ran through it from either side were clipped at its far end into extra
    tract bases or post-homopolymer junk (G/C runs, error-laden reference -- the resident Alu, which is
    why the clip 'looks like an Alu of the same class'). Reviewed somatic calls of 24 runs: caps 128/468
    FPs, 0/220 PD49229 vector integrations, and 4 other TPs -- all PD42191 calls on A-tracts with junk
    clips whose carriers are every colony but the two lowest-depth ones. 'flag': only one breakpoint on
    a tract end (37 FPs, 1 TP) -- noted, never capped. Neither fires when a clip, the tract bases next
    to its junction removed, is RTE sequence (rte_clip): 0/94 germline loci with a genuine Alu clip."""
    p = parse_locus(loc)
    if not p or genome is None:
        return "", ""
    c, a, b = p
    lo, hi = min(a, b), max(a, b)          # the TSD / site is reference [lo, hi), 0-based
    w = 60
    ref = genome.fetch(c, lo - w, hi + w)
    if not ref:
        return "", ""
    s = e = 0
    base = ""
    for m in re.finditer(r"A+|C+|G+|T+", ref):
        ms, me = m.start() + lo - w, m.end() + lo - w
        if me >= lo - TRACT_TOL and ms <= hi + TRACT_TOL and me - ms > e - s:
            s, e, base = ms, me, m.group()[0]
    if e - s < TRACT_MIN:
        return "", ""
    on_lo, on_hi = abs(lo - s) <= TRACT_TOL, abs(hi - e) <= TRACT_TOL
    if not (on_lo or on_hi):
        return "", ""
    for side in ("L", "R"):
        cl = ""
        for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
            cl = "".join(re.findall("[a-z]+", src)).upper()
            if cl:
                break
        # the L clip sits left of the site (its junction is its right end), the R clip right of it
        cl = cl.rstrip(base) if side == "L" else cl.lstrip(base)
        if rte_clip(cl, lib):
            return "", ""
    tract = f"reference {base}{e - s} tract {c}:{s + 1}-{e}"
    if on_lo and on_hi:
        return "cap", f"poly-A tract read-through: TSD = {tract} (both breakpoints on its ends), no clip is RTE sequence"
    return "flag", f"flag: one breakpoint on a {tract} end, no clip is RTE sequence (not capped)"


def rich_tract(ref, lo, hi, base):
    """(s, e) of the longest base-rich tract of ref near [lo, hi) (0-based, ref coordinates), or None: pure
    runs of `base` >= ALU_TAIL_SEED bp within 30 bp of the site, merged with neighbouring runs across
    interruptions of <= ALU_TAIL_GAP bp while >= ALU_TAIL_FRAC of the tract stays `base`. A reference Alu's
    tail is rarely a clean homopolymer (A8GA12, TTTTTTGGTTTT...), which is what tract_tsd() misses."""
    runs = [(m.start(), m.end()) for m in re.finditer(base + "+", ref)]
    best = None
    for i, (s, e) in enumerate(runs):
        if e - s < ALU_TAIL_SEED or e < lo - 30 or s > hi + 30:
            continue
        a = b = i

        def fits(na, nb):   # runs na..nb as one tract: every interruption short, base share kept
            return (runs[na + 1][0] - runs[na][1] <= ALU_TAIL_GAP if na < a else
                    runs[nb][0] - runs[nb - 1][1] <= ALU_TAIL_GAP) and \
                ref.count(base, runs[na][0], runs[nb][1]) >= ALU_TAIL_FRAC * (runs[nb][1] - runs[na][0])
        while True:
            if b + 1 < len(runs) and fits(a, b + 1):
                b += 1
            elif a > 0 and fits(a - 1, b):
                a -= 1
            else:
                break
        s, e = runs[a][0], runs[b][1]
        if best is None or e - s > best[1] - best[0]:
            best = (s, e)
    return best


def alu_tail(loc, genome, lib):
    """'' or why the call is read-through of a reference Alu's 3' end (2026-12-08): a breakpoint within
    ALU_TAIL_TOL bp of an end of an A/T-rich tract >= ALU_TAIL_MIN bp whose 5' side (the 150 bp before an
    A-tract, after a T-tract, reverse-complemented) is Alu body, i.e. the tract IS an Alu's poly-A (or its
    middle A-rich linker). Reads from this or a paralogous Alu run through the tract and clip into its far
    side, so the clip resembles an Alu and tract_tsd()'s RTE-clip exemption does not apply here. Reviewed
    calls (refilter of peartree_documents_filtered, 2026-12-08): 61 hit, all FP on re-review but PD42191
    9:138098950; 0 of the 220 PD49229 vectors. No fragment-count rescue: the calls it would have kept
    (>= 11 pooled fragments on an end) were FPs on re-review (Jeremy, 2026-12-08). The SINE context comes from the sequence, not RepeatMasker, so it
    works in discovery coordinates on any assembly; old AluJ / AluS / FLAM copies align at 0.75-0.9."""
    p = parse_locus(loc)
    alu = next((s.rstrip("A") for n, s, _ in lib if n.split()[0] == "ALU_Y"), "")
    if not p or genome is None or not alu:
        return ""
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    w = ALU_TAIL_UP + 60
    start = max(0, lo - w)
    ref = (genome.fetch(c, start, hi + w) or "").upper()
    if not ref:
        return ""
    rlo, rhi = lo - start, hi - start
    best = None
    for base in "AT":
        t = rich_tract(ref, rlo, rhi, base)
        if t and t[1] - t[0] >= ALU_TAIL_MIN and (abs(rlo - t[0]) <= ALU_TAIL_TOL or abs(rhi - t[1]) <= ALU_TAIL_TOL):
            if best is None or t[1] - t[0] > best[1] - best[0]:
                best = (t[0], t[1], base)
    if not best:
        return ""
    s, e, base = best
    up = ref[max(0, s - ALU_TAIL_UP):s] if base == "A" else revcomp(ref[e:e + ALU_TAIL_UP])
    _, span, ident = sw_local(up, alu)
    if span < ALU_TAIL_SPAN or ident < ALU_TAIL_ID:
        return ""
    return (f"Alu 3' end read-through: breakpoint on the {base}-rich tract {c}:{s + start + 1}-{e + start} "
            f"({e - s} bp) of a reference Alu ({span} bp @ {ident:.2f} to ALU_Y)")


def homopolymer_site(loc, genome):
    """'' or why a breakpoint sits in a reference homopolymer (2026-12-12): a single-base run with >= HOMO_MIN
    of its bp inside +- HOMO_WINDOW bp of either breakpoint. Inside a homopolymer the aligner cannot place a
    breakpoint and polymerase slippage makes soft clips of post-run junk, so the 'insertion' is read-through.
    judge() applies it only when the class names no element (CLIP_NONRTE_CLASSES), which spares genuine RTEs
    and the vector integrations (PROVIRUS_LTR) that do land in A-tracts. Scored on every reviewed call in the
    .peartree documents on disk (4,324 TP/FP): all classes 950 FP / 28 TP; unresolved classes only 881 FP /
    16 TP, 5 of them PD49229 vectors that the current annotate already calls PROVIRUS_LTR (so exempt), the
    rest mostly short-clip 'unknown' / 'artefact' calls. Unlike tract_tsd() (cap) it needs no clip and no
    TSD on the run's ends, and unlike alu_tail() no Alu body upstream."""
    p = parse_locus(loc)
    if not p or genome is None:
        return ""
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    start = max(0, lo - HOMO_WINDOW)
    ref = (genome.fetch(c, start, hi + HOMO_WINDOW) or "").upper()
    if not ref:
        return ""
    best = (0, 0, 0, "")
    for bp in (lo, hi):
        ws, we = bp - HOMO_WINDOW - start, bp + HOMO_WINDOW - start
        for m in re.finditer(r"A+|C+|G+|T+", ref):
            n = min(m.end(), we) - max(m.start(), ws)
            if n > best[0]:
                best = (n, m.start(), m.end(), m.group()[0])
    n, s, e, base = best
    if n < HOMO_MIN:
        return ""
    return (f"breakpoint in a reference homopolymer: {base}{e - s} at {c}:{s + start + 1}-{e + start} "
            f"({n} bp within {HOMO_WINDOW} bp of a breakpoint), no element class")


def junction_halves(cons, evid, loc, side):
    """(reference anchor, clip) next to one junction from combine's consensus (REF upper | clip lower):
    the L clip is the lower-case run left of the anchor, the R clip the run right of it; ('', '') if absent"""
    for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
        m = re.search(r"([a-z]+)([A-Z]+)" if side == "L" else r"([A-Z]+)([a-z]+)", src or "")
        if m:
            a, b = m.groups()
            return (b, a.upper()) if side == "L" else (a, b.upper())
    return "", ""


def alu_colinear(loc, cons, evid, lib):
    """'' or why the call is an Alu template switch (2026-12-09): at one end, the reference anchor and the
    clip together are ONE contiguous stretch of an Alu consensus -- the clip carries on at exactly the
    consensus position where the resident (reference) Alu sequence stops. That is a read from another
    Alu copy split at a homologous position (template switch / mismapping between Alu copies, often an
    inverted copy 0.2-3 kb away), never an insertion: a real junction jumps to the insert's 5' start or
    its poly-A (the consensus carries none, so tail read-through does not count). Test: ALU_COL_W bp of
    anchor + clip align locally (either strand) to an ALU_* consensus at >= ALU_COL_ID with >= ALU_COL_SIDE
    bp on each side of the breakpoint, each side at that identity on its own (a short error-laden overhang
    is the aligner running on, e.g. a PD49227 vector LTR junction at 0.71). Structure only -- no fragment
    or quality rescue. Reviewed calls of peartree_documents_filtered_k3 (2026-12-09): 32/296 FP; the only
    2 'TP' hits (AX001 chr17:71232289, Pair28 X:63536740) re-judged FP by Jeremy; 16/24 of that day's FP
    reviews; 62 of 1400 unreviewed calls. Unfiltered documents: 6 % of single-colony calls, 0/10 Alu calls
    with >= 5 carriers. L1 / SVA are left out: genuine L1 inserts next to an old reference L1 align across
    the junction at 70-85 %."""
    alus = [(n, a, {a[i:i + ALU_COL_K] for i in range(len(a) - ALU_COL_K + 1)})
            for n, a in ((n, s.rstrip("A")) for n, s, _ in lib if n.split()[0].startswith("ALU"))]
    if not alus:
        return ""
    for side in ("L", "R"):
        anchor, clip = junction_halves(cons, evid, loc, side)
        if len(anchor) < ALU_COL_SIDE or len(clip) < ALU_COL_SIDE:
            continue
        if side == "L":
            q, bp = clip[-ALU_COL_W:] + anchor[:ALU_COL_W], min(len(clip), ALU_COL_W)
        else:
            q, bp = anchor[-ALU_COL_W:] + clip[:ALU_COL_W], min(len(anchor), ALU_COL_W)
        for strand, s, b in (("+", q, bp), ("-", revcomp(q), len(q) - bp)):
            for name, alu, kms in alus:
                if not any(s[i:i + ALU_COL_K] in kms for i in range(len(s) - ALU_COL_K + 1)):
                    continue
                _, qs, qe, _, path = sw_local_span(s, alu)
                left, right = b - qs, qe - b
                if min(left, right) < ALU_COL_SIDE:
                    continue
                # each side on its own: a short, error-laden overhang is a local alignment running on, not
                # a contiguous Alu (columns: the deleted-in-query ones count against the side they sit in)
                ids = []
                for lo_, hi_ in ((qs, b), (b, qe)):
                    cols, last = [], qs
                    for qi, ok in path:
                        last = qi if qi is not None else last
                        if lo_ <= last < hi_:
                            cols.append(ok)
                    ids.append(sum(cols) / len(cols) if cols else 0.0)
                if min(ids) >= ALU_COL_ID:
                    return (f"Alu colinear junction: {side} anchor + clip are one contiguous "
                            f"{name.split()[0]} stretch ({left}+{right} bp @ {ids[0]:.2f}/{ids[1]:.2f}, {strand}), "
                            f"the clip continues the reference Alu (template switch between Alu copies)")
    return ""


def clip_len(cons, evid, loc, side):
    """bp of inserted (lower-case) sequence in combine's consensus for one end, else the evidence
    table's clip_consensus"""
    for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
        n = sum(len(x) for x in re.findall("[a-z]+", src))
        if n:
            return n
    return 0


def short_clip_cap(ecls, ln, rn, n_carriers, polya):
    """'' or why the call is capped at tier D for its SHORTER clip (ln / rn = clip_len of the two ends,
    ecls = annotate_v2 class, '' when not annotated, polya = a poly-A on either end). See the module
    docstring for the reviewed counts behind the three thresholds."""
    short = min(ln, rn)
    what = f"short clip: L{ln}/R{rn} bp"
    if short < CLIP_MIN_BP:
        return f"{what}, shorter end < {CLIP_MIN_BP}"
    if n_carriers > CLIP_MAX_CARRIERS:
        return ""
    if ecls in CLIP_NONRTE_CLASSES and short < CLIP_NONRTE_BP:
        return f"{what}, shorter end < {CLIP_NONRTE_BP} with no element class ({ecls or 'not annotated'})"
    if ecls in RTE_CLASSES and not polya and short < CLIP_RTE_NOPOLYA_BP:
        return f"{what}, shorter end < {CLIP_RTE_NOPOLYA_BP} for {ecls} without a poly-A"
    return ""


def het_exempt(ln, rn, pool_alt):
    """the low-allele-fraction test only flags a call with a long clip on both ends and enough alt reads"""
    return min(ln, rn) >= HET_EXEMPT_CLIP_BP and pool_alt >= HET_EXEMPT_ALT


def nonlocal_mates(loc, reads_by, genome, window):
    """MATE reads of the locus carrying >= SHORT_MATE_MIN bp of non-homopolymer sequence that does not
    place on the reference within +-window: sequence from inside an insertion (or from a far partner).
    Mates that place locally are flank, which every artefact has too."""
    p = parse_locus(loc)
    if not p:
        return 0
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    start = max(1, lo - window)
    ref = genome.fetch(c, start - 1, hi + window) or ""
    idx = kmer_index(ref, LOCAL_K_MATE)
    n = 0
    for r in reads_by.get(loc, []):
        if r[1] != "MATE":
            continue
        seq = r[5].upper()
        if len(re.sub(r"(A{5,}|C{5,}|G{5,}|T{5,})", "", seq)) < SHORT_MATE_MIN:
            continue
        hit = place(seq, idx, LOCAL_K_MATE)
        if hit and hit[0] >= LOCAL_MATE_VOTES:
            continue
        n += 1
    return n


def _judged(s):
    """complex enough to call an inverted copy: ACGT only, no homopolymer >= 8, >= FOLDBACK_MIN_ENTROPY bits"""
    if not s or set(s) - set("ACGT") or re.search(r"A{8,}|C{8,}|G{8,}|T{8,}", s):
        return False
    h = -sum(n / len(s) * math.log2(n / len(s)) for n in collections.Counter(s).values())
    return h >= FOLDBACK_MIN_ENTROPY


def foldback_ends(loc, cons, evid, genome):
    """{side: bp} for each end whose clip begins, at the junction, with >= FOLDBACK_MIN_BP bp that are an
    exact inverted copy of the reference within +-FOLDBACK_WINDOW bp of that junction (the longest such
    run). The clip is taken in reference orientation from combine's consensus (lower case): the LEFT
    clip's junction-proximal bases are its last, the RIGHT clip's its first; a fold-back reads the
    opposite strand, so the reverse complement of that run is what the reference holds. Only the
    junction-proximal run is tested -- what follows it may be another read's bases pooled into the
    consensus (PD41048 chr2:124777237-124777233: R `tttcaaacattttc` + `tctgtttt`)."""
    p = parse_locus(loc)
    if not p or genome is None:
        return {}
    c, a, b = p
    out = {}
    for side, junction in (("L", a), ("R", b)):
        cl = ""
        for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
            # the clip run touching the reference part: leading lower case (L), trailing (R)
            m = re.match(r"[a-z]+", src) if side == "L" else re.search(r"[a-z]+$", src)
            if m:
                cl = m.group().upper()
                break
        if len(cl) < FOLDBACK_MIN_BP:
            continue
        ref = (genome.fetch(c, max(0, junction - 1 - FOLDBACK_WINDOW), junction + FOLDBACK_WINDOW) or "").upper()
        for n in range(min(len(cl), FOLDBACK_MAX_BP), FOLDBACK_MIN_BP - 1, -1):
            piece = cl[-n:] if side == "L" else cl[:n]
            if _judged(piece) and revcomp(piece) in ref:
                out[side] = n
                break
    return out


def foldback_reason(fb):
    """foldback_ends() result -> (hard-rule violation, tier_note flag); one of them is ''"""
    if len(fb) == 2:
        return (f"fold-back: both clips begin with an inverted copy of the flank "
                f"(L{fb['L']}/R{fb['R']} bp within +-{FOLDBACK_WINDOW} bp of the junction), nothing inserted", "")
    if fb:
        (side, n), = fb.items()
        return "", f"flag: {side} clip begins with a {n}-bp inverted copy of the flank (possible fold-back, not capped)"
    return "", ""


def local_rearrangement(loc, cons, evid, genome, polya=0.0, min_frag=0):
    """'' unless the whole 'insert' is nearby reference -> the reason. Every non-homopolymer piece
    >= LR_PIECE_MIN bp of both clips places gaplessly within +-LR_WINDOW bp of the site, at most LR_MAX_MM
    mismatches overall, >= LR_MIN_BP bp placed in all, and at least one piece comes from >= LR_MIN_DIST bp
    away (a piece right at the junction is flank / TSD, which a genuine insertion's clip can carry too);
    no poly-A >= LR_POLYA_MAX, and min_frag (the best colony's independent junction fragments on its
    weaker end) <= LR_MAX_FRAGMENTS. Mates are NOT required (unlike the local-origin cap): these are template
    switches / fold-back chimeras onto a nearby, usually INVERTED, reference copy (the review app's
    'near the site' segments; Pair28 16:20071770: a clip 12.6 kb and one 2.5 kb away, both minus strand).
    Reviewed somatic calls of 33 runs, each on its own assembly (2026-11-29): 139/1054 FPs, 0/923 TPs;
    125 of the 139 in the four Chapman 2024 HSCT runs (Pair28/31/38/41, where it fires on ~55 % of ALL
    somatic rows). Every FP had 2-3 fragments on its weaker end; the only TPs the placement alone hits
    are four genuine local inversions / SVs (PD49228 15:69488041 <-> 15:69500803, 1:97794367; PD49229
    1:109660358) with 4-6 at VAF ~0.5 -- hence LR_MAX_FRAGMENTS. Young Alu TPs whose clip matches a
    neighbouring reference Alu at ~1.4 % mismatch are kept out by LR_MAX_MM."""
    p = parse_locus(loc)
    if not p or genome is None or polya >= LR_POLYA_MAX or min_frag > LR_MAX_FRAGMENTS:
        return ""
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    start = max(1, lo - LR_WINDOW)
    ref = (genome.fetch(c, start - 1, hi + LR_WINDOW) or "").upper()
    if not ref:
        return ""
    pieces = []
    for side in ("L", "R"):
        cl = ""
        for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
            cl = "".join(re.findall("[a-z]+", src)).upper()
            if cl:
                break
        pieces += [(side, x) for x in re.split(r"A{6,}|C{6,}|G{6,}|T{6,}", cl) if len(x) >= LR_PIECE_MIN]
    if not pieces:
        return ""
    idx = kmer_index(ref, LR_K)
    bp = mm = far = 0
    where = []
    for side, s0 in pieces:
        hit = place(s0, idx, LR_K)
        if not hit:
            return ""
        _, strand, d = hit
        s = s0 if strand == "+" else revcomp(s0)
        if d < 0 or d + len(s) > len(ref):
            return ""
        m = sum(x != y for x, y in zip(s, ref[d:d + len(s)]))
        if m > LR_PIECE_MAX_MM * len(s):
            return ""
        pos = d + start
        dist = 0 if lo <= pos <= hi else min(abs(pos - lo), abs(pos + len(s) - 1 - hi))
        far = max(far, dist)
        bp, mm = bp + len(s), mm + m
        where.append(f"{side} {len(s)}bp = {c}:{pos}({strand}) {dist} bp away")
    if bp < LR_MIN_BP or far < LR_MIN_DIST or mm > LR_MAX_MM * bp:
        return ""
    return (f"local rearrangement: the whole clip is reference within {LR_WINDOW // 1000} kb "
            f"({mm} mm / {bp} bp; " + "; ".join(where) + ")")


BP_LOCAL = 100000       # breakpoint-cluster cap: "nearby" = within this of the site, same contig
BP_K = 12               # seed k-mer for placing reads / clips in the +-BP_LOCAL window
BP_MIN_CLIP = 20        # a split read: this many bases unaligned at an end of its local placement ...
BP_OFF_SITE = 15        # ... with that end this far from the call's own junctions
BP_MERGE = 10           # breakpoints within this are one
BP_MIN_EXTRA = 2        # extra breakpoints needed
BP_MIN_ALIGNED = 30     # a read places locally when a gapless block this long matches ...
BP_MAX_MM = 0.02        # ... at <= this mismatch rate (an artefact copies nearby reference exactly; element
                        # reads of a real L1 / Alu otherwise place on an older reference copy next door)
BP_MIN_UNIQUE = 0.5     # ... and at least this share of the block outside soft-masked repeats (when the genome
                        # carries masks): a genome-wide aligner would not place repeat sequence here either
BP_CLIP_NEAR = 30       # a clip placing further than this from the site is local sequence, not the site itself
BP_CLIP_MIN = 20        # a clip needs this long a placed block to count
BP_MATE_NEAR = 1000     # a mate further than this from the site is a local mate, not the ordinary pair
BP_MIN_MATES = 2
BP_TAG = "local breakpoint cluster: "


def aligned_block(s, ref, d):
    """best-scoring gapless block of s placed at ref offset d (match +1, mismatch -3, Kadane):
    (q_start, q_end, mismatches) or None"""
    best, cur, cur_s, cur_mm = None, 0, 0, 0
    for i, x in enumerate(s):
        r = d + i
        if r < 0 or r >= len(ref):
            cur, cur_s, cur_mm = 0, i + 1, 0
            continue
        hit = x == ref[r]
        if cur <= 0:
            cur, cur_s, cur_mm = 0, i, 0
        cur += 1 if hit else -3
        cur_mm += not hit
        if cur > 0 and (best is None or cur > best[0]):
            best = (cur, cur_s, i + 1, cur_mm)
    return best[1:] if best else None


def breakpoint_cluster(loc, reads_by, cons, evid, genome, carriers=()):
    """'' or the tier-D reason when the call is one of several chimeric junctions within BP_LOCAL bp in its
    carrier colonies (Pair28 1:174500422, 11:72881660, 3:21533929, 2026-12-05): >= BP_MIN_EXTRA other
    split-read breakpoints (a read placed in the window with >= BP_MIN_CLIP bases unaligned at an end, that
    end > BP_OFF_SITE bp from the call's junctions) AND (a clip consensus places BP_CLIP_NEAR bp - BP_LOCAL
    from the site OR >= BP_MIN_MATES mates place 1 kb - BP_LOCAL from it). The same rule as
    cluster/apply_breakpoint_cluster.py, which reads the review app's hs1 minimap2 placements; here every
    read of the carrier colonies (reads.fa) is placed gaplessly on the discovery genome, near-exactly
    (BP_MAX_MM) and mostly outside soft-masked repeats (BP_MIN_UNIQUE) -- the stand-in for genome-wide
    placement. Needs a soft-masked genome (UCSC .2bit); on an unmasked one it does not judge."""
    p = parse_locus(loc)
    reads = reads_by.get(loc, [])
    if not p or genome is None or not reads:
        return ""
    cs = set(carriers or ())
    if cs and any(r[2] in cs for r in reads):
        reads = [r for r in reads if r[2] in cs]
    c, a, b = p
    lo, hi = min(a, b), max(a, b)
    start = max(1, lo - BP_LOCAL)
    fm = getattr(genome, "fetch_masked", None)
    masked = (fm(c, start - 1, hi + BP_LOCAL) if fm else "") or ""
    ref = (masked or genome.fetch(c, start - 1, hi + BP_LOCAL) or "").upper()
    if not ref:
        return ""
    if masked == ref:
        # no soft-masked repeats to tell unique sequence from a repeat copy next door: a young L1 / Alu
        # insertion's own reads would place on reference copies and look like a cluster -- do not judge
        return ""
    has_mask = True
    idx = kmer_index(ref, BP_K)

    def dist(x0, x1):
        return max(0, x0 - hi, lo - x1)

    def placed(q):
        """(ref start 1-based, ref end, q_start, q_end, len, strand) of q's best local block, or None"""
        hit = place(q, idx, BP_K)
        if not hit:
            return None
        _, strand, d = hit
        s = q if strand == "+" else revcomp(q)
        blk = aligned_block(s, ref, d)
        if not blk:
            return None
        qs, qe, mm = blk
        if qe - qs < BP_CLIP_MIN or mm > BP_MAX_MM * (qe - qs):
            return None
        if has_mask:
            blk_ref = masked[d + qs:d + qe]
            if sum(x.isupper() for x in blk_ref) < BP_MIN_UNIQUE * len(blk_ref):
                return None
        return start + d + qs, start + d + qe - 1, qs, qe, len(s), strand

    bps, n_mate, seen = set(), 0, set()
    for side, role, sample, frag, r12, seq in reads:
        q = seq.upper()
        if q in seen:
            continue
        seen.add(q)
        pl = placed(q)
        if not pl or pl[3] - pl[2] < BP_MIN_ALIGNED:
            continue
        r0, r1, qs, qe, n, _ = pl
        x = dist(r0, r1)
        if x > BP_LOCAL:
            continue
        if role in ("MATE", "DISC") and x > BP_MATE_NEAR:
            n_mate += 1
        for clipped, pos in ((qs, r0), (n - qe, r1)):
            if clipped >= BP_MIN_CLIP and min(abs(pos - lo), abs(pos - hi)) > BP_OFF_SITE:
                bps.add(pos)
    n_bp, last = 0, None
    for x in sorted(bps):
        if last is None or x - last > BP_MERGE:
            n_bp += 1
        last = x
    if n_bp < BP_MIN_EXTRA:
        return ""
    n_clip = 0
    for side in ("L", "R"):
        cl = ""
        for src in (cons.get((loc, side), ""), evid.get((loc, side), {}).get("clip_consensus", "")):
            cl = "".join(re.findall("[a-z]+", src)).upper()
            if cl:
                break
        if not usable_clip(cl):
            continue
        pl = placed(cl)
        if pl and BP_CLIP_NEAR < dist(pl[0], pl[1]) <= BP_LOCAL:
            n_clip += 1
    if n_clip >= 1 or n_mate >= BP_MIN_MATES:
        return (f"{BP_TAG}{n_bp} other split-read breakpoints within {BP_LOCAL // 1000} kb, "
                f"{n_clip} clip(s) and {n_mate} mate(s) map nearby")
    return ""


class RuleContext:
    """What the per-locus rules (judge) need beyond the locus' own facts. Built by main() from the farm
    inputs, and by cluster/refilter.py from a finished run's published files, so both apply the SAME rules."""

    def __init__(self, cons=None, evid=None, reads_by=None, has_insertions=False, genome=None, rte_lib=(),
                 bias=None, cn_events=(), colonies=(), min_p=0.9, max_noncarrier=2, local_window=5000,
                 het_alpha=0.05, het_rho=0.005, breakpoint_cluster=True):
        self.cons, self.evid, self.reads_by = cons or {}, evid or {}, reads_by or {}
        self.has_insertions, self.genome, self.rte_lib = has_insertions, genome, rte_lib or []
        self.bias, self.cn_events, self.colonies = bias or {}, list(cn_events or ()), list(colonies or ())
        self.min_p, self.max_noncarrier, self.local_window = min_p, max_noncarrier, local_window
        self.het_alpha, self.het_rho, self.breakpoint_cluster = het_alpha, het_rho, breakpoint_cluster


def judge(f, ctx):
    """Every per-locus rule of the table, in one place. f = the locus' facts (see main(): loc, known, jc,
    carriers, min_p, nc_n, f2_label, kind, ecls, tcall, polya_len, left_polyA, right_polyA, pool_alt,
    pool_ref, partner_conflict, cn_carriers, normal_carried). -> (tier, notes, violations, support):
    notes = tier_note parts ('tier X -> D' first when capped; 'flag: ...' parts never cap), violations =
    the hard rules the call fails (-> the excluded sheet unless known), support = best colony's fragments."""
    loc, k, jc, carriers = f["loc"], f["known"], f["jc"], f["carriers"]
    ecls, tcall = f.get("ecls", ""), f.get("tcall", "")
    cons, evid, reads_by, genome = ctx.cons, ctx.evid, ctx.reads_by, ctx.genome
    min_p = f.get("min_p", float("nan"))
    good_p = bool(carriers) and min_p >= ctx.min_p
    if k:
        tier = "A"
    elif jc in ("clade", "private", "trunk") and good_p and (ecls in RTE_CLASSES or tcall in TPRT_CALLS):
        tier = "B"
    elif jc in ("clade", "private", "trunk") and good_p:
        tier = "C"
    else:
        tier = "D"
    notes = []
    if f.get("f2_label") == "phylo_violating":
        notes.append("phylo_violating (tree_fit genotype2)")
    if jc == "private" and f.get("nc_n", 0) > ctx.max_noncarrier:
        notes.append(f"alt reads in {f['nc_n']} non-carrier colonies")
    tprt_like = tcall in TPRT_CALLS or fnum(f.get("polya_len"), 0) >= 10
    lo_note = local_origin(loc, evid, cons, reads_by, genome, ctx.local_window) if not (k or tprt_like) else ""
    if lo_note:
        notes.append(lo_note)
    flags = []
    tt, tt_note = tract_tsd(loc, cons, evid, genome, ctx.rte_lib) if not k else ("", "")
    if tt == "cap":
        notes.append(tt_note)
    elif tt == "flag":
        flags.append(tt_note)
    ln = rn = 0
    if ctx.has_insertions and not k:
        ln, rn = clip_len(cons, evid, loc, "L"), clip_len(cons, evid, loc, "R")
        sc = short_clip_cap("" if ecls in (".", "NA", "nan") else ecls, ln, rn, len(carriers),
                            f.get("left_polyA") == "Y" or f.get("right_polyA") == "Y")
        if sc:
            notes.append(sc)
    pool_alt, pool_ref = f.get("pool_alt", 0), f.get("pool_ref", 0)
    cn_events = ctx.cn_events
    hemi = cn_hemizygous(loc, carriers, cn_events) if cn_events and jc in ("clade", "private", "trunk") else ""
    b = ctx.bias.get(f.get("kind", ""), ctx.bias.get("global", 1.0))
    if ctx.het_alpha > 0 and not k and pool_alt + pool_ref > 0 and hemi:
        e = CN_HEMI_AF / (1 - CN_HEMI_AF) * b
        ph = betabinom_cdf(pool_alt, pool_alt + pool_ref, e / (1 + e), ctx.het_rho)
        if ph < ctx.het_alpha:
            notes.append(f"allele fraction {pool_alt}/{pool_alt + pool_ref} below hemizygous: every carrier "
                         f"inside {hemi} (expected {e / (1 + e):.2f}, rho = {ctx.het_rho:g}, p = {ph:.2g})")
    elif ctx.het_alpha > 0 and not k and pool_alt + pool_ref > 0:
        ph = betabinom_cdf(pool_alt, pool_alt + pool_ref, b / (1 + b), ctx.het_rho)
        if ph < ctx.het_alpha:
            msg = (f"allele fraction {pool_alt}/{pool_alt + pool_ref} below heterozygous "
                   f"(expected {b / (1 + b):.2f}, rho = {ctx.het_rho:g}, p = {ph:.2g})")
            if het_exempt(ln, rn, pool_alt):
                flags.append(f"flag: {msg}, not capped: both clips >= {HET_EXEMPT_CLIP_BP} bp "
                             f"and >= {HET_EXEMPT_ALT} alt reads")
            else:
                notes.append(msg)
    # the costly placement only where it can still change a tier
    if ctx.breakpoint_cluster and not k and tier in ("B", "C") and not notes:
        bc = breakpoint_cluster(loc, reads_by, cons, evid, genome, carriers)
        if bc:
            notes.append(bc)
    if notes and tier in ("B", "C"):
        notes.insert(0, f"tier {tier} -> D")
        tier = "D"
    notes += flags
    violations, support = hard_rules(loc, reads_by, ctx.has_insertions, cons)
    if ctx.has_insertions and genome is not None:
        ln, rn = clip_len(cons, evid, loc, "L"), clip_len(cons, evid, loc, "R")
        if ln <= SHORT_CLIP_BP and rn <= SHORT_CLIP_BP and nonlocal_mates(loc, reads_by, genome, ctx.local_window) == 0:
            violations.append(f"both clips <= {SHORT_CLIP_BP} bp (L{ln}/R{rn}) and no mate with sequence "
                              f"off the local reference (+-{ctx.local_window} bp)")
    if genome is not None:
        fb_violation, fb_flag = foldback_reason(foldback_ends(loc, cons, evid, genome))
        if fb_violation:
            violations.append(fb_violation)
        elif fb_flag:
            notes.append(fb_flag)
    if genome is not None:
        mf = re.search(r"L(\d+)/R(\d+)", support or "")
        lr = local_rearrangement(loc, cons, evid, genome, fnum(f.get("polya_len"), 0),
                                 min(int(mf.group(1)), int(mf.group(2))) if mf else 0)
        if lr:
            violations.append(lr)
    if genome is not None and ctx.has_insertions and not k:
        at = alu_tail(loc, genome, ctx.rte_lib)
        if at:
            violations.append(at)
    if genome is not None and not k and ("" if ecls in (None, ".", "NA", "nan") else ecls) in CLIP_NONRTE_CLASSES:
        hp = homopolymer_site(loc, genome)
        if hp:
            violations.append(hp)
    if ctx.has_insertions and not k:
        ac = alu_colinear(loc, cons, evid, ctx.rte_lib)
        if ac:
            violations.append(ac)
    pc = f.get("partner_conflict", "") or ""
    if pc and pc != "." and ecls not in RTE_CLASSES and tcall not in TPRT_CALLS:
        violations.append("unrelated partners: " + pc)
    if cn_events:
        cn = cn_masked(loc, f.get("cn_carriers") or [], ctx.colonies, cn_events)
        if cn:
            violations.append("germline masked by copy-number loss: carriers = every tip outside " + cn)
    if f.get("normal_carried"):
        violations.append("germline: carried by the matched normal " + f["normal_carried"])
    if violations and k:
        notes.append("KNOWN but fails: " + "; ".join(violations))
    return tier, notes, violations, support


def binom_cdf(k, n, p):
    """P(X <= k), X ~ Binomial(n, p) (stdlib)"""
    if n <= 0:
        return 1.0
    lp, lq = math.log(p), math.log1p(-p)
    return min(1.0, sum(math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq)
                        for i in range(0, k + 1)))


def betabinom_cdf(k, n, p, rho):
    """P(X <= k), X ~ BetaBinomial(n, p, rho); rho <= 0 falls back to the binomial.

    Carrier alt/ref counts are overdispersed relative to a binomial: pooling over
    colonies, libraries and local mappability adds locus-to-locus spread in the alt
    fraction on top of read sampling. Measured on the 214 orthogonally validated
    somatic insertions in PD49229 (lentiviral vector integrations, confirmed against
    the published VIS list): Pearson chi2/df = 1.16, beta-binomial MLE rho = 0.010,
    LRT chi2 = 4.1 on 1 df. Ignoring it makes the test anti-conservative exactly where
    it has the most power, so the false-demotion rate of TRUE insertions climbs with
    depth (1% below 15 reads, 8% at 15-24, 11% at 25-39, 29% at 40+;
    Cochran-Armitage P = 0.003) while their allele fraction stays flat.
    """
    if n <= 0:
        return 1.0
    if rho <= 0:
        return binom_cdf(k, n, p)
    s = (1.0 - rho) / rho
    a0, b0 = p * s, (1.0 - p) * s
    base = math.lgamma(n + 1) + math.lgamma(a0 + b0) - math.lgamma(n + a0 + b0) - math.lgamma(a0) - math.lgamma(b0)
    return min(1.0, sum(math.exp(base - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                                 + math.lgamma(i + a0) + math.lgamma(n - i + b0))
                        for i in range(0, k + 1)))


def refbias_b(rows):
    """{kind: b} plus 'global' from the joint refbias table"""
    out = {}
    for r in rows:
        b = fnum(r.get("b"))
        if b != b or b <= 0:
            continue
        if r.get("scope") == "global":
            out["global"] = b
        elif r.get("scope") == "kind":
            out[r.get("name", "")] = b
    return out


# ------------------------------------------------------------------ xlsx (minimal SpreadsheetML)
def col_letter(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def sheet_xml(rows, widths=None, freeze=True, autofilter=True):
    out = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">']
    if freeze and rows:
        out.append('<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
                   'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>')
    if widths:
        out.append("<cols>" + "".join(f'<col min="{i + 1}" max="{i + 1}" width="{w}" customWidth="1"/>'
                                      for i, w in enumerate(widths)) + "</cols>")
    out.append("<sheetData>")
    for ri, row in enumerate(rows):
        cells = []
        for ci, v in enumerate(row):
            ref = f"{col_letter(ci)}{ri + 1}"
            style = ' s="1"' if ri == 0 and autofilter else ""
            if v is None or v == "":
                continue
            if isinstance(v, bool):
                v = "yes" if v else "no"
            if isinstance(v, (int, float)) and not (isinstance(v, float) and v != v):
                cells.append(f'<c r="{ref}"{style}><v>{v}</v></c>')
            else:
                t = escape(str(v))[:32000]
                cells.append(f'<c r="{ref}" t="inlineStr"{style}><is><t xml:space="preserve">{t}</t></is></c>')
        out.append(f'<row r="{ri + 1}">' + "".join(cells) + "</row>")
    out.append("</sheetData>")
    if autofilter and rows and rows[0]:
        out.append(f'<autoFilter ref="A1:{col_letter(len(rows[0]) - 1)}{max(1, len(rows))}"/>')
    out.append("</worksheet>")
    return "".join(out)


def write_xlsx(path, sheets):
    """sheets: list of (name, rows, widths, is_table)"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        n = len(sheets)
        z.writestr("[Content_Types].xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="xml" ContentType="application/xml"/>'
                   '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                   '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                   + "".join(f'<Override PartName="/xl/worksheets/sheet{i + 1}.xml" '
                             'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
                             for i in range(n)) + "</Types>")
        z.writestr("_rels/.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
                   "</Relationships>")
        z.writestr("xl/workbook.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                   'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                   + "".join(f'<sheet name="{escape(s[0])}" sheetId="{i + 1}" r:id="rId{i + 1}"/>' for i, s in enumerate(sheets))
                   + "</sheets></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   + "".join(f'<Relationship Id="rId{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i + 1}.xml"/>'
                             for i in range(n))
                   + f'<Relationship Id="rId{n + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
                   "</Relationships>")
        z.writestr("xl/styles.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                   '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font>'
                   '<font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
                   '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
                   '<fill><patternFill patternType="solid"><fgColor rgb="FFDDEBF7"/></patternFill></fill></fills>'
                   '<borders count="1"><border/></borders>'
                   '<cellStyleXfs count="1"><xf/></cellStyleXfs>'
                   '<cellXfs count="2"><xf xfId="0"/><xf xfId="0" fontId="1" fillId="2" applyFont="1" applyFill="1"/></cellXfs>'
                   '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
                   "</styleSheet>")
        for i, (name, rows, widths, is_table) in enumerate(sheets):
            z.writestr(f"xl/worksheets/sheet{i + 1}.xml", sheet_xml(rows, widths, freeze=is_table, autofilter=is_table))


# ------------------------------------------------------------------ combine outputs
def read_consensus(path, wanted):
    """combined.txt.gz (FASTQ, titles <locus>:L / <locus>:R) -> {(locus, 'L'|'R'): seq}"""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with gzip.open(path, "rt") as fh:
        while True:
            t = fh.readline()
            if not t:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            name = t.strip()[1:]
            loc, _, side = name.rpartition(":")
            if loc in wanted and side in ("L", "R"):
                out[(loc, side)] = seq
    return out


def read_evidence(path, wanted):
    """insertions.evidence.tsv.gz -> {(locus, 'L'|'R'): row} (side LEFT/RIGHT mapped to L/R)"""
    out = {}
    for r in read_tsv(path):
        loc = r.get("insertion_id", "")
        if loc in wanted:
            side = {"LEFT": "L", "RIGHT": "R"}.get(r.get("side", "").upper(), r.get("side", ""))
            out.setdefault((loc, side), r)
    return out


def read_reads(path, wanted):
    """insertions.reads.fa.gz (>locus|side|role|sample|frag|r12) -> {locus: [(side, role, sample, frag, r12, seq)]}"""
    out = collections.defaultdict(list)
    if not path or not os.path.exists(path):
        return out
    with gzip.open(path, "rt") as fh:
        head = None
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                head = line[1:].split("|")
            elif head is not None:
                if head[0] in wanted:
                    h = head + [""] * (6 - len(head))
                    out[head[0]].append((h[1], h[2], h[3], h[4], h[5], line))
                head = None
    return out


# ------------------------------------------------------------------ matched normal
P_CARRIER, P_ABSENT_ROW = 0.9, 0.8   # = tools/genotype2_io.py (stdlib-only here)


def read_normals(paths):
    """{sample: {locus: genotype2 row}} of the matched normals' per-sample files."""
    out = {}
    for p in paths:
        s = os.path.basename(p)
        s = re.sub(r"\.(txt|tsv)(\.gz)?$", "", s)
        rows = read_tsv(p)
        if rows and "p_het" not in rows[0]:
            sys.exit(f"--normal {p}: not a genotype2 per-sample file (no p_het column)")
        out[s] = {r["locus"]: r for r in rows}
    return out


def normal_bucket(g):
    """present / absent / ambiguous / no_data of one genotype2 row (genotype2_io.v2_row_bucket)."""
    if not g or g.get("status") != "ok":
        return "no_data"
    if fnum(g.get("p_het"), 0) + fnum(g.get("p_hom"), 0) >= P_CARRIER:
        return "present"
    if fnum(g.get("p_absent"), 0) >= P_ABSENT_ROW:
        return "absent"
    return "ambiguous"


def normal_summary(loc, normals):
    """(per-normal 'sample:alt/ref P=..' text, the same for the normals that carry the locus)."""
    txt, car = [], []
    for s, rows in normals.items():
        g = rows.get(loc)
        if not g or g.get("status") != "ok":
            txt.append(f"{s}:{(g or {}).get('status') or 'no row'}")
            continue
        alt, ref = int(fnum(g.get("n_alt"), 0)), int(fnum(g.get("n_ref"), 0))
        p = fnum(g.get("p_het"), 0) + fnum(g.get("p_hom"), 0)
        vaf = f", VAF {alt / (alt + ref):.2f}" if alt + ref else ""
        t = f"{s}:{alt}/{ref} P={p:.3f}{vaf}"
        txt.append(t)
        if normal_bucket(g) == "present":
            car.append(t)
    return "; ".join(txt), "; ".join(car)


def germline_status(loc, normals):
    """germline / non-germline P=<min p_absent over the normals> / unknown."""
    if not normals:
        return ""
    b = [normal_bucket(nr.get(loc)) for nr in normals.values()]
    if "present" in b:
        return "germline"
    if all(x == "absent" for x in b):
        return f"non-germline P={min(fnum(nr[loc].get('p_absent'), 0) for nr in normals.values()):.3f}"
    return "unknown"


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patient", required=True)
    ap.add_argument("--joint", required=True, help="genotype2 joint table (<P>.joint.tsv)")
    ap.add_argument("--genotype-dir", required=True, help="genotype2 per-colony files <colony>.txt.gz")
    ap.add_argument("--fit-v2", help="tree_fit phylo_fit.tsv on the genotype2 files")
    ap.add_argument("--fit-legacy", help="tree_fit phylo_fit.tsv on the legacy genotypes")
    ap.add_argument("--annotation", help="annotate_v2 table <P>.annotated.csv.gz")
    ap.add_argument("--known", help="patients/<organ>/<P>/known_insertions.tsv")
    ap.add_argument("--refbias", help="joint reference-bias table (<P>.joint.refbias.tsv)")
    ap.add_argument("--insertions-dir",
                    help="combine output dir: adds clip consensus (<P>.combined.txt.gz), per-side evidence "
                         "(<P>.insertions.evidence.tsv.gz) and a reads sheet with every clipped read and mate "
                         "(<P>.insertions.reads.fa.gz)")
    ap.add_argument("--rte-library", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "rte_library"),
                    help="RTE library dir: active.tsv describes the nearest active element (default: the repo's resources/rte_library)")
    ap.add_argument("--min-p", type=float, default=0.9, help="carrier P(carrier) for tiers B/C (0.9 = annotate_v2's)")
    ap.add_argument("--max-noncarrier-colonies", type=int, default=2,
                    help="a private call with alt reads in more other colonies is capped at tier D (default 2)")
    ap.add_argument("--genome", help="reference of the discovery genome (.2bit or FASTA): enables the local-origin check")
    ap.add_argument("--local-window", type=int, default=5000, help="local-origin check: bp either side of the locus")
    ap.add_argument("--het-alpha", type=float, default=0.05,
                    help="cap a call at tier D when its carriers' pooled alt reads reject a heterozygote at this "
                         "one-sided p (0 = off)")
    ap.add_argument("--het-rho", type=float, default=0.005,
                    help="overdispersion of the carrier alt fraction for the --het-alpha test (beta-binomial "
                         "intra-class correlation; 0 = plain binomial). A plain binomial demotes 7%% of the 214 "
                         "validated somatic insertions in PD49229 rather than the nominal 5%%, and does it more "
                         "often the deeper the locus. The default 0.005 restores the nominal rate (5.1%%) and only "
                         "releases loci at allele fraction >= 0.45, where real heterozygotes live; the MLE 0.01 "
                         "overshoots (4.2%%) and starts releasing PD45886's 0.18-0.27 artefact band")
    ap.add_argument("--copy-number", help="patients/<organ>/<P>/copy_number.tsv: clade losses / LOH that mask germline insertions")
    ap.add_argument("--tree", help="the patient SNV tree (Newick); resolves the copy_number.tsv clades")
    ap.add_argument("--assembly", default=os.environ.get("PT_ASSEMBLY", "GRCh38"), choices=("GRCh38", "GRCh37", "GRCm38"),
                    help="coordinates of the loci, for arm-level copy-number events (default $PT_ASSEMBLY or GRCh38)")
    ap.add_argument("--normal", action="append", default=[],
                    help="genotype2 per-sample file (<sample>.txt.gz) of a matched NON-tree sample (buccal, ...): "
                         "candidates it carries are excluded as germline; repeatable")
    ap.add_argument("--no-breakpoint-cluster", action="store_true",
                    help="skip the local breakpoint-cluster cap (it places every carrier read in +-100 kb)")
    ap.add_argument("--out", required=True, help="output .xlsx")
    a = ap.parse_args()

    joint = {r["locus"]: r for r in read_tsv(a.joint)}
    if not joint:
        sys.exit(f"no rows in {a.joint}")
    colonies = [k[2:] for k in next(iter(joint.values())) if k.startswith("p_")]
    fit2 = {r["locus"]: r for r in read_tsv(a.fit_v2)}
    fitl = {r["locus"]: r for r in read_tsv(a.fit_legacy)}
    ann = {r["locus"]: r for r in read_tsv(a.annotation)}
    known = [k for k in read_tsv(a.known) if k.get("locus")]
    active = {r["id"]: r for r in read_tsv(os.path.join(a.rte_library, "active.tsv")) if r.get("id")}
    bias = refbias_b(read_tsv(a.refbias))
    td_sources = {r["id"]: r for r in read_tsv(os.path.join(a.rte_library, "transduction_sources.tsv")) if r.get("id")}
    cn_events = []
    if a.copy_number and read_tsv(a.copy_number):
        if not a.tree:
            sys.exit("--copy-number needs --tree (the clades are tips' most recent common ancestors)")
        cen = read_centromeres(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources",
                                            "centromeres.tsv"), a.assembly)
        cn_events = read_copy_number(a.copy_number, a.tree, colonies, cen)
        for ev in cn_events:
            print(f"copy number: {ev[4]} -> {ev[0]}:{ev[1]}-{ev[2]}")
    genome = None
    if a.genome:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
        from tools.rte.genome import open_genome
        genome = open_genome(a.genome)
    rte_lib = rte_index(a.rte_library) if genome is not None else []
    normals = read_normals(a.normal)
    for n, rows_n in normals.items():
        print(f"matched normal {n}: {len(rows_n)} loci, "
              f"{sum(normal_bucket(g) == 'present' for g in rows_n.values())} carried")

    # candidate set
    cand = collections.OrderedDict()
    for loc, r in joint.items():
        if joint_class(r) in ("clade", "private"):
            cand[loc] = "genotype2"
    for loc, r in fitl.items():
        cls, lab = r.get("class", ""), r.get("label", "")
        if cls == "private" or (cls == "informative_shared" and lab == "phylo_consistent"):
            cand[loc] = cand.get(loc, "") and "both" or "legacy"
    trunk = set()
    if normals:
        for loc, r in joint.items():
            if joint_class(r) == "ROOT" and all(normal_bucket(nr.get(loc)) == "absent" for nr in normals.values()):
                trunk.add(loc)
                cand.setdefault(loc, "normal_absent")
        print(f"trunk: {len(trunk)} ROOT loci every matched normal is confidently without -> candidates")
    known_hit = {}
    for loc in joint:
        k = match_known(loc, known)
        if k:
            known_hit[loc] = k
            cand.setdefault(loc, "known")

    # per-colony reads for the candidates
    gt = {}
    for c in colonies:
        p = os.path.join(a.genotype_dir, c + ".txt.gz")
        if os.path.exists(p):
            gt[c] = {g["locus"]: g for g in read_tsv(p) if g["locus"] in cand}

    cons, evid, reads_by = {}, {}, {}
    if a.insertions_dir:
        stem = os.path.join(a.insertions_dir, a.patient)
        cons = read_consensus(stem + ".combined.txt.gz", cand)
        evid = read_evidence(stem + ".insertions.evidence.tsv.gz", cand)
        reads_by = read_reads(stem + ".insertions.reads.fa.gz", cand)
        print(f"combine outputs: consensus for {len({k[0] for k in cons})} loci, evidence for "
              f"{len({k[0] for k in evid})}, reads for {len(reads_by)} ({sum(map(len, reads_by.values()))} reads)")

    header = ["tier", "tier_note", "locus", "chrom", "start", "end", "kind", "source", "known", "known_carriers",
              "joint_class", "joint_best", "n_carriers", "carriers", "min_P_carrier", "post_best", "log10_bf_tree",
              "carrier_reads (alt/ref/uninf)", "carrier_vaf_mean", "alt_reads_in_noncarriers", "n_noncarriers_with_alt",
              "normal_reads (alt/ref, P carrier)", "germline_status",
              "treefit_v2_class", "treefit_v2_label", "treefit_v2_carriers",
              "treefit_legacy_class", "treefit_legacy_label", "treefit_legacy_carriers",
              "element_class", "element", "tprt_call", "tprt_score", "tsd_len", "tsd_seq", "polya_len",
              "left_polyA", "right_polyA", "en_motif", "structure", "element_identity", "nearest_active",
              "active_subfamily", "active_ta_status", "active_tier", "active_hotness", "active_n_daughters",
              "active_locus_hg38", "td3p_source", "td3p_source_band", "td3p_source_subfamily", "td3p_source_hotness",
              "td3p_source_n_daughters", "td3p_source_hg38", "td3p_end_in_flank", "covered_5p", "covered_3p", "rte_tags", "rte_detail",
              "site_region", "site_gene", "site_strand", "conclusion",
              "L_n_reads", "L_n_fragments", "L_n_samples", "L_n_mates", "L_polya_len", "L_beyond_polya",
              "R_n_reads", "R_n_fragments", "R_n_samples", "R_n_mates", "R_polya_len", "R_beyond_polya",
              "reads_by_role", "L_junction (REF upper | clip lower)", "R_junction (REF upper | clip lower)",
              "L_clip_consensus", "R_clip_consensus", "junction_fragments (best colony L/R)"]
    ctx = RuleContext(cons=cons, evid=evid, reads_by=reads_by, has_insertions=bool(a.insertions_dir), genome=genome,
                      rte_lib=rte_lib, bias=bias, cn_events=cn_events, colonies=colonies, min_p=a.min_p,
                      max_noncarrier=a.max_noncarrier_colonies, local_window=a.local_window,
                      het_alpha=a.het_alpha, het_rho=a.het_rho,
                      breakpoint_cluster=not a.no_breakpoint_cluster)
    rows, excluded = [], []
    for loc, src in cand.items():
        j = joint.get(loc, {})
        f2, fl, an = fit2.get(loc, {}), fitl.get(loc, {}), ann.get(loc, {})
        k = known_hit.get(loc)
        jc = joint_class(j) if j else "NA"
        if loc in trunk:
            jc = "trunk"
        carriers = [c for c in (j.get("carriers") or "").split(",") if c] if jc in ("clade", "private") else []
        if jc == "trunk":
            carriers = [c for c in colonies if fnum(j.get("p_" + c), 0) >= a.min_p]
        ps = [fnum(j.get("p_" + c)) for c in carriers]
        min_p = min(ps) if ps else float("nan")
        reads, vafs = [], []
        pool_alt = pool_ref = 0
        for c in carriers:
            g = gt.get(c, {}).get(loc)
            if g:
                reads.append(f"{c}:{g['n_alt']}/{g['n_ref']}/{g['n_uninf']}")
                pool_alt += int(fnum(g.get("n_alt"), 0))
                pool_ref += int(fnum(g.get("n_ref"), 0))
                v = fnum(g.get("vaf"))
                if v == v:
                    vafs.append(v)
        nc_alt, nc_n = 0, 0
        for c in gt:
            if c in carriers:
                continue
            g = gt[c].get(loc)
            if g:
                n = int(fnum(g.get("n_alt"), 0))
                nc_alt += n
                nc_n += n > 0
        ecls = an.get("class", "")
        tcall = an.get("tprt_call", "")
        nreads, ncar = normal_summary(loc, normals)
        gstat = germline_status(loc, normals)
        facts = {"loc": loc, "known": bool(k), "jc": jc, "carriers": carriers, "min_p": min_p, "nc_n": nc_n,
                 "f2_label": f2.get("label", ""), "kind": j.get("locus_kind") or f2.get("locus_kind", ""),
                 "ecls": ecls, "tcall": tcall, "polya_len": an.get("polya_len"),
                 "left_polyA": an.get("left_polyA"), "right_polyA": an.get("right_polyA"),
                 "pool_alt": pool_alt, "pool_ref": pool_ref, "partner_conflict": an.get("partner_conflict", ""),
                 "cn_carriers": carriers or [c for c in (fl.get("carriers") or f2.get("carriers") or "").split(",") if c],
                 "normal_carried": ncar}
        tier, notes, violations, support = judge(facts, ctx)
        p = parse_locus(loc) or ("", "", "")
        num = lambda x: (round(fnum(x), 4) if fnum(x) == fnum(x) else (x or ""))
        clean = lambda x: "" if x in (None, ".", "NA", "nan") else x
        rows.append([tier, "; ".join(notes), loc, p[0], p[1], p[2], j.get("locus_kind") or f2.get("locus_kind", ""), src,
                     bool(k), k.get("carriers", "") if k else "",
                     jc, j.get("best", ""), len(carriers) if carriers else "", ",".join(carriers),
                     round(min_p, 4) if min_p == min_p else "", num(j.get("post_best")), num(j.get("log10_bf_tree")),
                     "; ".join(reads), round(sum(vafs) / len(vafs), 3) if vafs else "", nc_alt, nc_n, nreads, gstat,
                     f2.get("class", ""), f2.get("label", ""), f2.get("carriers", ""),
                     fl.get("class", ""), fl.get("label", ""), fl.get("carriers", ""),
                     clean(ecls) or ("(not annotated)" if not an else ""), clean(an.get("element", "")),
                     clean(tcall), num(clean(an.get("tprt_score", ""))), num(clean(an.get("tsd_len", ""))),
                     clean(an.get("tsd_seq", "")), num(clean(an.get("polya_len", ""))),
                     clean(an.get("left_polyA", "")), clean(an.get("right_polyA", "")),
                     clean(an.get("en_motif", "")), clean(an.get("structure", "")),
                     num(clean(an.get("element_identity", ""))), clean(an.get("nearest_active", "")),
                     *active_cols(active.get(an.get("nearest_active", ""), {})),
                     *td_cols(an, td_sources),
                     num(clean(an.get("covered_5p", ""))), num(clean(an.get("covered_3p", ""))),
                     clean(an.get("tags", "")), clean(an.get("rte_detail", "")),
                     clean(an.get("site_region", "")), clean(an.get("site_gene", "")), clean(an.get("site_strand", "")),
                     clean(an.get("conclusion", ""))] + side_cols(loc, evid, cons, reads_by) + [support])
        if violations and not k:
            excluded.append(["; ".join(violations)] + rows.pop())
    rank = {"A": 0, "B": 1, "C": 2, "D": 3}
    H = {h: i for i, h in enumerate(header)}
    rows.sort(key=lambda r: (rank[r[0]], bool(r[1]), -(r[H["n_carriers"]] or 0), -(fnum(r[H["tprt_score"]], 0)), r[H["locus"]]))
    excluded.sort(key=lambda r: (rank[r[1]], r[1 + H["locus"]]))
    widths = [5, 40, 28, 7, 11, 11, 18, 10, 7, 30, 10, 16, 6, 40, 9, 9, 9, 50, 9, 9, 9, 30, 24,
              18, 16, 30, 18, 16, 30, 18, 18, 12, 8, 7, 14, 8, 6, 6, 9, 14, 9, 14, 9, 7, 16, 12, 8, 30, 20, 18, 18, 10, 8, 30, 9, 8, 8, 20, 60, 14, 14, 6, 60,
              7, 7, 7, 7, 7, 9, 7, 7, 7, 7, 7, 9, 30, 60, 60, 50, 50, 22]

    tier_n = collections.Counter(r[0] for r in rows)
    readme = [["PEAR-TREE somatic insertion candidates", a.patient],
              ["", ""],
              ["rows", len(rows)]] + [[f"tier {t}", f"{tier_n.get(t, 0)}  -  {d}"] for t, d in TIERS.items()] + [
              ["excluded", f"{len(excluded)}  -  hard rules: |TSD/deletion| <= {MAX_SITE_GAP} bp; in one colony >= {MIN_JUNCTION_FRAGMENTS} "
                           f"independent fragments on one end and >= {MIN_OTHER_END_FRAGMENTS} on the other"
                           + (f", or >= {LONE_END_STRONG} on one end and >= 1 on the other" if LONE_END_STRONG else "")
                           + " (CLIP/POLYA; beside a clip also SHORT; "
                           f"a discordant pair never counts; fragments must agree on >= {AGREE12_BP} clip bases with <= {FRAG_AGREE_EDITS} "
                           "mismatches/indels, poly-A bases count; "
                           f"a shared molecule end, or read+mate within {DUP_SHIFT} bp = one PCR molecule); "
                           f"not both clips <= {SHORT_CLIP_BP} bp without a mate off the local reference; "
                           f"the clips not entirely reference within {LR_WINDOW // 1000} kb (<= {int(LR_MAX_MM * 100)} % mismatch, "
                           f"one piece >= {LR_MIN_DIST} bp away, poly-A < {LR_POLYA_MAX}, <= {LR_MAX_FRAGMENTS} fragments on an end: a local template switch); "
                           "the two clips not uniquely mapped to unrelated loci (annotate partner_conflict); "
                           "carriers not exactly the tips OUTSIDE clades with a copy-number loss / LOH of the locus "
                           f"(copy_number.tsv, +-{int(CN_TOLERANCE * 100)} % of tips: a germline insertion on the lost homolog)"
                           + ("" if a.insertions_dir else "  [fragment rule NOT checked: no --insertions-dir]")
                           + ("" if genome else "  [short-clip rule NOT checked: no --genome]")],
              ["", ""],
              ["inputs", ""],
              ["genotype2 joint", os.path.abspath(a.joint)],
              ["genotype2 per-colony", os.path.abspath(a.genotype_dir)],
              ["tree_fit (genotype2)", os.path.abspath(a.fit_v2) if a.fit_v2 else "-"],
              ["tree_fit (legacy)", os.path.abspath(a.fit_legacy) if a.fit_legacy else "-"],
              ["annotation", os.path.abspath(a.annotation) if a.annotation else "-"],
              ["known insertions", os.path.abspath(a.known) if a.known else "-"],
              ["matched normal", ", ".join(os.path.abspath(x) for x in a.normal) or "-"],
              ["copy number", os.path.abspath(a.copy_number) if cn_events else "-"]] + [
              ["", f"{ev[4]} = {ev[0]}:{ev[1]}-{ev[2]} ({a.assembly})"] for ev in cn_events] + [
              ["", ""],
              ["columns", ""],
              ["tier_note", "why a call was capped at tier D: phylo_violating (tree_fit genotype2), alt reads in more than "
                            f"{a.max_noncarrier_colonies} non-carrier colonies (private calls), local origin -- every clip is "
                            f"reference within {a.local_window} bp and the mates lie in the flanks, so nothing was inserted -- "
                            f"or an allele fraction below heterozygous (pooled carrier alt reads, one-sided "
                            f"beta-binomial p < {a.het_alpha} against b/(1+b) with overdispersion rho = {a.het_rho:g}, "
                            f"b = the joint reference bias; a colony is clonal"
                            + (f"; below hemizygous instead when every carrier is inside a clade with a copy-number "
                               f"LOSS of the locus: {CN_HEMI_AF} at odds x b" if cn_events else "") + "), "
                            f"(only flagged when both clips are >= {HET_EXEMPT_CLIP_BP} bp and the carriers pool "
                            f">= {HET_EXEMPT_ALT} alt reads), or a short clip -- the shorter clip consensus is "
                            f"< {CLIP_MIN_BP} bp, or < {CLIP_NONRTE_BP} bp with no element class, or < {CLIP_RTE_NOPOLYA_BP} bp "
                            f"for an RTE class without a poly-A (the last two only with <= {CLIP_MAX_CARRIERS} carriers), "
                            f"or a poly-A tract read-through -- the TSD is a reference single-base run >= {TRACT_MIN} bp "
                            f"with both breakpoints on its ends and no clip is RTE sequence (one breakpoint only: "
                            f"'flag:', not capped), or a local breakpoint cluster -- >= {BP_MIN_EXTRA} other split-read "
                            f"breakpoints within {BP_LOCAL // 1000} kb in the carriers' reads and a clip (or >= {BP_MIN_MATES} "
                            f"mates) placing nearby"
                            + ("" if genome else " (local-origin check OFF: no --genome)")],
              ["source", "genotype2 = joint step places it on a branch below the root; legacy = legacy tree_fit "
                         "calls it private / phylo-consistent shared; both; known = only via the known list"],
              ["joint_class", "clade (>= 2 carriers below one branch), private (one tip), ROOT, INDEP, NOISE; "
                              "trunk = ROOT but absent from the matched normal (--normal): clone-wide somatic candidate"],
              ["min_P_carrier", "lowest per-colony P(carrier) among the joint carriers; annotate_v2 counts a carrier at >= 0.9. "
                                "Judge private calls on this, not on log10_bf_tree (a private event's BF saturates near 2)"],
              ["carrier_reads", "per carrier colony: alt / ref / uninformative reads from the genotype2 realignment"],
              ["alt_reads_in_noncarriers", "alt reads summed over all other colonies (background / missed carriers)"],
              ["germline_status", "matched normal verdict: germline (it carries the locus), non-germline P=<its p_absent> "
                                  "(confidently without it; a joint ROOT locus becomes joint_class trunk), or unknown "
                                  "(ambiguous / no reads / no --normal)"],
              ["normal_reads", "per matched normal (--normal): alt / ref reads and P(carrier) = p_het + p_hom; a normal "
                               "carrying the locus (P >= 0.9) excludes it as germline. A low VAF there can be blood "
                               "leukocytes in the swab, not the germline"],
              ["treefit_*", "tools/phylo/tree_fit.py read-vote model on each genotyper: class (germline, informative_shared, "
                            "private, noise, uninformative_depth) and label (phylo_consistent / ambiguous / phylo_violating)"],
              ["element_class ... conclusion", "annotate_v2 on the legacy run (only loci with a legacy het/hom call are annotated; "
                                               "'(not annotated)' otherwise)"],
              ["tprt_call / tprt_score", "TPRT hallmark call (TPRT, LIKELY_TPRT, UNCERTAIN, ...) and score"],
              ["nearest_active / element_identity", "the active L1 (resources/rte_library/active.tsv) whose sequence best matches the "
                                                    "INSERTED sequence that was assembled, and the identity over that covered part only -- "
                                                    "short covered parts (see covered_5p/3p) cannot tell young L1s apart"],
              ["active_tier / hotness / n_daughters", "hot_source = published source element (hotness strong/hot/active from its "
                                                      "daughter count); L1HS_Ta_intact / L1HS_preTa_intact = intact young L1HS without "
                                                      "(candidate / none_reported) or with reported activity"],
              ["td3p_source ...", "3' transduction (TD3P / ORPHAN_TD): the source L1 (resources/rte_library/transduction_sources.tsv), "
                                  "its band, subfamily, hotness and published daughters, hg38 position, and how far into its 3' flank "
                                  "the transduced sequence reaches (td3p_end_in_flank, bp)"],
              ["covered_5p / covered_3p", "element consensus coordinates the assembled insert covers (5' truncation point / 3' end)"],
              ["L_/R_ n_reads ... beyond_polya", "combine evidence per insertion end (L = left junction, R = right): reads, "
                                                 "distinct fragments, colonies, mates, median poly-A length, sequence beyond the poly-A"],
              ["L_/R_junction", "combine junction consensus: reference flank in UPPER case, clipped (inserted) sequence in lower case"],
              ["L_/R_clip_consensus", "the clip consensus written to <P>.combined.txt.gz"],
              ["reads sheet", "every read combine kept for the locus (<P>.insertions.reads.fa.gz): side, role (CLIP = split read at "
                              "the junction, POLYA, DISC = discordant pair, SPAN, SHORT, MATE = the mate of an evidence read), "
                              "colony, whether that colony is a joint carrier, fragment id, read 1/2, sequence in allele-forward "
                              "orientation. Filter by locus"]]
    sheets = [("README", readme, [26, 120], False), ("somatic", [header] + rows, widths, True),
              ("excluded", [["excluded_by"] + header] + excluded, [60] + widths, True)]
    krows = [r for r in rows if r[0] == "A"]
    sheets.append(("known", [header] + krows, widths, True))
    if reads_by:
        order = {r[H["locus"]]: (i, r[0], r[H["carriers"]]) for i, r in enumerate(rows)}
        rr = [["tier", "locus", "side", "role", "colony", "joint_carrier", "fragment", "read", "length", "sequence"]]
        for loc in sorted(reads_by, key=lambda x: order.get(x, (10 ** 9, "", ""))[0]):
            _, tier, car = order.get(loc, (0, "", ""))
            cs = set(car.split(",")) if car else set()
            for side, role, sample, frag, r12, seq in sorted(reads_by[loc], key=lambda r: (r[0], r[1] != "CLIP", r[1], r[2])):
                rr.append([tier, loc, side, role, sample, "yes" if sample in cs else "no", frag, r12, len(seq), seq])
        sheets.append(("reads", rr, [5, 28, 7, 7, 18, 8, 18, 5, 7, 160], True))
    rb = read_tsv(a.refbias)
    if rb:
        h = list(rb[0].keys())
        sheets.append(("refbias", [h] + [[num_or(r[c]) for c in h] for r in rb], [10, 22] + [12] * (len(h) - 2), True))
    write_xlsx(a.out, sheets)
    print(f"wrote {a.out}: {len(rows)} loci ({', '.join(f'{t} {tier_n.get(t, 0)}' for t in TIERS)}), "
          f"{len(excluded)} excluded by the hard rules")


def active_cols(r):
    """active.tsv metadata of the nearest active element: subfamily, Ta status, tier (hot_source = a published
    source element; L1HS_Ta/preTa_intact = intact young L1HS), hotness, daughters, hg38 position"""
    if not r:
        return ["", "", "", "", "", ""]
    loc = f"{r.get('hg38_chrom', '')}:{r.get('hg38_start', '')}-{r.get('hg38_end', '')}({r.get('strand', '')})"
    return [r.get("subfamily", ""), r.get("ta_status", ""), r.get("tier", ""), r.get("hotness", ""),
            num_or(r.get("n_daughters", "")), loc]


def td_cols(an, td_sources):
    """3' transduction source (tag TD3P_SOURCE=<id>) described from transduction_sources.tsv, and how far
    into its 3' flank the transduced sequence reaches (rte_detail td_end)"""
    tags = (an.get("tags") or "").split(",")
    sid = next((t.split("=", 1)[1] for t in tags if t.startswith("TD3P_SOURCE=")), "")
    m = re.search(r"(?:^|;)td_end=([^;]+)", an.get("rte_detail") or "")
    td_end = num_or(m.group(1)) if m else ""
    r = td_sources.get(sid, {})
    if not sid:
        return ["", "", "", "", "", "", td_end]
    loc = f"{r.get('hg38_chrom', '')}:{r.get('hg38_start', '')}-{r.get('hg38_end', '')}({r.get('strand', '')})" if r else ""
    return [sid, r.get("band_published") or r.get("band", ""), r.get("subfamily", ""), r.get("hotness", ""),
            num_or(r.get("n_daughters", "")), loc, td_end]


def side_cols(loc, evid, cons, reads_by):
    out = []
    for side in ("L", "R"):
        e = evid.get((loc, side), {})
        out += [num_or(e.get("n_reads", "")), num_or(e.get("n_fragments", "")), num_or(e.get("n_samples", "")),
                num_or(e.get("n_mates", "")), num_or(e.get("polya_len_median", "")), e.get("beyond_polya", "")]
    roles = collections.Counter(f"{r[0]}:{r[1]}" for r in reads_by.get(loc, []))
    out.append(", ".join(f"{k} {v}" for k, v in sorted(roles.items())))
    out += [evid.get((loc, "L"), {}).get("clip_consensus", ""), evid.get((loc, "R"), {}).get("clip_consensus", ""),
            cons.get((loc, "L"), ""), cons.get((loc, "R"), "")]
    return out


def num_or(x):
    try:
        f = float(x)
        return int(f) if f.is_integer() and "." not in str(x) else f
    except (TypeError, ValueError):
        return x


if __name__ == "__main__":
    main()
