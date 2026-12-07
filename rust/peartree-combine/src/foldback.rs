//! Combine-stage cruciform fold-back filter (`foldback_filter`), the pooled counterpart of
//! discovery's SPEC-9 gate.
//!
//! Low-input enzymatic-fragmentation libraries turn cruciform DNA at inverted repeats into
//! hairpin fragments whose soft clip is an inverted copy of the adjacent reference (Ellis et al.
//! 2021 Nat Protoc, Fig. 3). Discovery drops the clear cases per colony; what survives there has
//! clips too short in one colony, or a hairpin with a mismatch. Combine judges the POOLED clip of
//! each end (the one written to `combined.txt.gz`), allowing `foldback_max_mismatch` mismatches.
//!
//! Per end: the junction-proximal `k` clip bases (a clip of `min_short`..`k`-1 bases whole) are
//! looked up, reverse-complemented, within ±`window` bp of the junction. `Clear` = a full `k`-mer
//! matched; `Maybe` = a shorter clip matched. A locus is dropped when either end is `Clear` or
//! both ends are `Clear`/`Maybe` (Jeremy 2026-10-09: a short possible fold-back only goes with a
//! fold-back partner). Low-complexity probes (homopolymer >= 8, entropy < `min_entropy`) are never
//! judged. PD45886, ±50 bp, <= 1 mismatch: 17 of the 93 private calls that pass the discovery gate,
//! 6/2573 germline MEIs.

use crate::genome::RefFetch;
use crate::model::{Insertion, Interner, TokKind};

const PROBE_MAX_RUN: usize = 8;

#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub k: usize,
    pub min_short: usize,
    pub window: i64,
    pub max_mismatch: usize,
    pub min_entropy: f64,
    /// `foldback_prefix`: a clip whose junction-proximal `min_short`..`k`-1 bases are an EXACT
    /// inverted flank copy is `Maybe` whatever follows them (see `prefix_fold`).
    pub prefix: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fold {
    Clear,
    Maybe,
    No,
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn entropy(s: &[u8]) -> f64 {
    let mut c = [0usize; 4];
    for b in s {
        match b {
            b'A' => c[0] += 1,
            b'C' => c[1] += 1,
            b'G' => c[2] += 1,
            b'T' => c[3] += 1,
            _ => {}
        }
    }
    let n: usize = c.iter().sum();
    if n == 0 {
        return 0.0;
    }
    c.iter().filter(|&&x| x > 0).map(|&x| x as f64 / n as f64).map(|p| -p * p.log2()).sum()
}

fn longest_run(s: &[u8]) -> usize {
    let (mut best, mut cur, mut prev) = (0, 0, 0u8);
    for &b in s {
        cur = if b == prev { cur + 1 } else { 1 };
        prev = b;
        best = best.max(cur);
    }
    best
}

/// The junction-proximal probe of a REFERENCE-orientation clip (`left` = LEFT end: the clip
/// precedes the junction, so its last bases; RIGHT: its first), uppercased. None when shorter
/// than `min_short`, non-ACGT or low-complexity.
pub fn probe(clip: &[u8], left: bool, fp: &Params) -> Option<Vec<u8>> {
    let n = clip.len().min(fp.k);
    if n == 0 || n < fp.min_short.min(fp.k) {
        return None;
    }
    let s = if left { &clip[clip.len() - n..] } else { &clip[..n] };
    let p: Vec<u8> = s.iter().map(|b| b.to_ascii_uppercase()).collect();
    if !p.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return None;
    }
    if entropy(&p) < fp.min_entropy || longest_run(&p) >= PROBE_MAX_RUN {
        return None;
    }
    Some(p)
}

/// Fewest mismatches of `q` against any gapless window of `r` (None when `r` is shorter).
fn best_mismatch(q: &[u8], r: &[u8]) -> Option<usize> {
    if r.len() < q.len() {
        return None;
    }
    r.windows(q.len()).map(|w| w.iter().zip(q).filter(|(a, b)| a != b).count()).min()
}

/// Length of the longest junction-proximal run of a REFERENCE-orientation clip, `min_short` <=
/// n < the whole probe, that is a judged, EXACT inverted copy of the window `r`; 0 when none.
/// The pooled clip can run on past the hairpin stem into another read's bases (PD41048
/// chr2:124777237-124777233: R clip `tttcaaacattttc` + `tctgtttt`), which the whole-probe test
/// reads as "not a fold-back". No mismatch is allowed here: `max_mismatch` on a 12-mer would
/// make an 11-mer enough.
pub fn prefix_fold(clip: &[u8], left: bool, r: &[u8], fp: &Params) -> usize {
    let top = clip.len().min(fp.k);
    for n in (fp.min_short.max(1)..top).rev() {
        let sub = Params { k: n, min_short: n, ..*fp };
        let Some(p) = probe(clip, left, &sub) else { continue };
        if best_mismatch(&revcomp(&p), r) == Some(0) {
            return n;
        }
    }
    0
}

/// Verdict for one end.
pub fn classify(genome: &dyn RefFetch, contig: &str, clip: &[u8], left: bool, junction: i64, fp: &Params) -> Fold {
    let whole = probe(clip, left, fp);
    if whole.is_none() && !(fp.prefix && clip.len() > fp.min_short) {
        return Fold::No;
    }
    let r = genome.fetch(contig, (junction - fp.window).max(0), junction + fp.window + 1);
    if let Some(p) = whole {
        if matches!(best_mismatch(&revcomp(&p), &r), Some(mm) if mm <= fp.max_mismatch) {
            return if p.len() >= fp.k { Fold::Clear } else { Fold::Maybe };
        }
    }
    if fp.prefix && prefix_fold(clip, left, &r, fp) > 0 { Fold::Maybe } else { Fold::No }
}

/// Drop rule on the two end verdicts.
pub fn drops(l: Fold, r: Fold) -> bool {
    l == Fold::Clear || r == Fold::Clear || (l != Fold::No && r != Fold::No)
}

/// The two end verdicts of an insertion. `Insertion` stores `left_clipped` REVERSE-COMPLEMENTED
/// (outward from the junction, `LEFT:CLIPPED.revcomp()`, insertion.rs) and `right_clipped` in
/// reference orientation; `classify` takes reference orientation, so the left clip is flipped back
/// here (left_consensus() does the same flip for combined.txt.gz). Ends without a clip, or whose
/// name token is not a junction coordinate (`polyA_` / `disc_` / `oneside_`), are `No`.
pub fn end_verdicts(ins: &Insertion, contigs: &Interner, genome: &dyn RefFetch, fp: &Params) -> (Fold, Fold) {
    let contig = contigs.name(ins.contig);
    let l = match (&ins.left_clipped, ins.name_start.kind) {
        (Some(c), TokKind::Pos) => classify(genome, contig, &revcomp(&c.seq), true, ins.name_start.pos, fp),
        _ => Fold::No,
    };
    let r = match (&ins.right_clipped, ins.name_end.kind) {
        (Some(c), TokKind::Pos) => classify(genome, contig, &c.seq, false, ins.name_end.pos, fp),
        _ => Fold::No,
    };
    (l, r)
}

/// True if the insertion is a fold-back artefact (see `drops`).
pub fn insertion_is_foldback(ins: &Insertion, contigs: &Interner, genome: &dyn RefFetch, fp: &Params) -> bool {
    let (l, r) = end_verdicts(ins, contigs, genome, fp);
    drops(l, r)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Fake(Vec<u8>, i64); // sequence starting at offset .1 on contig "12"
    impl RefFetch for Fake {
        fn fetch(&self, seqname: &str, start: i64, end: i64) -> Vec<u8> {
            if seqname != "12" {
                return Vec::new();
            }
            let (s, e) = ((start - self.1).max(0) as usize, ((end - self.1).max(0) as usize).min(self.0.len()));
            if s >= e { Vec::new() } else { self.0[s..e].to_vec() }
        }
    }

    // hg19 chr12:[81477142, 81477242), PD45886 lo0019 (combine L/R junctions at 81477172 / 81477195)
    const SITE: &[u8] = b"TTTTTTTCTTTTGAGACGGAGTCTCACTCTGTCACCCAGCCTGGAGTGCAATGGCATGATCTCTGCTCACTGCAACCTCCATCTCCCCGCTTCAACCATT";
    const FP: Params = Params { k: 20, min_short: 12, window: 50, max_mismatch: 1, min_entropy: 1.0, prefix: false };
    const FPP: Params = Params { prefix: true, ..FP };

    // hg38 chr2:[124777165, 124777285) (0-based), PD41048: inverted repeat AATGTTT GAAA AAACATT
    const IR_SITE: &[u8] = b"AGAACACCTGGGTTTGTCCCTAGCACCAGTGATCCACAAAATCAGGTTCTTGTAGCTTGAAAATGTTTGAAAAAACATTGGTTCTGTTTTTATATTCAGGAAAAGTGAGTGATTAAATCA";

    struct Chr2(Vec<u8>, i64);
    impl RefFetch for Chr2 {
        fn fetch(&self, seqname: &str, start: i64, end: i64) -> Vec<u8> {
            if seqname != "chr2" {
                return Vec::new();
            }
            let (s, e) = ((start - self.1).max(0) as usize, ((end - self.1).max(0) as usize).min(self.0.len()));
            if s >= e { Vec::new() } else { self.0[s..e].to_vec() }
        }
    }

    #[test]
    fn pd41048_prefix_foldback_behind_a_chimeric_consensus_tail() {
        let g = Chr2(IR_SITE.to_vec(), 124777165);
        // combined.txt.gz: L `accaatgttttttc|AAACATTGG...`, R `...GAAAATGTTT|tttcaaacattttctctgtttt`
        let (l, r): (&[u8], &[u8]) = (b"accaatgttttttc", b"tttcaaacattttctctgtttt");
        assert_eq!(classify(&g, "chr2", l, true, 124777237, &FP), Fold::Maybe);
        assert_eq!(classify(&g, "chr2", r, false, 124777233, &FP), Fold::No, "20-base probe runs into the tail");
        assert!(!drops(Fold::Maybe, Fold::No));
        assert_eq!(classify(&g, "chr2", r, false, 124777233, &FPP), Fold::Maybe);
        assert_eq!(classify(&g, "chr2", l, true, 124777237, &FPP), Fold::Maybe);
        let win = g.fetch("chr2", 124777233 - 50, 124777233 + 51);
        assert_eq!(prefix_fold(r, false, &win, &FPP), 14);
        // LEFT end: the junction-proximal bases are the clip's LAST ones
        let win = g.fetch("chr2", 124777237 - 50, 124777237 + 51);
        assert_eq!(prefix_fold(b"ggccgggcgcaccaatgttttttc", true, &win, &FPP), 14);
        assert_eq!(classify(&g, "chr2", b"ggccgggcgcaccaatgttttttc", true, 124777237, &FPP), Fold::Maybe);
        // 11 bp only, a direct copy, an element clip: kept
        assert_eq!(classify(&g, "chr2", b"tttcaaacattggccgggcgcgg", false, 124777233, &FPP), Fold::No);
        assert_eq!(classify(&g, "chr2", b"gaaaatgtttgaaaggccgggcgc", false, 124777233, &FPP), Fold::No);
        assert_eq!(classify(&g, "chr2", b"ggccgggcgcggtggctcacgcctg", false, 124777233, &FPP), Fold::No);
    }

    fn g() -> Fake {
        Fake(SITE.to_vec(), 81477142)
    }

    #[test]
    fn lo0019_ends_in_reference_orientation() {
        // combined.txt.gz: L `tgggtgacagagtgagactcc|GTCACCC...`, R `...GTGCAATG|agcagagatcatgccatt`
        assert_eq!(classify(&g(), "12", b"tgggtgacagagtgagactcc", true, 81477172, &FP), Fold::Clear);
        assert_eq!(classify(&g(), "12", b"agcagagatcatgccatt", false, 81477195, &FP), Fold::Maybe);
        assert!(drops(Fold::Clear, Fold::Maybe));
    }

    #[test]
    fn one_mismatch_hairpin_is_caught_two_are_not() {
        // flip one base of the L clip (an imperfect inverted repeat)
        assert_eq!(classify(&g(), "12", b"tgggtgacagaCtgagactcc", true, 81477172, &FP), Fold::Clear);
        assert_eq!(classify(&g(), "12", b"tgggtgacagaCtgagaTtcc", true, 81477172, &FP), Fold::No);
        let strict = Params { max_mismatch: 0, ..FP };
        assert_eq!(classify(&g(), "12", b"tgggtgacagaCtgagactcc", true, 81477172, &strict), Fold::No);
    }

    #[test]
    fn strand_and_complexity() {
        // the L clip's DIRECT copy of the flank (not inverted) is no fold-back
        assert_eq!(classify(&g(), "12", b"GGAGTCTCACTCTGTCACCC", true, 81477172, &FP), Fold::No);
        assert!(probe(b"aaaaaaaaaaaaaaaaaaaaaaaa", true, &FP).is_none());
        assert!(probe(b"gagactcc", true, &FP).is_none(), "below min_short");
        assert_eq!(classify(&g(), "7", b"tgggtgacagagtgagactcc", true, 81477172, &FP), Fold::No, "contig absent");
    }

    /// Through the PRODUCTION path: a discovery record parsed by `parse_discovery_file` (which
    /// stores the left clip reverse-complemented) -- the bug in 5ed4f32 judged the stored strand.
    #[test]
    fn parsed_discovery_record_lo0019() {
        use flate2::{write::GzEncoder, Compression};
        use std::io::Write;
        let rec = |t: &str, q: &str| format!("@{t}\n{q}\n+\n{}\n", "I".repeat(q.len()));
        // PD45886b_lo0019.txt.gz, verbatim
        let mut t = String::new();
        t += &rec("12:81477172-81477195:LEFT:CLIPPED", "TGGGTGACAGAGTGAGACTCC");
        t += &rec("12:81477172-81477195:LEFT:ALIGNED", "GTCACCCAGCCTGGAGTGCAATGGCATGATCTCTGCTCA");
        t += &rec("12:81477172-81477195:RIGHT:ALIGNED", "TTTTGGTTTTTTTTTTTTTTTTTTTTGAGACGGAGTCTCACTCTGTCACCCAGCCTGGAGTGCAATG");
        t += &rec("12:81477172-81477195:RIGHT:CLIPPED", "AGCAGAGATCATGCCATT");
        // control: the LEFT clip's far end is a DIRECT copy of the flank (what the bug flagged)
        t += &rec("12:81477172-81477180:LEFT:CLIPPED", "GAGTCTCACTCTGTCACCCAGTTCAGGCATAAACCTTGACG");
        t += &rec("12:81477172-81477180:LEFT:ALIGNED", "GTCACCCAGCCTGGAGTGCAATGGCATGATCTCTGCTCA");
        t += &rec("12:81477172-81477180:RIGHT:ALIGNED", "TTTTGGTTTTTTTTTTTTTTTTTTTTGAGACGGAGTCTCACTCTGTCACCCAG");
        t += &rec("12:81477172-81477180:RIGHT:CLIPPED", "GGCCGGGCGCGGTGGCTCACGCCTG");
        let p = std::env::temp_dir().join(format!("pt_foldback_{}.txt.gz", std::process::id()));
        let mut e = GzEncoder::new(std::fs::File::create(&p).unwrap(), Compression::fast());
        e.write_all(t.as_bytes()).unwrap();
        e.finish().unwrap();
        let contigs = Interner::new();
        let imp = crate::insertion::parse_discovery_file(&p, 0, &contigs).unwrap();
        let _ = std::fs::remove_file(&p);
        assert_eq!(end_verdicts(&imp.records[0], &contigs, &g(), &FP), (Fold::Clear, Fold::Maybe));
        assert!(insertion_is_foldback(&imp.records[0], &contigs, &g(), &FP));
        assert_eq!(end_verdicts(&imp.records[1], &contigs, &g(), &FP).0, Fold::No);
    }

    /// Real data, opt-in, production path: PEARTREE_TEST_DISCOVERY_DIR=<dir of <colony>.txt.gz>
    /// PEARTREE_TEST_2BIT=<genome>.2bit PEARTREE_TEST_OUT=<file> -- every discovery record this
    /// filter would drop, as `<colony>\t<locus>`.
    #[test]
    fn real_discovery_scan() {
        use std::io::Write;
        let (Ok(dir), Ok(tb), Ok(out)) = (
            std::env::var("PEARTREE_TEST_DISCOVERY_DIR"),
            std::env::var("PEARTREE_TEST_2BIT"),
            std::env::var("PEARTREE_TEST_OUT"),
        ) else {
            return;
        };
        let genome = crate::genome::Genome::open(std::path::Path::new(&tb)).unwrap();
        let mut w = std::fs::File::create(out).unwrap();
        let mut files: Vec<_> = std::fs::read_dir(&dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path())
            .filter(|p| p.to_string_lossy().ends_with(".txt.gz")).collect();
        files.sort();
        for p in files {
            let colony = p.file_name().unwrap().to_string_lossy().trim_end_matches(".txt.gz").to_string();
            let contigs = Interner::new();
            let imp = crate::insertion::parse_discovery_file(&p, 0, &contigs).unwrap();
            for ins in &imp.records {
                if insertion_is_foldback(ins, &contigs, &genome, &FP) {
                    writeln!(w, "{colony}\t{}", ins.name(&contigs)).unwrap();
                }
            }
        }
    }

    #[test]
    fn short_possible_needs_a_foldback_partner() {
        assert!(drops(Fold::Maybe, Fold::Maybe));
        assert!(drops(Fold::No, Fold::Clear));
        assert!(!drops(Fold::Maybe, Fold::No));
        assert!(!drops(Fold::No, Fold::No));
    }
}
