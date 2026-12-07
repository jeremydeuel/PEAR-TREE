//! SPEC-9: cruciform fold-back junction gate (`foldback_filter`).
//!
//! Low-input libraries made by enzymatic fragmentation turn cruciform DNA at inverted
//! repeats into hairpin fragments: the resolved hairpin carries a short stretch of the
//! *opposite strand* of the sequence beside it (Ellis et al. 2021 Nat Protoc 16:841,
//! Fig. 3g). Aligned, such a read is soft-clipped at the fold, and the clip is the reverse
//! complement of reference a few bases away. Many fragments fold at near-identical points,
//! so duplicate marking misses them and the clip cluster passes every fragment floor
//! (PD45886b_lo0019, 12:81477172: 84 reads in 170 bp, mates sharing a start with mirror
//! clips `97M54S`/`54S97M`). A real insertion's clip is element or transduced sequence, not
//! an inverted copy of its own flank — measured 2/2573 germline MEIs within ±50 bp at k=20.
//!
//! The reference is read from a UCSC .2bit by random access (a few bytes per breakpoint);
//! nothing is held in memory but the sequence index.

use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};

use rustc_hash::FxHashMap;

use crate::filters::{clip_entropy, longest_homopolymer_run};
use crate::config::CLIP_LEFT;

/// A probe with a homopolymer run >= `PROBE_MAX_RUN` (or below `Params::min_entropy` bits) is
/// not judged: poly-A/T and STR clips match inverted reference tracts by chance.
const PROBE_MAX_RUN: usize = 8;

/// The SPEC-9 knobs (config `foldback_k`, `foldback_min_short`, `foldback_window`,
/// `foldback_min_entropy`, `foldback_prefix`).
#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub k: usize,
    pub min_short: usize,
    pub window: i64,
    pub min_entropy: f64,
    /// Also call a clip a possible fold-back when only its junction-proximal `min_short`+
    /// bases are the inverted flank copy (see `prefix_fold`).
    pub prefix: bool,
}

/// Random-access reader for a UCSC .2bit file (versions 0 and 1, either byte order).
pub struct TwoBit {
    file: RefCell<BufReader<File>>,
    /// contig -> (offset of the packed DNA, length)
    seqs: FxHashMap<String, (u64, u64)>,
}

impl TwoBit {
    pub fn open(path: &str) -> io::Result<TwoBit> {
        let mut f = BufReader::new(File::open(path)?);
        let mut hdr = [0u8; 16];
        f.read_exact(&mut hdr)?;
        let le = match u32::from_le_bytes(hdr[0..4].try_into().unwrap()) {
            0x1A41_2743 => true,
            0x4327_411A => false,
            _ => return Err(io::Error::new(io::ErrorKind::InvalidData, format!("{path}: not a .2bit file"))),
        };
        let u32_at = |b: &[u8]| {
            let a: [u8; 4] = b.try_into().unwrap();
            if le { u32::from_le_bytes(a) } else { u32::from_be_bytes(a) }
        };
        let version = u32_at(&hdr[4..8]);
        let count = u32_at(&hdr[8..12]) as usize;
        let mut index = Vec::with_capacity(count);
        for _ in 0..count {
            let mut n = [0u8; 1];
            f.read_exact(&mut n)?;
            let mut name = vec![0u8; n[0] as usize];
            f.read_exact(&mut name)?;
            let off = if version == 1 {
                let mut b = [0u8; 8];
                f.read_exact(&mut b)?;
                if le { u64::from_le_bytes(b) } else { u64::from_be_bytes(b) }
            } else {
                let mut b = [0u8; 4];
                f.read_exact(&mut b)?;
                u32_at(&b) as u64
            };
            index.push((String::from_utf8_lossy(&name).into_owned(), off));
        }
        let mut seqs = FxHashMap::default();
        for (name, off) in index {
            // record: dnaSize, nBlockCount, nBlockStarts[], nBlockSizes[], maskBlockCount,
            // maskBlockStarts[], maskBlockSizes[], reserved, packedDna
            f.seek(SeekFrom::Start(off))?;
            let mut b = [0u8; 8];
            f.read_exact(&mut b)?;
            let (size, n_blocks) = (u32_at(&b[0..4]) as u64, u32_at(&b[4..8]) as u64);
            f.seek(SeekFrom::Current((8 * n_blocks) as i64))?;
            let mut m = [0u8; 4];
            f.read_exact(&mut m)?;
            let mask_blocks = u32_at(&m) as u64;
            let dna = off + 8 + 8 * n_blocks + 4 + 8 * mask_blocks + 4;
            seqs.insert(name, (dna, size));
        }
        Ok(TwoBit { file: RefCell::new(f), seqs })
    }

    /// The .2bit name for a BAM contig: as is, else with `chr` added or removed
    /// (hs37d5 `12` -> hg19 `chr12`); `MT`/`chrM` never match (rCRS vs hg19's chrM).
    fn resolve(&self, contig: &str) -> Option<(u64, u64)> {
        if matches!(contig, "MT" | "M" | "chrM" | "chrMT") {
            return None;
        }
        if let Some(&v) = self.seqs.get(contig) {
            return Some(v);
        }
        let alt = match contig.strip_prefix("chr") {
            Some(s) => s.to_string(),
            None => format!("chr{contig}"),
        };
        self.seqs.get(&alt).copied()
    }

    pub fn len(&self, contig: &str) -> Option<u64> {
        self.resolve(contig).map(|(_, l)| l)
    }

    /// Uppercase reference bases [start, end) (0-based, clamped to the contig). N blocks
    /// read as the packed placeholder (T); harmless here, a T run is never a judged probe.
    pub fn fetch(&self, contig: &str, start: i64, end: i64) -> Option<Vec<u8>> {
        let (dna, len) = self.resolve(contig)?;
        let s = start.max(0) as u64;
        let e = (end.max(0) as u64).min(len);
        if s >= e {
            return Some(Vec::new());
        }
        let (b0, b1) = (s / 4, e.div_ceil(4));
        let mut packed = vec![0u8; (b1 - b0) as usize];
        let mut f = self.file.borrow_mut();
        f.seek(SeekFrom::Start(dna + b0)).ok()?;
        f.read_exact(&mut packed).ok()?;
        const BASES: [u8; 4] = *b"TCAG";
        Some((s..e).map(|p| {
            let byte = packed[(p / 4 - b0) as usize];
            BASES[((byte >> (6 - 2 * (p % 4))) & 3) as usize]
        }).collect())
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// SPEC-9 verdict for one clip breakpoint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fold {
    /// >= `k` junction-proximal clip bases are an inverted copy of the flank: always dropped.
    Clear,
    /// a clip of `min_short`..`k`-1 bases, ALL of it an inverted copy of the flank -- or, with
    /// `Params::prefix`, a clip of any length whose junction-proximal `min_short`..`k`-1 bases
    /// are: too short to call alone, dropped only when its pairing partner is `Clear` or `Maybe`.
    Maybe,
    /// not a fold-back, or not judgeable (too short, non-ACGT, low-complexity, contig
    /// absent from the .2bit).
    No,
}

/// The junction-proximal probe of a breakpoint's STORED clip: from clustering on, both sides
/// store the clip reading outward from the junction (`CLIP_RIGHT` in reference orientation,
/// `CLIP_LEFT` reverse-complemented — model.rs `join`), so it is the first `k` bases either
/// way; a clip of `min_short`..`k`-1 bases is used whole. `None` when shorter, non-ACGT or
/// low-complexity.
pub fn probe(clipped: &[u8], fp: &Params) -> Option<Vec<u8>> {
    let n = clipped.len().min(fp.k);
    if n == 0 || n < fp.min_short.min(fp.k) {
        return None;
    }
    let p: Vec<u8> = clipped[..n].iter().map(|b| b.to_ascii_uppercase()).collect();
    if !p.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return None;
    }
    if clip_entropy(&p) < fp.min_entropy || longest_homopolymer_run(&p).0 >= PROBE_MAX_RUN {
        return None;
    }
    Some(p)
}

/// The probe as it would appear in the reference if the clip were a fold-back: a RIGHT clip
/// (reference orientation) folds onto the opposite strand, so its reverse complement; a LEFT
/// clip is already stored reverse-complemented, so the probe itself.
pub fn foldback_target(side: i32, probe: &[u8]) -> Vec<u8> {
    if side == CLIP_LEFT { probe.to_vec() } else { revcomp(probe) }
}

/// Length of the longest junction-proximal run of the STORED clip, `min_short` <= n < the
/// whole probe, that is a judged (ACGT, not low-complexity) inverted copy of the window `r`;
/// 0 when none. The whole-probe test misses a fold-back whose clip consensus runs on into
/// something else: the clip cluster pooled a second, noisier read with a longer clip, or the
/// hairpin read carries errors past the stem. PD41048b_lo0095 chr2:124777237-124777233: both
/// clips are 14 bp inverted copies of an 18-bp reference inverted repeat, but the RIGHT
/// consensus is 22 bp (`tttcaaacattttc` + `tctgtttt` from a third read), so its 20-base probe
/// did not match and the LEFT `Maybe` had no fold-back partner.
pub fn prefix_fold(side: i32, clipped: &[u8], r: &[u8], fp: &Params) -> usize {
    let top = clipped.len().min(fp.k);
    let lo = fp.min_short.max(1);
    for n in (lo..top).rev() {
        let sub = Params { k: n, min_short: n, ..*fp };
        let Some(p) = probe(&clipped[..n], &sub) else { continue };
        let target = foldback_target(side, &p);
        if r.windows(n).any(|w| w == target.as_slice()) {
            return n;
        }
    }
    0
}

/// Classify one breakpoint (stored clip orientation, see `probe`).
pub fn classify(tb: &TwoBit, contig: &str, side: i32, clipped: &[u8], breakpoint: i64, fp: &Params) -> Fold {
    let whole = probe(clipped, fp);
    if whole.is_none() && !(fp.prefix && clipped.len() > fp.min_short) {
        return Fold::No;
    }
    let Some(r) = tb.fetch(contig, breakpoint - fp.window, breakpoint + fp.window + 1) else { return Fold::No };
    if let Some(p) = whole {
        let target = foldback_target(side, &p);
        if r.windows(target.len()).any(|w| w == target.as_slice()) {
            return if p.len() >= fp.k { Fold::Clear } else { Fold::Maybe };
        }
    }
    if fp.prefix && prefix_fold(side, clipped, &r, fp) > 0 { Fold::Maybe } else { Fold::No }
}

/// SPEC-9 on one contig's breakpoint lists: drop every `Clear` fold-back, and every `Maybe`
/// whose opposite side holds a `Clear` or `Maybe` breakpoint it could pair with (RIGHT − LEFT
/// in `[pair_lo, pair_hi]`). Returns the number dropped.
pub fn gate_pairs<B>(
    l: &mut Vec<B>,
    r: &mut Vec<B>,
    class: impl Fn(&B) -> Fold,
    pos: impl Fn(&B) -> i64,
    pair_lo: i64,
    pair_hi: i64,
) -> usize {
    let cl: Vec<Fold> = l.iter().map(&class).collect();
    let cr: Vec<Fold> = r.iter().map(&class).collect();
    let partner_bad = |p: i64, other: &[B], oc: &[Fold], left: bool| {
        other.iter().zip(oc).any(|(o, &c)| {
            let gap = if left { pos(o) - p } else { p - pos(o) };
            c != Fold::No && gap >= pair_lo && gap <= pair_hi
        })
    };
    let keep_l: Vec<bool> = l
        .iter()
        .zip(&cl)
        .map(|(b, &c)| match c {
            Fold::Clear => false,
            Fold::Maybe => !partner_bad(pos(b), r, &cr, true),
            Fold::No => true,
        })
        .collect();
    let keep_r: Vec<bool> = r
        .iter()
        .zip(&cr)
        .map(|(b, &c)| match c {
            Fold::Clear => false,
            Fold::Maybe => !partner_bad(pos(b), l, &cl, false),
            Fold::No => true,
        })
        .collect();
    let before = l.len() + r.len();
    let mut it = keep_l.iter();
    l.retain(|_| *it.next().unwrap());
    let mut it = keep_r.iter();
    r.retain(|_| *it.next().unwrap());
    before - l.len() - r.len()
}

/// `--step foldback-scan`: apply the gate to each `<contig>:<L>-<R>:{LEFT,RIGHT}:CLIPPED`
/// record of a discovery FASTQ (.txt.gz). The LEFT clip is stored reverse-complemented
/// (`print_output`), so it is flipped back; its breakpoint is the name's first coordinate,
/// the RIGHT one's the second. Poly-A ends (`polyA_<pos>`) are not clip breakpoints and are
/// skipped, as in `output`.
pub fn scan_discovery_output<W: std::io::Write>(path: &str, tb: &TwoBit, fp: &Params, out: &mut W) -> io::Result<()> {
    use std::io::BufRead;
    let r = BufReader::new(flate2::read::MultiGzDecoder::new(File::open(path)?));
    writeln!(out, "locus\tside\tclip_len\tverdict")?;
    let mut lines = r.lines();
    while let Some(h) = lines.next() {
        let h = h?;
        let seq = lines.next().transpose()?.unwrap_or_default();
        lines.next();
        lines.next();
        let Some(name) = h.strip_prefix('@') else { continue };
        let (side, side_name) = if let Some(l) = name.strip_suffix(":LEFT:CLIPPED") {
            (CLIP_LEFT, l)
        } else if let Some(l) = name.strip_suffix(":RIGHT:CLIPPED") {
            (crate::config::CLIP_RIGHT, l)
        } else {
            continue;
        };
        let Some((contig, span)) = side_name.rsplit_once(':') else { continue };
        let Some((a, b)) = span.split_once('-') else { continue };
        let pos = if side == CLIP_LEFT { a } else { b };
        let Ok(bp) = pos.parse::<i64>() else { continue };
        // back to the stored orientation (print_output wrote the LEFT clip reverse-complemented)
        let clip = if side == CLIP_LEFT { revcomp(&seq.as_bytes().to_ascii_uppercase()) } else { seq.as_bytes().to_ascii_uppercase() };
        let verdict = match classify(tb, contig, side, &clip, bp, fp) {
            Fold::Clear => "foldback",
            Fold::Maybe => "maybe",
            Fold::No if probe(&clip, fp).is_none() && !(fp.prefix && clip.len() > fp.min_short) => "unjudged",
            Fold::No => "kept",
        };
        let s = if side == CLIP_LEFT { "L" } else { "R" };
        writeln!(out, "{side_name}\t{s}\t{}\t{verdict}", clip.len())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::CLIP_RIGHT;

    /// Pack `seqs` into a minimal version-0 little-endian .2bit (no N or mask blocks).
    fn write_2bit(path: &std::path::Path, seqs: &[(&str, &[u8])]) {
        let mut out = Vec::new();
        out.extend_from_slice(&0x1A41_2743u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&(seqs.len() as u32).to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        let idx_len: usize = seqs.iter().map(|(n, _)| 1 + n.len() + 4).sum();
        let mut off = 16 + idx_len;
        let mut recs = Vec::new();
        for (name, s) in seqs {
            out.push(name.len() as u8);
            out.extend_from_slice(name.as_bytes());
            out.extend_from_slice(&(off as u32).to_le_bytes());
            let mut r = Vec::new();
            r.extend_from_slice(&(s.len() as u32).to_le_bytes());
            r.extend_from_slice(&0u32.to_le_bytes()); // nBlockCount
            r.extend_from_slice(&0u32.to_le_bytes()); // maskBlockCount
            r.extend_from_slice(&0u32.to_le_bytes()); // reserved
            for chunk in s.chunks(4) {
                let mut byte = 0u8;
                for (i, b) in chunk.iter().enumerate() {
                    let code = match b { b'T' => 0, b'C' => 1, b'A' => 2, _ => 3 };
                    byte |= code << (6 - 2 * i);
                }
                r.push(byte);
            }
            off += r.len();
            recs.push(r);
        }
        for r in recs {
            out.extend_from_slice(&r);
        }
        std::fs::write(path, out).unwrap();
    }

    // hg19 chr12:[81477142, 81477242) (0-based), the PD45886 lo0019 fold-back site; the
    // "TSD" GTCACCCAGCCTGGAGTGCAATG starts at 81477172
    const SITE: &[u8] = b"TTTTTTTCTTTTGAGACGGAGTCTCACTCTGTCACCCAGCCTGGAGTGCAATGGCATGATCTCTGCTCACTGCAACCTCCATCTCCCCGCTTCAACCATT";

    fn tb() -> (tempdir::Dir, TwoBit) {
        let d = tempdir::Dir::new();
        let p = d.0.join("t.2bit");
        let mut chr = vec![b'G'; 81477142];
        chr.extend_from_slice(SITE);
        chr.extend(std::iter::repeat_n(b'C', 300));
        write_2bit(&p, &[("chr12", &chr), ("chr1", b"ACGTACGTAC")]);
        let t = TwoBit::open(p.to_str().unwrap()).unwrap();
        (d, t)
    }

    mod tempdir {
        pub struct Dir(pub std::path::PathBuf);
        impl Dir {
            pub fn new() -> Dir {
                let p = std::env::temp_dir().join(format!("foldback-test-{}-{:?}", std::process::id(), std::thread::current().id()));
                std::fs::create_dir_all(&p).unwrap();
                Dir(p)
            }
        }
        impl Drop for Dir {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
    }

    #[test]
    fn twobit_fetch_and_chr_toggle() {
        let (_d, t) = tb();
        assert_eq!(t.fetch("chr1", 0, 10).unwrap(), b"ACGTACGTAC");
        assert_eq!(t.fetch("1", 2, 6).unwrap(), b"GTAC", "hs37d5 name resolves to chr1");
        assert_eq!(t.fetch("chr1", 8, 50).unwrap(), b"AC", "clamped to the contig end");
        assert_eq!(t.fetch("12", 81477142, 81477142 + 10).unwrap(), &SITE[..10]);
        assert!(t.fetch("MT", 0, 5).is_none());
        assert!(t.fetch("GL000192.1", 0, 5).is_none());
        assert_eq!(t.len("12"), Some(81477142 + SITE.len() as u64 + 300));
    }

    // lo0019 12:81477172-81477195 as discovery STORES it: LEFT clip reverse-complemented
    // (file/combine show TGGGTGACAGAGTGAGACTCC), RIGHT clip in reference orientation.
    const L_STORED: &[u8] = b"GGAGTCTCACTCTGTCACCCA";
    const R_STORED: &[u8] = b"AGCAGAGATCATGCCATT"; // 18 bp
    const P: Params = Params { k: 20, min_short: 12, window: 50, min_entropy: 1.5, prefix: false };
    const P19: Params = Params { k: 20, min_short: 19, window: 50, min_entropy: 1.5, prefix: false };
    const PP: Params = Params { k: 20, min_short: 12, window: 50, min_entropy: 1.0, prefix: true };

    // hg38 chr2:[124777165, 124777285) (0-based), PD41048b_lo0095: the 18-bp inverted repeat
    // AATGTTT GAAA AAACATT sits at offset 56; LEFT junction 124777237, RIGHT 124777233.
    const IR_SITE: &[u8] = b"AGAACACCTGGGTTTGTCCCTAGCACCAGTGATCCACAAAATCAGGTTCTTGTAGCTTGAAAATGTTTGAAAAAACATTGGTTCTGTTTTTATATTCAGGAAAAGTGAGTGATTAAATCA";

    fn ir_tb() -> (tempdir::Dir, TwoBit) {
        let d = tempdir::Dir::new();
        let p = d.0.join("ir.2bit");
        let mut chr = vec![b'G'; 124777165];
        chr.extend_from_slice(IR_SITE);
        chr.extend(std::iter::repeat_n(b'C', 300));
        write_2bit(&p, &[("chr2", &chr)]);
        let t = TwoBit::open(p.to_str().unwrap()).unwrap();
        (d, t)
    }

    #[test]
    fn pd41048_prefix_foldback_behind_a_chimeric_consensus_tail() {
        let (_d, t) = ir_tb();
        // as STORED: LEFT `accaatgttttttc` reverse-complemented, RIGHT in reference orientation
        let l = b"GAAAAAACATTGGT";
        let r = b"TTTCAAACATTTTCTCTGTTTT"; // 14 bp fold-back + 8 bp of another read
        let off = Params { prefix: false, ..PP };
        assert_eq!(classify(&t, "chr2", CLIP_LEFT, l, 124777237, &off), Fold::Maybe);
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, r, 124777233, &off), Fold::No, "the 20-base probe runs into the tail");
        assert_eq!(classify(&t, "chr2", CLIP_LEFT, l, 124777237, &PP), Fold::Maybe);
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, r, 124777233, &PP), Fold::Maybe, "14-bp junction-proximal prefix");
        let ref_win = t.fetch("chr2", 124777233 - 50, 124777233 + 51).unwrap();
        assert_eq!(prefix_fold(CLIP_RIGHT, r, &ref_win, &PP), 14);
        // a prefix is never Clear: it still needs a fold-back partner
        let (mut lv, mut rv) = (vec![(124777237i64, Fold::Maybe)], vec![(124777233i64, Fold::Maybe)]);
        assert_eq!(gate_pairs(&mut lv, &mut rv, |b| b.1, |b| b.0, -30, 40), 2);
    }

    #[test]
    fn prefix_rule_keeps_direct_copies_short_prefixes_and_low_complexity() {
        let (_d, t) = ir_tb();
        // 11-bp inverted prefix only: below min_short
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, b"TTTCAAACATTGGCCGGGCGCGG", 124777233, &PP), Fold::No);
        // the flank repeated DIRECTLY (tandem dup), then other sequence
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, b"GAAAATGTTTGAAAGGCCGGGCGC", 124777233, &PP), Fold::No);
        // an element clip
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, b"GGCCGGGCGCGGTGGCTCACGCCTG", 124777233, &PP), Fold::No);
        // homopolymer prefix is never judged
        assert_eq!(classify(&t, "chr2", CLIP_RIGHT, b"TTTTTTTTTTTTTTCAAACATTTT", 124777233, &PP), Fold::No);
    }

    /// The real UCSC file, when available (PEARTREE_TEST_HG19_2BIT=/path/hg19.2bit); skipped
    /// otherwise. Pins the reader to UCSC's packing, not just to `write_2bit` above.
    #[test]
    fn real_hg19_lo0019_site() {
        let Ok(p) = std::env::var("PEARTREE_TEST_HG19_2BIT") else { return };
        let t = TwoBit::open(&p).unwrap();
        assert_eq!(t.len("12"), Some(133_851_895));
        assert_eq!(t.fetch("12", 81477142, 81477242).unwrap(), SITE);
        assert_eq!(classify(&t, "12", CLIP_LEFT, L_STORED, 81477172, &P), Fold::Clear);
    }

    #[test]
    fn lo0019_junctions() {
        let (_d, t) = tb();
        assert_eq!(classify(&t, "12", CLIP_LEFT, L_STORED, 81477172, &P), Fold::Clear);
        assert_eq!(classify(&t, "12", CLIP_RIGHT, R_STORED, 81477195, &P), Fold::Maybe, "18 bp: possible only");
        assert_eq!(classify(&t, "12", CLIP_RIGHT, R_STORED, 81477195, &P19), Fold::No, "below min_short");
    }

    #[test]
    fn strand_matters_a_direct_copy_is_not_a_foldback() {
        let (_d, t) = tb();
        // the LEFT clip in REFERENCE orientation (i.e. the wrong, unstored strand)
        assert_eq!(classify(&t, "12", CLIP_LEFT, b"TGGGTGACAGAGTGAGACTCC", 81477172, &P), Fold::No);
        // a RIGHT clip that repeats the flank directly (tandem dup), not inverted
        assert_eq!(classify(&t, "12", CLIP_RIGHT, b"GGAGTCTCACTCTGTCACCCAG", 81477195, &P), Fold::No);
    }

    #[test]
    fn element_clip_and_low_complexity_are_kept() {
        let (_d, t) = tb();
        // an Alu 5' end clip is not an inverted copy of this flank
        assert_eq!(classify(&t, "12", CLIP_RIGHT, b"GGCCGGGCGCGGTGGCTCACGCCTG", 81477195, &P), Fold::No);
        assert!(probe(b"AAAAAAAAAAAAAAAAAAAAAAAA", &P).is_none(), "poly-A never judged");
        assert!(probe(b"GGAGTCTCAC", &P).is_none(), "10 bp: too short");
        assert_eq!(classify(&t, "12", CLIP_LEFT, L_STORED, 81477172 + 5000, &P), Fold::No, "out of window");
    }

    #[test]
    fn short_possible_foldbacks_need_a_foldback_partner() {
        // (position, class); pairing window RIGHT - LEFT in [-30, 40]
        let run = |l: &[(i64, Fold)], r: &[(i64, Fold)]| {
            let (mut l, mut r) = (l.to_vec(), r.to_vec());
            let n = gate_pairs(&mut l, &mut r, |b| b.1, |b| b.0, -30, 40);
            (n, l.len(), r.len())
        };
        assert_eq!(run(&[(100, Fold::Clear)], &[(120, Fold::Maybe)]), (2, 0, 0), "Maybe + Clear");
        assert_eq!(run(&[(100, Fold::Maybe)], &[(120, Fold::Maybe)]), (2, 0, 0), "Maybe + Maybe");
        assert_eq!(run(&[(100, Fold::No)], &[(120, Fold::Maybe)]), (0, 1, 1), "Maybe + real clip");
        assert_eq!(run(&[(100, Fold::Maybe)], &[(500, Fold::Maybe)]), (0, 1, 1), "Maybes too far apart");
        assert_eq!(run(&[(100, Fold::No)], &[(120, Fold::Clear)]), (1, 1, 0), "Clear always goes");
        assert_eq!(run(&[(120, Fold::Maybe)], &[(100, Fold::Maybe)]), (2, 0, 0), "target-site deletion geometry");
    }
}
