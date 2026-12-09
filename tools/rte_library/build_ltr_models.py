def hervk_desc(name):
    """Description of an HML-2 LTR entry (regenerated when only the HIV entry is rebuilt)."""
    rmsk = {"LTR5_HS": "LTR5_Hs"}.get(name, name)
    window, max_div, n = SUBFAMILIES[rmsk]
    return ("species=human family=HERVK HERV-K (HML-2) LTR: majority-rule consensus of %d full-length "
            "hs1 %s copies (<= %.0f%% divergence, mafft --auto)" % (n, rmsk, max_div))


#!/usr/bin/env python3
"""Build resources/rte_library/ltr_models.fa — the LTR models the review app segments
provirus insertions against (NOT part of the TPRT element choice; see macapp/SPEC.md).

Three kinds of entry:

  LTR_HIV1                  the complete HIV-1 LTR (U3 454 + R 96 + U5 84 = 634 bp), HXB2 / K03455
      positions 1-634, fetched from NCBI. This is the model a WILD-TYPE provirus integration needs:
      LTR_LENTI_SIN is U3-deleted, so it explains only ~20 bp of a full U3 junction and the rest of
      the LTR is drawn as unmatched.

  LTR5_HS / LTR5A / LTR5B   HERV-K (HML-2) LTRs: majority-rule consensus (mafft --auto,
      build.py's `mafft_consensus`) of the youngest full-length rmsk copies in the review
      app's own hs1 genome, exactly as consensus.fa's L1/Alu/SVA entries are built.

  LTR_LENTI_SIN             the self-inactivating (U3-deleted) lentiviral-vector LTR of the
      BCL11A gene-therapy donors, not built here: it is the modal reconstructed insert of
      the PROVIRUS_LTR loci of PD49226 + PD49227 (217 of 688 junction contigs are this exact
      234-mer, the rest are substrings or its reverse complement) and carries the four HIV-1
      LTR probes of annotate_v2 / PTRules at their expected offsets (U3 0, R 54, U5 173-234).
      `--check-lenti` re-asserts those offsets against the committed file.

Usage (Jeremy's layout):
  python tools/rte_library/build_ltr_models.py \
      --twobit /Users/jeremy/Documents/insertion_review_refs/hs1.2bit \
      --rmsk /Users/jeremy/Documents/insertion_review_refs/prepared/hs1.rmsk.bed.gz \
      --work /private/tmp/ltr_work --out resources/rte_library/ltr_models.fa
"""
import argparse
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import TwoBit, revcomp, write_fasta, read_fasta
from build import mafft_consensus

PRIMARY = set(["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY"])

# rmsk repName -> (genomic length window, max % divergence, copies in the MSA)
SUBFAMILIES = {
    "LTR5_Hs": ((900, 1010), 8.0, 40),
    "LTR5A": ((900, 1010), 12.0, 20),
    "LTR5B": ((900, 1010), 10.0, 40),
}

# The complete HIV-1 LTR: HXB2 (K03455.1) 1-634 = U3 1-454, R 455-550, U5 551-634.
HIV1 = ("LTR_HIV1", "K03455.1", 1, 634)
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s"
          "&rettype=fasta&retmode=text&seq_start=%d&seq_stop=%d")

# model name -> description written into the FASTA. `species=` and `family=` are read by the app
# (PTAlign.LtrModel): species "any" models are offered whatever the run's assembly is.
DESC = {
    "LTR_LENTI_SIN":
        "species=any family=lentivirus self-inactivating (U3-deleted) lentiviral vector LTR; modal "
        "reconstructed insert of the PROVIRUS_LTR loci of PD49226+PD49227 (217/688 junction contigs); "
        "carries the annotate_v2 HIV-1 LTR probes at U3 0, R 54, U5 173-234",
    "LTR_HIV1":
        "species=any family=HIV1 complete HIV-1 LTR (U3 1-454, R 455-550, U5 551-634), HXB2 K03455.1 "
        "1-634: the wild-type provirus terminus, of which LTR_LENTI_SIN keeps only the U3 ends",
}

# PTRules.InsertionRules LTR probes -> expected offset in LTR_LENTI_SIN
LENTI_PROBES = {
    "TGGAAGGGCTAATTCACTCCCAA": 0,                                       # U3 5' terminus (SIN scar)
    "GGTCTCTCTGGTTAGACCAGAT": 54,                                       # R
    "TGTGACTCTGGTAACTAGAGATCCCTCAGACCCTTTTAGTCAGTGTGGAAAATCTCTAGCA": 173,  # U5 3' terminus
}


def copies(rmsk, name, window, max_div):
    """rmsk rows for one repName inside the length window, youngest first."""
    out = []
    op = gzip.open if rmsk.endswith(".gz") else open
    with op(rmsk, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or f[4] != name or f[0] not in PRIMARY:
                continue
            start, end, div = int(f[1]), int(f[2]), float(f[7])
            if not (window[0] <= end - start <= window[1]) or div > max_div:
                continue
            out.append((div, f[0], start, end, f[3]))
    out.sort(key=lambda r: (r[0], r[1], r[2]))
    return out


def hiv_ltr():
    """The HIV-1 LTR from NCBI, checked against the PTRules probes (curl: the Mac python has no CA bundle)."""
    name, acc, start, stop = HIV1
    body = subprocess.run(["curl", "-sSfL", EFETCH % (acc, start, stop)],
                          check=True, capture_output=True, text=True).stdout
    seq = "".join(l.strip() for l in body.split("\n")[1:]).upper()
    assert len(seq) == 634, len(seq)
    for probe, off in [("TGGAAGGGCTAATTCACTCCCAA", 0), ("GGTCTCTCTGGTTAGACCAGAT", 454)]:
        assert seq.find(probe) == off, "%s at %d, expected %d" % (probe, seq.find(probe), off)
    u5 = "TGTGACTCTGGTAACTAGAGATCCCTCAGACCCTTTTAGTCAGTGTGGAAAATCTCTAGCA"
    assert seq.endswith(u5), "U5 3' terminus not at the LTR end"
    return name, seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--twobit", required=True)
    ap.add_argument("--rmsk", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--check-lenti", action="store_true",
                    help="only verify the committed LTR_LENTI_SIN entry against the probes")
    ap.add_argument("--hiv-only", action="store_true",
                    help="keep the committed entries' sequences, (re)fetch LTR_HIV1 and rewrite --out")
    a = ap.parse_args()

    if a.check_lenti:
        seq = dict((n, s.upper()) for n, _, s in read_fasta(a.out))["LTR_LENTI_SIN"]
        for p, off in LENTI_PROBES.items():
            assert seq.find(p) == off, "probe %s at %d, expected %d" % (p, seq.find(p), off)
        assert len(seq) == 234 and seq.endswith("CA"), len(seq)
        print("LTR_LENTI_SIN ok: %d bp, all %d probes at their offsets" % (len(seq), len(LENTI_PROBES)))
        return

    if a.hiv_only:
        have = [(n, s.upper()) for n, _, s in read_fasta(a.out)]
        name, seq = hiv_ltr()
        kept = [(n, s) for n, s in have if n != name]
        with open(a.out, "w") as fh:
            for n, s in kept:
                write_fasta(fh, n, s, DESC.get(n) or hervk_desc(n))
                if n == "LTR_LENTI_SIN":
                    write_fasta(fh, name, seq, DESC[name])
        print("%s: %d bp written to %s" % (name, len(seq), a.out))
        return

    tb = TwoBit(a.twobit)
    lenti = dict((n, s.upper()) for n, _, s in read_fasta(a.out)).get("LTR_LENTI_SIN") if os.path.exists(a.out) else None
    if not lenti:
        sys.exit("%s must already carry LTR_LENTI_SIN (derived from the donor reconstructions)" % a.out)

    entries = []
    for name, (window, max_div, n) in SUBFAMILIES.items():
        rows = copies(a.rmsk, name, window, max_div)[:n]
        if len(rows) < 10:
            sys.exit("%s: only %d usable copies" % (name, len(rows)))
        seqs = []
        for div, chrom, start, end, strand in rows:
            g = tb.seq(chrom, start, end).upper()
            seqs.append(("%s_%s_%d" % (name, chrom, start + 1), g if strand == "+" else revcomp(g)))
        cons, nseq, _ = mafft_consensus(seqs, a.work, name, threads=a.threads)
        entries.append((name.upper(), cons,
                        "species=human family=HERVK HERV-K (HML-2) LTR: majority-rule consensus of %d "
                        "full-length hs1 %s copies (<= %.0f%% divergence, mafft --auto)"
                        % (nseq, name, max_div)))
        print("%s: %d copies -> %d bp" % (name, nseq, len(cons)), file=sys.stderr)

    hiv_name, hiv_seq = hiv_ltr()
    with open(a.out, "w") as fh:
        write_fasta(fh, "LTR_LENTI_SIN", lenti, DESC["LTR_LENTI_SIN"])
        write_fasta(fh, hiv_name, hiv_seq, DESC[hiv_name])
        for name, cons, desc in entries:
            write_fasta(fh, name, cons, desc)


if __name__ == "__main__":
    main()
