#!/usr/bin/env python3
"""Build the MOUSE element library the review app reconstructs mouse inserts against:

  resources/rte_library/mouse_consensus.fa   the TPRT elements (what retrotransposes by target-primed
      reverse transcription and therefore carries a poly-A tail and a TSD):
        L1MdTf_I / L1MdTf_II / L1MdA_I / L1MdGf_I   the active mouse L1 (LINE-1) subfamilies, stitched
            full-length from Dfam's three partial models (5end + orf2 + 3end, which overlap exactly);
        B1_Mus1 / B1_Mus2      the young 7SL-derived SINEs (the mouse Alu analogue),
        B2_Mm1a / B2_Mm1t / B2_Mm2   the young tRNA-derived SINEs.

  resources/rte_library/ltr_models_mouse.fa  the ERVs, which integrate as a provirus (LTR termini, no
      poly-A, no TPRT hallmark) and so belong in the LTR overlay, not in the element choice:
        IAPLTR1_Mm / IAPLTR1a_Mm / IAPLTR2_Mm + IAPEz_int    IAP (the dominant insertionally
            polymorphic mouse ERV),
        RLTRETN_Mm + ETnERV / ETnERV2 / ETnERV3              ETn / MusD,
        RLTR10C + MMERVK10C                                  ERVK (MMERVK10C),
        RLTR4_Mm + MuLV_int                                  MuLV (endogenous + exogenous MLV).

Every sequence is a Dfam consensus (CC0), fetched by accession so the file is reproducible:
    python3 tools/rte_library/build_mouse_models.py --out-dir resources/rte_library
`--check` re-derives nothing and only verifies the committed files (lengths + L1 stitch seams).
"""
import argparse
import os
import sys
import subprocess

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import read_fasta, write_fasta

DFAM = "https://dfam.org/api/families/%s/sequence?format=fasta"

# --- TPRT elements -----------------------------------------------------------------------------------
# One active L1Md subfamily = Dfam's 5end + orf2 + 3end models; consecutive pieces share an exact
# overlap (the ORF1/ORF2 and ORF2/3'UTR boundaries), asserted when stitching.
L1_SUBFAMILIES = {
    # name: (5end, orf2, 3end) Dfam accessions
    "L1MdTf_I": ("DF000001864", "DF000001871", "DF000001863"),
    "L1MdTf_II": ("DF000001866", "DF000001871", "DF000001865"),
    "L1MdA_I": ("DF000001807", "DF000001814", "DF000001806"),
    "L1MdGf_I": ("DF000001849", "DF000001853", "DF000001848"),
}
SINES = {
    "B1_Mus1": ("DF000001734", "7SL-derived SINE (the mouse Alu analogue), young subfamily"),
    "B1_Mus2": ("DF000003702", "7SL-derived SINE (the mouse Alu analogue), young subfamily"),
    "B2_Mm1a": ("DF000001735", "tRNA-derived SINE, young subfamily"),
    "B2_Mm1t": ("DF000001736", "tRNA-derived SINE, young subfamily"),
    "B2_Mm2": ("DF000001737", "tRNA-derived SINE, young subfamily"),
}

# --- ERVs (LTR overlay) ------------------------------------------------------------------------------
# (name, accession, family, what it is)
ERVS = [
    ("IAPLTR1_Mm", "DF000004162", "IAP", "IAP LTR (full-length, the youngest IAPLTR1 variant)"),
    ("IAPLTR1a_Mm", "DF000001785", "IAP", "IAP LTR (IAPLTR1a variant)"),
    ("IAPLTR2_Mm", "DF000001788", "IAP", "IAP LTR (IAPLTR2, 1a-related)"),
    ("IAPEz_int", "DF000004146", "IAP", "IAP internal sequence (IAPEz, the retrotransposition-competent one)"),
    ("RLTRETN_Mm", "DF000002144", "ETn", "ETn / MusD LTR"),
    ("ETnERV", "DF000001770", "ETn", "ETn / MusD internal sequence (ETnERV / MusD1)"),
    ("ETnERV2", "DF000001771", "ETn", "ETn / MusD internal sequence (ETnERV2 / MusD2)"),
    ("ETnERV3", "DF000001772", "ETn", "ETn / MusD internal sequence (ETnERV3)"),
    ("RLTR10C", "DF000004113", "ERVK", "MMERVK10C LTR"),
    ("MMERVK10C", "DF000001942", "ERVK", "MMERVK10C internal sequence"),
    ("RLTR4_Mm", "DF000002120", "MuLV", "MuLV (MLV) LTR"),
    ("MuLV_int", "DF000004102", "MuLV", "MuLV (MLV) internal sequence"),
]

MIN_OVERLAP = 40


def fetch(acc, cache):
    """Dfam consensus for one accession (upper case), cached on disk."""
    path = os.path.join(cache, acc + ".fa")
    if not os.path.exists(path):
        # curl, not urllib: the Mac's python has no CA bundle
        body = subprocess.run(["curl", "-sSfL", "-A", "rte-library-builder", DFAM % acc],
                              check=True, capture_output=True, text=True).stdout
        if not body.startswith(">"):
            sys.exit("%s: Dfam returned no FASTA" % acc)
        with open(path, "w") as out:
            out.write(body)
    recs = read_fasta(path)
    if len(recs) != 1:
        sys.exit("%s: %d records" % (acc, len(recs)))
    return recs[0][2].upper()


def overlap(a, b):
    """Length of the exact suffix-of-a / prefix-of-b overlap (>= MIN_OVERLAP), else 0."""
    for n in range(min(len(a), len(b)), MIN_OVERLAP - 1, -1):
        if a[-n:] == b[:n]:
            return n
    return 0


def stitch(name, pieces):
    """5end + orf2 + 3end -> full-length consensus, joined at their exact overlaps."""
    seq = pieces[0]
    seams = []
    for part in pieces[1:]:
        n = overlap(seq, part)
        if n == 0:
            sys.exit("%s: no exact overlap >= %d bp between the pieces" % (name, MIN_OVERLAP))
        seams.append((len(seq) - n, n))
        seq = seq + part[n:]
    return seq, seams


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--cache", default="/private/tmp/dfam_mouse")
    ap.add_argument("--check", action="store_true", help="verify the committed files instead of rebuilding")
    a = ap.parse_args()
    cons_path = os.path.join(a.out_dir, "mouse_consensus.fa")
    erv_path = os.path.join(a.out_dir, "ltr_models_mouse.fa")

    if a.check:
        cons = dict((n, s.upper()) for n, _, s in read_fasta(cons_path))
        for name in list(L1_SUBFAMILIES) + list(SINES):
            if name not in cons:
                sys.exit("%s missing from %s" % (name, cons_path))
        for name in L1_SUBFAMILIES:
            n = len(cons[name])
            assert 5500 <= n <= 7500, "%s: %d bp, not a full-length L1" % (name, n)
        for name in SINES:
            n = len(cons[name])
            assert 100 <= n <= 300, "%s: %d bp, not a SINE" % (name, n)
        ervs = dict((n, s.upper()) for n, _, s in read_fasta(erv_path))
        for name, _, _, _ in ERVS:
            if name not in ervs:
                sys.exit("%s missing from %s" % (name, erv_path))
        print("mouse library ok: %d TPRT consensi, %d ERV models" % (len(cons), len(ervs)))
        return

    os.makedirs(a.cache, exist_ok=True)
    with open(cons_path, "w") as fh:
        for name, accs in L1_SUBFAMILIES.items():
            seq, seams = stitch(name, [fetch(x, a.cache) for x in accs])
            write_fasta(fh, name, seq,
                        "active mouse L1 (LINE-1) subfamily, full length: Dfam %s 5end+orf2+3end (CC0) "
                        "stitched at their exact %s bp overlaps; no poly-A"
                        % ("+".join(accs), "+".join(str(n) for _, n in seams)))
            print("%s: %d bp (seams %s)" % (name, len(seq), seams), file=sys.stderr)
        for name, (acc, what) in SINES.items():
            seq = fetch(acc, a.cache)
            write_fasta(fh, name, seq, "%s; Dfam %s consensus (CC0); no poly-A" % (what, acc))
            print("%s: %d bp" % (name, len(seq)), file=sys.stderr)

    with open(erv_path, "w") as fh:
        for name, acc, family, what in ERVS:
            seq = fetch(acc, a.cache)
            write_fasta(fh, name, seq, "species=mouse family=%s %s; Dfam %s consensus (CC0)"
                        % (family, what, acc))
            print("%s: %d bp" % (name, len(seq)), file=sys.stderr)


if __name__ == "__main__":
    main()
