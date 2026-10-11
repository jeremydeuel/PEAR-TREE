#!/usr/bin/env python3
"""Build the retroviral-integration panel read by tools/rte/retrovirus.py.

    bash tools/rte_library/fetch_retrovirus_inputs.sh /abs/virus_inputs
    python tools/rte_library/build_retrovirus_panel.py \
        --inputs /abs/virus_inputs --out resources/rte_library/retrovirus_panel.fa

For each row of retrovirus_sources.tsv this reads the fetched GenBank flatfile, locates the two
LTRs in its feature table, and emits up to two panel records:

  * the INTEGRATED PROVIRUS: 5'LTR start .. 3'LTR end. This is what the annotator anchors on,
    because integration joins host DNA to a provirus terminus. Note what is deliberately NOT
    done here: the two bases lost from each viral end during 3'-processing are left in place,
    since the annotator's `terminus_tol` (default 3 bp) already absorbs them -- trimming them
    would bake one virus's processing geometry into the reference.
  * the SOLO LTR, when the LTRs are resolvable. A solo LTR is the common HERV-K configuration
    (the internal provirus lost to LTR-LTR recombination), and its own termini are then the
    junction-facing ends; it is also the sequence an exogenous provirus presents when only a
    short clip is available.

Every record's geometry is printed, because a wrong accession in the sources table shows up as
an obviously wrong provirus length / LTR span rather than as a silently bad reference. Rows
flagged verify=yes in the sources table are reported and, unless --accept-unverified is given,
refuse to produce a panel: an unchecked viral reference produces unchecked patient calls.

GenBank parsing is done here rather than with Biopython so the library build keeps the same
dependency-light shape as the rest of tools/rte_library.
"""
from __future__ import annotations

import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = os.path.join(HERE, "retrovirus_sources.tsv")

_FEAT = re.compile(r"^ {5}(\S+)\s+(\S.*)$")
_RANGE = re.compile(r"(\d+)\.\.(\d+)")


def read_sources(path=SOURCES):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 7:
                sys.exit(f"malformed row in {path}: {line!r}")
            rows.append(dict(id=f[0], accession=f[1], kind=f[2], tsd=f[3],
                             tsd_source=f[4], verify=f[5].strip().lower() == "yes",
                             desc=f[6]))
    return rows


def parse_genbank(path):
    """(sequence, features) from a GenBank flatfile. features = [(key, location_string)]."""
    seq = []
    feats = []
    in_feats = in_seq = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("FEATURES"):
                in_feats, in_seq = True, False
                continue
            if line.startswith("ORIGIN"):
                in_feats, in_seq = False, True
                continue
            if line.startswith("//"):
                break
            if in_seq:
                seq.append(re.sub(r"[^A-Za-z]", "", line))
            elif in_feats:
                m = _FEAT.match(line.rstrip("\n"))
                if m:
                    feats.append((m.group(1), m.group(2).strip()))
    return "".join(seq).upper(), feats


def ltr_spans(feats, seqlen):
    """1-based inclusive (start, end) of every LTR-like feature, in order. Accepts the several
    spellings deposited records use for the same thing (LTR, repeat_region /note="LTR", ...)."""
    spans = []
    for key, loc in feats:
        if key not in ("LTR", "repeat_region", "misc_feature"):
            continue
        if key != "LTR" and "ltr" not in loc.lower():
            # repeat_region/misc_feature only counts when the location line itself names an LTR;
            # qualifiers on following lines are not parsed (kept deliberately simple).
            continue
        m = _RANGE.search(loc)
        if not m:
            continue
        s, e = int(m.group(1)), int(m.group(2))
        if 1 <= s < e <= seqlen:
            spans.append((s, e))
    return sorted(set(spans))


def build(rows, inputs, out, accept_unverified=False, min_ltr=200, max_ltr=1200):
    unverified = [r for r in rows if r["verify"]]
    records = []
    problems = []
    for r in rows:
        gb = os.path.join(inputs, "gb", r["accession"] + ".gb")
        if not os.path.exists(gb):
            problems.append(f"{r['id']}: missing {gb} (run fetch_retrovirus_inputs.sh)")
            continue
        seq, feats = parse_genbank(gb)
        if not seq:
            problems.append(f"{r['id']}: no sequence parsed from {gb}")
            continue
        spans = ltr_spans(feats, len(seq))
        plausible = [(s, e) for s, e in spans if min_ltr <= e - s + 1 <= max_ltr]
        tsd = r["tsd"] if r["tsd"].isdigit() else "?"
        hdr = f"kind={r['kind']}|tsd={tsd}|desc={r['desc']}"
        if len(plausible) >= 2:
            p_start, p_end = plausible[0][0], plausible[-1][1]
            ltr5 = plausible[0]
            ltr3 = plausible[-1]
            geom = (f"{len(seq)} bp record; LTRs {ltr5[0]}-{ltr5[1]} / {ltr3[0]}-{ltr3[1]}; "
                    f"provirus {p_start}-{p_end} ({p_end - p_start + 1} bp)")
            records.append((r["id"], r["accession"], hdr, seq[p_start - 1:p_end]))
            records.append((f"{r['id']}-LTR", r["accession"], hdr,
                            seq[ltr5[0] - 1:ltr5[1]]))
        else:
            # No usable LTR feature table: keep the whole deposited record as the provirus. Its
            # own ends are then the termini, which is right for a record deposited as the
            # integrated provirus and wrong for one with host flank attached -- hence the note.
            geom = (f"{len(seq)} bp record; {len(spans)} LTR-like feature(s), "
                    f"{len(plausible)} of plausible length -> WHOLE RECORD used as the provirus")
            problems.append(f"{r['id']}: no LTR pair found in {os.path.basename(gb)}; "
                            f"using the whole {len(seq)} bp record. Check that this accession is "
                            f"the integrated provirus and carries no host flank.")
            records.append((r["id"], r["accession"], hdr, seq))
        print(f"  {r['id']:<14} {r['accession']:<10} {geom}")

    print()
    if unverified:
        print("UNVERIFIED rows (verify=yes in retrovirus_sources.tsv) -- accession and/or TSD "
              "was not checked against the primary source:")
        for r in unverified:
            print(f"  {r['id']:<14} {r['accession']:<10} tsd={r['tsd']} ({r['tsd_source']})")
        print()
    if problems:
        print("PROBLEMS:")
        for p in problems:
            print(f"  ! {p}")
        print()
    if unverified and not accept_unverified:
        sys.exit("refusing to write the panel: verify the rows above against their primary "
                 "sources (then correct retrovirus_sources.tsv and set verify=no), or pass "
                 "--accept-unverified to build anyway.")
    if not records:
        sys.exit("no records built")
    os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
    with open(out, "w") as fh:
        for rid, acc, hdr, seq in records:
            fh.write(f">{rid}|{acc}|{hdr}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    print(f"wrote {len(records)} records ({sum(len(s) for _, _, _, s in records)} bp) to {out}")
    print("set CONFIG['annotate']['retrovirus']['panel'] to this path to enable the channel.")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", required=True,
                    help="directory fetch_retrovirus_inputs.sh wrote (contains gb/)")
    ap.add_argument("--out", required=True, help="panel FASTA to write")
    ap.add_argument("--sources", default=SOURCES)
    ap.add_argument("--accept-unverified", action="store_true",
                    help="build even though rows are flagged verify=yes")
    a = ap.parse_args(argv)
    rows = read_sources(a.sources)
    print(f"{len(rows)} reference(s) from {a.sources}\n")
    build(rows, a.inputs, a.out, a.accept_unverified)


if __name__ == "__main__":
    main()
