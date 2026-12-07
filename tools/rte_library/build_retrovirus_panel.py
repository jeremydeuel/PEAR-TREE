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
            if len(f) < 8:
                sys.exit(f"malformed row in {path} (expected 8 columns, got {len(f)}): {line!r}")
            rows.append(dict(id=f[0], accession=f[1], kind=f[2], tsd=f[3],
                             tsd_source=f[4], expect=f[5].strip(),
                             verify=f[6].strip().lower() == "yes", desc=f[7]))
    return rows


def parse_genbank(path):
    """(sequence, features, definition) from a GenBank flatfile.

    features = [(key, location_string, qualifier_text)]. The qualifiers MATTER and an earlier
    version of this parser ignored them, which made it find zero LTRs in every single record:
    real records annotate an LTR as `repeat_region <range>` with the identification on the
    FOLLOWING lines (`/rpt_type=long_terminal_repeat`, sometimes `/note="5' LTR"`), so a parser
    that only reads the feature's first line sees a bare `1..634` and cannot tell an LTR from
    any other repeat.

    `definition` is the DEFINITION line's text (possibly continued over several lines), used to
    check the record is what the sources table claims it is."""
    seq = []
    feats = []
    defn = []
    in_feats = in_seq = in_defn = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("DEFINITION"):
                in_defn = True
                defn.append(line[len("DEFINITION"):].strip())
                continue
            if in_defn:
                # continuation lines of DEFINITION are indented; any new keyword ends it
                if line[:1].isspace() and line.strip():
                    defn.append(line.strip())
                    continue
                in_defn = False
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
                raw = line.rstrip("\n")
                m = _FEAT.match(raw)
                if m:
                    feats.append([m.group(1), m.group(2).strip(), ""])
                elif feats and raw.startswith(" " * 6):
                    # a qualifier / wrapped-location continuation line of the current feature
                    feats[-1][2] += " " + raw.strip()
    return "".join(seq).upper(), [tuple(f) for f in feats], " ".join(defn)


# The machine-readable marker, present in all nine panel records that annotate an LTR at all
# (and the only one present in the three HERV-K records and HTLV-3, which carry no /note).
_RPT_LTR = re.compile(r"rpt_type\s*=\s*long_terminal_repeat", re.I)
# Fallback: a free-text note naming an LTR *as a word*, so "5' LTR" and "atlv proviral 5' ltr"
# match while "R repeat 5' copy" and "terminal repeat 5' copy" -- the R-region features that sit
# INSIDE an LTR and would wreck the geometry -- do not.
_NOTE_LTR = re.compile(r"\bltrs?\b", re.I)


def _termini_note(prov):
    """Does this trimmed provirus look like an INTEGRATED one?

    An integrated retroviral provirus begins 5'-TG and ends CA-3': the invariant CA dinucleotide
    at each viral DNA end is what integrase's 3'-processing cuts back to, so the integrated form
    is TG...CA on the top strand. That makes `TG...CA` a free, strong check that the trim landed
    on the real termini -- exactly what this panel anchors on. It also catches the failure this
    builder actually had: with the LTR features unparsed, J02029 was left untrimmed and began
    GG (host flank) instead of TG."""
    ok5, ok3 = prov[:2] == "TG", prov[-2:] == "CA"
    if ok5 and ok3:
        return "[TG..CA ok]"
    return f"[!! termini {prov[:2]}..{prov[-2:]}, expected TG..CA]"


def ltr_spans(feats, seqlen):
    """1-based inclusive (start, end) of every LTR feature, in order.

    An LTR is a feature keyed `LTR`, or one keyed `repeat_region` / `misc_feature` whose
    qualifiers carry /rpt_type=long_terminal_repeat or a note naming an LTR."""
    spans = []
    for key, loc, quals in feats:
        if key == "LTR":
            pass
        elif key in ("repeat_region", "misc_feature") and (
                _RPT_LTR.search(quals) or _NOTE_LTR.search(quals)):
            pass
        else:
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
    inferred = [r for r in rows if r.get("tsd_source", "").strip() == "genus"]
    records = []
    problems = []
    wrong = []
    for r in rows:
        gb = os.path.join(inputs, "gb", r["accession"] + ".gb")
        if not os.path.exists(gb):
            problems.append(f"{r['id']}: missing {gb} (run fetch_retrovirus_inputs.sh)")
            continue
        seq, feats, defn = parse_genbank(gb)
        if not seq:
            problems.append(f"{r['id']}: no sequence parsed from {gb}")
            continue
        # IDENTITY CHECK. The first draft of the sources table carried two accessions that were
        # not retroviruses at all (a fish 16S rRNA and a mollusc COI gene) and two HERV-K
        # accessions off by a few places in the AF1646xx submission block. A wrong accession
        # must fail here, loudly, rather than become a silently bad reference that produces
        # silently bad patient calls -- so this is fatal, not a warning.
        want = r.get("expect") or ""
        if want and want.lower() not in defn.lower():
            wrong.append(f"{r['id']}: {r['accession']} DEFINITION does not contain "
                         f"{want!r}.\n      got: {defn[:160]}")
            print(f"  {r['id']:<14} {r['accession']:<12} *** WRONG RECORD ***")
            continue
        spans = ltr_spans(feats, len(seq))
        plausible = [(s, e) for s, e in spans if min_ltr <= e - s + 1 <= max_ltr]
        tsd = r["tsd"].strip() or "?"
        if not re.fullmatch(r"\d+|\d+\s*-\s*\d+|\?", tsd):
            sys.exit(f"{r['id']}: unparseable tsd {tsd!r} (want N, N-M or ?)")
        hdr = f"kind={r['kind']}|tsd={tsd}|desc={r['desc']}"
        if len(plausible) >= 2:
            p_start, p_end = plausible[0][0], plausible[-1][1]
            ltr5 = plausible[0]
            ltr3 = plausible[-1]
            prov = seq[p_start - 1:p_end]
            geom = (f"{len(seq)} bp record; LTRs {ltr5[0]}-{ltr5[1]} / {ltr3[0]}-{ltr3[1]}; "
                    f"provirus {p_start}-{p_end} ({p_end - p_start + 1} bp) "
                    f"{_termini_note(prov)}")
            records.append((r["id"], r["accession"], hdr, prov))
            records.append((f"{r['id']}-LTR", r["accession"], hdr,
                            seq[ltr5[0] - 1:ltr5[1]]))
        else:
            # No usable LTR feature table: keep the whole deposited record as the provirus. Its
            # own ends are then the termini, which is right for a record deposited as the
            # integrated provirus and wrong for one with host flank attached -- hence the note.
            geom = (f"{len(seq)} bp record; {len(spans)} LTR-like feature(s), "
                    f"{len(plausible)} of plausible length -> WHOLE RECORD used as the provirus "
                    f"{_termini_note(seq)}")
            problems.append(f"{r['id']}: no LTR pair found in {os.path.basename(gb)}; "
                            f"using the whole {len(seq)} bp record. Check that this accession is "
                            f"the integrated provirus and carries no host flank.")
            records.append((r["id"], r["accession"], hdr, seq))
        print(f"  {r['id']:<14} {r['accession']:<10} {geom}")

    print()
    if wrong:
        print("WRONG RECORDS -- the fetched sequence is not what the table claims:")
        for w in wrong:
            print(f"  ! {w}")
        print()
    if inferred:
        print("TSD inferred from the genus, NOT measured for these viruses (the TSD gate is "
              "correspondingly weaker evidence for them):")
        for r in inferred:
            print(f"  ~ {r['id']:<14} tsd={r['tsd']}")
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
    if wrong:
        sys.exit(f"refusing to write the panel: {len(wrong)} record(s) are not what the sources "
                 f"table claims. Fix the accession (or the `expect` string) and re-fetch.")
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
