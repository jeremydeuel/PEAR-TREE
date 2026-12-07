#!/usr/bin/env python3
"""SUPERSEDED by cluster/refilter.py, which re-applies EVERY current rule (somatic_table.judge) to finished runs
and writes filtered .peartree copies; kept for the record of what was applied when.

Apply the local-rearrangement rule of cluster/somatic_table.py to EXISTING <P>.somatic.xlsx files, in place.

Rows of the `somatic` sheet whose whole clip is nearby reference (somatic_table.local_rearrangement: a
template switch onto a local, usually inverted, copy) move to the `excluded` sheet with the same reason
somatic_table.py gives; nothing else in the workbook changes. For tables built before the rule existed
(f9f035f), until the farm reruns `report`.

--keep-reviewed (default on) leaves rows that already carry a verdict in the review app
(<dir>/.review/<P>.reviews.sqlite) in place, so no reviewed locus disappears from the app.

Assembly guard: the reference (upper-case) part of the L/R junction columns must match --genome at the
locus for >= 80 % of the checked rows, else the file is skipped (wrong assembly = silently wrong calls).

  python cluster/apply_local_rearrangement.py --genome ~/Documents/insertion_review_refs/hg19.2bit \
      --xlsx ~/Documents/hsc_results/Pair28_PD45804_PD45805/Pair28_PD45804_PD45805.somatic.xlsx [--dry-run]

Needs openpyxl (reading) and py2bit for a .2bit genome.
"""
import argparse
import os
import re
import sqlite3
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from somatic_table import fnum, local_rearrangement, parse_locus, write_xlsx  # noqa: E402

REASON = "local rearrangement"
FLANK_CHECK_ROWS, FLANK_MIN_MATCH = 200, 0.8


def reviewed(xlsx):
    d = os.path.dirname(os.path.abspath(xlsx))
    p = os.path.basename(xlsx)[:-len(".somatic.xlsx")]
    db = os.path.join(d, ".review", f"{p}.reviews.sqlite")
    if not os.path.exists(db):
        return set()
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        return {r[0] for r in con.execute("SELECT locus FROM reviews WHERE verdict != ''")}
    finally:
        con.close()


def flank_match(rows, H, genome):
    """share of rows whose reference junction sequence equals the genome at the locus"""
    ok = n = 0
    for r in rows[:FLANK_CHECK_ROWS]:
        p = parse_locus(str(r[H["locus"]]))
        j = str(r[H.get("L_junction (REF upper | clip lower)", -1)] or "") if "L_junction (REF upper | clip lower)" in H else ""
        ref = "".join(re.findall("[A-Z]+", j))
        if not p or len(ref) < 20:
            continue
        c, a, b = p
        lo = min(a, b)
        win = genome.fetch(c, lo - 400, lo + 400)
        n += 1
        ok += ref[-20:] in win or ref[:20] in win
    return ok / n if n else 0.0, n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", required=True, action="append", help="repeatable")
    ap.add_argument("--genome", required=True, help="the run's discovery reference (.2bit or FASTA)")
    ap.add_argument("--no-keep-reviewed", dest="keep_reviewed", action="store_false")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    import openpyxl
    from tools.rte.genome import open_genome
    genome = open_genome(a.genome)

    for xlsx in a.xlsx:
        wb = openpyxl.load_workbook(xlsx, read_only=False, data_only=True)
        sheets = []
        for ws in wb.worksheets:
            rows = [list(r) for r in ws.iter_rows(values_only=True)]
            widths = [ws.column_dimensions[openpyxl.utils.get_column_letter(i + 1)].width or 10
                      for i in range(max((len(r) for r in rows), default=0))]
            sheets.append([ws.title, rows, widths, ws.title != "README"])
        by = {s[0]: s for s in sheets}
        if "excluded" not in by:
            print(f"{xlsx}: no excluded sheet (pre-hard-rule table), skipped")
            continue
        som, exc = by["somatic"][1], by["excluded"][1]
        H = {h: i for i, h in enumerate(som[0])}
        if "junction_fragments (best colony L/R)" not in H:
            print(f"{xlsx}: no junction_fragments column (the real-local-SV guard needs it), skipped")
            continue
        frac, n = flank_match(som[1:], H, genome)
        if frac < FLANK_MIN_MATCH:
            print(f"{xlsx}: junction flanks match {a.genome} in {frac:.0%} of {n} rows -- wrong assembly? skipped")
            continue
        done = reviewed(xlsx) if a.keep_reviewed else set()
        keep, moved, kept_rev = [som[0]], 0, 0
        for r in som[1:]:
            loc = str(r[H["locus"]])
            lr = ""
            if r[H["tier"]] != "A":
                cons = {(loc, s): str(r[H[f"{s}_clip_consensus"]] or "") for s in ("L", "R")}
                mf = re.search(r"L(\d+)/R(\d+)", str(r[H["junction_fragments (best colony L/R)"]] or ""))
                lr = local_rearrangement(loc, cons, {}, genome, fnum(r[H["polya_len"]], 0),
                                         min(int(mf.group(1)), int(mf.group(2))) if mf else 0)
            if lr and loc in done:
                kept_rev += 1
                lr = ""
            if lr:
                exc.append([lr] + r)
                moved += 1
            else:
                keep.append(r)
        print(f"{xlsx}: flanks {frac:.0%}/{n}; {moved} rows -> excluded, {kept_rev} matching but reviewed kept, "
              f"{len(keep) - 1} somatic rows left" + ("  [dry run]" if a.dry_run else ""))
        if a.dry_run or not moved:
            continue
        by["somatic"][1] = keep
        rank = {"A": 0, "B": 1, "C": 2, "D": 3}
        loc_i = 1 + H["locus"]
        exc[1:] = sorted(exc[1:], key=lambda r: (rank.get(r[1], 9), str(r[loc_i])))
        readme = [r for r in by["README"][1] if not (r and r[0] == "local rearrangement")]
        n_lr = sum(1 for r in exc[1:] if str(r[0] or "").startswith(REASON))
        readme.append(["local rearrangement", f"applied afterwards by cluster/apply_local_rearrangement.py "
                                              f"({os.path.basename(a.genome)}): {n_lr} rows in excluded"
                                              + (", reviewed loci kept" if a.keep_reviewed else "")])
        by["README"][1] = readme
        write_xlsx(xlsx + ".tmp", [tuple(s) for s in sheets])
        os.replace(xlsx + ".tmp", xlsx)


if __name__ == "__main__":
    main()
