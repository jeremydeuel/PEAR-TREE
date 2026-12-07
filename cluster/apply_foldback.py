#!/usr/bin/env python3
"""SUPERSEDED by cluster/refilter.py, which re-applies EVERY current rule (somatic_table.judge) to finished runs
and writes filtered .peartree copies; kept for the record of what was applied when.

Apply the fold-back rule of cluster/somatic_table.py to EXISTING <P>.somatic.xlsx files, in place.

Rows of the `somatic` sheet whose BOTH clips begin, at the junction, with an exact inverted copy of the
flank (somatic_table.foldback_ends: a hairpin fold-back at an inverted repeat, nothing inserted) move to
the `excluded` sheet with the same reason somatic_table.py gives. Rows with ONE such end stay and get the
same `flag: ...` appended to tier_note (never a cap: reviewed calls, one end, 98 FP / 2 TP). Nothing else
in the workbook changes. For tables built before the rule existed (1a47b1b), until the farm reruns `report`.

--keep-reviewed (default on) leaves rows that already carry a verdict in the review app
(<dir>/.review/<P>.reviews.sqlite) in place, so no reviewed locus disappears from the app.

Assembly guard: the reference (upper-case) part of the L/R junction columns must match --genome at the
locus for >= 80 % of the checked rows, else the file is skipped (wrong assembly = silently wrong calls).

  python cluster/apply_foldback.py --genome ~/Documents/insertion_review_refs/hg19.2bit \\
      --xlsx ~/Documents/hsc_results/Pair28_PD45804_PD45805/Pair28_PD45804_PD45805.somatic.xlsx [--dry-run]

Needs openpyxl (reading) and py2bit for a .2bit genome.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from apply_local_rearrangement import FLANK_MIN_MATCH, flank_match, reviewed  # noqa: E402
from somatic_table import foldback_ends, foldback_reason, write_xlsx  # noqa: E402

REASON = "fold-back"
FLAG = "inverted copy of the flank (possible fold-back"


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
        if "excluded" not in by or "somatic" not in by:
            print(f"{xlsx}: no somatic / excluded sheet (pre-hard-rule table), skipped")
            continue
        som, exc = by["somatic"][1], by["excluded"][1]
        if not som:
            print(f"{xlsx}: empty somatic sheet, skipped")
            continue
        H = {h: i for i, h in enumerate(som[0])}
        missing = [c for c in ("locus", "tier", "tier_note", "L_clip_consensus", "R_clip_consensus") if c not in H]
        if missing:
            print(f"{xlsx}: no {', '.join(missing)} column, skipped")
            continue
        frac, n = flank_match(som[1:], H, genome)
        if frac < FLANK_MIN_MATCH:
            print(f"{xlsx}: junction flanks match {a.genome} in {frac:.0%} of {n} rows -- wrong assembly? skipped")
            continue
        done = reviewed(xlsx) if a.keep_reviewed else set()
        keep, moved, kept_rev, flagged = [som[0]], 0, 0, 0
        for r in som[1:]:
            loc = str(r[H["locus"]])
            cons = {(loc, s): str(r[H[f"{s}_clip_consensus"]] or "") for s in ("L", "R")}
            violation, flag = foldback_reason(foldback_ends(loc, cons, {}, genome))
            if violation and loc in done:
                kept_rev += 1
                violation = ""
            if violation:
                exc.append([violation] + r)
                moved += 1
                continue
            note = str(r[H["tier_note"]] or "")
            if flag and FLAG not in note:
                r[H["tier_note"]] = f"{note}; {flag}" if note else flag
                flagged += 1
            keep.append(r)
        print(f"{xlsx}: flanks {frac:.0%}/{n}; {moved} rows -> excluded, {kept_rev} matching but reviewed kept, "
              f"{flagged} one-end flags added, {len(keep) - 1} somatic rows left" + ("  [dry run]" if a.dry_run else ""))
        if a.dry_run or not (moved or flagged):
            continue
        by["somatic"][1] = keep
        rank = {"A": 0, "B": 1, "C": 2, "D": 3}
        loc_i = 1 + H["locus"]
        exc[1:] = sorted(exc[1:], key=lambda r: (rank.get(r[1], 9), str(r[loc_i])))
        if "README" in by:
            readme = [r for r in by["README"][1] if not (r and r[0] == REASON)]
            n_fb = sum(1 for r in exc[1:] if str(r[0] or "").startswith(REASON + ":"))
            readme.append([REASON, f"applied afterwards by cluster/apply_foldback.py "
                                   f"({os.path.basename(a.genome)}): {n_fb} rows in excluded, one-end flags in tier_note"
                                   + (", reviewed loci kept" if a.keep_reviewed else "")])
            by["README"][1] = readme
        write_xlsx(xlsx + ".tmp", [tuple(s) for s in sheets])
        os.replace(xlsx + ".tmp", xlsx)


if __name__ == "__main__":
    main()
