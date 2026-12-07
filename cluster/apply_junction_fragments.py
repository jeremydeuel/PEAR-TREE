#!/usr/bin/env python3
"""Cap existing somatic calls at tier D when an end has < 2 independent junction fragments in every colony.

somatic_table.py counts independent fragments per junction end and colony (junction_support) and excludes a
call no colony supports with >= 2 agreeing fragments on one end and >= 1 on the other (fragments_ok). Tables built before the count learned that
one molecule can be stored twice -- once as a CLIP fragment and once as a DISC fragment whose mate is the
same junction read (somatic_table.same_molecule) -- still list such calls. This script recounts them from
the run's own combine outputs and, instead of dropping rows a reviewer may already have looked at, CAPS
them: tier B/C -> D with the reason in tier_note (tier D rows only get the note; tier A is left alone).

Per review document (.peartree, SQLite): the source run is meta.source_dir, a run directory or a
<U>.review.zip. Its <P>.combined.txt.gz and <P>.insertions.reads.fa.gz are read, loci.tier / tier_note /
somatic_json are updated in place (reviews and blobs untouched), and for a run DIRECTORY the same change is
written to <P>.somatic.xlsx (backup <xlsx>.pre-junction-fragments) together with the new
`junction_fragments (best colony L/R)` text. A zip is never modified.

  python cluster/apply_junction_fragments.py --docs ~/Documents/peartree_documents --dry-run

Needs openpyxl only when an xlsx is patched.
"""
import argparse
import glob
import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from somatic_table import (FRAGMENT_RULE, best_support, fnum, fragments_ok, junction_support,  # noqa: E402
                           read_consensus, read_reads, write_xlsx)

README_KEY = "independent junction fragments"
TAG = FRAGMENT_RULE
OLD_TAG = "independent junction fragments on an end in every colony"   # the both-ends rule before 2026-12-07
CAPPED = re.compile(r"^tier ([BC]) -> D(?:; )?")
FRAG_COL = "junction_fragments (best colony L/R)"


def fragment_reasons(loci, cons, reads_by):
    """{locus: (reason, support text)} for the loci no colony supports on both ends; loci without any
    read in reads_by are skipped (nothing to count from, e.g. a bundle that carries only part of a run)"""
    out = {}
    for loc in loci:
        if loc not in reads_by:
            continue
        sup = junction_support(reads_by[loc], cons, loc)
        best = best_support(sup)
        txt = f"{best[0]}: L{best[1][0]}/R{best[1][1]}" if best else ""
        if not best or not fragments_ok(*best[1]):
            out[loc] = (TAG + (f" (best {txt})" if txt else " (no junction reads)"), txt)
    return out


def retier(tier, note, reason):
    """(tier, note, what: '' / 'capped' / 'noted') for one somatic row"""
    note = str(note or "")
    if not reason or tier == "A" or TAG in note:
        return tier, note or None, ""
    m = CAPPED.match(note)
    orig = m.group(1) if m else tier
    body = note[m.end():] if m else note
    i = body.find("flag: ")
    caps, flags = (body, "") if i < 0 else (body[:i].rstrip("; "), body[i:])
    caps = "; ".join(x for x in (caps, reason) if x)
    head = f"tier {orig} -> D" if orig in ("B", "C") else ""
    return "D", "; ".join(x for x in (head, caps, flags) if x), ("noted" if tier == "D" else "capped")


def source_files(src, tmp):
    """(combined, reads, xlsx or None) of a run directory or a review zip (members extracted to tmp)"""
    if os.path.isdir(src):
        c, r, x = (glob.glob(os.path.join(src, "*" + s)) for s in
                   (".combined.txt.gz", ".insertions.reads.fa.gz", ".somatic.xlsx"))
        return (c[0] if len(c) == 1 else None, r[0] if len(r) == 1 else None, x[0] if len(x) == 1 else None)
    if zipfile.is_zipfile(src):
        got = {}
        with zipfile.ZipFile(src) as z:
            for n in z.namelist():
                for key, suf in (("c", ".combined.txt.gz"), ("r", ".insertions.reads.fa.gz")):
                    if n.endswith(suf) and "/." not in n:
                        p = os.path.join(tmp, os.path.basename(n))
                        with open(p, "wb") as fh:
                            fh.write(z.read(n))
                        got[key] = p
        return got.get("c"), got.get("r"), None
    return None, None, None


def patch_doc(con, reasons):
    """loci.tier / tier_note / somatic_json <- the cap; returns {what: n}"""
    n = {}
    for id_, tier, note, sj in con.execute("select id, tier, tier_note, somatic_json from loci").fetchall():
        t, tn, what = retier(tier, note, reasons.get(id_, ("", ""))[0])
        if not what:
            continue
        n[what] = n.get(what, 0) + 1
        j = json.loads(sj) if sj else None
        if j is not None and "tier" in j:
            j["tier"], j["tier_note"] = t, tn
            if FRAG_COL in j and reasons[id_][1]:
                j[FRAG_COL] = reasons[id_][1]
            sj = json.dumps(j, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
        con.execute("update loci set tier=?, tier_note=?, somatic_json=? where id=?", (t, tn, sj, id_))
    return n


def patch_xlsx(xlsx, reasons):
    """the same cap on the somatic sheet (re-sorted as somatic_table.py sorts); returns rows changed"""
    import openpyxl
    wb = openpyxl.load_workbook(xlsx, read_only=False, data_only=True)
    sheets = []
    for ws in wb.worksheets:
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
        widths = [ws.column_dimensions[openpyxl.utils.get_column_letter(i + 1)].width or 10
                  for i in range(max((len(r) for r in rows), default=0))]
        sheets.append([ws.title, rows, widths, ws.title != "README"])
    by = {s[0]: s for s in sheets}
    som = by["somatic"][1]
    H = {h: i for i, h in enumerate(som[0])}
    n = 0
    for r in som[1:]:
        loc = str(r[H["locus"]])
        tier, note, what = retier(r[H["tier"]], r[H["tier_note"]], reasons.get(loc, ("", ""))[0])
        if what:
            n += 1
            r[H["tier"]], r[H["tier_note"]] = tier, note
            if FRAG_COL in H and reasons[loc][1]:
                r[H[FRAG_COL]] = reasons[loc][1]
    if not n:
        return 0
    rank = {"A": 0, "B": 1, "C": 2, "D": 3}
    ts = H.get("tprt_score")
    som[1:] = sorted(som[1:], key=lambda r: (rank.get(r[H["tier"]], 9), bool(r[H["tier_note"]]),
                                             -fnum(r[H["n_carriers"]], 0),
                                             -(fnum(r[ts], 0) if ts is not None else 0), str(r[H["locus"]])))
    if "README" in by:
        by["README"][1] = [r for r in by["README"][1] if not (r and r[0] == README_KEY)] + [[
            README_KEY, "applied afterwards by cluster/apply_junction_fragments.py: tier D when " + FRAGMENT_RULE
                        + "; fragments that share a molecule end are one, fragments of an end must agree on 12 "
                        "clip bases outside low complexity (a poly-A-only end is one), a discordant pair never counts"]]
    if not os.path.exists(xlsx + ".pre-junction-fragments"):
        shutil.copy2(xlsx, xlsx + ".pre-junction-fragments")
    write_xlsx(xlsx + ".tmp", [tuple(s) for s in sheets])
    os.replace(xlsx + ".tmp", xlsx)
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--doc", action="append", default=[], help="repeatable")
    ap.add_argument("--docs", help="every .peartree below this directory (folders named backup* are skipped)")
    ap.add_argument("--backup-dir", help="copy each document here before it is changed")
    ap.add_argument("--no-xlsx", action="store_true", help="leave <P>.somatic.xlsx alone, change only the document")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    docs = list(a.doc)
    if a.docs:
        root = os.path.expanduser(a.docs)
        docs += sorted(p for p in glob.glob(os.path.join(root, "**", "*.peartree"), recursive=True)
                       if not any(d.startswith("backup") for d in os.path.relpath(p, root).split(os.sep)[:-1]))
    if not docs:
        ap.error("give --doc or --docs")
    total = {}
    for doc in docs:
        name = os.path.basename(doc)
        con = sqlite3.connect(doc)
        src = (con.execute("select value from meta where key='source_dir'").fetchone() or [""])[0]
        with tempfile.TemporaryDirectory() as tmp:
            comb, reads, xlsx = source_files(src, tmp)
            if not (comb and reads):
                print(f"{name}: no combined / reads file in {src!r} -- skipped")
                con.close()
                continue
            loci = {r[0] for r in con.execute("select id from loci where coalesce(tier, '') != 'A'")}
            reasons = fragment_reasons(loci, read_consensus(comb, loci), read_reads(reads, loci))
        if a.dry_run:
            n = {}
            for id_, tier, note in con.execute("select id, tier, tier_note from loci"):
                what = retier(tier, note, reasons.get(id_, ("", ""))[0])[2]
                if what:
                    n[what] = n.get(what, 0) + 1
        else:
            if a.backup_dir and reasons:
                os.makedirs(a.backup_dir, exist_ok=True)
                shutil.copy2(doc, os.path.join(a.backup_dir, name))
            reviews = con.execute("select * from reviews order by locus").fetchall()
            n = patch_doc(con, reasons)
            if xlsx and not a.no_xlsx and patch_xlsx(xlsx, reasons):
                row = con.execute("select value from meta where key='source_stamp'").fetchone()
                st = json.loads(row[0]) if row else {}
                s = os.stat(xlsx)
                st["somatic_xlsx"] = [s.st_size, int(s.st_mtime)]
                con.execute("update meta set value=? where key='source_stamp'",
                            (json.dumps(st, sort_keys=True, separators=(",", ":")),))
            assert con.execute("select * from reviews order by locus").fetchall() == reviews
            con.commit()
        tiers = dict(con.execute("select coalesce(tier, '-'), count(*) from loci group by 1"))
        con.close()
        for k, v in n.items():
            total[k] = total.get(k, 0) + v
        print(f"{name}: {len(reasons)} of {len(loci)} calls fail the junction-fragment rule; "
              f"{n.get('capped', 0)} B/C -> D, {n.get('noted', 0)} tier-D notes; "
              + ("[dry run]" if a.dry_run else "now " + " ".join(f"{t}={tiers.get(t, 0)}" for t in "ABCD")))
    print(f"total over {len(docs)} documents: " + (", ".join(f"{v} {k}" for k, v in sorted(total.items())) or "nothing to change")
          + ("  [dry run]" if a.dry_run else ""))


if __name__ == "__main__":
    main()
