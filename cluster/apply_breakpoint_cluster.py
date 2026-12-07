#!/usr/bin/env python3
"""SUPERSEDED by cluster/refilter.py, which re-applies EVERY current rule (somatic_table.judge) to finished runs
and writes filtered .peartree copies; kept for the record of what was applied when.

Cap calls that sit in a LOCAL BREAKPOINT CLUSTER to tier D, in existing .peartree review documents and the
<P>.somatic.xlsx each was imported from.

The artefact (Pair28 1:174500422, 11:72881660, 3:21533929; mostly the Pair28 / Pair31 libraries): in the carrier
colony the call is one of several different chimeric junctions within a few kb -- fold-backs and short jumps
whose clips are reference sequence from next door -- not the two junctions of one insertion. On 2,233 reviewed
calls the rule below flags 254 of 1,244 FPs and 8 calls reviewed TP that turned out not to be insertions.

  rule   >= 2 extra split-read breakpoints (a read end clipped >= 20 bp, > 15 bp from the call's own junctions,
         within 100 kb on the same chromosome)
         AND  (a clip consensus maps 30 bp - 100 kb from the site  OR  >= 2 mates map 1 - 100 kb from the site)

The read placements are the review app's (hs1, stored in the document's `detail` blobs, read with
`ptreview dump locus`); the pipeline itself has no per-read local placements, so this cannot run in
somatic_table.py. A tier B/C row becomes D with `tier X -> D; local breakpoint cluster: ...`; a tier D row just
gains the reason; tier A is never touched; no row moves between sheets. The xlsx is patched first (original kept
as <xlsx>.pre-bp-cluster), then the document's ord / tier / tier_note / somatic_json are synced to it, so a
later re-import shows the same tiers. Reviews and blobs are not written. Idempotent.

  python cluster/apply_breakpoint_cluster.py --docs /Users/jeremy/Documents/peartree_documents [--dry-run]
  python cluster/apply_breakpoint_cluster.py --doc "/Users/jeremy/Documents/peartree_documents/HSC not healthy/Pair28_PD45804_PD45805.peartree"

Needs openpyxl and the app's ptreview (--ptreview).
"""
import argparse
import glob
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from somatic_table import fnum, write_xlsx  # noqa: E402

PTREVIEW = "/Users/jeremy/Documents/PEAR_TREE-macapp/macapp/build/PEAR-TREE Review.app/Contents/MacOS/ptreview"
README_KEY = "local breakpoint cluster"
TAG = "local breakpoint cluster: "
CAPPED = re.compile(r"^tier ([BC]) -> D(?:; )?")
BP_LOCAL = 100000       # "nearby"
BP_MIN_CLIP = 20        # a split read: this many bases clipped at an alignment end
BP_OFF_SITE = 15        # ... and that end this far from the call's own junctions
BP_MIN_EXTRA = 2        # extra breakpoints needed
BP_CLIP_NEAR = 30       # a clip consensus mapping further than this from the site is "local", not the site itself
BP_MATE_NEAR = 1000     # a mate further than this is a local mate, not the ordinary pair
BP_MIN_MATES = 2


def cluster_features(d):
    """(n extra breakpoints, n clips mapping locally, n mates mapping locally) from one `ptreview dump locus`
    record, or None when the site could not be lifted to hs1"""
    L = d.get("lift") or {}
    if not L.get("ok"):
        return None
    ctg = L["contig"]
    s0, s1 = sorted((L["start"], L["end"]))

    def dist(a):
        if not a or a.get("contig") != ctg or a.get("start") is None:
            return None
        return max(0, a["start"] - s1, s0 - a["end"])

    n_clip = 0
    for c in d.get("clips") or []:
        x = dist(c.get("genome_hit"))
        if x is not None and BP_CLIP_NEAR < x <= BP_LOCAL:
            n_clip += 1
    bps, n_mate = set(), 0
    for k in ("clip_mates", "discordant_pairs"):
        for m in d.get(k) or []:
            for w in ("anchor_map", "mate_map"):
                a = m.get(w) or {}
                x = dist(a)
                if x is None or x > BP_LOCAL:
                    continue
                if w == "mate_map" and x > BP_MATE_NEAR:
                    n_mate += 1
                ql = a.get("qlen") or 0
                plus = a.get("strand") == "+"
                ends = []                     # reference coordinate of each clipped read end
                if (a.get("q_start") or 0) >= BP_MIN_CLIP:
                    ends.append(a["start"] if plus else a["end"])
                if ql - (a.get("q_end") if a.get("q_end") is not None else ql) >= BP_MIN_CLIP:
                    ends.append(a["end"] if plus else a["start"])
                for p in ends:
                    if min(abs(p - s0), abs(p - s1)) > BP_OFF_SITE:
                        bps.add(p)
    n_bp, last = 0, None
    for p in sorted(bps):                     # breakpoints within 10 bp are one
        if last is None or p - last > 10:
            n_bp += 1
        last = p
    return n_bp, n_clip, n_mate


def cluster_cap(feat):
    """the tier_note reason, '' when the call is not in a local breakpoint cluster"""
    if not feat:
        return ""
    n_bp, n_clip, n_mate = feat
    if n_bp >= BP_MIN_EXTRA and (n_clip >= 1 or n_mate >= BP_MIN_MATES):
        return (f"{TAG}{n_bp} other split-read breakpoints within {BP_LOCAL // 1000} kb, "
                f"{n_clip} clip(s) and {n_mate} mate(s) map nearby")
    return ""


def retier(tier, note, reason):
    """(tier, note, what: '' / 'capped' / 'noted') for one somatic row given cluster_cap()'s reason"""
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


def patch_xlsx(xlsx, reasons, dry_run):
    """apply `reasons` {locus: reason} to the somatic sheet; returns ({what: n}, {locus: (row, tier, note)})"""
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
    n = {}
    for r in som[1:]:
        tier, note, what = retier(r[H["tier"]], r[H["tier_note"]], reasons.get(str(r[H["locus"]]), ""))
        if what:
            n[what] = n.get(what, 0) + 1
            r[H["tier"]], r[H["tier_note"]] = tier, note
    if n and not dry_run:
        rank = {"A": 0, "B": 1, "C": 2, "D": 3}
        ts = H.get("tprt_score")
        som[1:] = sorted(som[1:], key=lambda r: (rank.get(r[H["tier"]], 9), bool(r[H["tier_note"]]),
                                                 -fnum(r[H["n_carriers"]], 0),
                                                 -(fnum(r[ts], 0) if ts is not None else 0), str(r[H["locus"]])))
        if "README" in by:
            by["README"][1] = [r for r in by["README"][1] if not (r and r[0] == README_KEY)] + [[
                README_KEY, "applied afterwards by cluster/apply_breakpoint_cluster.py from the review document's read "
                            f"placements: tier D when the carrier reads show >= {BP_MIN_EXTRA} other split-read "
                            f"breakpoints within {BP_LOCAL // 1000} kb and a clip maps nearby (or >= {BP_MIN_MATES} "
                            "mates do) -- one of several local chimeric junctions, not an insertion"]]
        if not os.path.exists(xlsx + ".pre-bp-cluster"):
            shutil.copy2(xlsx, xlsx + ".pre-bp-cluster")
        write_xlsx(xlsx + ".tmp", [tuple(s) for s in sheets])
        os.replace(xlsx + ".tmp", xlsx)
    out = {}
    for i, r in enumerate(som[1:]):
        out.setdefault(str(r[H["locus"]]), (i, r[H["tier"]] or None, r[H["tier_note"]] or None))
    return n, out


def sync_doc(con, table):
    """loci.ord / tier / tier_note / somatic_json <- the xlsx rows; returns rows changed"""
    n = 0
    for id_, ord_, tier, note, sj in con.execute("select id, ord, tier, tier_note, somatic_json from loci").fetchall():
        if id_ not in table:
            continue
        i, t, tn = table[id_]
        if (ord_, tier, note) == (i, t, tn):
            continue
        j = json.loads(sj) if sj else None
        if j is not None and "tier" in j:
            j["tier"], j["tier_note"] = t, tn
            sj = json.dumps(j, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
        con.execute("update loci set ord=?, tier=?, tier_note=?, somatic_json=? where id=?", (i, t, tn, sj, id_))
        n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--doc", action="append", default=[], help="repeatable")
    ap.add_argument("--docs", help="every .peartree below this directory")
    ap.add_argument("--ptreview", default=PTREVIEW)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    docs = list(a.doc) + (sorted(glob.glob(os.path.join(os.path.expanduser(a.docs), "**", "*.peartree"), recursive=True))
                          if a.docs else [])
    if not docs:
        ap.error("give --doc or --docs")
    total = {}
    for doc in docs:
        con = sqlite3.connect(doc)
        src = (con.execute("select value from meta where key='source_dir'").fetchone() or [""])[0]
        xs = glob.glob(os.path.join(src, "*.somatic.xlsx"))
        if len(xs) != 1:
            print(f"{doc}: no single *.somatic.xlsx in {src!r} -- skipped")
            continue
        dump = json.loads(subprocess.run([a.ptreview, "dump", "locus", doc], check=True, capture_output=True).stdout)
        reasons = {k: cluster_cap(cluster_features(d)) for k, d in dump.items()}
        reasons = {k: v for k, v in reasons.items() if v}
        n, table = patch_xlsx(xs[0], reasons, a.dry_run)
        if not a.dry_run:
            reviews = con.execute("select * from reviews order by locus").fetchall()
            sync_doc(con, table)
            st = json.loads((con.execute("select value from meta where key='source_stamp'").fetchone() or ["{}"])[0])
            s = os.stat(xs[0])
            st["somatic_xlsx"] = [s.st_size, int(s.st_mtime)]
            con.execute("update meta set value=? where key='source_stamp'", (json.dumps(st, sort_keys=True, separators=(",", ":")),))
            assert con.execute("select * from reviews order by locus").fetchall() == reviews
            con.commit()
        tiers = dict(con.execute("select coalesce(tier, '-'), count(*) from loci group by 1"))
        con.close()
        for k, v in n.items():
            total[k] = total.get(k, 0) + v
        print(f"{os.path.basename(doc)}: {len(reasons)} of {len(dump)} calls in a local breakpoint cluster; "
              f"{n.get('capped', 0)} B/C -> D, {n.get('noted', 0)} tier-D notes; "
              + ("[dry run]" if a.dry_run else "now " + " ".join(f"{t}={tiers.get(t, 0)}" for t in "ABCD")))
    print(f"total over {len(docs)} documents: " + (", ".join(f"{v} {k}" for k, v in sorted(total.items())) or "nothing to change")
          + ("  [dry run]" if a.dry_run else ""))


if __name__ == "__main__":
    main()
