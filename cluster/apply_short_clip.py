#!/usr/bin/env python3
"""SUPERSEDED by cluster/refilter.py, which re-applies EVERY current rule (somatic_table.judge) to finished runs
and writes filtered .peartree copies; kept for the record of what was applied when.

Apply the short-clip cap and the low-allele-fraction exemption of cluster/somatic_table.py to EXISTING
<P>.somatic.xlsx files, in place.

Two tier changes on the `somatic` sheet, both exactly as somatic_table.py now makes them (the rules need
only columns the table already has -- no genome, no farm rerun):

  * short clip cap   somatic_table.short_clip_cap on the two clip lengths, the class, the carrier count and
                     the poly-A columns: a tier B/C row becomes D with `tier X -> D; short clip: ...`; a row
                     already capped just gains the reason
  * het exemption    an `allele fraction a/n below heterozygous (...)` cap on a row with both clips >= 50 bp
                     and >= 5 pooled alt reads (somatic_table.het_exempt) becomes a `flag:`; when it was the
                     ONLY cap the row gets its tier back (the X of `tier X -> D`)

No row moves between sheets, so nothing disappears from the review apps; tier A rows are never touched.
The `somatic` sheet is re-sorted the way somatic_table.py sorts it. Idempotent. The first change to a file
keeps the original beside it as <P>.somatic.xlsx.pre-short-clip.

  python cluster/apply_short_clip.py --xlsx ~/Documents/hsc_results/PD37580/PD37580.somatic.xlsx [--dry-run]
  python cluster/apply_short_clip.py --root ~/Documents/hsc_results [--dry-run]      # every */*.somatic.xlsx

Needs openpyxl (reading).
"""
import argparse
import glob
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from somatic_table import (CLIP_MAX_CARRIERS, CLIP_MIN_BP, CLIP_NONRTE_BP, CLIP_RTE_NOPOLYA_BP,  # noqa: E402
                           HET_EXEMPT_ALT, HET_EXEMPT_CLIP_BP, fnum, het_exempt, short_clip_cap, write_xlsx)

README_KEY = "short clip / het exemption"
HET = re.compile(r"(?<!flag: )allele fraction \d+/\d+ below heterozygous \([^)]*\)")
CAPPED = re.compile(r"^tier ([BC]) -> D(?:; )?")
NEED = ["tier", "tier_note", "locus", "n_carriers", "element_class", "left_polyA", "right_polyA",
        "carrier_reads (alt/ref/uninf)", "L_clip_consensus", "R_clip_consensus"]


def lower_bp(s):
    return sum(len(x) for x in re.findall("[a-z]+", str(s or "")))


def clip_lens(r, H):
    """as somatic_table.clip_len: combine's consensus, else the evidence table's clip_consensus"""
    out = []
    for side in ("L", "R"):
        n = lower_bp(r[H[f"{side}_clip_consensus"]])
        j = H.get(f"{side}_junction (REF upper | clip lower)")
        out.append(n or (lower_bp(r[j]) if j is not None else 0))
    return out


def retier(tier, note, ecls, ln, rn, n_carriers, polya, pool_alt):
    """(tier, note, what changed: '' / 'capped' / 'released' / 'noted') for one somatic row"""
    if tier == "A":
        return tier, note, ""
    note = str(note or "")
    m = CAPPED.match(note)
    orig = m.group(1) if m else tier            # the tier before any cap
    body = note[m.end():] if m else note
    i = body.find("flag: ")
    caps, flags = (body, "") if i < 0 else (body[:i].rstrip("; "), body[i:])
    changed = False
    h = HET.search(caps)
    if h and het_exempt(ln, rn, pool_alt):
        caps = "; ".join(x for x in (caps[:h.start()].strip("; "), caps[h.end():].strip("; ")) if x)
        flag = (f"flag: {h.group(0)}, not capped: both clips >= {HET_EXEMPT_CLIP_BP} bp "
                f"and >= {HET_EXEMPT_ALT} alt reads")
        flags = "; ".join(x for x in (flags, flag) if x)
        changed = True
    sc = short_clip_cap(ecls, ln, rn, n_carriers, polya)
    if sc and "short clip: " not in caps:
        caps = "; ".join(x for x in (caps, sc) if x)
        changed = True
    if not changed:
        return tier, note, ""
    new_tier = "D" if caps else orig
    head = f"tier {orig} -> D" if caps and orig in ("B", "C") else ""   # a row that was D before any cap just lists them
    what = "noted" if new_tier == tier else ("capped" if new_tier == "D" else "released")
    return new_tier, "; ".join(x for x in (head, caps, flags) if x), what


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", action="append", default=[], help="repeatable")
    ap.add_argument("--root", help="apply to every <root>/*/*.somatic.xlsx")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    files = list(a.xlsx) + (sorted(glob.glob(os.path.join(os.path.expanduser(a.root), "*", "*.somatic.xlsx"))) if a.root else [])
    if not files:
        ap.error("give --xlsx or --root")

    import openpyxl
    total = {}
    for xlsx in files:
        wb = openpyxl.load_workbook(xlsx, read_only=False, data_only=True)
        sheets = []
        for ws in wb.worksheets:
            rows = [list(r) for r in ws.iter_rows(values_only=True)]
            widths = [ws.column_dimensions[openpyxl.utils.get_column_letter(i + 1)].width or 10
                      for i in range(max((len(r) for r in rows), default=0))]
            sheets.append([ws.title, rows, widths, ws.title != "README"])
        by = {s[0]: s for s in sheets}
        som = by.get("somatic", [None, []])[1]
        H = {h: i for i, h in enumerate(som[0])} if som else {}
        missing = [c for c in NEED if c not in H]
        if missing:
            print(f"{xlsx}: no column {', '.join(missing)} -- skipped")
            continue
        n = {}
        for r in som[1:]:
            ln, rn = clip_lens(r, H)
            ecls = str(r[H["element_class"]] or "")
            pool = sum(int(x) for x in re.findall(r":(\d+)/\d+/\d+", str(r[H["carrier_reads (alt/ref/uninf)"]] or "")))
            tier, note, what = retier(r[H["tier"]], r[H["tier_note"]], "" if ecls == "(not annotated)" else ecls,
                                      ln, rn, int(fnum(r[H["n_carriers"]], 0)),
                                      r[H["left_polyA"]] == "Y" or r[H["right_polyA"]] == "Y", pool)
            if what:
                n[what] = n.get(what, 0) + 1
                r[H["tier"]], r[H["tier_note"]] = tier, note
        for k, v in n.items():
            total[k] = total.get(k, 0) + v
        tiers = {t: sum(1 for r in som[1:] if r[H["tier"]] == t) for t in "ABCD"}
        print(f"{xlsx}: {n.get('capped', 0)} B/C -> D (short clip), {n.get('released', 0)} D -> B/C (het exemption), "
              f"{n.get('noted', 0)} tier-D notes updated; now "
              + " ".join(f"{t}={v}" for t, v in tiers.items()) + ("  [dry run]" if a.dry_run else ""))
        if a.dry_run or not n:
            continue
        rank = {"A": 0, "B": 1, "C": 2, "D": 3}
        ts = H.get("tprt_score")
        som[1:] = sorted(som[1:], key=lambda r: (rank.get(r[H["tier"]], 9), bool(r[H["tier_note"]]),
                                                 -fnum(r[H["n_carriers"]], 0),
                                                 -(fnum(r[ts], 0) if ts is not None else 0), str(r[H["locus"]])))
        readme = [r for r in by["README"][1] if not (r and r[0] == README_KEY)] if "README" in by else None
        if readme is not None:
            readme.append([README_KEY, "applied afterwards by cluster/apply_short_clip.py: tier D when the shorter clip "
                                       f"is < {CLIP_MIN_BP} bp, or < {CLIP_NONRTE_BP} bp with no element class, or "
                                       f"< {CLIP_RTE_NOPOLYA_BP} bp for an RTE class without a poly-A (the last two with "
                                       f"<= {CLIP_MAX_CARRIERS} carriers); an allele fraction below heterozygous is only "
                                       f"flagged when both clips are >= {HET_EXEMPT_CLIP_BP} bp and the carriers pool "
                                       f">= {HET_EXEMPT_ALT} alt reads"])
            by["README"][1] = readme
        if not os.path.exists(xlsx + ".pre-short-clip"):
            shutil.copy2(xlsx, xlsx + ".pre-short-clip")
        write_xlsx(xlsx + ".tmp", [tuple(s) for s in sheets])
        os.replace(xlsx + ".tmp", xlsx)
    print(f"total over {len(files)} files: " + (", ".join(f"{v} {k}" for k, v in sorted(total.items())) or "nothing to change")
          + ("  [dry run]" if a.dry_run else ""))


if __name__ == "__main__":
    main()
