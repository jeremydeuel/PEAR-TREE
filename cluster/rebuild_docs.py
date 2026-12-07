#!/usr/bin/env python3
"""Rebuild every .peartree review document from its farm run with the current rules and the current app code,
carrying the reviews over.

The farm's <P>.somatic.xlsx was written by an older somatic_table; the per-colony genotype files and the tree_fit
output it was built from are not on the Mac, so the table cannot be recomputed here. Instead the rows refilter.py
already re-judged (somatic_table.judge(), the pipeline's own rules) are taken from the filtered document:

  1. <filtered>/<group>/<P>.peartree (cluster/refilter.py output): the kept loci, their new tier / tier_note and the
     full somatic row (somatic_json), in the refiltered order
  2. a staged copy of the run (a review zip with its somatic.xlsx replaced, or a folder of symlinks to the run
     directory plus the new somatic.xlsx) -> `ptreview import` (the app built from this checkout) -> a fresh document
  3. meta source_dir / tree_file point back to the real run (not the staging copy); the reviews of every kept locus
     are copied from the current document (all of them: those of removed loci stay dormant); reviewed loci the
     rules removed are listed in <out>/<group>/<P>.rebuild.tsv

ptreview must be built from the app code the documents should carry: 2026-12-07 that was main plus the uncommitted
work in the PEAR_TREE-macapp checkout (GRCh38 balanced breakpoints in hs1 space, recolouring, ...); a build from
main alone gives documents without GRCh38 discovery-genome windows. Compare a rebuilt document's `ptreview dump
evidence` with the current one before rebuilding everything.

usage:
  python cluster/rebuild_docs.py --docs /Users/jeremy/Documents/peartree_documents \
      --filtered /Users/jeremy/Documents/peartree_documents_filtered \
      --out /Users/jeremy/Documents/peartree_documents_rebuilt \
      --ptreview /Users/jeremy/Documents/PEAR_TREE-active/macapp/.build/release/ptreview [--only PD49226] [--threads 8]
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
import tempfile
import time
import zipfile
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import somatic_table as st  # noqa: E402

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
REVIEW_COLS = ["locus", "verdict", "note", "updated", "ann_class", "ann_note", "ann_updated", "verdict2", "note2", "updated2"]


def xlsx_header(data):
    """header row of sheet 'somatic' of an xlsx (bytes), or [] """
    try:
        z = zipfile.ZipFile(__import__("io").BytesIO(data))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid = next(s.get(f"{{{NS['r']}}}id") for s in wb.iter(f"{{{NS['m']}}}sheet") if s.get("name") == "somatic")
        target = next(r.get("Target") for r in rels if r.get("Id") == rid)
        sh = ET.fromstring(z.read("xl/" + target.lstrip("/").removeprefix("xl/")))
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(f"{{{NS['m']}}}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
        row = next(sh.iter(f"{{{NS['m']}}}row"))
        out = {}
        for c in row.iter(f"{{{NS['m']}}}c"):
            col = re.match(r"[A-Z]+", c.get("r")).group(0)
            idx = 0
            for ch in col:
                idx = idx * 26 + ord(ch) - 64
            if c.get("t") == "inlineStr":
                v = "".join(t.text or "" for t in c.iter(f"{{{NS['m']}}}t"))
            else:
                v = c.findtext("m:v", default="", namespaces=NS)
                if c.get("t") == "s":
                    v = shared[int(v)]
            out[idx - 1] = v
        return [out.get(i, "") for i in range(max(out) + 1)] if out else []
    except Exception:
        return []


def find_xlsx(src, P):
    """(bytes of the run's <P>.somatic.xlsx, member name in the zip or path)"""
    if os.path.isdir(src):
        p = os.path.join(src, f"{P}.somatic.xlsx")
        return (open(p, "rb").read(), p) if os.path.exists(p) else (b"", "")
    with zipfile.ZipFile(src) as z:
        for n in z.namelist():
            if n.endswith(f"{P}.somatic.xlsx"):
                return z.read(n), n
    return b"", ""


def stage(src, P, xlsx_bytes, member, tmp):
    """a copy of the run whose somatic.xlsx is the rebuilt one -> path to give ptreview import"""
    if os.path.isdir(src):
        d = os.path.join(tmp, P)
        os.makedirs(d)
        for f in os.listdir(src):
            if f.startswith(".") or ".somatic.xlsx" in f or f.endswith(".reviews.sqlite"):
                continue
            os.symlink(os.path.join(src, f), os.path.join(d, f))
        with open(os.path.join(d, f"{P}.somatic.xlsx"), "wb") as fh:
            fh.write(xlsx_bytes)
        return d
    out = os.path.join(tmp, os.path.basename(src))
    with zipfile.ZipFile(src) as zi, zipfile.ZipFile(out, "w", zipfile.ZIP_STORED) as zo:
        for info in zi.infolist():
            if info.filename == member:
                zo.writestr(info.filename, xlsx_bytes)
            else:
                with zi.open(info) as fi, zo.open(zipfile.ZipInfo(info.filename, info.date_time), "w") as fo:
                    shutil.copyfileobj(fi, fo, 1 << 20)
    return out


def rebuild_one(old_doc, filt_doc, out_doc, ptreview, rte_lib, threads, log):
    P = os.path.basename(old_doc)[:-len(".peartree")]
    o = sqlite3.connect(f"file:{old_doc}?mode=ro", uri=True)
    meta = dict(o.execute("select key, value from meta"))
    # every review of the current document, also those of loci no longer listed (the app keeps them dormant, so a
    # locus that comes back gets its review back)
    reviews = o.execute(f"select {', '.join(REVIEW_COLS)} from reviews").fetchall()
    old_ids = {r[0] for r in o.execute("select id from loci")}
    o.close()
    src, tree = meta.get("source_dir", ""), meta.get("tree_file", "")
    patient = meta.get("patient") or P
    f = sqlite3.connect(f"file:{filt_doc}?mode=ro", uri=True)
    kept = [(i, t, n, json.loads(sj) if sj else None)
            for i, t, n, sj in f.execute("select id, tier, tier_note, somatic_json from loci order by ord, id")]
    f.close()
    no_row = [i for i, _, _, r in kept if r is None]
    if no_row:
        log(f"{P}: {len(no_row)} kept loci have no somatic row -- skipped")
        return None
    xb, member = find_xlsx(src, patient)
    if not xb:
        log(f"{P}: no {patient}.somatic.xlsx in {src} -- skipped")
        return None
    header = xlsx_header(xb)
    keys = list(dict.fromkeys(k for _, _, _, r in kept for k in r))
    header = [h for h in header if h] + [k for k in keys if k not in header]
    rows = []
    for i, t, n, r in kept:
        r = dict(r)
        r["tier"], r["tier_note"] = t, n
        rows.append([r.get(h) for h in header])
    readme = [["rebuilt", "cluster/rebuild_docs.py: the rows of the refiltered document "
               f"{filt_doc} (somatic_table.judge() at {git_sha()}); the farm table was {src}"]]
    with tempfile.TemporaryDirectory(prefix=f"rebuild_{patient}_") as tmp:
        xp = os.path.join(tmp, "somatic.xlsx")
        st.write_xlsx(xp, [("README", readme, [26, 120], False), ("somatic", [header] + rows, None, True)])
        staged = stage(src, patient, open(xp, "rb").read(), member, tmp)
        os.makedirs(os.path.dirname(out_doc), exist_ok=True)
        part = out_doc + ".part"
        if os.path.exists(part):
            os.remove(part)
        cmd = [ptreview, "import", staged, part, "--no-legacy-reviews", "--threads", str(threads), "--rte-library", rte_lib]
        if os.path.isdir(src) and tree and "#" not in tree and os.path.exists(tree):
            cmd += ["--tree", tree]
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0 or not os.path.exists(part):
            log(f"{P}: ptreview import failed ({p.returncode}): {p.stderr.strip()[-600:]}")
            return None
        secs = time.time() - t0
        d = sqlite3.connect(part)
        # point the document at the real run, not the staging copy
        for k, v in d.execute("select key, value from meta").fetchall():
            if isinstance(v, str) and staged in v:
                d.execute("update meta set value=? where key=?", (v.replace(staged, src), k))
        new_ids = {r[0] for r in d.execute("select id from loci")}
        new_tiers = dict(d.execute("select id, tier from loci"))
        d.execute("delete from reviews")
        d.executemany(f"insert into reviews ({', '.join(REVIEW_COLS)}) values ({', '.join('?' * len(REVIEW_COLS))})",
                      reviews)
        summary = {"rebuild_commit": git_sha(), "source_doc": old_doc, "filtered_doc": filt_doc,
                   "loci": len(new_ids), "reviews_carried": sum(1 for r in reviews if r[0] in new_ids)}
        d.execute("insert or replace into meta(key, value) values ('rebuild', ?)", (json.dumps(summary, sort_keys=True),))
        d.commit()
        d.close()
        os.replace(part, out_doc)
    # consistency: same loci and tiers as the filtered document
    want = {i: t for i, t, _, _ in kept}
    miss, extra = sorted(set(want) - new_ids), sorted(new_ids - set(want))
    tier_diff = sorted(i for i in want.keys() & new_ids if (want[i] or "") != (new_tiers.get(i) or ""))
    # reviewed loci of the current document that the current rules removed (their reviews stay in the document)
    lost = [r for r in reviews if (r[1] or r[7]) and r[0] in old_ids and r[0] not in new_ids]
    with open(out_doc[:-len(".peartree")] + ".rebuild.tsv", "w") as fh:
        fh.write("locus\tstatus\tverdict\tverdict2\tnote\n")
        for r in lost:
            fh.write(f"{r[0]}\tremoved by the rules (review kept, dormant)\t{r[1]}\t{r[7]}\t{(r[2] or '').replace(chr(9), ' ')}\n")
        for i in miss:
            fh.write(f"{i}\tMISSING from the rebuilt document\t\t\t\n")
        for i in extra:
            fh.write(f"{i}\tEXTRA in the rebuilt document\t\t\t\n")
        for i in tier_diff:
            fh.write(f"{i}\ttier {want[i]} -> {new_tiers.get(i)}\t\t\t\n")
    log(f"{P}: {len(new_ids)} loci, {summary['reviews_carried']} reviews carried, {len(lost)} reviewed loci removed, "
        f"{len(miss)} missing, {len(extra)} extra, {len(tier_diff)} tier diffs; import {secs:.0f} s")
    return {"loci": len(new_ids), "reviews": summary["reviews_carried"], "lost": len(lost),
            "missing": len(miss), "extra": len(extra), "tier_diff": len(tier_diff)}


def git_sha():
    try:
        return subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "?"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs", required=True, help="the current documents (folders starting with . or backup are skipped)")
    ap.add_argument("--filtered", required=True, help="refilter.py --out of the same documents")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ptreview", required=True)
    ap.add_argument("--rte-library", default=os.path.join(HERE, "..", "resources", "rte_library"))
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--only", action="append", default=[], help="document name without .peartree (repeatable)")
    a = ap.parse_args()
    docs = []
    for p in sorted(glob.glob(os.path.join(a.docs, "**", "*.peartree"), recursive=True)):
        rel = os.path.relpath(p, a.docs)
        if any(part.startswith((".", "backup")) for part in rel.split(os.sep)[:-1]):
            continue
        if a.only and os.path.basename(p)[:-len(".peartree")] not in a.only:
            continue
        docs.append(rel)
    tot, failed = {}, []
    for rel in docs:
        filt = os.path.join(a.filtered, rel)
        if not os.path.exists(filt):
            print(f"{rel}: no filtered copy -- skipped", flush=True)
            failed.append(rel)
            continue
        r = rebuild_one(os.path.join(a.docs, rel), filt, os.path.join(a.out, rel), a.ptreview,
                        os.path.abspath(a.rte_library), a.threads, lambda m: print(m, flush=True))
        if r is None:
            failed.append(rel)
            continue
        for k, v in r.items():
            tot[k] = tot.get(k, 0) + v
    print(f"total: {len(docs) - len(failed)} rebuilt, {len(failed)} failed "
          + ", ".join(f"{v} {k}" for k, v in sorted(tot.items())) + (f"; failed: {', '.join(failed)}" if failed else ""))


if __name__ == "__main__":
    main()
