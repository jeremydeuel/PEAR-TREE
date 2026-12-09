#!/usr/bin/env python3
"""Re-apply the CURRENT somatic rules to finished runs and write filtered .peartree review documents.

The rules only ever got stricter, so a run done with older farm code needs no rerun: every call it kept is
judged again with cluster/somatic_table.judge() -- the same function the farm `report` step runs -- on the
run's own published files, and

  * a call that now fails a hard rule (fragments, short clips, fold-back, local rearrangement, unrelated
    partners, copy-number mask, matched normal, site gap) is REMOVED from the filtered document,
  * a call that is now capped (local origin, poly-A tract, short clip, low allele fraction, local breakpoint
    cluster, ...) becomes tier D with the reason in tier_note,
  * everything else keeps its row; the order is re-sorted as somatic_table.py sorts.

The source document is never modified: the filtered copy goes to --out (same sub-folders), together with
<doc>.refilter.tsv listing every change (locus, old tier, new tier, removed?, reason, review verdict), so a
removed call a reviewer had already judged is not lost silently. Reviews, blobs, re-classifications of the
kept calls are copied unchanged.

Never looser than before: a call the old table had capped at tier D that would now be B / C (a rule that
could not be evaluated here -- e.g. no reads for the locus, or a reference-bias table missing from a zip --
or a counting bug fixed since) keeps the old tier and note, and is listed with `kept stricter`.
--allow-relax takes the new verdict instead; --relax-fragments does so only where the row's ONLY cap is the
junction-fragment rule, which did loosen (2026-12-09: a lone fragment on one end passes beside >= 3 on the
other), so the rest of the "kept stricter" rows -- caps this script cannot re-evaluate here -- stay at tier D.

Inputs per document (meta.source_dir, a run directory or a <U>.review.zip): <P>.combined.txt.gz,
<P>.insertions.evidence.tsv.gz, <P>.insertions.reads.fa.gz, <P>.annotated.csv.gz, <P>.joint.refbias.tsv
(optional); the genome of meta.assembly (--genome-grch37 / --genome-grch38); the patient's
copy_number.tsv beside meta.tree_file (optional).

  python cluster/refilter.py --docs /Users/jeremy/Documents/peartree_documents \\
      --out /Users/jeremy/Documents/peartree_documents_filtered [--dry-run] [--allow-relax]
  python cluster/refilter.py --doc "/Users/jeremy/Documents/peartree_documents/HSC not healthy/PD49226.peartree" \\
      --out /Users/jeremy/Documents/peartree_documents_filtered

Needs py2bit for a .2bit genome (the review-app venv has it). Stdlib otherwise.
"""
import argparse
import collections
import glob
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
import somatic_table as st  # noqa: E402

GENOMES = {"GRCh37": "/Users/jeremy/Documents/insertion_review_refs/hg19.2bit",
           "GRCh38": "/Users/jeremy/rnaseq_bench/references/GRCh38.fa"}
SUFFIXES = {"combined": ".combined.txt.gz", "evidence": ".insertions.evidence.tsv.gz",
            "reads": ".insertions.reads.fa.gz", "annotated": ".annotated.csv.gz", "refbias": ".joint.refbias.tsv"}
RANK = {"A": 0, "B": 1, "C": 2, "D": 3}


def source_files(src, tmp):
    """{kind: path} of a run directory or a review zip (zip members extracted to tmp)"""
    out = {}
    if os.path.isdir(src):
        for k, suf in SUFFIXES.items():
            hits = [p for p in glob.glob(os.path.join(src, "*" + suf)) if not os.path.basename(p).startswith(".")]
            if len(hits) == 1:
                out[k] = hits[0]
    elif os.path.isfile(src) and zipfile.is_zipfile(src):
        with zipfile.ZipFile(src) as z:
            for n in z.namelist():
                if "/." in n or n.startswith("."):
                    continue
                for k, suf in SUFFIXES.items():
                    if n.endswith(suf) and k not in out:
                        p = os.path.join(tmp, os.path.basename(n))
                        with open(p, "wb") as fh:
                            fh.write(z.read(n))
                        out[k] = p
    return out


_GENOMES = {}


class _Faidx:
    """an indexed FASTA through pysam (no 3 GB load), chr-prefix tolerant like tools/rte/genome"""

    def __init__(self, path):
        import pysam
        self.fa = pysam.FastaFile(path)
        self.names = set(self.fa.references)

    def _resolve(self, c):
        if c in self.names:
            return c
        a = c[3:] if c.startswith("chr") else "chr" + c
        return a if a in self.names else None

    def length(self, c):
        r = self._resolve(c)
        return self.fa.get_reference_length(r) if r else 0

    def fetch(self, c, start, end):
        r = self._resolve(c)
        if not r:
            return ""
        n = self.fa.get_reference_length(r)
        return self.fa.fetch(r, max(0, start), min(n, end)).upper()


def load_genome(path):
    """one genome object per path for the whole run"""
    if path not in _GENOMES:
        if not path.endswith(".2bit") and os.path.exists(path + ".fai"):
            try:
                _GENOMES[path] = _Faidx(path)
            except ImportError:
                pass
        if path not in _GENOMES:
            from tools.rte.genome import open_genome
            _GENOMES[path] = open_genome(path)
    return _GENOMES[path]


def blank(x):
    return "" if x in (None, ".", "NA", "nan", "(not annotated)") else x


def facts_from_row(row, ann):
    """the judge() facts of one somatic-table row (doc somatic_json) + its annotate_v2 row"""
    carriers = [c for c in str(row.get("carriers") or "").split(",") if c]
    pool_alt = pool_ref = 0
    for part in str(row.get("carrier_reads (alt/ref/uninf)") or "").split("; "):
        m = re.search(r":(\d+)/(\d+)/", part)
        if m:
            pool_alt += int(m.group(1))
            pool_ref += int(m.group(2))
    known = str(row.get("known")).lower() in ("true", "yes", "1")
    tv2 = [c for c in str(row.get("treefit_v2_carriers") or "").split(",") if c]
    tvl = [c for c in str(row.get("treefit_legacy_carriers") or "").split(",") if c]
    normal = row.get("normal_reads (alt/ref, P carrier)") or ""
    return {"loc": row["locus"], "known": known, "jc": row.get("joint_class") or "NA", "carriers": carriers,
            "min_p": st.fnum(row.get("min_P_carrier")), "nc_n": int(st.fnum(row.get("n_noncarriers_with_alt"), 0)),
            "f2_label": blank(row.get("treefit_v2_label")) or "", "kind": blank(row.get("kind")) or "",
            "ecls": blank(ann.get("class", blank(row.get("element_class")) or "")) or "",
            "tcall": blank(ann.get("tprt_call", blank(row.get("tprt_call")) or "")) or "",
            "polya_len": ann.get("polya_len", row.get("polya_len")),
            "left_polyA": ann.get("left_polyA", row.get("left_polyA")),
            "right_polyA": ann.get("right_polyA", row.get("right_polyA")),
            "pool_alt": pool_alt, "pool_ref": pool_ref, "partner_conflict": ann.get("partner_conflict", ""),
            "cn_carriers": carriers or tvl or tv2,
            "normal_carried": "; ".join(p for p in str(normal).split("; ") if " P=" in p
                                        and st.fnum(p.split(" P=")[1].split(",")[0], 0) >= st.P_CARRIER)
                              if row.get("germline_status") == "germline" else ""}


def caps_of(note):
    """the cap parts of a tier_note (no 'tier X -> D' head, no flags)"""
    note = re.sub(r"^tier [BC] -> D(; )?", "", str(note or ""))
    i = note.find("flag: ")
    return note if i < 0 else note[:i].rstrip("; ")


# every wording the junction-fragment rule has been written with (somatic_table.FRAGMENT_RULE changes
# when the rule does): `--relax-fragments` lifts a cap made of these and nothing else.
FRAGMENT_TAGS = (st.FRAGMENT_RULE,
                 "no colony with >= 2 agreeing independent junction fragments on both ends",
                 "independent junction fragments on an end in every colony")


def only_fragment_caps(note):
    """the row is capped by the junction-fragment rule ALONE -- so a loosened fragment rule (k = 3,
    2026-12-09) may give the row its tier back, while a cap this script could not re-evaluate here
    (no refbias in a zip, no genome) keeps the row at tier D"""
    caps = [x for x in caps_of(note).split("; ") if x]
    return bool(caps) and all(x.startswith(FRAGMENT_TAGS) for x in caps)


def git_sha():
    try:
        return subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "?"


def refilter_doc(doc, out_doc, genomes, allow_relax, dry_run, keep_reviewed, bp_cluster=True, log=print,
                 relax_fragments=False):
    con = sqlite3.connect(f"file:{doc}?mode=ro", uri=True)
    meta = dict(con.execute("select key, value from meta"))
    P, asm, src = meta.get("patient", ""), meta.get("assembly", ""), meta.get("source_dir", "")
    rows = {}
    for id_, tier, note, sj in con.execute("select id, tier, tier_note, somatic_json from loci"):
        rows[id_] = (tier, note, json.loads(sj) if sj else None)
    verdicts = {r[0]: (r[1] or "", r[2] or "") for r in con.execute("select locus, verdict, verdict2 from reviews")}
    con.close()
    with tempfile.TemporaryDirectory() as tmp:
        files = source_files(src, tmp)
        missing = [k for k in ("combined", "evidence", "reads", "annotated") if k not in files]
        if missing:
            log(f"{os.path.basename(doc)}: source {src!r} lacks {', '.join(missing)} -- skipped")
            return None
        loci = set(rows)
        cons = st.read_consensus(files["combined"], loci)
        evid = st.read_evidence(files["evidence"], loci)
        reads_by = st.read_reads(files["reads"], loci)
        ann = {r["locus"]: r for r in st.read_tsv(files["annotated"]) if r.get("locus") in loci}
        bias = st.refbias_b(st.read_tsv(files.get("refbias")))
    gpath = genomes.get(asm)
    if not gpath or not os.path.exists(gpath):
        log(f"{os.path.basename(doc)}: no local genome for assembly {asm!r} -- skipped")
        return None
    genome = load_genome(gpath)
    colonies = json.loads(meta.get("colonies_json") or "[]")
    cn_events = []
    tree = meta.get("tree_file", "")
    cn_path = os.path.join(os.path.dirname(tree), "copy_number.tsv") if tree and "#" not in tree else ""
    if not cn_path:   # a tree read from a zip: look for the patient folder in the repo
        hits = glob.glob(os.path.join(HERE, "..", "patients", "*", P, "copy_number.tsv"))
        cn_path = hits[0] if hits else ""
    if cn_path and os.path.exists(cn_path) and st.read_tsv(cn_path):
        tree_path = tree if tree and "#" not in tree and os.path.exists(tree) else ""
        if tree_path:
            cen = st.read_centromeres(os.path.join(HERE, "..", "resources", "centromeres.tsv"), asm)
            cn_events = st.read_copy_number(cn_path, tree_path, colonies, cen)
    ctx = st.RuleContext(cons=cons, evid=evid, reads_by=reads_by, has_insertions=True, genome=genome,
                         rte_lib=st.rte_index(os.path.join(HERE, "..", "resources", "rte_library")), bias=bias,
                         cn_events=cn_events, colonies=colonies, breakpoint_cluster=bp_cluster)

    changes, new = [], {}
    n = collections.Counter()
    for loc, (tier, note, row) in rows.items():
        note = note or ""
        if row is None:
            n["no row"] += 1
            new[loc] = (tier, note, False)
            continue
        f = facts_from_row(row, ann.get(loc, {}))
        if loc not in reads_by:
            # nothing to count / place from (a bundle that misses the locus): judge without the read-based
            # rules rather than exclude it for "no junction reads"
            ctx.has_insertions = False
        t2, notes, viol, support = st.judge(f, ctx)
        ctx.has_insertions = True
        if loc not in reads_by:
            n["no reads"] += 1
        note2 = "; ".join(notes)
        v = verdicts.get(loc, ("", ""))
        if viol and not f["known"]:
            if keep_reviewed and (v[0] or v[1]):
                reason = "excluded by: " + "; ".join(viol)
                head = f"tier {tier} -> D; " if tier in ("B", "C") else ""
                new[loc] = ("D" if tier != "A" else tier, head + reason + ("; " + caps_of(note) if caps_of(note) else ""), False)
                changes.append((loc, tier, new[loc][0], "kept (reviewed)", "; ".join(viol), *v))
                n["excluded, kept (reviewed)"] += 1
            else:
                new[loc] = (None, None, True)
                changes.append((loc, tier, "", "removed", "; ".join(viol), *v))
                n["removed"] += 1
            continue
        if (RANK.get(t2, 9) < RANK.get(tier, 9) and tier == "D" and not allow_relax
                and not (relax_fragments and only_fragment_caps(note))):
            new[loc] = (tier, note, False)
            if caps_of(note):
                changes.append((loc, tier, tier, "kept stricter", f"new rules give {t2}: {note2 or '-'}", *v))
                n["kept stricter"] += 1
            continue
        if (t2, note2) != (tier, note):
            what = "capped" if t2 == "D" and tier in ("B", "C") else ("relaxed" if RANK.get(t2, 9) < RANK.get(tier, 9) else "note")
            changes.append((loc, tier, t2, what, note2, *v))
            n[what] += 1
        new[loc] = (t2, note2, False)

    kept = {k: x for k, x in new.items() if not x[2]}

    def sort_key(loc):
        t, nt, _ = kept[loc]
        r = rows[loc][2] or {}
        return (RANK.get(t, 9), bool(nt), -st.fnum(r.get("n_carriers"), 0), -st.fnum(r.get("tprt_score"), 0), loc)

    order = {loc: i for i, loc in enumerate(sorted(kept, key=sort_key))}
    tiers = collections.Counter(x[0] for x in kept.values())
    summary = {"refilter_commit": git_sha(), "source_doc": doc, "loci_before": len(rows), "loci_after": len(kept),
               **{k: v for k, v in n.items()}}
    if not dry_run:
        os.makedirs(os.path.dirname(out_doc), exist_ok=True)
        if os.path.exists(out_doc):
            os.remove(out_doc)
        src_con = sqlite3.connect(f"file:{doc}?mode=ro", uri=True)
        dst = sqlite3.connect(out_doc)
        src_con.backup(dst)          # a consistent copy even if the app has the source open
        src_con.close()
        gone = [k for k, x in new.items() if x[2]]
        dst.executemany("delete from loci where id=?", [(k,) for k in gone])
        dst.executemany("delete from blobs where locus=?", [(k,) for k in gone])
        dst.executemany("delete from reviews where locus=?", [(k,) for k in gone])
        for loc, (t, nt, _) in kept.items():
            row = rows[loc][2]
            sj = None
            if row is not None:
                row = dict(row)
                row["tier"], row["tier_note"] = t, (nt or None)
                sj = json.dumps(row, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
            dst.execute("update loci set ord=?, tier=?, tier_note=?, somatic_json=coalesce(?, somatic_json) where id=?",
                        (order[loc], t, nt or None, sj, loc))
        dst.execute("insert or replace into meta(key, value) values ('refilter', ?)",
                    (json.dumps(summary, sort_keys=True, separators=(",", ":")),))
        dst.commit()
        dst.execute("vacuum")
        dst.close()
        with open(out_doc + ".refilter.tsv", "w") as fh:
            fh.write("locus\told_tier\tnew_tier\tchange\treason\tverdict\tverdict2\n")
            for c in sorted(changes, key=lambda c: (c[3], c[0])):
                fh.write("\t".join(str(x or "") for x in c) + "\n")
    log(f"{os.path.basename(doc)}: {len(rows)} -> {len(kept)} calls; "
        + ", ".join(f"{v} {k}" for k, v in sorted(n.items())) + "; now "
        + " ".join(f"{t}={tiers.get(t, 0)}" for t in "ABCD")
        + f"; removed with a verdict: {sum(1 for c in changes if c[3] == 'removed' and (c[5] or c[6]))}"
        + (" [dry run]" if dry_run else ""))
    return summary, changes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--doc", action="append", default=[], help="repeatable")
    ap.add_argument("--docs", help="every .peartree below this directory (folders named backup* are skipped)")
    ap.add_argument("--out", required=True, help="directory for the filtered documents (sub-folders kept)")
    ap.add_argument("--genome-grch37", default=GENOMES["GRCh37"])
    ap.add_argument("--genome-grch38", default=GENOMES["GRCh38"])
    ap.add_argument("--allow-relax", action="store_true", help="take the new verdict even where it is looser than the old cap")
    ap.add_argument("--relax-fragments", action="store_true",
                    help="as --allow-relax, but only for a row whose only cap is the junction-fragment rule "
                         "(it loosened on 2026-12-09: a lone fragment passes beside >= 3 on the other end)")
    ap.add_argument("--keep-reviewed", action="store_true",
                    help="cap (tier D) instead of removing an excluded call that has a review verdict")
    ap.add_argument("--no-breakpoint-cluster", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    docs = [(d, os.path.basename(d)) for d in a.doc]
    if a.docs:
        root = os.path.abspath(os.path.expanduser(a.docs))
        for p in sorted(glob.glob(os.path.join(root, "**", "*.peartree"), recursive=True)):
            rel = os.path.relpath(p, root)
            if not any(x.startswith("backup") for x in rel.split(os.sep)[:-1]):
                docs.append((p, rel))
    if not docs:
        ap.error("give --doc or --docs")
    out_root = os.path.abspath(os.path.expanduser(a.out))
    genomes = {"GRCh37": a.genome_grch37, "GRCh38": a.genome_grch38}
    total = collections.Counter()
    for doc, rel in docs:
        if os.path.abspath(doc).startswith(out_root + os.sep):
            continue
        res = refilter_doc(doc, os.path.join(out_root, rel), genomes, a.allow_relax, a.dry_run, a.keep_reviewed,
                           bp_cluster=not a.no_breakpoint_cluster, relax_fragments=a.relax_fragments)
        if res:
            for k, v in res[0].items():
                if isinstance(v, int):
                    total[k] += v
    print("total: " + ", ".join(f"{v} {k}" for k, v in sorted(total.items())))


if __name__ == "__main__":
    main()
