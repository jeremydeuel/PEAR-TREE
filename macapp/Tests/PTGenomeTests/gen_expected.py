"""Expected values for PTGenomeTests from the Python reference (read-only on the refs).
Run: /Users/jeremy/Documents/PEAR_TREE-review/venv/bin/python gen_expected.py"""
import json, random, sys, os, gzip
os.environ["IR_GENOME_MAP"] = "0"
sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
from insertion_review import genome as G, config, locus
import py2bit

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "expected")
rnd = random.Random(20261130)
g = G.Genome()

# ---- 2bit fetch
fetch = []
for path, name in ((str(config.DEFAULT.hs1_2bit), "hs1"), ("/Users/jeremy/Documents/insertion_review_refs/hg19.2bit", "hg19")):
    tb = py2bit.open(path)
    chroms = tb.chroms()
    names = list(chroms)
    n = 0
    cases = []
    for c in names[:25] if name == "hs1" else names[:25]:
        L = chroms[c]
        cases += [(c, 0, 50), (c, L - 50, L), (c, -20, 30), (c, L - 30, L + 40), (c, 0, 1), (c, L - 1, L), (c, L // 2, L // 2 + 1000)]
    for _ in range(260):
        c = rnd.choice(names[:25]); L = chroms[c]
        s = rnd.randrange(0, L); ln = rnd.choice([1, 2, 3, 4, 5, 17, 100, 400, 3000, 40000])
        cases.append((c, s, s + ln))
    # N-rich regions: scan chr starts (telomeres / centromere gaps)
    for c in names[:25]:
        L = chroms[c]
        for s in range(0, L, max(1, L // 7)):
            seq = tb.sequence(c, s, min(L, s + 20000)).upper()
            if "N" in seq:
                cases.append((c, max(0, s + seq.index("N") - 30), s + seq.index("N") + 30))
    for c, s, e in cases:
        L = chroms[c]
        s2, e2 = max(0, s), min(L, e)
        seq = "" if e2 <= s2 else tb.sequence(c, s2, e2).upper()
        fetch.append({"asm": name, "contig": c, "start": s, "end": e, "seq": seq})
    fetch.append({"asm": name, "lens": {c: chroms[c] for c in names}})
json.dump(fetch, open(f"{OUT}/fetch.json", "w"))

# ---- lift: raw chain block positions to bias the samples toward edges
def blocks(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        sfrom = None
        for line in fh:
            f = line.split()
            if not f: continue
            if f[0] == "chain":
                sname = f[2]; sfrom = int(f[5]); ssz = int(f[3])
                out.setdefault(sname, [ssz, []])
            elif len(f) == 3:
                out[sname][1].append((sfrom, sfrom + int(f[0]))); sfrom += int(f[0]) + int(f[1])
            elif len(f) == 1:
                out[sname][1].append((sfrom, sfrom + int(f[0])))
    return out

lifts = []
for asm in ("GRCh38", "GRCh37"):
    bl = blocks(str(config.DEFAULT.chains[asm]))
    prim = [c for c in bl if c[3:].isdigit() or c in ("chrX", "chrY", "chrM")] or list(bl)
    def disc(c):  # discovery naming of a chain contig
        if asm == "GRCh38": return c
        return "MT" if c == "chrM" else c[3:]
    pts = []
    for _ in range(1200):
        c = rnd.choice(prim); pts.append((c, rnd.randrange(0, bl[c][0])))
    for _ in range(500):   # block edges
        c = rnd.choice(prim); s, e = rnd.choice(bl[c][1]); pts.append((c, rnd.choice([s - 1, s, e - 1, e, s + 1])))
    for _ in range(100):   # any chain contig incl. alts / random
        c = rnd.choice(list(bl)); pts.append((c, rnd.randrange(0, bl[c][0])))
    pts += [("chrFake", 100), ("chr1", -5)]
    for c, p in pts:
        d = disc(c) if c in bl else c
        r = g.lift(d, p, asm)
        lifts.append({"asm": asm, "contig": d, "pos": p, "res": r})
json.dump(lifts, open(f"{OUT}/lift.json", "w"))

# ---- lift_locus / lift_interval / nudge on synthetic loci
loc = []
for asm in ("GRCh38", "GRCh37"):
    bl = blocks(str(config.DEFAULT.chains[asm]))
    prim = [c for c in bl if c[3:].isdigit() or c in ("chrX", "chrY")]
    for i in range(900):
        c = rnd.choice(prim); L = bl[c][0]
        mode = rnd.random()
        if mode < 0.5:
            s, e = rnd.choice(bl[c][1]); s0 = rnd.randrange(s, max(s + 1, e)); pos = s0
        else:
            pos = rnd.randrange(0, L)
        gap = rnd.choice([0, 10, 25, -12, 30, 300, -300])
        start, end = pos, pos + gap if gap >= 0 else pos
        if gap < 0: start, end = pos - gap, pos     # start>end for deletions (start=pos+|gap|)
        if rnd.random() < 0.5:   # near chain gaps: edge of a block
            s, e = rnd.choice(bl[c][1]); start = e - rnd.randrange(0, 4); end = start + abs(gap)
            if gap < 0: start, end = end, start
        tok = rnd.choice([None, None, None, "start", "end"])
        dc = c if asm == "GRCh38" else (c[3:] if c != "chrM" else "MT")
        d = {"contig": dc, "start": start, "end": end, "gap": gap, "token_on": tok}
        entry = {"asm": asm, "d": d, "lift": locus.lift_locus(g, d, asm)}
        entry["interval"] = g.lift_interval(dc, None if tok == "start" else start, None if tok == "end" else end, asm)
        loc.append(entry)
json.dump(loc, open(f"{OUT}/liftlocus.json", "w"))
print("fetch", len(fetch), "lift", len(lifts), "-strand", sum(1 for x in lifts if x["res"] and x["res"]["strand"] == "-"),
      "none", sum(1 for x in lifts if not x["res"]), "locus", len(loc),
      "locus ok", sum(1 for x in loc if x["lift"]["ok"]), "minus", sum(1 for x in loc if x["lift"]["strand"] == "-"),
      "notes", sum(1 for x in loc if x["lift"]["note"]))
