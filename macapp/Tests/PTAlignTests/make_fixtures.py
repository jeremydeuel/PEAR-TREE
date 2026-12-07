"""Generate PTAlign parity fixtures from the Python reference (insertion_review/align.py + rte.py).

    /Users/jeremy/Documents/PEAR_TREE-review/venv/bin/python \
        /Users/jeremy/Documents/PEAR_TREE-macapp/macapp/Tests/PTAlignTests/make_fixtures.py

Writes macapp/.fixtures/gold_align/{sw,map,bestfit,fitto,misc}.json (+ windows.json = window sequences).
Real sequences come from the gold LOCUS JSON (macapp/.fixtures/gold/<P>/locus/*.json): clip seqs, mate
seqs, view400 seqs and the 20 kb clip windows (fetched from hs1.2bit at the gold window coordinates).
"""
import glob
import json
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
import numpy as np  # noqa: E402
import py2bit  # noqa: E402
from insertion_review import align as A, rte  # noqa: E402

MACAPP = Path(__file__).resolve().parents[2]
GOLD = MACAPP / ".fixtures" / "gold"
OUT = MACAPP / ".fixtures" / "gold_align"
LIB = MACAPP.parent / "resources" / "rte_library"
HS1 = "/Users/jeremy/Documents/insertion_review_refs/hs1.2bit"

R = random.Random(20261130)
OUT.mkdir(parents=True, exist_ok=True)


def rseq(n, alphabet="ACGT"):
    return "".join(R.choice(alphabet) for _ in range(n))


def mutate(s, sub=0.05, indel=0.02, alphabet="ACGT"):
    out = []
    for ch in s:
        x = R.random()
        if x < indel / 2:
            continue                      # deletion
        if x < indel:
            out.append(rseq(R.randint(1, 4), alphabet))   # insertion
        if R.random() < sub:
            out.append(R.choice(alphabet))
        else:
            out.append(ch)
    return "".join(out)


def sprinkle(s, chars="NRYKMSWBDHV", p=0.01):
    return "".join(R.choice(chars) if R.random() < p else c for c in s)


def lower_some(s):
    if R.random() < 0.3:
        a = R.randint(0, len(s))
        b = R.randint(a, len(s))
        return s[:a] + s[a:b].lower() + s[b:]
    return s


def ad(a):
    return None if a is None else a.to_dict()


# ------------------------------------------------------------------ gold-derived real sequences
loci = []
tb = py2bit.open(HS1)
windows = {}
for f in sorted(glob.glob(str(GOLD / "*" / "locus" / "*.json"))):
    d = json.load(open(f))
    loci.append(d)
    for c in d["clips"]:
        w = c.get("window")
        if w:
            key = f'{w["contig"]}:{w["start"]}-{w["end"]}'
            if key not in windows:
                windows[key] = tb.sequence(w["contig"], w["start"], w["end"]).upper()
print("loci", len(loci), "windows", len(windows))
(OUT / "windows.json").write_text(json.dumps(windows))

clip_seqs, mate_seqs, view_seqs = [], [], []
for d in loci:
    for c in d["clips"]:
        if c.get("seq"):
            clip_seqs.append(c["seq"])
    for p in (d.get("discordant_pairs") or []) + (d.get("clip_mates") or []):
        if p.get("mate_seq"):
            mate_seqs.append(p["mate_seq"])
    if d.get("view400") and d["view400"].get("seq"):
        view_seqs.append(d["view400"]["seq"])
print("clips", len(clip_seqs), "mates", len(mate_seqs), "views", len(view_seqs))

lib = rte.RteLibrary(LIB)

# ------------------------------------------------------------------ sw_align
t0 = time.time()
sw = []


def add_sw(q, r, mode, both=True, strand=None):
    sw.append({"q": q, "r": r, "mode": mode, "both": both, "strand": strand,
               "expect": ad(A.sw_align(q, r, mode=mode, both_strands=both, strand=strand))})


for k in range(2400):
    kind = k % 8
    if kind == 0:     # pure random
        q, r = rseq(R.randint(1, 120)), rseq(R.randint(1, 300))
    elif kind == 1:   # planted mutated copy
        q = rseq(R.randint(10, 250))
        r = rseq(R.randint(0, 200)) + mutate(q) + rseq(R.randint(0, 200))
    elif kind == 2:   # planted reverse complement
        q = rseq(R.randint(10, 250))
        r = rseq(R.randint(0, 200)) + A.revcomp(mutate(q, 0.08, 0.04)) + rseq(R.randint(0, 200))
    elif kind == 3:   # IUPAC / N / lower case
        q = lower_some(sprinkle(rseq(R.randint(5, 150)), p=0.05))
        r = lower_some(sprinkle(rseq(R.randint(0, 100)) + mutate(q.upper()) + rseq(R.randint(0, 100)), p=0.03))
    elif kind == 4:   # repeats / homopolymers (tie-breaking)
        unit = rseq(R.randint(1, 6))
        q = (unit * 60)[:R.randint(5, 120)]
        r = rseq(R.randint(0, 50)) + (unit * 100)[:R.randint(5, 300)] + rseq(R.randint(0, 50))
    elif kind == 5:   # query longer than ref
        r = rseq(R.randint(1, 60))
        q = rseq(R.randint(0, 30)) + mutate(r) + rseq(R.randint(0, 60))
    elif kind == 6:   # heavy indels
        q = rseq(R.randint(20, 200))
        r = rseq(R.randint(0, 80)) + mutate(q, 0.1, 0.15) + rseq(R.randint(0, 80))
    else:             # low complexity alphabet
        q = rseq(R.randint(5, 100), "AT")
        r = rseq(R.randint(5, 300), "AAT")
    mode = "glocal" if R.random() < 0.45 else "local"
    x = R.random()
    if x < 0.6:
        add_sw(q, r, mode)
    elif x < 0.75:
        add_sw(q, r, mode, both=False)
    else:
        add_sw(q, r, mode, strand=R.choice("+-"))

# real: clips/mates vs view400 and vs pieces of windows
wkeys = list(windows)
for q in clip_seqs:
    v = R.choice(view_seqs)
    add_sw(q, v, "local")
    add_sw(q, v, "glocal")
for q in R.sample(mate_seqs, min(300, len(mate_seqs))):
    w = windows[R.choice(wkeys)]
    a = R.randint(0, max(0, len(w) - 1500))
    add_sw(q, w[a:a + 1500], R.choice(["local", "glocal"]))
# locus._glocal_fit on gold fits: sw_align(qseq, wseq[a0:a1], glocal, strand)
for d in loci:
    for c in d["clips"]:
        w, fit = c.get("window"), c.get("fit")
        if not (w and fit and c.get("seq")):
            continue
        wseq = windows[f'{w["contig"]}:{w["start"]}-{w["end"]}']
        ws = w["start"]
        # recover the local hit from window.hits (overlapping genome hit preferred, as locus.py does)
        hits = [h for h in w["hits"] if h["query"] == f'{c["side"]} clip']
        if not hits:
            continue
        gh = c["genome_hit"]
        ov = [h for h in hits if h["start"] < gh["end"] and gh["start"] < h["end"]]
        h = ov[0] if ov else hits[0]
        pad = len(c["seq"]) + 20
        a0, a1 = max(0, h["start"] - ws - pad), min(len(wseq), h["end"] - ws + pad)
        add_sw(c["seq"], wseq[a0:a1], "glocal", strand=h["strand"])
print("sw", len(sw), round(time.time() - t0, 1), "s")
(OUT / "sw.json").write_text(json.dumps(sw))

# ------------------------------------------------------------------ map_to_window
t0 = time.time()
mp = []


def add_map(q, wkey=None, wseq=None, offset=0, **kw):
    ref = windows[wkey] if wkey else wseq
    hits = A.map_to_window(q, ref, offset, **kw)
    case = {"q": q, "offset": offset, "kw": kw, "expect": hits}
    if wkey:
        case["window"] = wkey
    else:
        case["w"] = wseq
    mp.append(case)


# real: every clip into every window of its locus (locus.py), + gold mates (max_hits=1)
for d in loci:
    wins = [(c, f'{c["window"]["contig"]}:{c["window"]["start"]}-{c["window"]["end"]}')
            for c in d["clips"] if c.get("window")]
    for c, key in wins:
        ws = c["window"]["start"]
        for q in [x["seq"] for x in d["clips"] if x.get("seq")]:
            add_map(q, key, offset=ws)
        for p in (d.get("discordant_pairs") or []) + (d.get("clip_mates") or []):
            for wh in p.get("window_hits") or []:
                if wh["clip_side"] == c["side"]:
                    add_map(p["mate_seq"], key, offset=ws, max_hits=1)
# extra mates into random windows
for q in R.sample(mate_seqs, min(150, len(mate_seqs))):
    key = R.choice(wkeys)
    add_map(q, key, offset=R.randint(0, 10**6), max_hits=1)
# random windows with planted copies (multi hits, second_best, filters, glocal)
for k in range(500):
    q = rseq(R.randint(15, 200))
    parts = []
    for _ in range(R.randint(0, 5)):
        parts.append(rseq(R.randint(0, 400)))
        x = R.random()
        parts.append(mutate(q, 0.03, 0.01) if x < 0.4 else A.revcomp(mutate(q, 0.06, 0.02)) if x < 0.7
                     else mutate(q[R.randint(0, len(q) // 2):], 0.1, 0.03))
    parts.append(rseq(R.randint(1, 400)))
    w = "".join(parts)
    if R.random() < 0.2:
        w = lower_some(sprinkle(w, p=0.01))
    kw = {}
    if R.random() < 0.3:
        kw["min_identity"] = R.choice([0.0, 0.5, 0.7, 0.95])
    if R.random() < 0.3:
        kw["min_aligned"] = R.choice([0, 5, 50])
    if R.random() < 0.4:
        kw["max_hits"] = R.choice([1, 2, 3, 10])
    if R.random() < 0.15:
        kw["mode"] = "glocal"
    add_map(q, wseq=w, offset=R.randint(0, 5000), **kw)
print("map", len(mp), round(time.time() - t0, 1), "s")
(OUT / "map.json").write_text(json.dumps(mp))

# ------------------------------------------------------------------ best_fit
t0 = time.time()
bf = []


def add_bf(seq, top=5, fast=False):
    bf.append({"seq": seq, "top": top, "fast": fast, "expect": lib.best_fit(seq, top=top, fast=fast)})


for s in clip_seqs:
    add_bf(s, 5)
    add_bf(s, 1, True)
for s in mate_seqs:
    add_bf(s, 1, True)
for s in R.sample(mate_seqs, min(150, len(mate_seqs))):
    add_bf(s, 5)
# library fragments, mutated, with/without poly-A, either strand, various lengths
for k in range(500):
    i = R.randrange(len(lib.seqs))
    s = lib.seqs[i]
    n = R.choice([12, 18, 23, 30, 45, 80, 150, 220, 400])
    a = R.randint(0, max(0, len(s) - n))
    frag = mutate(s[a:a + n], R.choice([0.0, 0.02, 0.08, 0.2]), R.choice([0.0, 0.01, 0.04]))
    x = R.random()
    if x < 0.25:
        frag = frag + "A" * R.randint(5, 40)
    elif x < 0.4:
        frag = "T" * R.randint(5, 40) + frag
    if R.random() < 0.5:
        frag = A.revcomp(frag)
    if R.random() < 0.3:
        frag = rseq(R.randint(5, 60)) + frag
    if R.random() < 0.1:
        frag = lower_some(sprinkle(frag, "N", 0.02))
    add_bf(frag, R.choice([1, 3, 5]), R.random() < 0.3)
for k in range(150):   # random / low complexity / poly-A heavy
    x = R.random()
    if x < 0.4:
        s = rseq(R.randint(1, 250))
    elif x < 0.7:
        s = rseq(R.randint(0, 30)) + "A" * R.randint(5, 60) + rseq(R.randint(0, 30))
    else:
        s = rseq(R.randint(5, 150), R.choice(["AT", "AAAT", "TTTG", "CA", "GGA"]))
    add_bf(s, 5, R.random() < 0.3)
print("bestfit", len(bf), round(time.time() - t0, 1), "s")
(OUT / "bestfit.json").write_text(json.dumps(bf))

# ------------------------------------------------------------------ fit_to (locus.py rte_partner)
t0 = time.time()
ft = []
for d in loci:
    for c in d["clips"]:
        p = c.get("rte_partner")
        if p:
            o = next(x for x in d["clips"] if x is not c)
            ft.append({"library": o["rte"]["library"], "name": o["rte"]["name"], "seq": c["seq"],
                       "strands": ["+", "-"], "n_shuffle": 200,
                       "expect": lib.fit_to(o["rte"]["library"], o["rte"]["name"], c["seq"])})
for k in range(30):
    i = R.randrange(len(lib.seqs))
    e = lib.entries[i]
    s = lib.seqs[i]
    n = R.randint(8, 60)
    a = R.randint(0, max(0, len(s) - n))
    q = mutate(s[a:a + n], 0.1, 0.03) if R.random() < 0.7 else rseq(n)
    if R.random() < 0.5:
        q = A.revcomp(q)
    strands = R.choice([["+", "-"], ["+"], ["-"]])
    ns = R.choice([20, 200])
    ft.append({"library": e["library"], "name": e["name"], "seq": q, "strands": strands, "n_shuffle": ns,
               "expect": lib.fit_to(e["library"], e["name"], q, strands=tuple(strands), n_shuffle=ns)})
print("fitto", len(ft), round(time.time() - t0, 1), "s")
(OUT / "fitto.json").write_text(json.dumps(ft))

# ------------------------------------------------------------------ misc: rng, polya, kmers, library summary
misc = {"perm": [], "polya": [], "kmers": [], "library": {}}
for seed in [0, 1, 12345, 7919 * 30 + 2000, 2**32 - 1, 2**32 + 5, 2**40 + 3]:
    s = "ACGTACGTAACGGTTA" * R.randint(1, 4)
    misc["perm"].append({"seed": seed, "seq": s, "expect": "".join(np.random.default_rng(seed).permutation(list(s)))})
for k in range(300):
    s = "".join(R.choice(["A" * R.randint(1, 15), "T" * R.randint(1, 15), rseq(R.randint(0, 6))]) for _ in range(R.randint(0, 6)))
    if R.random() < 0.2:
        s = s.lower()
    misc["polya"].append({"seq": s, "expect": rte.polya_status(s)})
for k in range(50):
    s = sprinkle(rseq(R.randint(0, 80), R.choice(["ACGT", "AC", "AAAAC"])), "N", 0.03)
    misc["kmers"].append({"seq": s, "expect": [int(x) for x in rte._kmer_codes(A.encode(s))]})
misc["library"] = {
    "n_entries": len(lib.entries),
    "entries": [{"library": e["library"], "name": e["name"], "subfamily": e["subfamily"], "family": e["family"],
                 "active": e["active"], "info": e["info"], "len": len(lib.seqs[i])} for i, e in enumerate(lib.entries)],
    "landmarks": lib.landmarks,
    "kmer_counts": [],
}
for k in range(40):
    s = clip_seqs[k % len(clip_seqs)] if k % 2 else mutate(lib.seqs[R.randrange(len(lib.seqs))][:300])
    misc["library"]["kmer_counts"].append({"seq": s, "expect": [int(x) for x in lib._kmer_counts(A.encode(s.upper()))]})
(OUT / "misc.json").write_text(json.dumps(misc))
print("done")
