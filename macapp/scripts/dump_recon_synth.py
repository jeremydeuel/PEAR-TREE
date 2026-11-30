"""Synthetic parity cases for paths the gold loci do not reach: reconstruct.extend_through with poly-A
read-through (anchored + unanchored), and reconstruct._events with inversions / deletions / duplications.
-> .fixtures/gold_recon/synthetic.json"""
import json, random, sys
sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
from insertion_review import config, rte, reconstruct as R, align as A
from insertion_review.locus import revcomp

lib = rte.get_library(config.DEFAULT.rte_library)
cons = R.Consensus(lib)
rng = random.Random(7)
B = "ACGT"


def rnd(n):
    return "".join(rng.choice(B) for _ in range(n))


def noisy(s, p):
    return "".join(rng.choice(B) if rng.random() < p else c for c in s)


ext_cases = []
for t in range(60):
    ent = rng.choice(cons.entries)
    el3 = ent["seq"][-rng.randint(150, 400):]
    base = rng.choice("AT")
    tail_el = revcomp(el3) if base == "T" else el3        # element sense after the run
    td = rnd(rng.choice([0, 0, 20, 40]))                  # optional 3' transduction
    run = rng.randint(14, 60)
    flank = rnd(200)
    pre = rnd(rng.randint(30, 80))
    allele = flank + pre + base * run + td + (base * rng.randint(0, 15)) + tail_el + rnd(150)
    seed_end = len(flank) + len(pre) + min(run, rng.randint(12, 30))
    seed = allele[len(flank) - 50:seed_end]
    reads = []
    nreads = rng.randint(3, 25)
    p_after = rng.choice([0.0, 0.05, 0.15, 0.3])
    for _ in range(nreads):
        st = rng.randint(len(flank) - 60, len(allele) - 160)
        r = allele[st:st + rng.randint(100, 151)]
        cut = max(0, len(flank) + len(pre) + run - st)
        r = r[:cut] + noisy(r[cut:], p_after)
        reads.append(r)
    for _ in range(rng.randint(0, 6)):                    # reads starting inside the run
        k = rng.randint(0, 3)
        st = len(flank) + len(pre) + k
        reads.append(allele[st:st + rng.randint(100, 151)])
    rng.shuffle(reads)
    use_stop = rng.random() < 0.3
    far = allele[seed_end + rng.randint(100, 300):][:600] if use_stop else ""
    pqs = [A._Prepared(r) for r in reads]
    stop = R._closer(far, len(seed)) if use_stop else None
    C, n, at, info = R.extend_through(seed, pqs, R.MAX_INSERT, stop, cons.entries)
    rt = R._readthrough(seed + "", pqs, cons.entries)
    ext_cases.append({"seed": seed, "reads": reads, "far": far if use_stop else None,
                      "out": {"contig": C, "n": n, "at": at, "info": info},
                      "readthrough": None if rt is None else {"contig": rt[0], "info": rt[1]}})
print("extend cases:", len(ext_cases), "with read-through:", sum(bool(c["out"]["info"]) for c in ext_cases),
      "direct readthrough hits:", sum(c["readthrough"] is not None for c in ext_cases))

ev_cases = []
for t in range(300):
    ent = rng.choice(cons.entries)
    n = ent["len"]
    segs, pos = [], 600
    for k in range(rng.randint(1, 4)):
        a = rng.randint(0, n - 30)
        b = min(n, a + rng.randint(25, 400))
        st = rng.choice("+-")
        ln = b - a + rng.randint(-5, 5)
        sec = rng.random() < 0.1
        s = {"type": "element", "start": pos, "end": pos + ln, "strand": st, "cons_start": a, "cons_end": b,
             "element": ent["name"], "identity": round(rng.uniform(0.8, 1), 4), "observed": rng.random() < 0.8}
        if sec:
            s["secondary"] = True
        segs.append(s)
        pos += ln + rng.choice([0, 0, 10])
        if rng.random() < 0.2:
            segs.append({"type": "gap", "kind": "gap", "start": pos, "end": pos + 100, "label": "g"})
            pos += 100
        if rng.random() < 0.3:
            segs.append({"type": "polyA", "start": pos, "end": pos + 20, "base": "A", "label": "poly-A 20 bp"})
            pos += 20
        if rng.random() < 0.4:
            ty = rng.choice(["unmatched", "genomic", "local"])
            u = {"type": ty, "start": pos + rng.choice([0, 2, 8]), "end": pos + 60, "seq": "ACGT"}
            if ty == "genomic":
                u["genome_map"] = {"status": "unique", "contig": "chr2", "start": 1234567, "end": 1234627,
                                   "strand": "-", "qlen": 60, "n_equal": 1}
            if ty == "local":
                u["hs1"] = ["chr1", 1000, 1060]
                u["dist"] = rng.choice([-1500, 0, 2300])
            segs.append(u)
            pos += 60
    segs.sort(key=lambda x: (x["start"], x["end"]))
    el = [s for s in segs if s["type"] == "element" and not s.get("secondary")]
    strand = R._main_strand([[dict(s, q_start=s["start"], q_end=s["end"]) for s in el]], ent) if el else None
    has_ent = rng.random() < 0.95
    d = {"kind": rng.choice(["TSD", "DELETION", "BLUNT"]), "gap": rng.randint(1, 30)}
    contigs = {"merged": rng.random() < 0.5, "conflict": rng.choice([None, None, "conflict text"])}
    try:
        ev = R._events(segs, ent if has_ent else None, strand, {}, d, contigs)
    except Exception as e:
        continue
    ev_cases.append({"segs": segs, "ent": ent["name"] if has_ent else None, "ent_len": n, "strand": strand,
                     "kind": d["kind"], "gap": d["gap"], "contigs": contigs, "events": ev})
print("event cases:", len(ev_cases), "types:", sorted({e["type"] for c in ev_cases for e in c["events"]}))
json.dump({"extend": ext_cases, "events": ev_cases},
          open("/Users/jeremy/Documents/PEAR_TREE-macapp/macapp/.fixtures/gold_recon/synthetic.json", "w"))
