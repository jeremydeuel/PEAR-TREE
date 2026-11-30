#!/usr/bin/env python3
"""Compare `ptreview dump ...` output with the Python app's gold JSON (macapp/.fixtures/gold/<P>/).

usage: parity_compare.py <gold_dir> <dump_dir> [--genome-map] [--json out.json]
  dump_dir holds locus.json ({id: LOCUS JSON}), reconstruct.json, loci.json, tree.json, reviews.tsv
Rules: null-valued keys are dropped on both sides; per-request fields (timings) ignored; floats compared to 1e-9
relative. Without --genome-map the gold's anchor_map / mate_map / genome_map (and reconstruction genome_map /
mate_genome) are ignored. Prints a per-field summary of differences; exit 1 when anything differs."""
import json, os, sys, collections, math

gold, dump = sys.argv[1], sys.argv[2]
with_map = "--genome-map" in sys.argv
out_json = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None

MAP_KEYS = {"anchor_map", "mate_map", "genome_map", "mate_genome"}


def clean(x, path=""):
    if isinstance(x, dict):
        out = {}
        for k, v in x.items():
            if v is None or k == "timings":
                continue
            if not with_map and k in MAP_KEYS:
                continue
            out[k] = clean(v, path + "." + k)
        return out
    if isinstance(x, list):
        return [clean(v, path) for v in x]
    return x


def diff(a, b, path, out, limit=50):
    """a = gold, b = ours."""
    if len(out) >= limit:
        return
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in b:
                out.append((path + "." + k, "missing in swift", a[k]))
            elif k not in a:
                out.append((path + "." + k, "extra in swift", b[k]))
            else:
                diff(a[k], b[k], path + "." + k, out, limit)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, f"list length {len(a)} vs {len(b)}", None))
        for i, (x, y) in enumerate(zip(a, b)):
            diff(x, y, f"{path}[{i}]", out, limit)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        if not (a == b or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)):
            out.append((path, f"{a!r} vs {b!r}", None))
    elif a != b:
        out.append((path, f"{str(a)[:80]!r} vs {str(b)[:80]!r}", None))


def generic(p):
    """path with list indices removed, for per-field counting."""
    import re
    return re.sub(r"\[\d+\]", "[]", p)


report = {}
ok = True
field_counts = collections.Counter()


def compare_set(name, gold_map, ours_map):
    global ok
    same, differ, missing = 0, {}, []
    for k, g in gold_map.items():
        if k not in ours_map:
            missing.append(k)
            continue
        d = []
        diff(clean(g), clean(ours_map[k]), "", d)
        if d:
            differ[k] = d
            for p, _, _ in d:
                field_counts[(name, generic(p))] += 1
        else:
            same += 1
    extra = sorted(set(ours_map) - set(gold_map))
    print(f"{name}: {same} identical, {len(differ)} differ, {len(missing)} missing, {len(extra)} extra")
    for k, d in list(differ.items())[:8]:
        print(f"  {k}:")
        for p, m, _ in d[:6]:
            print(f"     {p}: {m}")
    if missing:
        print("  missing:", missing[:10])
    if differ or missing or extra:
        ok = False
    report[name] = {"identical": same, "differ": {k: [(p, m) for p, m, _ in v] for k, v in differ.items()},
                    "missing": missing, "extra": extra}


def load(p):
    with open(p) as fh:
        return json.load(fh)


# loci
gl = load(os.path.join(gold, "loci.json"))
ol = load(os.path.join(dump, "loci.json"))
compare_set("loci", {"loci": gl}, {"loci": ol})
order_same = [r["id"] for r in gl["rows"]] == [r["id"] for r in ol["rows"]]
print("  list order identical:", order_same)
ok &= order_same

# locus details
gd = {}
for f in sorted(os.listdir(os.path.join(gold, "locus"))):
    d = load(os.path.join(gold, "locus", f))
    gd[d["id"]] = d
compare_set("locus", gd, load(os.path.join(dump, "locus.json")))

# reconstructions
rd = os.path.join(gold, "reconstruct")
gr = {}
if os.path.isdir(rd):
    for f in sorted(os.listdir(rd)):
        d = load(os.path.join(rd, f))
        gr[d.get("id") or f[:-5]] = d
rp = os.path.join(dump, "reconstruct.json")
compare_set("reconstruct", gr, load(rp) if os.path.exists(rp) else {})

# tree
compare_set("tree", {"tree": load(os.path.join(gold, "tree.json"))}, {"tree": load(os.path.join(dump, "tree.json"))})

# reviews.tsv
g = open(os.path.join(gold, "reviews.tsv")).read()
o = open(os.path.join(dump, "reviews.tsv")).read()
print("reviews.tsv:", "identical" if g == o else "DIFFERS")
if g != o:
    ok = False
    gl_, ol_ = g.splitlines(), o.splitlines()
    for i, (x, y) in enumerate(zip(gl_, ol_)):
        if x != y:
            print("  line", i, "\n   gold:", x, "\n   ours:", y)
            break
    if len(gl_) != len(ol_):
        print("  line count", len(gl_), "vs", len(ol_))
report["reviews_tsv_identical"] = g == o

print("\nper-field difference counts:")
for (n, p), c in field_counts.most_common(40):
    print(f"  {c:5d}  {n}{p}")
if out_json:
    json.dump(report, open(out_json, "w"), indent=1, default=str)
sys.exit(0 if ok else 1)
