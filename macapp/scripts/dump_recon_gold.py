"""Record every Genome.fetch and gmap.map_read call of reconstruct.Reconstructor.run for the gold loci,
so the Swift PTReconstruct port can be replayed without a genome / minimap2 index.

Inputs: gold_raw/<P>/<id>.json (= Dataset.get(id), read-only) and gold/<P>/locus/<id>.json (LOCUS JSON).
Nothing under macapp/.fixtures/runs or ~/Documents/hsc_results is opened. Loads the minimap2 index ONCE.
Output: gold_recon/<P>/<id>.json = {fetches: [[contig, start, end, seq]], maps: [[seq, site_contig, site_pos,
result]], gold_equal: bool, diff: [...]}."""
import json, os, sys, time
sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
from insertion_review import config, genome, rte, gmap, reconstruct

FIX = "/Users/jeremy/Documents/PEAR_TREE-macapp/macapp/.fixtures"
REQ = ("review", "somatic", "annotation_override", "timings")


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if v is not None}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def diff(a, b, path="", out=None):
    out = [] if out is None else out
    if type(a) != type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        out.append(path); return out
    if isinstance(a, dict):
        for k in set(a) | set(b):
            if k not in a or k not in b:
                out.append(f"{path}.{k}")
            else:
                diff(a[k], b[k], f"{path}.{k}", out)
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append(path + "[len]")
        for i, (x, y) in enumerate(zip(a, b)):
            diff(x, y, f"{path}[{i}]", out)
    elif a != b:
        out.append(path)
    return out


cfg = config.DEFAULT
g = genome.Genome(cfg)
lib = rte.get_library(cfg.rte_library)
gmap.start_loading(cfg)
t = time.time()
print("gmap available:", gmap.available(timeout=1800), gmap.status(), f"{time.time()-t:.0f}s", flush=True)

rec = {"fetches": [], "maps": []}
_fetch, _map = g.fetch, gmap.map_read


def fetch(c, s, e):
    r = _fetch(c, s, e)
    rec["fetches"].append([c, int(s), int(e), r])
    return r


def map_read(seq, site=None):
    r = _map(seq, site)
    rec["maps"].append([seq, site[0] if site else None, site[1] if site else None, r])
    return r


g.fetch = fetch
gmap.map_read = map_read


class DS:
    def __init__(self, P):
        self.P = P

    def get(self, lid):
        return json.load(open(f"{FIX}/gold_raw/{self.P}/{lid.replace(':', '_')}.json"))


class B:
    pass


n_eq = n_tot = 0
for P in sys.argv[1:] or ["PD57332", "PD42191"]:
    b = B(); b.ds, b.g, b.rte = DS(P), g, lib
    R = reconstruct.Reconstructor(b)
    os.makedirs(f"{FIX}/gold_recon/{P}", exist_ok=True)
    for fn in sorted(os.listdir(f"{FIX}/gold/{P}/reconstruct")):
        gold = json.load(open(f"{FIX}/gold/{P}/reconstruct/{fn}"))
        L = json.load(open(f"{FIX}/gold/{P}/locus/{fn}"))
        rec["fetches"], rec["maps"] = [], []
        t = time.time()
        out = R.run(gold["id"], L)
        dt = time.time() - t
        out = json.loads(json.dumps(out))
        a = strip({k: v for k, v in out.items() if k not in REQ})
        bb = strip({k: v for k, v in gold.items() if k not in REQ})
        d = diff(a, bb)
        n_tot += 1; n_eq += not d
        json.dump({"id": gold["id"], "fetches": rec["fetches"], "maps": rec["maps"], "gold_equal": not d,
                   "diff": d[:50], "python_s": round(dt, 3)}, open(f"{FIX}/gold_recon/{P}/{fn}", "w"))
        print(P, gold["id"], f"{dt:.1f}s", "EQUAL" if not d else f"DIFF {d[:5]}", len(rec["maps"]), flush=True)
print("DONE", n_eq, "/", n_tot, "python re-runs equal the gold", flush=True)
