"""Dump Dataset.get(id) (the RAW per-locus dict) of every somatic locus of the fixture runs.
Works on a COPY of macapp/.fixtures/runs/<P> (Dataset writes <run>/.review/)."""
import json, os, shutil, sys, tempfile
sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
os.environ["IR_GENOME_MAP"] = "0"
from insertion_review.data import Dataset

FIX = "/Users/jeremy/Documents/PEAR_TREE-macapp/macapp/.fixtures"
for P in sys.argv[1:] or ["PD57332", "PD42191"]:
    tmp = tempfile.mkdtemp(prefix="rawgold_")
    run = os.path.join(tmp, P)
    shutil.copytree(f"{FIX}/runs/{P}", run)
    ds = Dataset(run)
    out = f"{FIX}/gold_raw/{P}"
    os.makedirs(out, exist_ok=True)
    ids = [r[0] for r in ds._con().execute("SELECT locus FROM so.somatic ORDER BY row")]
    for i in ids:
        try:
            d = ds.get(i)
        except KeyError:
            print("skip (gap filter)", i); continue
        d["somatic"] = ds.get_somatic(i)
        with open(f"{out}/{i.replace(':', '_')}.json", "w") as f:
            json.dump(d, f, allow_nan=False)
    json.dump({"patient": ds.patient, "assembly": ds.assembly, "somatic_order": ids}, open(f"{out}/_index.json", "w"))
    print(P, len(ids), "loci", ds.assembly)
    shutil.rmtree(tmp)
