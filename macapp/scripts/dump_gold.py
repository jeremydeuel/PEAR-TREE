"""Dump gold JSON from the Python insertion_review app for parity tests of the Swift port."""
import json, sys, time, urllib.parse
from pathlib import Path
sys.path.insert(0, "/Users/jeremy/Documents/PEAR_TREE-review")
from insertion_review import server, gmap, config
root, out = Path(sys.argv[1]), Path(sys.argv[2])
app = server.create_app(root, prefetch=False, watch_runs=False)
c = app.test_client()
print("waiting for minimap2 index", flush=True)
print("gmap available:", gmap.available(timeout=1800), gmap.status(), flush=True)
pts = c.get("/api/patients").get_json()
for p in pts:
    k = p["key"]; o = out / k; (o / "locus").mkdir(parents=True, exist_ok=True); (o / "reconstruct").mkdir(exist_ok=True)
    c.post(f"/api/patients/{k}/open")
    while True:
        st = [x for x in c.get("/api/patients").get_json() if x["key"] == k][0]
        if st["state"] in ("ready", "error"): break
        time.sleep(1)
    print(k, st["state"], st.get("error"), flush=True)
    if st["state"] != "ready": continue
    (o / "patient.json").write_text(json.dumps(st, indent=1))
    b = f"/p/{k}/api/"
    (o / "meta.json").write_text(json.dumps(c.get(b + "meta").get_json(), indent=1))
    loci = c.get(b + "loci?limit=100000").get_json()
    (o / "loci.json").write_text(json.dumps(loci, indent=1))
    (o / "tree.json").write_text(json.dumps(c.get(b + "tree?verdicts=TP,pending,unsure,FP").get_json(), indent=1))
    (o / "reviews.tsv").write_bytes(c.get(b + "reviews.tsv").data)
    for i, r in enumerate(loci["rows"]):
        lid = r["id"]; fn = lid.replace(":", "_") + ".json"; q = urllib.parse.quote(lid, safe=":")
        t = time.time()
        (o / "locus" / fn).write_text(json.dumps(c.get(b + "locus/" + q).get_json(), indent=1))
        rr = c.get(b + "reconstruct/" + q)
        if rr.status_code == 200:
            (o / "reconstruct" / fn).write_text(json.dumps(rr.get_json(), indent=1))
        print(k, i + 1, len(loci["rows"]), lid, f"{time.time()-t:.1f}s", rr.status_code, flush=True)
print("DONE", flush=True)
