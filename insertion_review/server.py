"""Flask app (SPEC.md "HTTP API"): one server for every patient run under a results root
(patient list at /, each run at /p/<key>/). Local only: binds 127.0.0.1 by default."""
from __future__ import annotations

import threading
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from flask import Flask, Response, abort, jsonify, redirect, request, send_from_directory
from werkzeug.exceptions import HTTPException

from . import config

STATIC = Path(__file__).resolve().parent / "static"
FILTERS = ("q", "cls", "call", "min_carriers", "reviewed", "sort", "somatic")
# (pipeline wording, UI wording) — byte strings, rewritten in every JSON response
_DISPLAY_TERMS = ((b"lentiviral vector", b"PROVIRUS_LTR"),)


class LocusCache:
    """Thread-safe LRU of built LOCUS JSON (filter-independent part); one build per id at a time."""

    def __init__(self, builder, size=24):     # per run; a built locus carries all its reads
        self.builder, self.size = builder, size
        self._d: OrderedDict = OrderedDict()
        self._lock = threading.Lock()
        self._building: dict[str, threading.Lock] = {}

    def get(self, locus_id):
        with self._lock:
            if locus_id in self._d:
                self._d.move_to_end(locus_id)
                return self._d[locus_id]
            lk = self._building.setdefault(locus_id, threading.Lock())
        with lk:
            with self._lock:
                if locus_id in self._d:
                    return self._d[locus_id]
            obj = self.builder.build(locus_id)
            with self._lock:
                self._d[locus_id] = obj
                while len(self._d) > self.size:
                    self._d.popitem(last=False)
                self._building.pop(locus_id, None)
            return obj

    def has(self, locus_id):
        with self._lock:
            return locus_id in self._d


class _ReconBuilder:
    """LocusCache builder for the reconstruction view: built on top of the cached LOCUS JSON."""

    def __init__(self, locus_cache):
        from . import reconstruct
        self.cache = locus_cache
        self.r = reconstruct.Reconstructor(locus_cache.builder)

    def build(self, locus_id):
        return self.r.run(locus_id, self.cache.get(locus_id))


def _filters(args) -> dict:
    f = {k: args.get(k) for k in FILTERS if args.get(k) not in (None, "")}
    if "min_carriers" in f:
        try:
            f["min_carriers"] = int(f["min_carriers"])
        except ValueError:
            f.pop("min_carriers")
    return f


_scan = {"t": 0.0, "root": None, "found": {}}
_scan_lock = threading.Lock()
SCAN_TTL = 15.0      # s: the overview polls every 1.5 s while a run loads; a rescan walks every run dir


def find_results_cached(root) -> dict:
    with _scan_lock:
        if _scan["root"] == str(root) and time.time() - _scan["t"] < SCAN_TTL:
            return dict(_scan["found"])
    found = find_results(root)
    with _scan_lock:
        _scan.update(t=time.time(), root=str(root), found=found)
    return dict(found)


def find_results(root) -> dict:
    """Results dirs under root (depth <= 2) -> {key: path}. A dir holding <P>.combined.txt.gz is one
    patient run; key = its path below root, collapsed to the top folder when that holds one run
    (hsc_results/PD45886_foldback2/PD45886 -> "PD45886_foldback2")."""
    root = Path(root).expanduser().resolve()
    found = {}
    for d in sorted(p for p in [root, *root.iterdir()] if p.is_dir()):
        if any(d.glob("*.combined.txt.gz")):
            found[d.name] = d
            continue
        if d == root:
            continue
        subs = sorted(s for s in d.iterdir() if s.is_dir() and any(s.glob("*.combined.txt.gz")))
        for s in subs:
            found[d.name if len(subs) == 1 else f"{d.name}~{s.name}"] = s
    return found


class Patient:
    """One results dir: Dataset + LocusBuilder + LRU, built in the background on first open."""

    def __init__(self, key, path):
        self.key, self.path = key, path
        self.state, self.error = "idle", None      # idle | loading | ready | error
        self.ds = self.cache = self.recon = None
        self._lock = threading.Lock()
        self._stale_since = None       # (source stamp, first seen) while a loaded run's files differ from its cache

    def start(self, shared, pool, reload=False):
        with self._lock:
            if self.state == "loading" or (self.state == "ready" and not reload):
                return
            self.state, self.error = "loading", None
        pool.submit(self._load, shared)

    RELOAD_SETTLE = 60.0   # s the changed files must stay unchanged first (results are copied in from the farm)

    def reload_if_stale(self, summary, shared, pool) -> None:
        """Results re-copied under a loaded run: rebuild once the new files have settled."""
        if self.state not in ("ready", "error") or summary.get("cache") != "stale":
            self._stale_since = None
            return
        from . import crossrun
        from .data import _sources
        st = crossrun._stamp(*_sources(self.path, summary["patient"]).values())
        if self._stale_since is None or self._stale_since[0] != st:
            self._stale_since = (st, time.time())
        elif time.time() - self._stale_since[1] >= self.RELOAD_SETTLE:
            self._stale_since = None
            print(f"{self.key}: results changed on disk, reloading", flush=True)
            self.start(shared, pool, reload=True)

    def _load(self, shared):
        from . import data, locus
        try:
            ds = data.Dataset(self.path)
            shared.warm(ds)
            ds.meta()            # memoized run summary, so the run overview never computes it
            self.cache = LocusCache(locus.LocusBuilder(ds, shared.genome, shared.align, shared.lib, shared.cfg))
            self.recon = LocusCache(_ReconBuilder(self.cache), size=12)
            self.ds = ds
            self.state = "ready"
            print(f"{self.key}: ready ({ds.n_loci:,} loci)", flush=True)
        except Exception as e:  # noqa: BLE001 - reported on the index page
            self.state, self.error = "error", f"{type(e).__name__}: {e}"
            print(f"{self.key}: load failed: {self.error}", flush=True)

    def info(self) -> dict:
        """Overview row. Counts come from crossrun.run_summary (memoized on file stamps), so the list
        shows every run without loading any of them."""
        from . import crossrun
        d = {"key": self.key, "path": str(self.path), "state": self.state, "error": self.error,
             "prepared": (self.path / ".review").is_dir()}
        try:
            d.update(crossrun.run_summary(self.path))
        except Exception as e:  # noqa: BLE001 - one broken run must not take the list down
            d["summary_error"] = f"{type(e).__name__}: {e}"
        return d


class Shared:
    """Genome, RTE library and numba kernels: loaded once, used by every patient."""

    def __init__(self, cfg):
        from . import align, genome, rte
        self.cfg, self.align = cfg, align
        self.genome = genome.Genome(cfg)
        self.lib = rte.get_library(cfg.rte_library)
        from . import gmap
        gmap.start_loading(cfg)      # hs1 minimap2 index for genome-wide mate placement (background)
        self._warm, self._lock = False, threading.Lock()

    def warm(self, ds):
        from . import locus
        with self._lock:
            if self._warm:
                return
            t = time.time()
            self.align.warmup()
            # first lift loads the chain (~4 s); first rmsk/transcripts open the tabix files
            rows = ds.list_loci(limit=1)[1]
            if rows:
                lf = locus.lift_locus(self.genome, ds.get(rows[0]["id"]), ds.assembly)
                if lf["contig"]:
                    self.genome.rmsk(lf["contig"], lf["start"], lf["start"] + 1)
                    self.genome.transcripts(lf["contig"], lf["start"], lf["start"] + 1)
            self._warm = True
            print(f"warm-up (numba, chain, tabix) {time.time() - t:.1f}s", flush=True)


WATCH_EVERY = 30.0


def create_app(results_root, cfg=config.DEFAULT, prefetch=True, preload=(), watch_runs=True):
    shared = Shared(cfg)
    patients = {k: Patient(k, p) for k, p in find_results(results_root).items()}
    loader = ThreadPoolExecutor(max_workers=1, thread_name_prefix="load")   # one cache build at a time
    pre = ThreadPoolExecutor(max_workers=1, thread_name_prefix="prefetch")
    open_all = "all" in preload             # --open all: every run now, and runs copied in later
    for k in (patients if open_all else preload):
        if k in patients:
            patients[k].start(shared, loader)

    def watch():
        """Every WATCH_EVERY s: pick up runs copied in (and open them under --open all), and rebuild a
        loaded run whose results were replaced on disk once they have settled."""
        while True:
            time.sleep(WATCH_EVERY)
            try:
                for k, p in find_results_cached(results_root).items():
                    if k not in patients:
                        patients[k] = Patient(k, p)
                        if open_all:
                            patients[k].start(shared, loader)
                for pt in list(patients.values()):
                    pt.reload_if_stale(pt.info(), shared, loader)
            except Exception as e:  # noqa: BLE001 - the watcher must outlive one bad run dir
                print(f"watcher: {e!r}", flush=True)

    if watch_runs:
        threading.Thread(target=watch, daemon=True, name="run-watcher").start()

    app = Flask(__name__, static_folder=None)
    app.config["patients"] = patients

    def ready(key) -> Patient:
        pt = patients.get(key)
        if pt is None:
            abort(404, description=f"unknown patient {key}")
        if pt.state != "ready":
            abort(409, description=f"{key} is {pt.state}; open it from the patient list")
        return pt

    @app.after_request
    def no_cache(resp):
        resp.headers["Cache-Control"] = "no-cache, no-store, must-revalidate"   # never stale JS / JSON
        return resp

    @app.after_request
    def display_terms(resp):
        # Display-only renames of pipeline wording, applied to every JSON payload so each view
        # (list, locus, tree, somatic review, raw table columns) shows the same term. The stored
        # results and the TSV export keep the pipeline's original text.
        if resp.mimetype == "application/json" and not resp.direct_passthrough:
            body = resp.get_data()
            for old, new in _DISPLAY_TERMS:
                body = body.replace(old, new)
            resp.set_data(body)
        return resp

    @app.errorhandler(HTTPException)
    def http_error(e):
        return jsonify({"error": e.description or e.name}), e.code

    @app.errorhandler(Exception)
    def any_error(e):
        app.logger.exception("unhandled error")
        return jsonify({"error": f"{type(e).__name__}: {e}"}), 500

    # ---- patient list
    @app.get("/")
    def home():
        return send_from_directory(STATIC, "home.html")

    @app.get("/static/<path:name>")
    def static_files(name):
        return send_from_directory(STATIC, name)

    @app.get("/api/patients")
    def list_patients():
        # rescan (at most every SCAN_TTL s) so runs copied in after startup appear without a restart
        for k, p in find_results_cached(results_root).items():
            if k not in patients:
                patients[k] = Patient(k, p)
                if open_all:
                    patients[k].start(shared, loader)
        return jsonify([pt.info() for pt in patients.values()])

    # ---- cross-patient secondary review: first-pass TP LINE / ALU / SVA calls awaiting / carrying their
    # second sign-off (reads the .review/ sqlite files; no run has to be loaded)
    @app.get("/somatic")
    def somatic_page():
        return send_from_directory(STATIC, "somatic.html")

    @app.get("/api/somatic_reviews")
    def somatic_reviews():
        from . import crossrun
        for k, p in find_results_cached(results_root).items():
            if k not in patients:
                patients[k] = Patient(k, p)
        return jsonify(crossrun.secondary_reviews(patients))

    @app.post("/api/patients/<key>/open")
    def open_patient(key):
        pt = patients.get(key)
        if pt is None:
            abort(404, description=f"unknown patient {key}")
        pt.start(shared, loader)
        return jsonify(pt.info())

    # ---- one patient, mounted at /p/<key>/ (the frontend uses relative URLs)
    @app.get("/p/<key>")
    def patient_slash(key):
        return redirect(f"/p/{key}/")

    @app.get("/p/<key>/")
    def index(key):
        if key not in patients:
            abort(404, description=f"unknown patient {key}")
        if patients[key].state != "ready":
            return redirect(f"/#open={key}")
        return send_from_directory(STATIC, "index.html")

    @app.get("/p/<key>/api/meta")
    def meta(key):
        ds = ready(key).ds
        return jsonify(dict(ds.meta(), key=key, annotation_classes=ds.annotation_classes()))

    @app.get("/p/<key>/api/loci")
    def loci(key):
        ds = ready(key).ds
        f = _filters(request.args)
        try:
            offset = int(request.args.get("offset", 0))
            limit = min(int(request.args.get("limit", 100)), 5000)
        except ValueError:
            abort(400, description="offset/limit must be integers")
        total, rows = ds.list_loci(offset=offset, limit=limit, **f)
        return jsonify({"total": total, "rows": rows})

    @app.get("/p/<key>/api/locus/<path:locus_id>")
    def get_locus(key, locus_id):
        pt = ready(key)
        ds, cache = pt.ds, pt.cache
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        f = _filters(request.args)
        t = time.time()
        cached = cache.has(locus_id)
        obj = dict(cache.get(locus_id))
        prev_id, next_id, idx, total = ds.neighbours(locus_id, **f)
        obj.update(prev_id=prev_id, next_id=next_id, index=idx, total=total,
                   review=ds.get_review(locus_id) or {"verdict": "", "note": ""},
                   annotation_override=ds.get_annotation(locus_id),
                   somatic=ds.get_somatic(locus_id))
        obj["timings"] = dict(obj.get("timings", {}), request_ms=round((time.time() - t) * 1000), cached=cached)
        if prefetch and next_id and not cache.has(next_id):
            pre.submit(_safe, cache.get, next_id)
        return jsonify(obj)

    @app.get("/p/<key>/api/reconstruct/<path:locus_id>")
    def get_reconstruction(key, locus_id):
        """Somatic review only: insert reconstruction vs the young-element consensuses (reconstruct.py)."""
        pt = ready(key)
        ds = pt.ds
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        som = ds.get_somatic(locus_id)
        if not som:
            return jsonify({"error": f"{locus_id} is not in this run's somatic table: the reconstruction "
                                     "tool is for somatic review only"}), 404
        t = time.time()
        cached = pt.recon.has(locus_id)
        obj = dict(pt.recon.get(locus_id))
        obj.update(review=ds.get_review(locus_id) or {"verdict": "", "note": ""}, somatic=som,
                   annotation_override=ds.get_annotation(locus_id))
        obj["timings"] = dict(obj.get("timings", {}), request_ms=round((time.time() - t) * 1000), cached=cached)
        return jsonify(obj)

    @app.get("/p/<key>/api/tree")
    def tree_view(key):
        from . import tree
        v = [x for x in (request.args.get("verdicts") or "TP").split(",") if x]
        return jsonify(tree.build(ready(key).ds, verdicts=v, cfg=cfg))

    @app.post("/p/<key>/api/review/<path:locus_id>")
    def review(key, locus_id):
        ds = ready(key).ds
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        body = request.get_json(force=True, silent=True) or {}
        try:
            ds.set_review(locus_id, body.get("verdict", "") or "", body.get("note", "") or "")
        except ValueError as e:
            return jsonify({"ok": False, "error": str(e)}), 400
        return jsonify({"ok": True, "review": ds.get_review(locus_id)})

    @app.post("/p/<key>/api/review2/<path:locus_id>")
    def review2(key, locus_id):
        """Second sign-off (first verdict must be TP on a LINE / ALU / SVA call). Body {"verdict","note"}."""
        ds = ready(key).ds
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        body = request.get_json(force=True, silent=True) or {}
        try:
            ds.set_review2(locus_id, body.get("verdict", "") or "", body.get("note", "") or "")
        except ValueError as e:
            return jsonify({"ok": False, "error": str(e)}), 400
        return jsonify({"ok": True, "review": ds.get_review(locus_id)})

    @app.post("/p/<key>/api/annotation/<path:locus_id>")
    def annotation(key, locus_id):
        """Reviewer annotation override. Body {"class": str, "note": str, "base_updated": str|null}; class
        and note both '' clears it. base_updated (the "updated" the page loaded) makes a stale tab get 409."""
        from .data import StaleAnnotation
        ds = ready(key).ds
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        body = request.get_json(force=True, silent=True) or {}
        kw = {"expected_updated": body["base_updated"]} if "base_updated" in body else {}
        try:
            cur = ds.set_annotation(locus_id, body.get("class", ""), body.get("note", ""), **kw)
        except StaleAnnotation as e:
            return jsonify({"ok": False, "error": str(e), "current": e.current}), 409
        except ValueError as e:
            return jsonify({"ok": False, "error": str(e)}), 400
        # the class decides whether a second sign-off is needed: hand back the re-derived review state
        return jsonify({"ok": True, "annotation_override": cur, "review": ds.get_review(locus_id)})

    @app.get("/p/<key>/api/reviews.tsv")
    def export_reviews(key):
        """Verdicts + reviewer annotations with the pipeline columns next to them (TSV download)."""
        ds = ready(key).ds
        cols = ds.EXPORT_COLUMNS

        def cell(v):
            return "" if v is None else str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")
        lines = ["\t".join(cols)] + ["\t".join(cell(r[c]) for c in cols) for r in ds.export_reviews()]
        return Response("\n".join(lines) + "\n", mimetype="text/tab-separated-values",
                        headers={"Content-Disposition": f'attachment; filename="{ds.patient}.reviews.tsv"'})

    @app.get("/p/<key>/<path:name>")
    def patient_files(key, name):
        # frontend assets resolve next to the page (style.css, app.js, util.js, api.js, ...)
        if name.startswith("api/") or not (STATIC / name).is_file():
            return jsonify({"error": f"not found: {name}"}), 404
        return send_from_directory(STATIC, name)

    return app


def _safe(fn, *a):
    try:
        fn(*a)
    except Exception as e:  # noqa: BLE001 - prefetch must never crash the server
        print(f"prefetch failed: {e!r}", flush=True)


def serve(results_root, host="127.0.0.1", port=5055, preload=()):
    app = create_app(results_root, preload=preload)
    print(f"serving {len(app.config['patients'])} patient runs under {results_root} on http://{host}:{port}/", flush=True)
    app.run(host=host, port=port, threaded=True, debug=False)
