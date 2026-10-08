"""Flask app (SPEC.md "HTTP API"). Local only: binds 127.0.0.1 by default."""
from __future__ import annotations

import threading
import time
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from flask import Flask, abort, jsonify, request, send_from_directory
from werkzeug.exceptions import HTTPException

from . import config

STATIC = Path(__file__).resolve().parent / "static"
FILTERS = ("q", "cls", "call", "min_carriers", "reviewed", "sort", "somatic")


class LocusCache:
    """Thread-safe LRU of built LOCUS JSON (filter-independent part); one build per id at a time."""

    def __init__(self, builder, size=64):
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


def _filters(args) -> dict:
    f = {k: args.get(k) for k in FILTERS if args.get(k) not in (None, "")}
    if "min_carriers" in f:
        try:
            f["min_carriers"] = int(f["min_carriers"])
        except ValueError:
            f.pop("min_carriers")
    return f


def create_app(results_dir, cfg=config.DEFAULT, warm=True, prefetch=True):
    from . import align, data, genome, locus, rte

    ds = data.Dataset(results_dir)
    g = genome.Genome(cfg)
    lib = rte.get_library(cfg.rte_library)
    if warm:
        t = time.time()
        align.warmup()
        # first lift loads the chain (~4 s); first rmsk/transcripts open the tabix files
        rows = ds.list_loci(limit=1)[1]
        if rows:
            d = ds.get(rows[0]["id"])
            lf = locus.lift_locus(g, d, ds.assembly)
            if lf["contig"]:
                g.rmsk(lf["contig"], lf["start"], lf["start"] + 1)
                g.transcripts(lf["contig"], lf["start"], lf["start"] + 1)
        print(f"warm-up (numba, chain, tabix) {time.time() - t:.1f}s", flush=True)
    builder = locus.LocusBuilder(ds, g, align, lib, cfg)
    cache = LocusCache(builder)
    pre = ThreadPoolExecutor(max_workers=1, thread_name_prefix="prefetch")

    app = Flask(__name__, static_folder=None)
    app.config["dataset"] = ds
    app.config["cache"] = cache

    @app.get("/")
    def index():
        return send_from_directory(STATIC, "index.html")

    @app.get("/static/<path:name>")
    def static_files(name):
        return send_from_directory(STATIC, name)

    @app.get("/<path:name>")
    def root_files(name):
        # frontend assets resolve at the root (style.css, app.js, util.js, api.js, tracks.js, views.js)
        if name.startswith("api/") or not (STATIC / name).is_file():
            return jsonify({"error": f"not found: /{name}"}), 404
        return send_from_directory(STATIC, name)

    @app.after_request
    def no_cache(resp):
        resp.headers["Cache-Control"] = "no-cache, no-store, must-revalidate"   # never stale JS / JSON
        return resp

    @app.errorhandler(HTTPException)
    def http_error(e):
        return jsonify({"error": e.description or e.name}), e.code

    @app.errorhandler(Exception)
    def any_error(e):
        app.logger.exception("unhandled error")
        return jsonify({"error": f"{type(e).__name__}: {e}"}), 500

    @app.get("/api/meta")
    def meta():
        return jsonify(ds.meta())

    @app.get("/api/loci")
    def loci():
        f = _filters(request.args)
        try:
            offset = int(request.args.get("offset", 0))
            limit = min(int(request.args.get("limit", 100)), 5000)
        except ValueError:
            abort(400, description="offset/limit must be integers")
        total, rows = ds.list_loci(offset=offset, limit=limit, **f)
        return jsonify({"total": total, "rows": rows})

    @app.get("/api/locus/<path:locus_id>")
    def get_locus(locus_id):
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        f = _filters(request.args)
        t = time.time()
        cached = cache.has(locus_id)
        obj = dict(cache.get(locus_id))
        prev_id, next_id, idx, total = ds.neighbours(locus_id, **f)
        obj.update(prev_id=prev_id, next_id=next_id, index=idx, total=total,
                   review=ds.get_review(locus_id) or {"verdict": "", "note": ""},
                   somatic=ds.get_somatic(locus_id))
        obj["timings"] = dict(obj.get("timings", {}), request_ms=round((time.time() - t) * 1000), cached=cached)
        if prefetch and next_id and not cache.has(next_id):
            pre.submit(_safe, cache.get, next_id)
        return jsonify(obj)

    @app.get("/api/tree")
    def tree_view():
        from . import tree
        v = [x for x in (request.args.get("verdicts") or "TP").split(",") if x]
        return jsonify(tree.build(ds, verdicts=v, cfg=cfg))

    @app.post("/api/review/<path:locus_id>")
    def review(locus_id):
        if not ds.has(locus_id):
            return jsonify({"error": f"unknown locus {locus_id}"}), 404
        body = request.get_json(force=True, silent=True) or {}
        try:
            ds.set_review(locus_id, body.get("verdict", "") or "", body.get("note", "") or "")
        except ValueError as e:
            return jsonify({"ok": False, "error": str(e)}), 400
        return jsonify({"ok": True})

    return app


def _safe(fn, *a):
    try:
        fn(*a)
    except Exception as e:  # noqa: BLE001 - prefetch must never crash the server
        print(f"prefetch failed: {e!r}", flush=True)


def serve(results_dir, host="127.0.0.1", port=5055):
    app = create_app(results_dir)
    print(f"serving {results_dir} on http://{host}:{port}/", flush=True)
    app.run(host=host, port=port, threaded=True, debug=False)
