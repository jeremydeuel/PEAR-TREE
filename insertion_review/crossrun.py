"""Cross-patient somatic review list + the run overview's per-run summary (both memoized): every run's reviewer verdicts (TP / unsure by default) joined to its
somatic xlsx row, read straight from the `.review/` sqlite files -- no run needs to be loaded.

`<run>/.review/<P>.reviews.sqlite` (verdicts), `<P>.somatic.sqlite` (the xlsx sidecar, built when the run
is first opened) and `<P>.sqlite` (the locus cache, for loci that are not in the somatic xlsx).
A run whose sidecars do not exist yet contributes nothing until it has been opened once."""
from __future__ import annotations

import json
import sqlite3
import threading
from pathlib import Path

from .data import _fingerprint, _sources, find_patient, locus_ok

# Both pages poll every run; every answer is memoized on the (size, mtime) of the files it was read from,
# so a repeat costs a few stat() calls and a verdict saved anywhere invalidates exactly that run.
_memo: dict = {}
_memo_lock = threading.Lock()


def _stamp(*paths) -> tuple:
    out = []
    for p in paths:
        try:
            st = Path(p).stat()
            out.append((st.st_size, st.st_mtime_ns))
        except FileNotFoundError:
            out.append(None)
    return tuple(out)


def _memoized(key, stamp, fn):
    with _memo_lock:
        hit = _memo.get(key)
        if hit is not None and hit[0] == stamp:
            return hit[1]
    val = fn()
    with _memo_lock:
        _memo[key] = (stamp, val)
    return val


def _review_files(path: Path, patient: str) -> dict:
    rd = path / ".review"
    return {"reviews": rd / f"{patient}.reviews.sqlite", "somatic": rd / f"{patient}.somatic.sqlite",
            "loci": rd / f"{patient}.sqlite"}


def run_summary(path) -> dict:
    """Overview row of one run, without loading it: patient, assembly, somatic loci and tiers (from the
    somatic sidecar), verdicts on somatic loci, and whether the locus cache must be (re)built first.
    Memoized on the sidecar / reviews / source-file stamps."""
    path = Path(path)
    try:
        patient = find_patient(path)
    except FileNotFoundError:
        return {}
    f = _review_files(path, patient)
    src = _sources(path, patient)
    stamp = _stamp(f["reviews"], f["somatic"], f["loci"], *src.values())
    return _memoized(("summary", str(path)), stamp, lambda: _summary(path, patient, f, src))


def _summary(path, patient, f, src) -> dict:
    d = {"patient": patient, "assembly": None, "n_loci": None, "somatic": None, "reviewed": None,
         "cache": "missing"}
    if f["somatic"].exists():
        con = _ro(f["somatic"])
        try:
            ids = [r[0] for r in con.execute("SELECT locus FROM somatic")]
            tiers = {}
            for r in con.execute("SELECT locus, tier FROM somatic"):
                if locus_ok(r[0]):
                    tiers[r[1]] = tiers.get(r[1], 0) + 1
        finally:
            con.close()
        ok = [i for i in ids if locus_ok(i)]
        d["n_loci"] = len(ok)
        d["somatic"] = {"n": len(ok), "tiers": dict(sorted(tiers.items(), key=lambda kv: str(kv[0])))} if ok else None
        if ok:
            d["assembly"] = "GRCh38" if all(i.startswith("chr") for i in ok[:200]) else "GRCh37"
        if f["reviews"].exists():
            con = _ro(f["reviews"])
            try:
                okset = set(ok)
                d["reviewed"] = sum(1 for r in con.execute("SELECT locus FROM reviews WHERE verdict != ''")
                                    if r[0] in okset)
            finally:
                con.close()
    if f["loci"].exists():
        try:
            con = _ro(f["loci"])
            try:
                fp = con.execute("SELECT value FROM meta WHERE key='fingerprint'").fetchone()
            finally:
                con.close()
            d["cache"] = "ok" if fp and fp[0] == _fingerprint(src) else "stale"
        except sqlite3.Error:
            d["cache"] = "stale"
    return d

# somatic xlsx columns carried into the list (the full row stays on the locus page)
SOMATIC_COLS = ("tier", "tier_note", "element_class", "element", "tprt_call", "tprt_score", "kind",
                "joint_class", "joint_best", "n_carriers", "carriers", "min_P_carrier", "carrier_vaf_mean",
                "n_noncarriers_with_alt", "tsd_len", "polya_len", "site_region", "site_gene", "conclusion")


def _ro(path: Path):
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=10)
    con.row_factory = sqlite3.Row
    return con


def run_rows(key: str, path: Path, verdicts: tuple[str, ...]) -> list[dict]:
    """Reviewed SOMATIC loci of one run with a verdict in `verdicts`, in the run's somatic-xlsx order.
    Memoized on the stamps of the three sqlite files (a new verdict / rebuilt cache invalidates it)."""
    path = Path(path)
    try:
        patient = find_patient(path)
    except FileNotFoundError:
        return []
    f = _review_files(path, patient)
    if not f["reviews"].exists():
        return []
    rows = _memoized(("rows", str(path), tuple(sorted(verdicts))), _stamp(*f.values()),
                     lambda: _run_rows(key, path, patient, verdicts))
    return [dict(r) for r in rows]          # callers annotate rows; never hand out the memo itself


def _run_rows(key, path, patient, verdicts) -> list[dict]:
    rv = path / ".review" / f"{patient}.reviews.sqlite"
    con = _ro(rv)
    try:
        q = ",".join("?" * len(verdicts))
        reviews = [dict(r) for r in con.execute(
            f"SELECT locus, verdict, note, updated, ann_class, ann_note FROM reviews WHERE verdict IN ({q})",
            verdicts)]
    finally:
        con.close()
    reviews = [r for r in reviews if locus_ok(r["locus"])]
    if not reviews:
        return []
    ids = [r["locus"] for r in reviews]
    som, loc = {}, {}
    so = path / ".review" / f"{patient}.somatic.sqlite"
    if so.exists():
        con = _ro(so)
        try:
            for i in range(0, len(ids), 500):
                chunk = ids[i:i + 500]
                for r in con.execute(f"SELECT locus, row, row_json FROM somatic WHERE locus IN ({','.join('?' * len(chunk))})", chunk):
                    som[r["locus"]] = (r["row"], json.loads(r["row_json"]))
        finally:
            con.close()
    lc = path / ".review" / f"{patient}.sqlite"
    if lc.exists():
        con = _ro(lc)
        try:
            for i in range(0, len(ids), 500):
                chunk = ids[i:i + 500]
                for r in con.execute(
                        "SELECT id, ord, class, element, tprt_call, tprt_score, joint_best, n_carriers, kind, conclusion "
                        f"FROM loci WHERE id IN ({','.join('?' * len(chunk))})", chunk):
                    loc[r["id"]] = dict(r)
        finally:
            con.close()
    out = []
    for r in reviews:
        lid = r["locus"]
        srow, s = som.get(lid, (None, None))
        l = loc.get(lid) or {}
        d = {"key": key, "patient": patient, "id": lid, "somatic": s is not None, "xlsx_row": srow,
             "verdict": r["verdict"], "note": r["note"] or "", "updated": r["updated"],
             "ann_class": r["ann_class"] or "", "ann_note": r["ann_note"] or "", "ord": l.get("ord")}
        s = s or {}
        for c in SOMATIC_COLS:
            d[c] = s.get(c)
        # loci outside the xlsx (or blank xlsx cells): the pipeline annotation from the locus cache
        for c, lc_col in (("element_class", "class"), ("element", "element"), ("tprt_call", "tprt_call"),
                          ("tprt_score", "tprt_score"), ("joint_best", "joint_best"), ("n_carriers", "n_carriers"),
                          ("kind", "kind"), ("conclusion", "conclusion")):
            if d[c] in (None, "") and l.get(lc_col) not in (None, ""):
                d[c] = l[lc_col]
        if d["somatic"]:        # only somatic insertions are reviewed; old non-somatic verdicts stay hidden
            out.append(d)
    big = 1 << 40
    out.sort(key=lambda d: (not d["somatic"], d["xlsx_row"] if d["xlsx_row"] is not None else big,
                            d["ord"] if d["ord"] is not None else big, d["id"]))
    return out


def somatic_reviews(patients: dict, verdicts=("TP", "unsure")) -> dict:
    """{"rows": [...], "runs": [{"key","patient","state","n"}]} over every run (patients = {key: Patient})."""
    rows, runs = [], []
    for key, pt in patients.items():
        rr = run_rows(key, Path(pt.path), tuple(verdicts))
        for r in rr:
            r["state"] = pt.state
        rows += rr
        runs.append({"key": key, "state": pt.state, "n": len(rr),
                     "prepared": (Path(pt.path) / ".review").is_dir()})
    return {"rows": rows, "runs": runs}
