"""Cross-patient somatic review list: every run's reviewer verdicts (TP / unsure by default) joined to its
somatic xlsx row, read straight from the `.review/` sqlite files -- no run needs to be loaded.

`<run>/.review/<P>.reviews.sqlite` (verdicts), `<P>.somatic.sqlite` (the xlsx sidecar, built when the run
is first opened) and `<P>.sqlite` (the locus cache, for loci that are not in the somatic xlsx).
A run whose sidecars do not exist yet contributes nothing until it has been opened once."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from .data import find_patient, locus_ok

# somatic xlsx columns carried into the list (the full row stays on the locus page)
SOMATIC_COLS = ("tier", "tier_note", "element_class", "element", "tprt_call", "tprt_score", "kind",
                "joint_class", "joint_best", "n_carriers", "carriers", "min_P_carrier", "carrier_vaf_mean",
                "n_noncarriers_with_alt", "tsd_len", "polya_len", "site_region", "site_gene", "conclusion")


def _ro(path: Path):
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=10)
    con.row_factory = sqlite3.Row
    return con


def run_rows(key: str, path: Path, verdicts: tuple[str, ...]) -> list[dict]:
    """Reviewed loci of one run with a verdict in `verdicts`, in the run's somatic-xlsx order
    (then locus order for loci outside the xlsx)."""
    try:
        patient = find_patient(path)
    except FileNotFoundError:
        return []
    rv = path / ".review" / f"{patient}.reviews.sqlite"
    if not rv.exists():
        return []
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
        out.append(d)
    big = 1 << 40
    out.sort(key=lambda d: (not d["somatic"], d["xlsx_row"] if d["xlsx_row"] is not None else big,
                            d["ord"] if d["ord"] is not None else big, d["id"]))
    return out


def somatic_reviews(patients: dict, verdicts=("TP", "unsure"), somatic_only=True) -> dict:
    """{"rows": [...], "runs": [{"key","patient","state","n"}]} over every run (patients = {key: Patient})."""
    rows, runs = [], []
    for key, pt in patients.items():
        rr = run_rows(key, Path(pt.path), tuple(verdicts))
        if somatic_only:
            rr = [r for r in rr if r["somatic"]]
        for r in rr:
            r["state"] = pt.state
        rows += rr
        runs.append({"key": key, "state": pt.state, "n": len(rr),
                     "prepared": (Path(pt.path) / ".review").is_dir()})
    return {"rows": rows, "runs": runs}
