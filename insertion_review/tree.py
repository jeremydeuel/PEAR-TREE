"""Patient phylogeny with the manually reviewed insertions and the TP53-mutant clades placed on it.

Tree: Newick `<P>.tree` (results dir first, then `<repo>/patients/*/<P>/<P>.tree`, then the main checkout's patients/); tip names are the
colony ids used by genotype2 (`p_<colony>` columns of `<P>.joint.tsv`). Branch lengths = SNVs.
TP53: `~/Documents/TP53_HSPC_trees/index.tsv` rows of the patient (tips listed per variant).
An insertion is placed on the branch above the MRCA of its carriers (joint.tsv `carriers`, else the
somatic xlsx `carriers`); `monophyletic` is False when that clade holds tips that are not carriers.
"""
from __future__ import annotations

import csv
from pathlib import Path

from . import config


def parse_newick(text: str) -> dict:
    """{'name','len','children'} nested dicts; tolerant of internal labels and missing lengths."""
    s = text.strip().rstrip(";")
    i = 0

    def node():
        nonlocal i
        children = []
        if s[i] == "(":
            i += 1
            while True:
                children.append(node())
                if s[i] == ",":
                    i += 1
                    continue
                if s[i] == ")":
                    i += 1
                    break
                raise ValueError(f"newick: unexpected {s[i]!r} at {i}")
        j = i
        while i < len(s) and s[i] not in ",():":
            i += 1
        name = s[j:i].strip().strip("'") or None
        length = 0.0
        if i < len(s) and s[i] == ":":
            i += 1
            j = i
            while i < len(s) and s[i] not in ",()":
                i += 1
            length = float(s[j:i] or 0)
        return {"name": name, "len": length, "children": children}

    return node()


def find_tree(results_dir, patient, cfg=config.DEFAULT) -> Path | None:
    p = Path(results_dir) / f"{patient}.tree"
    if p.exists():
        return p
    for d in (cfg.patients_dir, *cfg.extra_patients_dirs):
        hits = sorted(d.glob(f"*/{patient}/{patient}.tree"))
        if hits:
            return hits[0]
    return None


def tp53_clades(patient, tips: set, cfg=config.DEFAULT) -> list[dict]:
    """TP53 variants of this patient from the TP53_HSPC_trees index (only tips present in the tree)."""
    idx = cfg.tp53_index
    if not idx.exists():
        return []
    out = []
    with open(idx, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if patient not in (r.get("pd_id") or "").replace("+", " ").split():
                continue
            ts = [t.strip() for t in (r.get("tips") or "").split(",") if t.strip()]
            out.append({"gene": r.get("gene") or "TP53", "change": r.get("protein_change") or "",
                        "mutation_id": r.get("mutation_id") or "", "clade_type": r.get("clade_type") or "",
                        "coding": (r.get("coding") or "").lower() != "no",
                        "nested_in": r.get("nested_in") or "", "tips": [t for t in ts if t in tips],
                        "tips_missing": [t for t in ts if t not in tips], "source": str(idx)})
    return out


def _index(root):
    """Pre-order ids; per node: parent, tip set."""
    nodes, parent, tipsets = [], {}, {}

    def walk(n, par):
        nid = len(nodes)
        n["id"] = nid
        nodes.append(n)
        parent[nid] = par
        if not n["children"]:
            tipsets[nid] = frozenset([n["name"]])
        else:
            acc = set()
            for c in n["children"]:
                acc |= tipsets[walk(c, nid)]
            tipsets[nid] = frozenset(acc)
        return nid

    walk(root, None)
    return nodes, parent, tipsets


def place(carriers, nodes, tipsets) -> dict:
    """Smallest clade containing all carriers (in-tree ones)."""
    cs = frozenset(c for c in carriers if c in tipsets[0])
    if not cs:
        return {"node": None, "monophyletic": False, "extra": [], "missing": sorted(carriers)}
    best = 0
    for nid in range(len(nodes)):      # pre-order: deeper nodes come later; keep the smallest superset
        if cs <= tipsets[nid] and len(tipsets[nid]) <= len(tipsets[best]):
            best = nid
    extra = sorted(tipsets[best] - cs)
    return {"node": best, "monophyletic": not extra, "extra": extra,
            "missing": sorted(set(carriers) - cs), "clade_size": len(tipsets[best])}


def build(ds, verdicts=("TP",), cfg=config.DEFAULT) -> dict:
    path = find_tree(ds.results_dir, ds.patient, cfg)
    if path is None:
        return {"patient": ds.patient, "tree": None, "error": f"no {ds.patient}.tree in the results dir or patients/"}
    root = parse_newick(path.read_text())
    nodes, parent, tipsets = _index(root)
    tips = set(tipsets[0])
    tp53 = tp53_clades(ds.patient, tips, cfg)
    for t in tp53:
        t.update(place(t["tips"], nodes, tipsets)) if t["tips"] else t.update(node=None, monophyletic=False)

    ins = []
    for rv in ds.reviews(verdicts):
        lid = rv["locus"]
        if not ds.has(lid):
            continue
        rec = ds.get(lid)
        so = ds.get_somatic(lid) or {}
        a = rec.get("annotation") or {}
        joint = rec.get("joint") or {}
        carriers, src = list(joint.get("carriers") or []), "joint.tsv"
        if not carriers and so.get("carriers"):
            carriers, src = [c.strip() for c in str(so["carriers"]).split(",") if c.strip()], "somatic xlsx"
        p = place(carriers, nodes, tipsets)
        in_tp53 = [t["change"] for t in tp53 if t.get("node") is not None and p["node"] is not None
                   and tipsets[p["node"]] <= tipsets[t["node"]]]
        ins.append({"id": lid, "verdict": rv["verdict"], "note": rv["note"], "carriers": carriers,
                    "verdict2": rv["verdict2"], "note2": rv["note2"], "final": rv["final"],
                    "second_required": rv["second_required"],
                    "carriers_source": src, "n_carriers": len(carriers),
                    "class": rv.get("ann_class") or a.get("class") or so.get("element_class"),
                    "class_pipeline": a.get("class") or so.get("element_class"),
                    "class_reviewer": rv.get("ann_class") or None,
                    "element": a.get("element") or so.get("element"),
                    "conclusion": a.get("conclusion") or so.get("conclusion"),
                    "kind": so.get("kind") or rec.get("kind"), "tier": so.get("tier"),
                    "in_tp53_clade": in_tp53, **p})

    def js(n):
        return {"id": n["id"], "name": n["name"], "len": n["len"], "children": [js(c) for c in n["children"]]}

    return {"patient": ds.patient, "tree_file": str(path), "n_tips": len(tips), "tree": js(root),
            "tp53": tp53, "insertions": ins, "verdicts": list(verdicts)}
