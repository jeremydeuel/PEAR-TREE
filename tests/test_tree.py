"""Newick parsing + MRCA placement for the tree page. Run: venv/bin/python tests/test_tree.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from insertion_review import tree  # noqa: E402


def test_place():
    root = tree.parse_newick("((A:1,B:2)x:3,(C:1,(D:1,E:1):2):1);")
    nodes, parent, tipsets = tree._index(root)
    p = tree.place(["A", "B"], nodes, tipsets)
    assert p["monophyletic"] and p["clade_size"] == 2 and nodes[p["node"]]["name"] == "x"
    p = tree.place(["E"], nodes, tipsets)
    assert p["monophyletic"] and nodes[p["node"]]["name"] == "E"
    p = tree.place(["A", "C"], nodes, tipsets)          # spans the root
    assert not p["monophyletic"] and p["node"] == 0 and set(p["extra"]) == {"B", "D", "E"}
    p = tree.place(["Z"], nodes, tipsets)
    assert p["node"] is None and p["missing"] == ["Z"]


def test_real_tree():
    root = tree.parse_newick(open("patients/peripheral_blood/PD51635/PD51635.tree").read())
    nodes, parent, tipsets = tree._index(root)
    assert len(tipsets[0]) == 117
    t53 = tree.tp53_clades("PD51635", set(tipsets[0]))
    assert {t["change"] for t in t53} >= {"p.L130F"} and all(not t["tips_missing"] for t in t53)


if __name__ == "__main__":
    test_place(); test_real_tree(); print("ok")
