# PEAR-TREE - mouse (GRCm38) element classes in tools/annotate_v2.py
#
# PT_ASSEMBLY=GRCm38 turns on the B1 / B2 / ERVK classes (annotate_v2.MOUSE, read at import, so
# each case runs annotate_v2 in a subprocess with its own environment). mm10 RepeatMasker files
# B1 under SINE/Alu: without the mouse rule a B1 call reads as ALU. Human runs must not change.
#
# Run with:  python -m pytest test/test_annotate_mouse_classes.py   (from the repo root; needs
# src/config.py, as every annotate test)
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# conclusion strings in the shapes _element_conclusion() writes: Dfam hit str() = "model strand
# (start-end|len)", rmsk str() = "repName|repFamily|repClass|strand"
CASES = {
    "polyA <- B1_Mus1 + (3-130|148)": ("RTE_other", "B1"),
    "B1_Mm|Alu|SINE|+(+) <- polyA": ("ALU", "B1"),
    "PB1D10 - (1-120|140) -> polyA": ("RTE_other", "B1"),
    "polyA <- B2_Mm1a + (10-180|193)": ("RTE_other", "B2"),
    "IAPLTR1_Mm + (1-300|367) <- IAPEz-int + (6000-6481|6481)": ("RTE_other", "ERVK"),
    "ETnERV3 - (1-500|5808) -> RLTRETN_Mm|ERVK|LTR|-(-)": ("RTE_other", "ERVK"),
    "L1MdTf_I_3end + (700-987|993) -> polyA": ("LINE1", "LINE1"),
    "polyA <- B1_Mur4 + (1-120|150)": ("RTE_other", "B1"),
    "B3 + (1-200|240) -> polyA": ("RTE_other", "B2"),
    "ERVB7_1-LTR_MM - (1-300|500) -> polyA": ("RTE_other", "ERVK"),
    "RLTR10|ERVK|LTR|+(+) <- polyA": ("RTE_other", "ERVK"),
    "Lx2B_3end + (1-500|900) -> polyA": ("RTE_other", "LINE1"),
    "polyA <- B4A + (1-200|250)": ("RTE_other", "RTE_other"),
    "MTA_Mm + (1-300|400) -> polyA": ("RTE_other", "RTE_other"),
    "polyA <- AluYa5 + (1-280|311)": ("ALU", "ALU"),
    "L1HS + (5900-6000|6064) -> polyA": ("LINE1", "LINE1"),
    "artefact": ("artefact", "artefact"),
    "unknown (unmapped complex insertion)": ("unknown", "unknown"),
}

PROBE = """
import json, sys
sys.path.insert(0, 'tools')
import annotate_v2 as a
cases = json.loads(sys.stdin.read())
print(json.dumps({c: a.VariantAnnotationContainer.element_class(c) for c in cases}))
print(json.dumps([a.MOUSE, list(a.ELEMENT_CLASSES)]))
"""


def classes(assembly):
    env = dict(os.environ, PYTHONPATH=ROOT)
    env.pop("PT_ASSEMBLY", None)
    if assembly:
        env["PT_ASSEMBLY"] = assembly
    out = subprocess.run([sys.executable, "-c", PROBE], input=json.dumps(list(CASES)), env=env,
                         cwd=ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
    return json.loads(out[-2]), json.loads(out[-1])


def test_human_unchanged():
    for asm in (None, "GRCh38", "GRCh37"):
        got, (mouse, elems) = classes(asm)
        assert not mouse and elems == ["ALU", "LINE1", "SVA", "RTE_other"]
        assert got == {c: v[0] for c, v in CASES.items()}, asm


def test_mouse_classes():
    got, (mouse, elems) = classes("GRCm38")
    assert mouse and {"B1", "B2", "ERVK"} <= set(elems)
    assert got == {c: v[1] for c, v in CASES.items()}


if __name__ == "__main__":
    test_human_unchanged()
    test_mouse_classes()
    print("ok")
