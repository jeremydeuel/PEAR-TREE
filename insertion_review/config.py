"""Paths for the insertion review app (local workstation)."""
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
REFS = Path("/Users/jeremy/Documents/insertion_review_refs")


@dataclass(frozen=True)
class Config:
    hs1_2bit: Path = REFS / "hs1.2bit"
    chains: dict = field(default_factory=lambda: {
        "GRCh38": REFS / "hg38ToHs1.over.chain.gz",
        "GRCh37": Path.home() / ".pyliftover" / "hg19ToHs1.over.chain.gz",
    })
    rmsk_out: Path = Path("/Users/jeremy/Documents/rates_and_mpn_trees/mpn_trees/annot_support/hs1.repeatMasker.out.gz")
    gtf: Path = REFS / "hs1.ncbiRefSeq.gtf.gz"
    rte_library: Path = REPO / "resources" / "rte_library"
    prepared_dir: Path = REFS / "prepared"
    patients_dir: Path = REPO / "patients"            # patients/<organ>/<P>/<P>.tree
    # the main checkout's patients/ is the one kept current (new donors land there first)
    extra_patients_dirs: tuple = (Path.home() / "Documents" / "PEAR_TREE" / "patients",)
    tp53_index: Path = Path.home() / "Documents" / "TP53_HSPC_trees" / "index.tsv"
    view400: int = 400
    view40k: int = 40_000
    clip_window: int = 20_000


DEFAULT = Config()
