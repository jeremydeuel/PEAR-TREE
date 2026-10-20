"""CLI: python -m insertion_review {prep-refs | build-mmi | prep --results DIR | serve [--root DIR] [--open KEY ...|all] [--port] [--host]}"""
import argparse
import sys
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m insertion_review")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep-refs", help="bgzip+tabix hs1 RepeatMasker and transcripts (once)")
    p.add_argument("--force", action="store_true")
    sub.add_parser("build-mmi", help="minimap2 -x sr index of hs1 for genome-wide mate placement (once, ~10 min, ~7 GB)")
    p = sub.add_parser("prep", help="build the per-patient SQLite cache")
    p.add_argument("--results", required=True)
    p.add_argument("--force", action="store_true", help="rebuild even if the cache is fresh")
    p = sub.add_parser("serve", help="run the review web app for every patient run under --root")
    p.add_argument("--root", default=str(Path.home() / "Documents" / "hsc_results"),
                   help="folder of results dirs (default ~/Documents/hsc_results)")
    p.add_argument("--open", nargs="*", default=[], metavar="KEY", help="load these runs at startup ('all' = every run, including ones copied in later)")
    p.add_argument("--port", type=int, default=5055)
    p.add_argument("--host", default="127.0.0.1")
    a = ap.parse_args(argv)

    if a.cmd == "prep-refs":
        from .genome import prep_refs
        prep_refs(force=a.force)
    elif a.cmd == "build-mmi":
        from .gmap import build_mmi
        print(build_mmi())
    elif a.cmd == "prep":
        from .data import Dataset
        ds = Dataset(a.results, rebuild=a.force)
        print(f"{ds.patient} ({ds.assembly}): {ds.n_loci:,} reviewable loci; cache {ds.db_path}")
    elif a.cmd == "serve":
        import resource
        # macOS soft limit is 256 fds; every run holds sqlite + tabix + BAM handles
        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        want = 8192 if hard == resource.RLIM_INFINITY else min(8192, hard)
        if soft != resource.RLIM_INFINITY and soft < want:
            resource.setrlimit(resource.RLIMIT_NOFILE, (want, hard))
        from .server import serve
        serve(a.root, host=a.host, port=a.port, preload=a.open)
    return 0


if __name__ == "__main__":
    sys.exit(main())
