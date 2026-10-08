"""CLI: python -m insertion_review {prep-refs | prep --results DIR | serve --results DIR [--port] [--host]}"""
import argparse
import sys


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m insertion_review")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep-refs", help="bgzip+tabix hs1 RepeatMasker and transcripts (once)")
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("prep", help="build the per-patient SQLite cache")
    p.add_argument("--results", required=True)
    p.add_argument("--force", action="store_true", help="rebuild even if the cache is fresh")
    p = sub.add_parser("serve", help="run the review web app")
    p.add_argument("--results", required=True)
    p.add_argument("--port", type=int, default=5055)
    p.add_argument("--host", default="127.0.0.1")
    a = ap.parse_args(argv)

    if a.cmd == "prep-refs":
        from .genome import prep_refs
        prep_refs(force=a.force)
    elif a.cmd == "prep":
        from .data import Dataset
        ds = Dataset(a.results, rebuild=a.force)
        print(f"{ds.patient} ({ds.assembly}): {ds.n_loci:,} reviewable loci; cache {ds.db_path}")
    elif a.cmd == "serve":
        from .server import serve
        serve(a.results, host=a.host, port=a.port)
    return 0


if __name__ == "__main__":
    sys.exit(main())
