#!/usr/bin/env python3
"""cluster/apply_breakpoint_cluster.py: the local-breakpoint-cluster rule and its tier_note edit."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
from apply_breakpoint_cluster import cluster_cap, cluster_features, retier  # noqa: E402


def aln(start, end, strand="+", q0=0, q1=151, contig="chr1"):
    return {"contig": contig, "start": start, "end": end, "strand": strand, "q_start": q0, "q_end": q1, "qlen": 151}


def locus(clips=(), pairs=(), ok=True):
    return {"lift": {"ok": ok, "contig": "chr1", "start": 10000, "end": 10020},
            "clips": [{"genome_hit": c} for c in clips],
            "clip_mates": [{"anchor_map": a, "mate_map": m} for a, m in pairs], "discordant_pairs": []}


class Features(unittest.TestCase):
    def test_plain_insertion_has_no_cluster(self):
        # junction reads clipped AT the site, mates in an element on another chromosome
        d = locus(clips=[aln(500, 600, contig="chr7")],
                  pairs=[(aln(9900, 10000, q1=100), aln(500, 651, contig="chr7")),
                         (aln(10020, 10120, q0=51), aln(700, 851, contig="chr7"))])
        self.assertEqual(cluster_features(d), (0, 0, 0))
        self.assertEqual(cluster_cap(cluster_features(d)), "")

    def test_cluster(self):
        # clip maps 2 kb away; two reads split at other places nearby, mates 1-2 kb away
        d = locus(clips=[aln(8000, 8090)],
                  pairs=[(aln(9700, 9798, q1=98), aln(8600, 8751, "-")),
                         (aln(9400, 9484, q1=84), aln(8100, 8251, "-")),
                         (aln(9900, 10000, q1=100), aln(8000, 8095, q0=56))])
        f = cluster_features(d)
        self.assertEqual(f, (3, 1, 3))
        self.assertIn("local breakpoint cluster: 3 other", cluster_cap(f))

    def test_needs_two_breakpoints_and_something_local(self):
        self.assertEqual(cluster_cap((1, 2, 5)), "")
        self.assertEqual(cluster_cap((4, 0, 1)), "")
        self.assertTrue(cluster_cap((2, 0, 2)))
        self.assertTrue(cluster_cap((2, 1, 0)))

    def test_nearby_breakpoints_merge_and_minus_strand_end(self):
        # a minus-strand read clipped at its query start is clipped at the alignment END
        d = locus(pairs=[(aln(9000, 9100, "-", q0=51), aln(9000, 9151)), (aln(8995, 9104, "-", q0=42), aln(9000, 9151))])
        self.assertEqual(cluster_features(d)[0], 1)

    def test_unlifted(self):
        self.assertIsNone(cluster_features(locus(ok=False)))
        self.assertEqual(cluster_cap(None), "")


class Retier(unittest.TestCase):
    R = "local breakpoint cluster: 3 other split-read breakpoints within 100 kb, 1 clip(s) and 3 mate(s) map nearby"

    def test_caps_b(self):
        self.assertEqual(retier("B", None, self.R), ("D", "tier B -> D; " + self.R, "capped"))

    def test_keeps_flags_last(self):
        t, n, w = retier("C", "flag: something", self.R)
        self.assertEqual((t, n, w), ("D", "tier C -> D; " + self.R + "; flag: something", "capped"))

    def test_already_capped_gains_reason(self):
        t, n, w = retier("D", "tier B -> D; short clip: L20/R18 bp, shorter end < 50 with no element class (unknown)", self.R)
        self.assertEqual((t, w), ("D", "noted"))
        self.assertTrue(n.startswith("tier B -> D; short clip") and n.endswith(self.R))

    def test_tier_a_and_idempotent(self):
        self.assertEqual(retier("A", None, self.R), ("A", None, ""))
        once = retier("B", None, self.R)
        self.assertEqual(retier(once[0], once[1], self.R), (once[0], once[1], ""))
        self.assertEqual(retier("B", "x", ""), ("B", "x", ""))


if __name__ == "__main__":
    unittest.main()
