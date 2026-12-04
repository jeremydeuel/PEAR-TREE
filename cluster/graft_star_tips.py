#!/usr/bin/env python3
"""Graft colonies that are not on a patient's SNV tree onto it as a star at the root.

    python3 cluster/graft_star_tips.py --tree patients/peripheral_blood/AX001/tree_AX001_4_01_standard_rho01.tree \
        --samples hsc_direct/AX001/AX001/samples.tsv --out AX001_star.tree

The joint genotyper (genotype2 --step joint) refuses genotype files whose colony is not a tree tip.
When there is no phylogeny for some colonies yet (AX001: 398 of 744 HSC colonies, 2026-12-04), this
puts each of them on its own branch straight from the root:

    (<original tree>:0, offtree_1:D, offtree_2:D, ...);

D = mean root-to-tip length of the original tree (a colony's whole history since the zygote is
"private" in a star, so its branch is as long as a typical tip's full depth; with
--branch-prior length the prior then matches an on-tree colony's). Consequences: an insertion
private to one off-tree colony is placed on that colony's branch; one shared by several off-tree
colonies cannot be placed (no common branch) and comes out as ROOT/INDEP/NOISE by the joint model.

Colony names = column 1 of --samples (hsc samples.tsv) or the `sample` column of a colonies.tsv.
Prints the counts to stderr. Deterministic: off-tree tips are appended in sorted order.
"""
import argparse
import sys


def tips_and_mean_depth(newick):
    """Tip names (in Newick order), the mean root-to-tip branch-length sum, and the body without ';'."""
    s = newick.strip().rstrip(";").strip()
    n, pos = len(s), 0
    depths = []                      # [name, length-sum so far]; ancestors' lengths added on ')'

    def label_len():
        nonlocal pos
        j = pos
        while j < n and s[j] not in ",():;":
            j += 1
        label, length = s[pos:j].strip().strip("'\""), 0.0
        if j < n and s[j] == ":":
            k = j + 1
            while k < n and s[k] not in ",();":
                k += 1
            length = float(s[j + 1:k] or 0)
            j = k
        pos = j
        return label, length

    def node():
        nonlocal pos
        if s[pos] == "(":
            first = len(depths)
            pos += 1
            while True:
                node()
                if s[pos] == ",":
                    pos += 1
                    continue
                pos += 1             # ')'
                break
            _, length = label_len()
            for d in depths[first:]:
                d[1] += length
        else:
            label, length = label_len()
            depths.append([label, length])

    node()
    if pos != n:
        raise ValueError(f"unparsed Newick tail at {pos}: {s[pos:pos + 40]!r}")
    return [d[0] for d in depths], sum(d[1] for d in depths) / len(depths), s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--samples", required=True, help="hsc samples.tsv (col 1) or colonies.tsv (`sample` column)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    names, mean, body = tips_and_mean_depth(open(a.tree).read())
    rows = [l.rstrip("\n").split("\t") for l in open(a.samples) if l.strip() and not l.startswith("#")]
    col = rows[0].index("sample") if "sample" in rows[0] else 0
    if "sample" in rows[0]:
        rows = rows[1:]
    colonies = sorted({r[col] for r in rows if len(r) > col and r[col]})
    on = set(names)
    off = [c for c in colonies if c not in on]
    if not off:
        sys.exit(f"graft_star_tips: every colony is already a tip of {a.tree}; nothing to graft")
    body = body[: body.rindex(")") + 1]          # drop any root label/length; the old root hangs at 0
    star = ",".join(f"{c}:{mean:.1f}" for c in off)
    with open(a.out, "w") as fh:
        fh.write(f"({body}:0,{star});\n")
    print(f"graft_star_tips: tree tips {len(names)} (mean root-to-tip {mean:.1f}), colonies {len(colonies)}: "
          f"{len(colonies) - len(off)} on the tree, {len(off)} grafted as star tips -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
