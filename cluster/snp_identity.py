#!/usr/bin/env python3
"""Same-individual check from a multi-sample `samtools mpileup` (no reference needed).

    snp_identity.py <pileup.txt> <samples.tsv> > identity.tsv

samples.tsv: one line per pileup sample column, in order: <name>\t<suspect|control>.

The controls define the donor's germline. Every sample is scored against the pooled
controls (a control is scored leave-one-out, so the control rows are the null):

  het_lost      at the donor's heterozygous sites (panel carries two alleles, each >=25%),
                the fraction where the sample shows ONE allele only at depth >= 8.
                Same individual: ~0.01 (sampling). Unrelated individual: ~0.5-0.6.
  foreign_hi    sites where the sample carries an allele the panel never shows
                (>=3 reads, VAF >= 0.25). Same individual: ~0. Another person: ~1 per kb.
  foreign_lo    as above, >=2 reads but VAF < 0.25: the contamination signal (a second
                genome mixed in at 5-30%). Compare with the control rows.
"""
import sys

MIN_DP = 8          # sample depth to score a site
BASES = "ACGT"


def parse(bases):
    """Count A/C/G/T in one mpileup base string (reference absent, so bases are literal)."""
    c = [0, 0, 0, 0]
    i, n = 0, len(bases)
    while i < n:
        ch = bases[i]
        if ch == "^":
            i += 2
            continue
        if ch in "+-":
            j = i + 1
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1:j])
            continue
        k = BASES.find(ch.upper())
        if k >= 0:
            c[k] += 1
        i += 1
    return c


def main():
    pileup, sample_tsv = sys.argv[1], sys.argv[2]
    names, roles = [], []
    for line in open(sample_tsv):
        f = line.rstrip("\n").split("\t")
        if f[0]:
            names.append(f[0])
            roles.append(f[1])
    ns = len(names)
    ctrl = [i for i in range(ns) if roles[i] == "control"]
    if len(ctrl) < 4:
        sys.exit("need >= 4 controls")
    stat = [dict(dp=0, sites=0, het=0, het_lost=0, het_minor=0.0, mono=0, hi=0, lo=0) for _ in range(ns)]
    nsites = 0
    for line in open(pileup):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 + 3 * ns:
            continue
        nsites += 1
        cnt = [parse(f[4 + 3 * i]) for i in range(ns)]
        tot = [sum(cnt[i][b] for i in ctrl) for b in range(4)]
        for s in range(ns):
            own = cnt[s]
            d = sum(own)
            stat[s]["dp"] += d
            stat[s]["sites"] += 1
            if d < MIN_DP:
                continue
            is_ctrl = roles[s] == "control"
            npanel = len(ctrl) - (1 if is_ctrl else 0)
            panel = [tot[b] - own[b] for b in range(4)] if is_ctrl else tot
            pd = sum(panel)
            if pd < max(30, 4 * npanel):
                continue
            order = sorted(range(4), key=lambda b: -panel[b])
            a, b = order[0], order[1]
            if panel[b] >= 0.25 * pd and panel[a] + panel[b] >= 0.98 * pd:
                st = stat[s]
                st["het"] += 1
                lo = min(own[a], own[b])
                st["het_minor"] += lo / d
                if lo == 0:
                    st["het_lost"] += 1
            else:
                st = stat[s]
                st["mono"] += 1
                for x in range(4):
                    if panel[x] == 0 and own[x] >= 2:
                        if own[x] >= 3 and own[x] >= 0.25 * d:
                            st["hi"] += 1
                        elif own[x] < 0.25 * d:
                            st["lo"] += 1
                        break

    def med(v):
        v = sorted(v)
        return v[len(v) // 2] if v else 0

    c_lost = [stat[i]["het_lost"] / stat[i]["het"] for i in ctrl if stat[i]["het"]]
    c_hi = [stat[i]["hi"] for i in ctrl]
    c_lo = [stat[i]["lo"] / max(1, stat[i]["mono"]) for i in ctrl]
    print("# %d pileup sites, %d controls, %d suspects" % (nsites, len(ctrl), ns - len(ctrl)))
    print("# control null: het_lost median %.4f max %.4f | foreign_hi median %d max %d | foreign_lo/Mb median %.1f max %.1f"
          % (med(c_lost), max(c_lost or [0]), med(c_hi), max(c_hi or [0]), 1e6 * med(c_lo), 1e6 * max(c_lo or [0])))
    print("sample\trole\tmean_depth\thet_sites\thet_lost\thet_lost_frac\thet_minor_frac\tscored_sites\tforeign_hi\tforeign_lo\tforeign_lo_per_Mb\tverdict")
    for s in range(ns):
        st = stat[s]
        lost = st["het_lost"] / st["het"] if st["het"] else float("nan")
        minor = st["het_minor"] / st["het"] if st["het"] else float("nan")
        lo_mb = 1e6 * st["lo"] / max(1, st["mono"])
        hi_mb = 1e6 * st["hi"] / max(1, st["mono"])
        if st["het"] < 100:
            v = "TOO_FEW_SITES"
        elif lost > 0.2:
            v = "DIFFERENT_INDIVIDUAL"
        elif lost > 3 * max(max(c_lost or [0]), 0.01) or hi_mb > 15 \
                or (lo_mb > 3 * max(1e6 * max(c_lo or [0]), 5)):
            v = "CHECK_mixture_or_LOH"
        else:
            v = "same_individual"
        print("%s\t%s\t%.1f\t%d\t%d\t%.4f\t%.3f\t%d\t%d\t%d\t%.1f\t%s"
              % (names[s], roles[s], st["dp"] / max(1, st["sites"]), st["het"], st["het_lost"], lost, minor,
                 st["mono"], st["hi"], st["lo"], lo_mb, v))


if __name__ == "__main__":
    main()
