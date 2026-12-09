# machado2022 — lymphocyte-colony trees REBUILT from published mutation calls (2026-11-29)

Machado 2022 Nature (10.1038/s41586-022-05072-7) published **no phylogeny files** (none in
the supplement, none in `machadoheather/lymphocyte_somatic_mutation`). These three trees are
therefore **our reconstructions, not the authors' trees**.

| file | donor | alias | tips | mutations | parsimony score |
|---|---|---|---|---|---|
| `PD42775.tree` | PD42775 | TX002 (`tonsilPS`) | 9 | 5,172 | 5,177 |
| `PD42473.tree` | PD42473 | TX001 (`tonsilMS`) | 39 | 11,001 | 11,029 |
| `PD42874.tree` | PD42874 + PD40315 | CB001 (`stemcellCB2`) | 31 (21 lymphocyte `PD42874b_lo*` + 10 HSPC `PD40315*`) | 2,433 | 2,438 |

## Source
`data/som2_indel_SNV_allDF_v2.txt.gz` from
https://github.com/machadoheather/lymphocyte_somatic_mutation (the paper's "all somatic
mutation calls"; columns `ID chr pos ref mut HQ.alt.freq sample donor`, SNVs + indels).

## Method (`build_machado_trees.R <som2.txt.gz> <outdir>`)
Presence/absence matrix (mutation called in sample = 1) per donor, all-zero outgroup,
maximum parsimony (`phangorn::pratchet`, seed 1), ACCTRAN branch lengths (= mutation counts),
outgroup dropped, zero-length edges collapsed. Tip names are the Sanger sample ids.

## Caveats
- Absence = "not called", not "confirmed absent" (no per-site depth in the public table), so
  shared branches are a lower bound and a few homoplasies remain (score minus mutations: 5 / 28 / 5).
- Polyclonal lymphocytes: the trees are near-star (PD42775 has only 19 shared mutations).
  Fine for tip membership and private-vs-shared; do not over-read the short internal branches.
- `PD42874.tree` overlaps the 10 `PD40315*` HSPC tips with the Mitchell CB001 tree.
