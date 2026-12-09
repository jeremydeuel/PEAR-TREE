# leesix2025wilms — Wilms tumour phylogenies, TOPOLOGY ONLY (fetched 2026-11-29)

Lee-Six 2025 Nat Commun (10.1038/s41467-025-59854-4, PMC12122882). Newick strings are in the
Source Data workbook `41467_2025_59854_MOESM4_ESM.xlsx`, sheet `fig2` (identical copy in
`supp_fig8`), split across several rows per patient.

| file | tips | tip type |
|---|---|---|
| `PD26636.tree` | 12 | single-cell-derived organoids (`PD26636b60` style names, as published) |
| `PD37585.tree` | 10 | organoids |
| `PD49348.tree` | 9 | organoids |
| `PD52209.tree` | 29 | LCM (`PD52209c_lo*`) |
| `PD52230.tree` | 30 | LCM (`PD52230e_lo*`) |
| `PD54846.tree` | 23 | LCM (`PD54846a_lo*`, `PD54846d_lo*`) |

Processing: `extract_newick_from_supplement.py` joins the rows; `clean_newick.R` drops the
`root000000` outgroup, expands the abbreviated LCM tip names (`09c_lo0007` -> `PD52209c_lo0007`)
and removes branch lengths.

- **No branch lengths**: the published strings carry none (or a dummy 1.00). Mutation-scaled
  trees are not public; the repo scripts (github.com/HLee-Six/infant_Wilms, Zenodo
  10.5281/zenodo.15045557) rebuild them from farm-only inputs.
- Organoid tip names (`...b60`, `...d00`) are the paper's labels; not yet checked against farm sample ids.
- `PD63760` has bulk WGS + NanoSeq only -> no tree exists.
- Sheet row `PD37950` is our colorectal PD37590 (typo in the paper) -> not re-ingested.
- Mostly TUMOUR samples.
