# Marshall 2026 — healthy colon crypt trees (Lee-Six 2019 re-analysis + children)

Marshall H. et al., *Common early-life exposure of the colorectal epithelium to the
microbiome-derived mutagen colibactin*, bioRxiv 2026, doi 10.64898/2026.11.16.766949 (Stratton lab).
Newick trees fetched 2026-12-01 from `github.com/hmarshall14/ChildhoodColibactinExposure`
at commit deb129e552b1931b092edb34a4f7cd567bde693b. Branch lengths = raw SNV counts.
Only HEALTHY-colon donors were fetched.

## leesix2019/ — 23 Lee-Six 2019 donors without colorectal cancer
From `Data/Lee_Six_Nature_2019/snv_phylogenetics_output/<label>/`. EGA EGAD00001004192/4193.
Donor = the paper's patient label (Nature supplement MOESM4).

- **Most BCSP patients have NO PD id of their own.** Their crypts sit under shared batch PD numbers
  (PD36813 holds 12 people; also PD36719, PD37513, PD37514). The letter suffix is **not** the
  patient: PD36813a crypts belong to O189, O208, O251, OO94 and OO99. Use the tree tips, or
  `files_added_post_publication/Key_matching_Ids.csv` in github.com/HLee-Six/colon_microbiopsies.
- HLS (organ donor) has no PD id at all; crypts are named `HLS_*`.
- PD34200 (49 tips) and PD37449 (30 tips) here SUPERSEDE the 5- and 10-tip trees in
  `../leesix2019colorectal/` (each a strict superset of the old tips).
- PD37590: this repo's tree has 27 tips; we keep our 44-tip `leesix2019colorectal` tree (a superset,
  already on the farm). The 27-tip file is kept here for reference only.
- PD28690 = warm autopsy, metastatic oesophageal cancer: colon normal, the person is not healthy.
- Not fetched: the 15 BCSP patients WITH CRC (O395, O401, O340, O438, OO10, O232, OOO8, O174, O337,
  O225, O333, O176, O193, OOO7, O244). No tree exists for 312, 300, OO35 or O311.

## children/ — 52 children without IBD (Marshall 2026's own cohort)
From `snv_phylogenetic_trees/PD<id>/`. EGA EGAD00001015830. Metadata: `Data/Main_Outputs/biopsy_metadata.csv`.

- UK PD65106–PD65145 (abdominal pain / exclude IBD, or painless rectal bleeding); Denmark PD69082–PD69100
  (evaluated for IBD). Ages 1.7–17.
- Not pristine: PD65108 and PD65132 had threadworm; PD65142, PD69086, PD69095 and PD69098 had a juvenile polyp;
  PD69090 had an infection; PD69096 had lymphocytic gastritis.
- Terminal-ileum biopsies are in PD69095, PD69098 and PD69099; donor_clinical.tsv names the biopsy.
- Not fetched: PD65141 (FAP); PD65115, PD65130, PD65134, PD65135 (2–4 crypts, no tree); the 33 IBD
  children PD67979–PD68026.
