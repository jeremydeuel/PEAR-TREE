# Mouse HSPC colonies (+ colon crypts) — 29 mice, 1953 tips total

GRCm38 (mm10) colony WGS, Ensembl numeric contigs; run with `cluster/hsc_run.sh` (assembly GRCm38,
resources from `cluster/install.sh setup-mouse`). Trees: `cluster/trees/mouse_supertrees.R` on the
JAK2/HNRNPA1 mouse paper's ALL_TREES.RDS (largest combined HSC+MPP[+LSK] tree per mouse; MD7180-7182
colon crypts MX718x*_lo00NN grafted at their 2-9 SNV join point; `zeros` outgroup dropped).
colonies.tsv is filled on the farm from iRODS with PREFER_PROJECTS="2953 2990 3022 3046 3185 3349 3358 3388"
(the GRCm38 WGS projects; 3050 3663 3945 3946 3954 3955 7312 hold GRCm39 remaps, 3370 targeted). 2026-12-05:
all 1,953 tips found a BAM there.

| mouse | age (decode table) | tips | crypts | tips without a BAM in the old run | source tree |
|---|---|---|---|---|---|
| MD7180 | 30 | 605 | 6 | 2 (MD7180tg_lo0001,MD7180tl_lo0001) | MD7180_combined_HSC_MPP_LSK_added + MD7180_ColonCrypts_50HSCs crypts |
| MD7181 | 30 | 198 | 5 | 0 | MD7181_combined_HSC_MPP_LSK + MD7181_ColonCrypts_50HSCs crypts |
| MD7182 | 30 | 185 | 5 | 1 (MD7182vo_lo0001) | MD7182_combined_HSC_MPP_LSK + MD7182_ColonCrypts_50HSCs crypts |
| MD7183 | 3 | 374 | 0 | 1 (MD7183o) | MD7183_combined_HSC_MPP |
| MD7184 | 3 | 133 | 0 | 1 (MD7184aj) | MD7184_combined_HSC_MPP |
| MD7185 | 3 | 123 | 0 | 1 (MD7185k) | MD7185_combined_HSC_MPP |
| MD7673 | 18 | 22 | 0 | 0 | MD7673_HSC_MPP_combined |
| MD7674 | 18 | 24 | 0 | 0 | MD7674_HSC_MPP_combined |
| MD7675 | 18 | 23 | 0 | 0 | MD7675_HSC_MPP_combined |
| MD7676 | 18 | 29 | 0 | 0 | MD7676_HSC_MPP_combined |
| MD7677 | 18 | 24 | 0 | 0 | MD7677_HSC_MPP_combined |
| MD7678 | 24 | 13 | 0 | 0 | MD7678_HSC |
| MD7679 | 24 | 13 | 0 | 0 | MD7679_HSC |
| MD7680 | 24 | 11 | 0 | 0 | MD7680_HSC |
| MD7681 | 24 | 11 | 0 | 0 | MD7681_HSC |
| MD7682 | 24 | 14 | 0 | 0 | MD7682_HSC |
| MD7683 | 30 | 7 | 0 | 0 | MD7683_HSC |
| MD7684 | 28 | 12 | 0 | 0 | MD7684_HSC |
| MD7685 | 28 | 12 | 0 | 0 | MD7685_HSC |
| MD7686 | 28 | 12 | 0 | 0 | MD7686_HSC |
| MD7687 | 28 | 13 | 0 | 0 | MD7687_HSC |
| MD7688 | 12 | 11 | 0 | 0 | MD7688_HSC |
| MD7689 | 12 | 11 | 0 | 0 | MD7689_HSC |
| MD7690 | 12 | 12 | 0 | 0 | MD7690_HSC |
| MD7691 | 12 | 7 | 0 | 0 | MD7691_HSC |
| MD7692 | 12 | 11 | 0 | 0 | MD7692_HSC |
| MD7693 | 0.05 | 14 | 0 | 0 | MD7693_HSC_MPP_combined |
| MD7694 | 0.05 | 19 | 0 | 0 | MD7694_HSC_MPP_combined |
| MD7695 | 0.05 | 10 | 0 | 0 | MD7695_HSC_MPP_combined |
