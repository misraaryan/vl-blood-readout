# Robustness analyses

These analyses test the main result further. The plan was written and pushed (10 December 2026) before any of them was run, but after the original results were known: see [`00_analysis_plan.md`](00_analysis_plan.md). The frozen results in `results/` are unchanged. Every analysis first reproduces the frozen held-out AUCs (India exp1 0.900, Macedonia 0.879) and the 40-gene list exactly, and stops if they differ.

CIs here use a fresh bootstrap stream (1,000 resamples, seed 0) for each comparison. They can differ by 0.01 to 0.02 from the frozen CIs for the same AUC. Use the frozen CIs for frozen numbers.

## Code

- `code/10_upgrade_analyses.py`: plan sections A, B, C, D, F and G. Run it from the repository root with `VL_DATA` set as for `code/`.
- `code/11_new_mimic_cohorts.py --geo <folder>`: section E. It reads the GEO series matrices, the platform annotation tables and, for GSE107994/GSE107991, the submitters' edgeR-normalised files. `--inspect` prints the sample annotations, so the group rules can be checked.

## Results (`results/`)

| File | What it holds |
|---|---|
| `A_composition_residual.csv`, `A_residual_signature_genes.csv`, `A_residual_slopes_final.csv` | Genes selected after regressing out 8 cell-type scores in each fold |
| `B_exclusion_swap_uganda.csv`, `B_uganda_excluded_signature_genes.csv` | Uganda as the malaria-exclusion cohort, with Benin as the test |
| `C_asymptomatic_power.csv` | Minimum detectable AUC for each asymptomatic group |
| `D_small_panels.csv` | 4- and 6-gene panels chosen inside each fold, in rank form and in expression-difference (qPCR-like) form |
| `E_new_mimic_cohorts.csv`, `E_sensitivity.csv` | Dengue, scrub typhus, murine typhus, enteric fever, E. coli, sepsis and three more TB cohorts |
| `FG_suo_weighted_and_paired_delong.csv` | Suo 3-gene score with the published weights (Illumina cohorts), and paired DeLong tests |
| `universe_genes.txt` | The 8,895-gene universe |

## Main findings

**A. Cell composition.** With the 8 cell-type scores regressed out (OLS on pooled training controls with cohort fixed effects; marker genes excluded), held-out VL vs healthy AUC is 0.900 (India exp1), 0.945 (India exp2), 1.000 (Brazil) and 0.812 (Macedonia). The pre-set rule (≥ 0.75 in at least 3 of 4) is met, so a component independent of composition exists. The residual signature is broader, though. It scores higher in Nepal enteric fever (0.994) and in E-MTAB-8818 asymptomatic infection (0.802), and nearer chance in UK TB and pneumonia. The below-chance TB and pneumonia AUCs of the frozen signature are therefore a composition effect.

**B. Exclusion swap.** With Uganda as the exclusion cohort, Benin malaria vs healthy is 0.582 (folds 0.592 to 0.729). The frozen Benin-excluded signature gives 0.635 on Uganda. Malaria exclusion carries over only partly between malaria cohorts, to a similar degree in both directions. VL detection is unchanged (0.900 to 1.000).

**C. Power.** At 80% power and two-sided α = 0.05, the smallest AUC the design could detect is about 0.78 (India Quantiferon+), 0.85 (India DAT-high), 0.80 (Brazil DTH+) and 0.88 (E-MTAB-8818). The observed values (0.445, 0.438, 0.548, 0.556) mean that no large difference was seen. They do not show that the groups are the same.

**D. Small panels.** 4-gene panels chosen inside the folds give held-out AUC 0.900 and 0.945 (India), 1.000 (Brazil) and 0.887 (Macedonia), and the expression-difference form gives almost the same values. Gene choice varies between folds. The final 4-gene panel (up STMN1, CHI3L2; down ANTXR2, RAF1) gives 0.963 in E-MTAB-8818. Like the full signature, it is not specific against brucellosis or enteric fever. These are array and RNA-seq results only; no qPCR was done.

**E. New mimics.** For the frozen signature vs each series' own healthy controls:

| Condition | AUC |
|---|---|
| Dengue | 0.994 and 1.000 (GSE51808); 0.949 (GSE206829) |
| Scrub typhus | 0.979 |
| Murine typhus | 0.894 |
| Enteric fever (second cohort) | 0.905 |
| E. coli infection | 0.208 |
| Bacterial sepsis | 0.485 to 0.685 |
| Active TB | 0.581 (GSE19491), 0.734 (GSE107994), 0.544 (GSE107991) |

The readout is not specific against acute tropical febrile illnesses. It stays near or below chance in bacterial sepsis. In TB it ranges from near chance to moderate, not below chance as in GSE42834. The Suo 3-gene score detects TB better (0.778 to 0.967). No whole-blood HLH series with healthy controls was found.

Deviations from the plan:
- GSE206829 deposits about 53% of its log-ratios as null. A sample whose score cannot be computed is therefore dropped for that score only; this happened to one sample, for the 4-gene panel.
- Group parsing was corrected to match each series' annotation fields. No group definition changed.
- GSE211567 (no healthy controls) and GSE43777 (convalescent controls only) were not scored.

**F/G. Suo weights and paired tests.**
- VL detection does not differ significantly from Suo, with mean-rank or published weights (DeLong p 0.21 to 1.0).
- The signature is lower than Suo in UK TB (0.335 vs 0.931 and 0.990; p < 0.001) and UK pneumonia (0.328 vs 0.624 and 0.595; p ≤ 0.004).
- For leishmaniasis vs brucellosis (Macedonia held out), the signature scores 0.698, against 0.530 for the low-neutrophil score (p = 0.010) and 0.602 for Suo (p = 0.081).
- Against the low-neutrophil score in Macedonia VL vs healthy: 0.879 vs 0.673 (p = 0.004).

## Figure

`code/12_fig3_specificity_all.py` draws `results/fig3_specificity_all_conditions.png` (Fig. 3 of the paper; also copied to `results/paper_figures/`): directional AUC (95% CI) of the signature, the low-neutrophil score and the Suo 3-gene score for every comparison condition.

## Multiple testing

`code/13_holm_correction.py` applies a Holm correction across all 109 paired DeLong tests in `FG_suo_weighted_and_paired_delong.csv` and `E_new_mimic_cohorts.csv` and writes `results/H_delong_holm.csv`. Unadjusted p-values in the paper are descriptive. After correction, the signature's advantages over the neutrophil score in Macedonia (p = 0.004, Holm 0.34) and for leishmaniasis vs brucellosis (p = 0.010, Holm 0.81) are not significant.
