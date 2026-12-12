# vl-blood-readout

Code and results for the paper:

**A Whole-Blood Gene Signature of Active Visceral Leishmaniasis: Cross-Continent Validation and Specificity Limits**
Aryan Misra and Yasha Hasija, Department of Biotechnology, Delhi Technological University (2026).

The study asks whether a simple rank-based whole-blood score for visceral leishmaniasis (VL) transfers across cohorts, platforms and continents. Twenty up- and 20 down-regulated genes were selected that change consistently in VL from India, Brazil and North Macedonia but not in Beninese childhood malaria. The score is the mean within-sample percentile rank of the up genes minus that of the down genes, so it has no trained weights. It was validated by leave-one-cohort-out (LOCO), in an independent Brazilian RNA-seq cohort (E-MTAB-8818), against 13 other conditions, and against a low-neutrophil marker score and a published three-gene score (IFNG, GBP5, MX2).

## Main result

Directional AUC against each study's own healthy controls (higher = more VL-like), range across LOCO folds. The paper reports these values in the text and Fig. 1; this table gives the full ranges.

| Test | VL-only comparator | Malaria-excluded signature |
|---|---|---|
| Held-out VL vs healthy | 0.92 to 1.00 | 0.88 to 1.00 |
| Uganda malaria | 0.85 to 0.92 | 0.55 to 0.58 |
| UK tuberculosis | 0.65 to 0.87 | 0.22 to 0.46 |
| UK pneumonia | 0.61 to 0.70 | 0.29 to 0.40 |
| Macedonia brucellosis (Macedonia-held-out fold) | 0.81 | 0.80 |
| Leishmaniasis vs brucellosis (Macedonia-held-out fold) | 0.80 | 0.70 (95% CI 0.53 to 0.85) |

Independent cohort E-MTAB-8818 (12 active VL, 9 asymptomatic, 9 healthy; never used for selection): VL vs healthy 0.972 (0.89 to 1.00), asymptomatic vs healthy 0.556 (0.26 to 0.85).

- **Disease state:** asymptomatic infection scores like health, and Indian patients' scores fall after treatment (Wilcoxon p = 0.039 and 0.002). The treatment response did not replicate in Sudan (p = 0.57), but the Sudanese samples (GSE95625) are lymph node aspirates, not whole blood (Salih et al. 2017), so this is not a valid test of a blood score.
- **Limits:** the score does not separate VL from brucellosis or from enteric fever in Nepal (0.91 vs healthy), and much of its signal tracks relative neutropenia. It is a transferable readout of VL disease state, not a VL-specific test. The robustness analyses below add that it is also high in dengue, scrub and murine typhus and a second enteric fever cohort, and stays low in neutrophilic bacterial infection.

Full tables are in `results/`; `results/Supplementary_Material.xlsx` collects them in one workbook (its README sheet maps each sheet to the paper). The paper has no separate supplement and points to this repository. The 40 signature genes, with their direction and per-cohort Welch t on ranks, are in `results/final_signature_genes.csv`.

## Revision of 12 December 2026

The paper was restructured around one primary objective (does the predefined score separate active VL from healthy controls in cohorts, regions and platforms it was not built on?). Three analyses were added:

- **Sensitivity and specificity at a cutoff fixed on training cohorts** (`code/14_heldout_sens_spec_fig1.py`, `results/heldout_sens_spec.csv`, paper Table II and Fig. 1). In each LOCO fold the cutoff maximising Youden's index on the pooled training scores was applied unchanged to the held-out cohort. The ranking transferred but an absolute cutoff did not: India 10/10 and 11/11 sensitivity with 0% specificity; North Macedonia 0/16 sensitivity with 100% specificity; Teresina 8/8 and 8/15; Sergipe 6/12 and 9/9. Score baselines differ between cohorts, most strongly between platforms.
- **Malaria AUC reconciliation** (`code/15_malaria_reconciliation.py`, `results/malaria_reconciliation.csv`). The Uganda values 0.554 to 0.576 (fold-specific gene sets) and 0.635 (final gene set) come from the same data and controls scored with different gene sets.
- **E-MTAB-8818 batch check** (`code/16_emtab8818_batch_check.py`, `results/emtab8818_batch_check.csv`). All nine asymptomatic samples were deposited later, but submitted file names show one sequencing run holding 6 VL, 7 asymptomatic and 5 healthy samples. Within that run, VL vs asymptomatic AUC was 0.905 and asymptomatic vs healthy 0.629. Batches are inferred from file names.

Paper figures after the revision: Fig. 1 = `results/paper_figures/fig1_heldout_summary.pdf` (score distributions and ROC curves for every held-out and external cohort); Fig. 2 = the forest plot of 13 comparison conditions (`fig3_specificity_all_conditions.png`). The logistic-regression comparison, the four-gene subset and the five-control local calibration are no longer in the paper; their tables stay here.

## Robustness analyses

Further robustness tests, whose plan (`upgrade/00_analysis_plan.md`) was specified and committed on 10 December 2026 before they were run but after the original results were known, are in [`upgrade/`](upgrade/README.md): genes chosen after removing cell composition, a swap of the malaria exclusion and test cohorts, power for the asymptomatic groups, 4- and 6-gene panels, nine more comparison conditions (dengue, scrub and murine typhus, enteric fever, E. coli, bacterial sepsis, three TB cohorts), and paired tests against the Suo 3-gene score and a neutrophil score. They include results that limit the main claim. In particular, the readout is not specific against dengue or rickettsial fevers.

## Labels in the result tables

Some frozen result tables (`loco_results.csv`, the Sudan, Nepal and `ml_*` tables) use historical column labels: "Generic" is the VL-only comparator, and "VL-specific" is the malaria-excluded signature. The label does not mean the score is specific to VL; the paper shows it is not. The tables were left unchanged so they match the frozen analysis.

The `ml_*` tables and the matching workbook sheets are earlier machine-learning checks that are not part of the paper.

## Repository layout

```
code/                     core functions (vlcore.py) and analysis scripts
results/                  result tables
results/paper_figures/    figures used in the paper
data/README.md            where to download the public inputs
```

## Reproducing the analysis

The analysis uses Python 3.13.

```
pip install -r requirements.txt
```

Download the public inputs as described in `data/README.md` and set the environment variable `VL_DATA` to that folder (default `data/`). Then run from the repository root:

| Step | Script | Output |
|---|---|---|
| Core: percentile ranks, Welch t, gene selection, score, LOCO, bootstrap AUC | `vlcore.py` (loaded through `vlcore_wrapper.py`) | used by the scripts below |
| Published three-gene baseline vs the signature | `02_suo3_baseline.py` | `suo3_baseline_comparison.csv` |
| External validation in E-MTAB-8818 | `03_emtab8818_external.py` | `emtab8818_external_validation.csv` |
| Paper Figs. 1 and 2 (LOCO AUCs; treated and asymptomatic scores, from `treated_asymptomatic_sample_scores.csv`) | `04_paper_figures.py` | `paper_figures/fig1_loco_auc.png`, `fig2_treated_asymptomatic.png` |
| Paper Fig. 3 (all 13 comparison conditions, forest plot) | `07_paper_fig3_forest.py` | `paper_figures/fig3_specificity_all_conditions.png` |
| Local-calibration simulation and logistic regression vs the neutrophil score | `05_local_calibration_and_logistic.py` (cells extracted from the frozen analysis notebook) | `local_calibration_simulation.csv`, `incremental_value_vs_neutrophil.csv`, `incremental_value_lrt_and_normal_neutrophil_cases.csv` |
| Paired treatment check of the full score (India, day 0 vs day 30) | `06_treatment_fullscore_check.py` | `treatment_fullscore_check.csv` |

`02_suo3_baseline.py` first re-derives the frozen LOCO values (India exp. 1 0.900, Macedonia 0.879) and the final 40-gene list, and stops if they do not match. Random steps use seed 0, except the local-calibration simulation (seed 42); bootstrap CIs use 1,000 resamples (2,000 for the logistic-regression AUC differences).

## Data sources

- GSE125991, GSE125992 (India VL): Fakiola M. et al., PLoS Negl. Trop. Dis. 13:e0007673 (2019), doi:10.1371/journal.pntd.0007673
- GSE77528 (Brazil VL): Gardinassi L. G. et al., PLoS Negl. Trop. Dis. 10:e0005123 (2016), doi:10.1371/journal.pntd.0005123
- GSE69597 (North Macedonia leishmaniasis and brucellosis): NCBI GEO, no linked publication found
- GSE34404 (Benin malaria): Idaghdour Y. et al., PNAS 109:16786 (2012)
- GSE117613 (Uganda malaria): Nallandhighal S. et al., J. Infect. Dis. 219:154 (2019)
- GSE42834 (UK tuberculosis and pneumonia): Bloom C. I. et al., PLoS One 8:e70630 (2013)
- GSE113866 (Nepal enteric and culture-negative fever): Blohmke C. J. et al., EMBO Mol. Med. 11:e10431 (2019)
- GSE95625 (Sudan VL before and after treatment; lymph node aspirates, not blood): Salih M. A. M. et al., Parasite Immunol. 39:e12431 (2017)
- GSE51808 (dengue, dengue haemorrhagic fever): Kwissa M. et al., Cell Host Microbe 16:115 (2014), doi:10.1016/j.chom.2014.06.001
- GSE54514 (sepsis): Parnell G. P. et al., Shock 40:166 (2013)
- GSE19491 (tuberculosis): Berry M. P. R. et al., Nature 466:973 (2010)
- GSE107994, GSE107991 (tuberculosis): Singhania A. et al., Nat. Commun. 9:2308 (2018)
- GSE206829 (Sri Lanka acute febrile illness) and GSE69528 (sepsis, melioidosis): NCBI GEO, no linked publication
- E-MTAB-8818 (Brazil, Sergipe): ArrayExpress (submitter R. P. Almeida), no linked publication; gene counts from Expression Atlas. Same Sergipe group as Maruyama et al. 2022 (E-MTAB-11047), which is a different dataset
- Three-gene baseline: Suo T. et al., Front. Cell. Infect. Microbiol. 16:1924856 (2026), doi:10.3389/fcimb.2026.1924856

## License

Code: MIT (see `LICENSE`). Result tables and figures: CC BY 4.0. The datasets are licensed by their providers.
