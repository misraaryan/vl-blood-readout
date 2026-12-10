# vl-blood-readout

Code and results for the paper:

**A Transferable Whole-Blood Readout of Visceral Leishmaniasis Disease State, and Its Limits of Specificity Across Thirteen Other Conditions**
Aryan Misra and Yasha Hasija, Department of Biotechnology, Delhi Technological University (2026).

The study asks whether a simple rank-based whole-blood score for visceral leishmaniasis (VL) transfers across cohorts, platforms and continents. Twenty up- and 20 down-regulated genes were selected that change consistently in VL from India, Brazil and North Macedonia but not in Beninese childhood malaria. The score is the mean within-sample percentile rank of the up genes minus that of the down genes, so it has no trained weights. It was validated by leave-one-cohort-out (LOCO), in an independent Brazilian RNA-seq cohort (E-MTAB-8818), against six comparison diseases, and against a low-neutrophil marker score and a published three-gene score (IFNG, GBP5, MX2).

## Main result

Directional AUC against each study's own healthy controls (higher = more VL-like), range across LOCO folds:

| Test | Generic signature | Malaria-excluded signature |
|---|---|---|
| Held-out VL vs healthy | 0.92 to 1.00 | 0.88 to 1.00 |
| Uganda malaria | 0.85 to 0.92 | 0.55 to 0.58 |
| UK tuberculosis | 0.65 to 0.87 | 0.22 to 0.46 |
| UK pneumonia | 0.61 to 0.70 | 0.29 to 0.40 |
| Macedonia brucellosis (Macedonia-held-out fold) | 0.81 | 0.80 |
| Leishmaniasis vs brucellosis (Macedonia-held-out fold) | 0.80 | 0.70 (95% CI 0.53 to 0.85) |

Independent cohort E-MTAB-8818 (12 active VL, 9 asymptomatic, 9 healthy; never used for selection): VL vs healthy 0.972 (0.89 to 1.00), asymptomatic vs healthy 0.556 (0.26 to 0.85).

- **Disease state:** asymptomatic infection scores like health, and Indian patients' scores fall after treatment (Wilcoxon p = 0.039 and 0.002). The treatment response did not replicate in Sudan (p = 0.57).
- **Limits:** the score does not separate VL from brucellosis or from enteric fever in Nepal (0.91 vs healthy), and much of its signal tracks relative neutropenia. It is a transferable readout of VL disease state, not a VL-specific test. The robustness analyses below add that it is also high in dengue, scrub and murine typhus and a second enteric fever cohort, and stays low in neutrophilic bacterial infection.

Full tables are in `results/`, and the paper's Supplementary Material is `results/Supplementary_Material.xlsx`. The 40 signature genes, with their direction and per-cohort Welch t on ranks, are in `results/final_signature_genes.csv`.

## Robustness analyses

Further robustness tests, whose plan (`upgrade/00_analysis_plan.md`) was specified and committed on 10 December 2026 before they were run but after the original results were known, are in [`upgrade/`](upgrade/README.md): genes chosen after removing cell composition, a swap of the malaria exclusion and test cohorts, power for the asymptomatic groups, 4- and 6-gene panels, nine more comparison conditions (dengue, scrub and murine typhus, enteric fever, E. coli, bacterial sepsis, three TB cohorts), and paired tests against the Suo 3-gene score and a neutrophil score. They include results that limit the main claim. In particular, the readout is not specific against dengue or rickettsial fevers.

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
| Figures 2 and 3 | `04_paper_figures.py` | `paper_figures/` |
| Figure 4 (all comparison conditions) | `upgrade/code/12_fig4_specificity_all.py` | `paper_figures/fig4_specificity_all_conditions.png` |

`02_suo3_baseline.py` first re-derives the frozen LOCO values (India exp. 1 0.900, Macedonia 0.879) and the final 40-gene list, and stops if they do not match. All random steps use seed 0; bootstrap CIs use 1,000 resamples.

## Data sources

- GSE125991, GSE125992 (India VL): Fakiola M. et al., PLoS Negl. Trop. Dis. 13:e0007673 (2019), doi:10.1371/journal.pntd.0007673
- GSE77528 (Brazil VL): Gardinassi L. G. et al., PLoS Negl. Trop. Dis. 10:e0005123 (2016), doi:10.1371/journal.pntd.0005123
- GSE69597 (North Macedonia leishmaniasis and brucellosis), GSE34404 (Benin malaria), GSE117613 (Uganda malaria), GSE42834 (UK tuberculosis and pneumonia), GSE113866 (Nepal enteric fever), GSE95625 (Sudan VL before and after treatment): NCBI GEO
- GSE51808 (dengue), GSE206829 (Sri Lanka acute febrile illness), GSE54514 and GSE69528 (sepsis, melioidosis), GSE19491, GSE107994, GSE107991 (tuberculosis): NCBI GEO, used in the robustness analyses
- E-MTAB-8818 (Brazil, Sergipe): ArrayExpress; gene counts from Expression Atlas
- Three-gene baseline: Suo T. et al., Front. Cell. Infect. Microbiol. 16:1924856 (2026), doi:10.3389/fcimb.2026.1924856

## License

Code: MIT (see `LICENSE`). Result tables and figures: CC BY 4.0. The datasets are licensed by their providers.
