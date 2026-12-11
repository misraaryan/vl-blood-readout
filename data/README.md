# Input data

All inputs are public. Put them in this folder (or set `VL_DATA` to another folder):

```
data/
  geo/                      GEO series-matrix files, e.g. GSE125991_series_matrix.txt.gz
  cohorts.pkl               processed expression of the nine training and specificity comparisons
  new_cohorts.pkl           processed expression of Nepal (GSE113866) and Sudan (GSE95625)
  E-MTAB-8818/
    E-MTAB-8818.sdrf.txt                    from ArrayExpress
    expression_atlas/E-MTAB-8818-raw-counts.tsv   from Expression Atlas
```

| Accession | Source | Content | Source study |
|---|---|---|---|
| GSE125991, GSE125992 | GEO | India VL, experiments 1 and 2 (Illumina HT-12 v4), with treated and asymptomatic groups | Fakiola et al. 2019, PLoS NTD |
| GSE77528 | GEO | Brazil VL (Illumina HT-12 v4), with treated and DTH-positive asymptomatic groups | Gardinassi et al. 2016, PLoS NTD |
| GSE69597 | GEO | North Macedonia leishmaniasis and brucellosis (RNA-seq) | – |
| GSE34404 | GEO | Benin childhood malaria (gene-exclusion cohort only) | Idaghdour et al. 2012, PNAS |
| GSE117613 | GEO | Uganda severe childhood malaria | Nallandhighal et al. 2019, J Infect Dis |
| GSE42834 | GEO | UK tuberculosis and pneumonia | Bloom et al. 2013, PLoS One |
| GSE113866 | GEO | Nepal enteric fever and culture-negative fever | Blohmke et al. 2019, EMBO Mol Med |
| GSE95625 | GEO | Sudan VL before and after sodium stibogluconate (Affymetrix HuGene 1.0 ST) | Salih et al. 2017, Parasite Immunol |
| E-MTAB-8818 | ArrayExpress / Expression Atlas | Brazil (Sergipe) active VL, asymptomatic and healthy (RNA-seq) | – (no linked publication; submitted by R. P. Almeida, same Sergipe group as Maruyama et al. 2022, which is E-MTAB-11047) |

Further comparison cohorts used in the robustness analyses (`upgrade/`) and in the paper's Table II:

| Accession | Source | Content | Source study |
|---|---|---|---|
| GSE51808 | GEO | Dengue fever and dengue haemorrhagic fever | Kwissa et al. 2014, Cell Host Microbe |
| GSE206829 | GEO | Sri Lanka acute febrile illness (dengue, scrub typhus, murine typhus, enteric fever, E. coli) | – (no linked publication) |
| GSE54514 | GEO | Bacterial sepsis, survivors and non-survivors (day-1 samples) | Parnell et al. 2013, Shock |
| GSE69528 | GEO | Melioidosis and other sepsis | – (no linked publication) |
| GSE19491 | GEO | Tuberculosis | Berry et al. 2010, Nature |
| GSE107994, GSE107991 | GEO | Tuberculosis | Singhania et al. 2018, Nat Commun |

Pre-processing: Illumina probes mapped to symbols with the GPL10558 annotation and averaged per gene; GSE34404 log2-transformed; RNA-seq counts summed per HGNC symbol, filtered to CPM > 1 in more than half of the samples, and transformed to log2(CPM + 1). All cohorts are restricted to a common universe of 8,895 genes and converted to within-sample percentile ranks, with no cross-dataset batch correction.

The `.pkl` files are Python pickles written with pandas 3.x; open them only with a matching pandas version.
