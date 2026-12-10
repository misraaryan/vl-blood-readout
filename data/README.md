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

| Accession | Source | Content |
|---|---|---|
| GSE125991, GSE125992 | GEO | India VL, experiments 1 and 2 (Illumina HT-12 v4), with treated and asymptomatic groups |
| GSE77528 | GEO | Brazil VL (Illumina HT-12 v4), with treated and DTH-positive asymptomatic groups |
| GSE69597 | GEO | North Macedonia leishmaniasis and brucellosis (RNA-seq) |
| GSE34404 | GEO | Benin childhood malaria (gene-exclusion cohort only) |
| GSE117613 | GEO | Uganda severe childhood malaria |
| GSE42834 | GEO | UK tuberculosis and pneumonia |
| GSE113866 | GEO | Nepal enteric fever and culture-negative fever |
| GSE95625 | GEO | Sudan VL before and after sodium stibogluconate (Affymetrix HuGene 1.0 ST) |
| E-MTAB-8818 | ArrayExpress / Expression Atlas | Brazil (Sergipe) active VL, asymptomatic and healthy (RNA-seq) |

Pre-processing: Illumina probes mapped to symbols with the GPL10558 annotation and averaged per gene; GSE34404 log2-transformed; RNA-seq counts summed per HGNC symbol, filtered to CPM > 1 in more than half of the samples, and transformed to log2(CPM + 1). All cohorts are restricted to a common universe of 8,895 genes and converted to within-sample percentile ranks, with no cross-dataset batch correction.

The `.pkl` files are Python pickles written with pandas 3.x; open them only with a matching pandas version.
