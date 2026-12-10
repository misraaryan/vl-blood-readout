# Upgrade analyses: pre-specified plan (written 10 Dec 2026, before any new result was computed)

Rules: frozen results are not changed. All new outputs go to upgrade/ in this repository. Every result below is reported whichever way it goes. Nothing in this plan is tuned after seeing held-out results. Any deviation is listed in a "Deviations" section of the results README with the reason.

Shared machinery (unchanged from the frozen analysis): within-sample percentile ranks over the 8,895-gene universe; Welch t on ranks; build() rule (VL t > 2.5 in every training VL cohort, exclusion-cohort t < 1, top 20 up / 20 down by margin); directional AUC; bootstrap 95% CI (1,000 resamples, seed 0); LOCO over India (exp1+exp2), Brazil, Macedonia. Before any new analysis the frozen LOCO AUCs (India exp1 0.900, Macedonia 0.879) and the final 40-gene list must reproduce exactly, or the run stops.

Cell-type scores: mean percentile rank of the 8 marker lists in Methods Table II (neutrophil, monocyte, T, B, NK, plasma, erythroid, platelet).

## A. Composition-residual signature (plan point 1)
- In each LOCO fold, for every gene, fit OLS: rank ~ 8 cell-type scores + cohort indicator, using healthy controls only of the training cohorts (training VL cohorts + Benin exclusion cohort), pooled. Per-cohort fits are impossible for India exp1 (6 controls < 9 parameters).
- Residual = rank minus (8 slopes x cell scores) for every sample in every cohort (the intercept is a per-cohort constant and does not affect within-cohort t or AUC).
- Marker genes are removed from the candidate pool. build() is then applied to Welch t on residuals (same thresholds, same exclusion cohort).
- Primary score: mean residual(up) minus mean residual(down). Secondary: the same genes scored on raw ranks.
- Endpoints: held-out VL vs healthy AUC per cohort; Uganda malaria, UK TB, UK pneumonia, Macedonia brucellosis vs healthy; leishmaniasis vs brucellosis; Nepal enteric and culture-negative fever (final all-cohort residual signature); treated/asymptomatic vs healthy; Spearman correlation of residual score with neutrophil score in healthy controls.
- Decision rule (fixed now): if the residual score keeps held-out VL vs healthy AUC >= 0.75 in at least 3 of the 4 held-out VL tests (India exp1, India exp2, Brazil, Macedonia), the paper may say a composition-independent component exists; otherwise it must say the readout is mainly composition.
- Sensitivity only: same procedure fitting slopes on pooled controls of ALL cohorts in the fold's training set plus the held-out cohort's controls (transductive, flagged as optimistic).

## B. Exclusion/test swap (plan point 3)
- Rebuild every LOCO fold with Uganda (GSE117613) as the exclusion cohort instead of Benin. Test on Benin malaria vs Benin controls (93 vs 62) and all other endpoints in A.
- Report next to the frozen Benin-excluded results. No choice between them is made from test results: the frozen Benin-excluded signature stays primary; the swap is a robustness check.

## C. Asymptomatic infection: power, not "indistinguishable" (plan point 4)
- For each asymptomatic group vs its healthy controls (India QFT+, India DAT-high, Brazil DTH+, E-MTAB-8818 asymptomatic): observed AUC with 95% CI, and the minimum AUC detectable with 80% power at two-sided alpha 0.05 (Mann-Whitney, Noether approximation, and a 10,000-draw binormal simulation as a check).
- Wording rule: report "no difference was detected; the study could detect AUC >= X", never "indistinguishable".

## D. Small panel (plan point 5)
- Inside each LOCO fold, take the fold's own ranked up and down lists and keep the top k/2 up and top k/2 down, k = 4 and 6 (fixed; no other k, no greedy search).
- Two score forms: (i) percentile-rank form; (ii) qPCR-like form = mean log expression of up genes minus mean log expression of down genes within the sample (self-normalising, like a delta-Ct contrast; needs no other genes).
- Evaluate on the held-out cohort and the specificity cohorts. The final reported panel is the top k/2 + k/2 of the all-cohort final signature. No claim of qPCR performance: data are microarray/RNA-seq only.

## E. More fever mimics and raw TB (plan points 6 and 8)
- Candidate cohorts (subject to verification of design, tissue = whole blood, and healthy controls in the same series): dengue GSE51808, sepsis GSE54514, TB GSE107994 (RNA-seq) and/or GSE19491, scrub typhus if any whole-blood series with controls exists. HLH: dropped (no whole-blood series with controls known).
- Score each with the final 40-gene signature, the low-neutrophil score and the Suo 3-gene score; AUC disease vs that series' healthy controls with bootstrap CI; number of signature genes present reported. High AUC in a mimic means the readout is NOT specific against it and is reported as such.

## F. Suo weighted model (plan point 8)
- Apply logit = -18.7752806 + 0.7503904 IFNG + 2.2059416 GBP5 - 1.1916386 MX2 to log2 expression on Illumina cohorts only. Report AUC (intercept and scale do not affect AUC). Non-Illumina cohorts keep the unweighted mean-rank form, labelled as such.

## G. Paired comparisons (not in the original plan list; added because a reviewer will ask)
- DeLong test for the difference in AUC between the signature and (i) Suo 3-gene, (ii) low-neutrophil score, on the same samples, for each held-out VL test and each specificity cohort. Two-sided, no multiplicity correction claimed as confirmatory; reported as descriptive.

## H. Sudan (plan point 7)
- No new analysis. Text only: paired design on one platform (so platform offsets cancel), n = 9, different drug and sampling time from India.

## I. Precision (plan point 8)
- Text only: counts as fractions (e.g. 11/12), AUC to 3 decimals and CIs to 2 throughout, matching the result tables.
