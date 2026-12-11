"""Paired day-0 vs day-30 check of the FULL signature score in India1 (GSE125991) and India2 (GSE125992).
Uses code/vlcore.py unchanged via vlcore_wrapper.py. Pairing (ActiveCase_PatientN with Treated_PatientN) and
the up/down halves follow the notebook cell that produced results/treatment_recovery_by_axis.csv.
The paper reports the India held-out signature (built without the Indian cohorts): 7 of 9 lower, p = 0.039;
10 of 10 lower, p = 0.002 (two-sided Wilcoxon signed-rank). Writes results/treatment_fullscore_check.csv."""
import os, sys, gzip
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from vlcore_wrapper import vl, ROOT
R, X, D, build, train_of, score, common = vl["R"], vl["X"], vl["D"], vl["build"], vl["train_of"], vl["score"], vl["common"]
NEU = [g for g in ["FCGR3B","CXCR2","CSF3R","FPR1","FPR2","MNDA","CMTM2","PROK2"] if g in common]
final = build(["India1","India2","Brazil","MacL"])          # final signature: all VL cohorts, Benin malaria exclusion
heldI = build(train_of("India"))                             # India-held-out signature (used for the workbook rows)
ref = pd.read_csv(os.path.join(ROOT, "results", "final_signature_genes.csv"))
assert sorted(ref.gene) == sorted(final[0] + final[1]), "final signature does not match the frozen table"
rows = []
for k, acc in [("India1","GSE125991"), ("India2","GSE125992")]:
    with gzip.open(f"{D}/{acc}_series_matrix.txt.gz", "rt", errors="replace") as fh:
        titles = [t.strip('"') for t in next(l for l in fh if l.startswith("!Sample_title")).rstrip("\n").split("\t")[1:]]
    pa = [(titles.index(t), titles.index(t.replace("ActiveCase","Treated"))) for t in titles if "ActiveCase" in t and t.replace("ActiveCase","Treated") in titles]
    r = R[k]; h = X[k]["healthy"]
    for sname, (up, dn) in [("final (all VL cohorts)", final), ("India held-out", heldI)]:
        measures = [("FULL score", score(r, up, dn)), ("up half", r.loc[up].mean().values), ("down half", -r.loc[dn].mean().values)]
        if sname.startswith("final"): measures.append(("neutrophil score", -r.loc[NEU].mean().values))
        for nm, v in measures:
            sig_label = "n/a (marker genes)" if nm == "neutrophil score" else sname
            act = np.array([v[i] for i, _ in pa]); trt = np.array([v[j] for _, j in pa]); d = act - trt; hm = np.median(v[h])
            rows.append(dict(experiment=k, accession=acc, signature=sig_label, measure=nm, pairs=len(pa),
                             pairs_lower_after=int((trt < act).sum()), median_active=round(float(np.median(act)), 3),
                             median_treated=round(float(np.median(trt)), 3), median_healthy=round(float(hm), 3),
                             median_drop=round(float(np.median(d)), 3),
                             median_pct_gap_recovered=f"{100*np.median(d/(act-hm)):.0f}%",
                             wilcoxon_p_two_sided=float(f"{wilcoxon(d).pvalue:.3g}")))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(ROOT, "results", "treatment_fullscore_check.csv"), index=False)
pd.set_option("display.width", 250); print(out.to_string(index=False))
print("pairs India1/India2 titles checked; final up:", final[0][:3], "...")
