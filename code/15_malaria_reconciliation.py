"""One table reconciling every Uganda-malaria (and UK TB/pneumonia) AUC quoted in the paper: same data and controls, different gene sets."""
import os, sys, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vlcore_wrapper import vl, ROOT
b, tr, s, auc_ci, R, lab, gen = vl["build"], vl["train_of"], vl["score"], vl["auc_ci"], vl["R"], vl["lab"], vl["generic"]
src = {"Mal2": "Mal2", "Mal1": "Mal1", "TB": "TB", "PN": "TB"}
nm = {"Mal2": "Uganda malaria vs healthy", "Mal1": "Benin malaria vs healthy (used for exclusion)", "TB": "UK TB vs healthy", "PN": "UK pneumonia vs healthy"}
sets = {f"{h} held out": tr(h) for h in vl["VLsets"]}; sets["final (all 3 VL cohorts)"] = ["India1", "India2", "Brazil", "MacL"]
rows = []
for fold, keys in sets.items():
    for sig, (up, dn) in (("VL-only comparator", gen(keys)), ("malaria-excluded (paper signature)", b(keys))):
        for k in ["Mal2", "TB", "PN", "Mal1"]:
            a, lo, hi = auc_ci(s(R[src[k]], up, dn), *lab[k])
            rows.append(dict(gene_set=fold, signature=sig, comparison=nm[k], AUC=round(a, 3), CI=f"{lo:.2f}-{hi:.2f}"))
T = pd.DataFrame(rows); T.to_csv(os.path.join(ROOT, "results", "malaria_reconciliation.csv"), index=False)
print(T.pivot_table(index=["signature", "comparison"], columns="gene_set", values="AUC", aggfunc="first").to_string())
