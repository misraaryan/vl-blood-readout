"""E-MTAB-8818 batch check. Two batch definitions from the SDRF:
(1) ENA submission (ERR2174xxx = samples first deposited for E-MTAB-4902/6137; ERR3957xxx = added later);
(2) sequencing sample sheet from submitted file names (numeric names 47-70 with S1-S24 = one 24-sample run, 'run A';
    named IDs such as P20-D0-M or C10F = 'run B').
AUCs of the final signature within each batch, and healthy-vs-healthy across batches (batch shift on the score)."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vlcore_wrapper import vl, ROOT, DATA
build, score, auc_ci, common = vl["build"], vl["score"], vl["auc_ci"], vl["common"]
D8 = os.path.join(DATA, "E-MTAB-8818")
sd = pd.read_csv(os.path.join(D8, "E-MTAB-8818.sdrf.txt"), sep="\t", dtype=str).drop_duplicates("Comment[ENA_RUN]").set_index("Comment[ENA_RUN]")
grp = sd["Characteristics[disease]"].map({"normal": "healthy", "positive serology to Leishmania": "asymptomatic", "visceral Leishmaniasis": "active VL"})
fn = sd["Comment[SUBMITTED_FILE_NAME]"].str.split("/").str[-1]
runA = fn.str.match(r"^\d+_S\d+_L\d+")
ena1 = sd.index.str.startswith("ERR2174")
C = pd.read_csv(os.path.join(D8, "expression_atlas", "E-MTAB-8818-raw-counts.tsv"), sep="\t")
nm = C["Gene Name"].astype("string"); ok = nm.notna() & (nm.str.strip() != "") & (nm != C["Gene ID"])
S = C.loc[ok].drop(columns="Gene ID").groupby("Gene Name").sum()[list(grp.index)]
cpm = S / S.sum(axis=0) * 1e6; L = np.log2(cpm[(cpm > 1).mean(axis=1) > 0.5] + 1)
R8 = L.loc[[g for g in common if g in L.index]].rank(axis=0, pct=True)
up, dn = build(["India1", "India2", "Brazil", "MacL"]); s = score(R8, [g for g in up if g in R8.index], [g for g in dn if g in R8.index])
g = grp.values; V, A, H = g == "active VL", g == "asymptomatic", g == "healthy"
print(pd.crosstab(pd.Series(np.where(runA, "run A (numeric names)", "run B (named IDs)"), name="sequencing batch"), pd.Series(g, name="group")))
print(pd.crosstab(pd.Series(np.where(ena1, "ERR2174 (first deposit)", "ERR3957 (later)"), name="ENA batch"), pd.Series(g, name="group")))
rows = []
for bname, mask in (("all", np.ones(len(g), bool)), ("run A only", runA.values), ("run B only", ~runA.values)):
    for comp, p, n in (("VL vs healthy", V, H), ("asymptomatic vs healthy", A, H), ("VL vs asymptomatic", V, A)):
        pp, nn = p & mask, n & mask
        if pp.sum() >= 2 and nn.sum() >= 2:
            a, lo, hi = auc_ci(s, pp, nn); rows.append(dict(batch=bname, comparison=comp, n_pos=int(pp.sum()), n_neg=int(nn.sum()), AUC=round(a, 3), CI=f"{lo:.2f}-{hi:.2f}"))
for gname, gm in (("healthy", H), ("active VL", V)):
    a, lo, hi = auc_ci(s, gm & runA.values, gm & ~runA.values)
    rows.append(dict(batch="run A vs run B", comparison=f"{gname}: run A vs run B (0.5 = no batch shift)", n_pos=int((gm & runA.values).sum()), n_neg=int((gm & ~runA.values).sum()), AUC=round(a, 3), CI=f"{lo:.2f}-{hi:.2f}"))
T = pd.DataFrame(rows); T.to_csv(os.path.join(ROOT, "results", "emtab8818_batch_check.csv"), index=False); print(T.to_string(index=False))
print("median score by batch x group:"); print(pd.DataFrame({"s": s, "g": g, "b": np.where(runA, "A", "B")}).groupby(["b", "g"]).s.median().round(3))
