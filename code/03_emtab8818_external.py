"""E-MTAB-8818 (Brazil, Sergipe; RNA-seq) as an external VL cohort. Never used for gene selection.
Input: Expression Atlas raw counts and the ArrayExpress SDRF in data/E-MTAB-8818/. Writes results/emtab8818_external_validation.csv."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from vlcore_wrapper import vl, ROOT, DATA
common, auc_ci = vl["common"], vl["auc_ci"]
D = os.path.join(DATA, "E-MTAB-8818")
log = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

# --- sample annotation from SDRF (one row per read file; collapse to runs) ---
sd = pd.read_csv(os.path.join(D, "E-MTAB-8818.sdrf.txt"), sep="\t", dtype=str)
ann = sd[["Comment[ENA_RUN]", "Characteristics[individual]", "Characteristics[disease]"]].drop_duplicates()
ann.columns = ["run", "individual", "disease"]
say("SDRF runs:", ann.run.nunique(), "individuals:", ann.individual.nunique(), "annotation rows:", len(ann))
dup = ann[ann.individual.duplicated(keep=False)]
say("individuals with >1 run:", dup.individual.unique().tolist() or "none")
ann = ann.set_index("run")
grp = ann.disease.map({"normal": "healthy", "positive serology to Leishmania": "asymptomatic",
                       "visceral Leishmaniasis": "active VL"})
assert grp.notna().all()

# --- counts -> symbols -> CPM filter -> log2(CPM+1) -> universe -> ranks ---
C = pd.read_csv(os.path.join(D, "expression_atlas", "E-MTAB-8818-raw-counts.tsv"), sep="\t")
say("count matrix:", C.shape[0], "Ensembl genes x", C.shape[1] - 2, "runs")
assert set(grp.index) == set(C.columns[2:])
nm = C["Gene Name"].astype("string")
ok = nm.notna() & (nm.str.strip() != "") & (nm != C["Gene ID"])
say("Ensembl genes with a gene name (Atlas 'Gene Name' column, Ensembl 107):", int(ok.sum()))
S = C.loc[ok].drop(columns="Gene ID").groupby("Gene Name").sum()[list(grp.index)]
say("symbols after summing counts per symbol:", S.shape[0])
cpm = S / S.sum(axis=0) * 1e6
keep = (cpm > 1).mean(axis=1) > 0.5
L = np.log2(cpm[keep] + 1)
say("symbols kept (CPM > 1 in > 50% of 30 samples):", int(keep.sum()))
genes = [g for g in common if g in L.index]
say(f"universe genes present: {len(genes)} of {len(common)}")
Rk = L.loc[genes].rank(axis=0, pct=True)
fin = pd.read_csv(os.path.join(ROOT, "results", "final_vl_specific_signature.csv"))
up = [g for g in fin.loc[fin.direction == "up", "gene"] if g in Rk.index]
dn = [g for g in fin.loc[fin.direction == "down", "gene"] if g in Rk.index]
say(f"final signature genes present: {len(up)}/20 up, {len(dn)}/20 down; missing:",
    sorted(set(fin.gene) - set(up) - set(dn)) or "none")
NEUT = ["FCGR3B", "CSF3R", "FPR1", "FPR2", "MNDA", "CMTM2", "PROK2"]; SUO = ["IFNG", "GBP5", "MX2"]
nn = [g for g in NEUT if g in Rk.index]; ss = [g for g in SUO if g in Rk.index]
say("neutrophil markers present:", nn, "; Suo genes present:", ss)
scores = {"VL signature (final, all-cohort)": (Rk.loc[up].mean() - Rk.loc[dn].mean()).values,
          "low-neutrophil score (minus mean rank of markers)": -Rk.loc[nn].mean().values,
          "Suo 3-gene (IFNG, GBP5, MX2)": Rk.loc[ss].mean().values}
g = grp.values; H, A, V = g == "healthy", g == "asymptomatic", g == "active VL"
say("groups:", {"active VL": int(V.sum()), "asymptomatic": int(A.sum()), "healthy": int(H.sum())})

rows = []
for name, s in scores.items():
    for comp, p, n in (("active VL vs healthy", V, H),
                       ("asymptomatic vs healthy (0.5 = like healthy)", A, H),
                       ("active VL vs asymptomatic", V, A)):
        a, lo, hi = auc_ci(s, p, n)
        rows.append(dict(score=name, comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()),
                         AUC=round(a, 3), CI_95=f"{lo:.2f}-{hi:.2f}"))

# --- local calibration: 5 drawn healthy controls, z >= 2, 1,000 draws ---
rng = np.random.default_rng(0); hidx = np.where(H)[0]
def q(x): return f"{np.median(x):.2f} [{np.percentile(x, 25):.2f}-{np.percentile(x, 75):.2f}]"
for name, s in scores.items():
    spec, fv, fa = [], [], []
    for _ in range(1000):
        d = rng.choice(hidx, 5, replace=False); und = np.setdiff1d(hidx, d)
        z = (s - s[d].mean()) / s[d].std(ddof=1)
        spec.append((z[und] < 2).mean()); fv.append((z[V] >= 2).mean() * 100); fa.append((z[A] >= 2).mean() * 100)
    rows.append(dict(score=name, comparison="local calibration: 5 healthy drawn, z>=2, 1000 draws, median [IQR]",
                     calib_specificity_undrawn_healthy=q(spec), calib_pct_VL_flagged=q(fv),
                     calib_pct_asymptomatic_flagged=q(fa)))
out = pd.DataFrame(rows)
out[["n_pos", "n_neg"]] = out[["n_pos", "n_neg"]].astype("Int64")
out.to_csv(os.path.join(ROOT, "results", "emtab8818_external_validation.csv"), index=False)
open(os.path.join(ROOT, "results", "emtab8818_run_log.txt"), "w").write("\n".join(log) + "\n")
print(out.to_string())
