"""Pre-specified robustness analyses (see upgrade/00_analysis_plan.md), sections A, B, C, D, F, G.
Run from the repository root with VL_DATA pointing at the data folder:
    python upgrade/code/10_upgrade_analyses.py
Writes CSV tables and a run log to upgrade/results/. Frozen results in results/ are not touched."""
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "code"))
from vlcore_wrapper import vl, DATA
G, lab, common, X, R, Rc, T = vl["G"], vl["lab"], vl["common"], vl["X"], vl["R"], vl["Rc"], vl["T"]
build, score, train_of, auc, VLsets = vl["build"], vl["score"], vl["train_of"], vl["auc"], vl["VLsets"]
OUT = os.path.join(ROOT, "upgrade", "results"); os.makedirs(OUT, exist_ok=True)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- reproduction gate
upI, dnI = build(train_of("India")); upM, dnM = build(train_of("Macedonia"))
r1 = auc(score(R["India1"], upI, dnI), *lab["India1"]); r2 = auc(score(Rc["MacL"], upM, dnM), *lab["MacL"])
fin = pd.read_csv(os.path.join(ROOT, "results", "final_signature_genes.csv"))
upF = fin.loc[fin.direction == "up", "gene"].tolist(); dnF = fin.loc[fin.direction == "down", "gene"].tolist()
uB, dB = build(["India1", "India2", "Brazil", "MacL"])
ok = round(r1, 3) == 0.900 and round(r2, 3) == 0.879 and set(uB) == set(upF) and set(dB) == set(dnF)
say(f"REPRO India exp1 {r1:.3f} (0.900), Macedonia {r2:.3f} (0.879), final list identical: {set(uB) == set(upF) and set(dB) == set(dnF)}")
if not ok: sys.exit("reproduction failed")

# ---------------------------------------------------------------- shared helpers
rng = np.random.default_rng(0)
def ci(s, p, n, B=1000):
    """AUC and percentile bootstrap CI; separate RNG so frozen RNG streams are untouched."""
    y = np.r_[np.ones(p.sum()), np.zeros(n.sum())]; x = np.r_[np.asarray(s)[p], np.asarray(s)[n]]
    from sklearn.metrics import roc_auc_score
    a = roc_auc_score(y, x); bs = []
    r = np.random.default_rng(0)
    for _ in range(B):
        i = r.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], x[i]))
    return round(a, 3), f"{np.percentile(bs, 2.5):.2f}-{np.percentile(bs, 97.5):.2f}"

def delong(s1, s2, p, n):
    """Paired DeLong test for two scores on the same samples. Returns (auc1, auc2, p)."""
    def comp(s):
        X1, Y0 = np.asarray(s)[p], np.asarray(s)[n]
        psi = (X1[:, None] > Y0[None, :]) + 0.5 * (X1[:, None] == Y0[None, :])
        return psi.mean(), psi.mean(axis=1), psi.mean(axis=0)
    a1, v10a, v01a = comp(s1); a2, v10b, v01b = comp(s2)
    m, k = p.sum(), n.sum()
    S10 = np.cov(np.vstack([v10a, v10b])); S01 = np.cov(np.vstack([v01a, v01b]))
    var = (S10[0, 0] + S10[1, 1] - 2 * S10[0, 1]) / m + (S01[0, 0] + S01[1, 1] - 2 * S01[0, 1]) / k
    if var <= 0: return a1, a2, 1.0
    z = (a1 - a2) / np.sqrt(var); return a1, a2, 2 * stats.norm.sf(abs(z))

MARK = {"neutrophil": ["FCGR3B", "CSF3R", "FPR1", "FPR2", "MNDA", "CMTM2", "PROK2"],
        "monocyte": ["CD14", "LYZ", "CSF1R", "FCN1", "VCAN", "S100A12"],
        "T cell": ["CD3E", "CD3D", "CD3G", "CD2", "CD5", "CD6", "LCK", "CD28"],
        "B cell": ["MS4A1", "CD79A", "CD79B", "CD19", "CD22", "BANK1"],
        "NK cell": ["GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "GZMB"],
        "plasma cell": ["TNFRSF17", "TXNDC5", "POU2AF1"],
        "erythroid": ["ALAS2", "CA1", "AHSP", "HBD", "EPB42", "SNCA"],
        "platelet": ["PPBP", "ITGA2B", "GP9", "TUBB1"]}
ALLMARK = {g for v in MARK.values() for g in v}
SUO = ["IFNG", "GBP5", "MX2"]
def cells(r):
    return pd.DataFrame({c: r.loc[[g for g in m if g in r.index]].mean() for c, m in MARK.items()}).T
def neut(r): return -r.loc[[g for g in MARK["neutrophil"] if g in r.index]].mean().values
def suo(r): return r.loc[[g for g in SUO if g in r.index]].mean().values
say("marker genes present in universe:", {c: sum(g in set(common) for g in m) for c, m in MARK.items()})
say("signature genes that are markers:", sorted(set(upF + dnF) & ALLMARK) or "none")

# other cohorts: Nepal, Sudan, E-MTAB-8818
nc = pickle.load(open(os.path.join(DATA, "new_cohorts.pkl"), "rb"))
GN, grpN = nc["GN"], np.asarray(nc["grpN"])
RN = GN.loc[[g for g in common if g in GN.index]].rank(axis=0, pct=True)
GS, titS = nc["GS"], list(nc["titS"])
RS = GS.loc[[g for g in common if g in GS.index]].rank(axis=0, pct=True)
idsS = sorted({t.split("_")[-1] for t in titS})
preS = [titS.index(f"VL_pre_{i}") for i in idsS]; postS = [titS.index(f"VL_post_{i}") for i in idsS]
E = os.path.join(DATA, "E-MTAB-8818")
C8 = pd.read_csv(os.path.join(E, "E-MTAB-8818-raw-counts.tsv"), sep="\t")
sd = pd.read_csv(os.path.join(E, "E-MTAB-8818.condensed-sdrf.tsv"), sep="\t", header=None, dtype=str, names=range(7))
dis = sd[(sd[3] == "characteristic") & (sd[4] == "disease")].set_index(2)[5]
g8 = dis.map({"normal": "healthy", "positive serology to Leishmania": "asymptomatic", "visceral Leishmaniasis": "active VL"})
nm = C8["Gene Name"].astype("string"); keep = nm.notna() & (nm.str.strip() != "") & (nm != C8["Gene ID"])
S8 = C8.loc[keep].drop(columns="Gene ID").groupby("Gene Name").sum()[list(g8.index)]
cpm = S8 / S8.sum(axis=0) * 1e6; L8 = np.log2(cpm[(cpm > 1).mean(axis=1) > 0.5] + 1)
R8 = L8.loc[[g for g in common if g in L8.index]].rank(axis=0, pct=True)
g8 = g8.values; H8, A8, V8 = g8 == "healthy", g8 == "asymptomatic", g8 == "active VL"
say("E-MTAB-8818 groups VL/asym/healthy:", V8.sum(), A8.sum(), H8.sum(), "; universe genes", R8.shape[0])
chk = auc(score(R8, [g for g in upF if g in R8.index], [g for g in dnF if g in R8.index]), V8, H8)
say(f"E-MTAB-8818 frozen-signature check: {chk:.3f} (expected 0.972)")

# India pooled groups (as in treated_asymptomatic_scores.csv)
mI = {g: np.r_[X["India1"][g], X["India2"][g]] for g in X["India1"]}
def india_pooled(f): return np.r_[f("India1"), f("India2")]

def tstat(mat, a, b):
    return pd.Series(stats.ttest_ind(mat.loc[:, a], mat.loc[:, b], axis=1, equal_var=False).statistic, index=mat.index)
def build_from(Tdf, vlk, oth, k=20, thr=2.5, exclude=()):
    Tdf = Tdf.drop(index=[g for g in exclude if g in Tdf.index])
    vt, ot = Tdf[list(vlk)], Tdf[list(oth)]
    upc = (vt.min(axis=1) - ot.clip(lower=0).max(axis=1))[(vt.min(axis=1) > thr) & (ot.max(axis=1) < 1)]
    dnc = ((-vt).min(axis=1) - (-ot).clip(lower=0).max(axis=1))[((-vt).min(axis=1) > thr) & ((-ot).max(axis=1) < 1)]
    return upc.sort_values(ascending=False).index[:k].tolist(), dnc.sort_values(ascending=False).index[:k].tolist()

SPEC = [("Uganda malaria vs healthy", "Mal2"), ("Benin malaria vs healthy", "Mal1"), ("UK TB vs healthy", "TB"),
        ("UK pneumonia vs healthy", "PN"), ("Macedonia brucellosis vs healthy", "MacB")]
HELD = {"India": [("India exp1 VL vs healthy", "India1"), ("India exp2 VL vs healthy", "India2")],
        "Brazil": [("Brazil VL vs healthy", "Brazil")], "Macedonia": [("Macedonia leishmaniasis vs healthy", "MacL")]}
def mac_lb(s): return s, lab["MacL"][0], lab["MacB"][0]

# ================================================================ A. composition-residual signature
say("\n=== A. composition-residual signature ===")
CS = {k: cells(R[k]) for k in R}
def slopes(train_keys):
    """OLS of each gene's rank on 8 cell scores + cohort dummies, healthy controls of train_keys pooled."""
    Ys, Xs, D = [], [], []
    for j, k in enumerate(train_keys):
        src = {"MacL": "Mac", "MacB": "Mac", "PN": "TB"}.get(k, k); n = lab[k][1]
        Ys.append(R[src].loc[common].values[:, n]); Xs.append(CS[src].values[:, n])
        d = np.zeros((len(train_keys), n.sum())); d[j] = 1; D.append(d)
    Y = np.hstack(Ys).T; Xm = np.vstack([np.hstack(Xs), np.hstack(D)]).T
    b, *_ = np.linalg.lstsq(Xm, Y, rcond=None)
    say(f"  slopes fitted on {Y.shape[0]} pooled controls from {train_keys}")
    return pd.DataFrame(b[:8].T, index=common, columns=list(MARK))
def resid(r, bet):
    cs = cells(r); g = [x for x in bet.index if x in r.index]
    return r.loc[g] - bet.loc[g].values @ cs.loc[list(MARK)].values
RES = {"MacL": "Mac", "MacB": "Mac", "PN": "TB"}
rowsA = []
def addA(fold, comp, s, p, n, kind):
    a, c = ci(s, p, n); rowsA.append(dict(fold=fold, score=kind, comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()), AUC=a, CI_95=c))
foldsA = {}
for held in ["India", "Brazil", "Macedonia"]:
    tr = train_of(held); bet = slopes(tr + ["Mal1"])
    Rr = {k: resid(R[k], bet) for k in R}; Rrc = {**Rr, **{a: Rr[b] for a, b in RES.items()}}
    Tr = pd.DataFrame({k: tstat(Rrc[k], *lab[k]) for k in tr + ["Mal1"]})
    up, dn = build_from(Tr, tr, ["Mal1"], exclude=ALLMARK); foldsA[held] = (bet, up, dn)
    say(f"  fold {held}: {len(up)} up / {len(dn)} down; overlap with frozen fold list:",
        len(set(up + dn) & set(sum(build(tr), []))))
    for comp, k in HELD[held] + SPEC:
        addA(f"{held} held out", comp, score(Rrc[k], up, dn), *lab[k], "residual signature (residual ranks)")
        addA(f"{held} held out", comp, score(Rc[k], up, dn), *lab[k], "residual-selected genes on raw ranks")
    addA(f"{held} held out", "Macedonia leishmaniasis vs brucellosis", *mac_lb(score(Rr["Mac"], up, dn)), "residual signature (residual ranks)")
    if held == "India":
        s = india_pooled(lambda k: score(Rr[k], up, dn))
        for g in ["treated (day 30)", "Quantiferon+ asymptomatic", "DAT-high asymptomatic"]:
            addA("India held out", f"India pooled {g} vs healthy", s, mI[g], mI["healthy"], "residual signature (residual ranks)")
    if held == "Brazil":
        s = score(Rr["Brazil"], up, dn)
        for g in ["post-treatment (2-5 mo)", "DTH+ asymptomatic"]:
            addA("Brazil held out", f"Brazil {g} vs healthy", s, X["Brazil"][g], X["Brazil"]["healthy"], "residual signature (residual ranks)")
# final residual signature (all VL cohorts)
allvl = ["India1", "India2", "Brazil", "MacL"]; bet = slopes(allvl + ["Mal1"])
Rr = {k: resid(R[k], bet) for k in R}; Rrc = {**Rr, **{a: Rr[b] for a, b in RES.items()}}
Tr = pd.DataFrame({k: tstat(Rrc[k], *lab[k]) for k in allvl + ["Mal1"]})
upA, dnA = build_from(Tr, allvl, ["Mal1"], exclude=ALLMARK)
bet.to_csv(os.path.join(OUT, "A_residual_slopes_final.csv"))  # used to score external cohorts
open(os.path.join(OUT, "universe_genes.txt"), "w").write("\n".join(common) + "\n")
say("  final residual signature up:", upA); say("  final residual signature down:", dnA)
say("  overlap with frozen 40 genes:", len(set(upA + dnA) & set(upF + dnF)))
for comp, k in SPEC: addA("final (all VL cohorts)", comp, score(Rrc[k], upA, dnA), *lab[k], "residual signature (residual ranks)")
addA("final (all VL cohorts)", "Macedonia leishmaniasis vs brucellosis", *mac_lb(score(Rr["Mac"], upA, dnA)), "residual signature (residual ranks)")
RNr = resid(RN, bet)
for comp, gg in (("Nepal enteric fever vs healthy", "EF"), ("Nepal culture-negative fever vs healthy", "sEF")):
    addA("final (all VL cohorts)", comp, score(RNr, [g for g in upA if g in RNr.index], [g for g in dnA if g in RNr.index]), grpN == gg, grpN == "CTRL", "residual signature (residual ranks)")
R8r = resid(R8, bet); s8 = score(R8r, [g for g in upA if g in R8r.index], [g for g in dnA if g in R8r.index])
addA("final (all VL cohorts)", "E-MTAB-8818 VL vs healthy", s8, V8, H8, "residual signature (residual ranks)")
addA("final (all VL cohorts)", "E-MTAB-8818 asymptomatic vs healthy", s8, A8, H8, "residual signature (residual ranks)")
RSr = resid(RS, bet); sS = score(RSr, [g for g in upA if g in RSr.index], [g for g in dnA if g in RSr.index])
dS = sS[preS] - sS[postS]
rowsA.append(dict(fold="final (all VL cohorts)", score="residual signature (residual ranks)", comparison="Sudan paired pre vs post (9)",
                  paired=f"{(dS > 0).sum()}/9 dropped; median drop {np.median(dS):.3f}; Wilcoxon p {stats.wilcoxon(sS[preS], sS[postS]).pvalue:.2f}"))
# correlation of residual score with neutrophil score in healthy controls (held-out fold score)
for held, (bet_h, up, dn) in foldsA.items():
    for comp, k in HELD[held]:
        src = RES.get(k, k); rr = resid(R[src], bet_h); n = lab[k][1]
        rho_res = stats.spearmanr(score(rr, up, dn)[n], neut(R[src])[n]).statistic
        u0, d0 = build(train_of(held)); rho_raw = stats.spearmanr(score(R[src], u0, d0)[n], neut(R[src])[n]).statistic
        rowsA.append(dict(fold=f"{held} held out", score="Spearman with low-neutrophil score, healthy controls",
                          comparison=comp, n_neg=int(n.sum()), rho_residual=round(rho_res, 2), rho_frozen=round(rho_raw, 2)))
A = pd.DataFrame(rowsA); A.to_csv(os.path.join(OUT, "A_composition_residual.csv"), index=False)
pd.DataFrame({"gene": upA + dnA, "direction": ["up"] * len(upA) + ["down"] * len(dnA)}).to_csv(os.path.join(OUT, "A_residual_signature_genes.csv"), index=False)
heldA = A[(A.score == "residual signature (residual ranks)") & A.comparison.isin([c for v in HELD.values() for c, _ in v]) & A.fold.str.contains("held out")]
n_ok = int((heldA.AUC >= 0.75).sum())
say(f"  DECISION RULE: residual held-out VL AUC >= 0.75 in {n_ok} of 4 tests ->",
    "composition-independent component supported" if n_ok >= 3 else "readout is mainly composition")
say(heldA[["comparison", "AUC", "CI_95"]].to_string(index=False))

# ================================================================ B. Uganda as exclusion cohort
say("\n=== B. exclusion swap: Uganda excluded, Benin tested ===")
rowsB = []
def addB(fold, comp, s, p, n, sig):
    a, c = ci(s, p, n); rowsB.append(dict(fold=fold, signature=sig, comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()), AUC=a, CI_95=c))
foldsB = {}
for held in ["India", "Brazil", "Macedonia"]:
    tr = train_of(held); up, dn = build(tr, oth=("Mal2",)); u0, d0 = build(tr); foldsB[held] = (up, dn)
    say(f"  fold {held}: Uganda-excluded {len(up)}+{len(dn)} genes; overlap with Benin-excluded fold list {len(set(up + dn) & set(u0 + d0))}/40")
    for comp, k in HELD[held] + SPEC:
        addB(f"{held} held out", comp, score(Rc[k], up, dn), *lab[k], "Uganda-excluded")
        addB(f"{held} held out", comp, score(Rc[k], u0, d0), *lab[k], "Benin-excluded (frozen)")
    addB(f"{held} held out", "Macedonia leishmaniasis vs brucellosis", *mac_lb(score(R["Mac"], up, dn)), "Uganda-excluded")
    if held == "India":
        s = india_pooled(lambda k: score(R[k], up, dn))
        for g in ["treated (day 30)", "Quantiferon+ asymptomatic", "DAT-high asymptomatic"]:
            addB("India held out", f"India pooled {g} vs healthy", s, mI[g], mI["healthy"], "Uganda-excluded")
    if held == "Brazil":
        s = score(R["Brazil"], up, dn)
        for g in ["post-treatment (2-5 mo)", "DTH+ asymptomatic"]:
            addB("Brazil held out", f"Brazil {g} vs healthy", s, X["Brazil"][g], X["Brazil"]["healthy"], "Uganda-excluded")
upB, dnB = build(allvl, oth=("Mal2",))
say("  final Uganda-excluded up:", upB); say("  final Uganda-excluded down:", dnB)
say("  overlap with frozen 40:", len(set(upB + dnB) & set(upF + dnF)))
for comp, k in SPEC:
    addB("final (all VL cohorts)", comp, score(Rc[k], upB, dnB), *lab[k], "Uganda-excluded")
    addB("final (all VL cohorts)", comp, score(Rc[k], upF, dnF), *lab[k], "Benin-excluded (frozen)")
addB("final (all VL cohorts)", "Macedonia leishmaniasis vs brucellosis", *mac_lb(score(R["Mac"], upB, dnB)), "Uganda-excluded")
for comp, gg in (("Nepal enteric fever vs healthy", "EF"), ("Nepal culture-negative fever vs healthy", "sEF")):
    addB("final (all VL cohorts)", comp, score(RN, [g for g in upB if g in RN.index], [g for g in dnB if g in RN.index]), grpN == gg, grpN == "CTRL", "Uganda-excluded")
s8 = score(R8, [g for g in upB if g in R8.index], [g for g in dnB if g in R8.index])
addB("final (all VL cohorts)", "E-MTAB-8818 VL vs healthy", s8, V8, H8, "Uganda-excluded")
addB("final (all VL cohorts)", "E-MTAB-8818 asymptomatic vs healthy", s8, A8, H8, "Uganda-excluded")
B = pd.DataFrame(rowsB); B.to_csv(os.path.join(OUT, "B_exclusion_swap_uganda.csv"), index=False)
pd.DataFrame({"gene": upB + dnB, "direction": ["up"] * len(upB) + ["down"] * len(dnB)}).to_csv(os.path.join(OUT, "B_uganda_excluded_signature_genes.csv"), index=False)
say(B[B.comparison.str.contains("Benin|India exp|Brazil VL|leishmaniasis vs healthy")][["fold", "signature", "comparison", "AUC", "CI_95"]].to_string(index=False))

# ================================================================ C. power for asymptomatic groups
say("\n=== C. power: minimum detectable AUC (80% power, two-sided alpha 0.05) ===")
def noether(n1, n2, a=0.05, pw=0.8):
    N = n1 + n2; c = n1 / N; return 0.5 + (stats.norm.ppf(1 - a / 2) + stats.norm.ppf(pw)) / np.sqrt(12 * c * (1 - c) * N)
def sim_mde(n1, n2, reps=10000, a=0.05):
    r = np.random.default_rng(0)
    for A_ in np.arange(0.60, 0.99, 0.005):
        d = np.sqrt(2) * stats.norm.ppf(A_)
        x = r.normal(d, 1, (reps, n1)); y = r.normal(0, 1, (reps, n2))
        p = stats.mannwhitneyu(x, y, axis=1, alternative="two-sided").pvalue
        if (p < a).mean() >= 0.8: return round(A_, 3)
    return np.nan
TA = pd.read_csv(os.path.join(ROOT, "results", "treated_asymptomatic_scores.csv"))
EM = pd.read_csv(os.path.join(ROOT, "results", "emtab8818_external_validation.csv"))
grpsC = [("India pooled, Quantiferon+ asymptomatic", 17, 16, "0.445", "treated_asymptomatic_scores.csv (no CI in table)"),
         ("India pooled, DAT-high asymptomatic", 8, 16, "0.438", "treated_asymptomatic_scores.csv (no CI in table)"),
         ("Brazil, DTH+ asymptomatic", 14, 15, "0.548", "treated_asymptomatic_scores.csv (no CI in table)"),
         ("E-MTAB-8818, seropositive asymptomatic", 9, 9, "0.556 (0.26-0.85)", "emtab8818_external_validation.csv")]
rowsC = []
for name, n1, n2, obs, src in grpsC:
    rowsC.append(dict(group_vs_healthy=name, n_group=n1, n_healthy=n2, observed_AUC=obs, source=src,
                      MDE_AUC_noether=round(noether(n1, n2), 3), MDE_AUC_simulation=sim_mde(n1, n2)))
# CIs for the India/Brazil asymptomatic AUCs (same held-out-fold signatures as the frozen table)
sI = india_pooled(lambda k: score(R[k], upI, dnI)); uBr, dBr = build(train_of("Brazil")); sBr = score(R["Brazil"], uBr, dBr)
for row, (s, p, n) in zip(rowsC[:3], [(sI, mI["Quantiferon+ asymptomatic"], mI["healthy"]), (sI, mI["DAT-high asymptomatic"], mI["healthy"]),
                                      (sBr, X["Brazil"]["DTH+ asymptomatic"], X["Brazil"]["healthy"])]):
    a, c = ci(s, p, n); row["recomputed_AUC"] = a; row["CI_95"] = c
C = pd.DataFrame(rowsC); C.to_csv(os.path.join(OUT, "C_asymptomatic_power.csv"), index=False); say(C.to_string(index=False))

# ================================================================ D. small panels (selected inside folds)
say("\n=== D. 4- and 6-gene panels selected inside each LOCO fold ===")
GG = {**G, "MacL": G["Mac"], "MacB": G["Mac"], "PN": G["TB"]}
def expr(k, up, dn):
    g = GG[k]; return (g.loc[up].mean() - g.loc[dn].mean()).values
rowsD = []
def addD(fold, panel, form, comp, s, p, n):
    a, c = ci(s, p, n); rowsD.append(dict(fold=fold, panel=panel, form=form, comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()), AUC=a, CI_95=c))
for held in ["India", "Brazil", "Macedonia"]:
    up, dn = build(train_of(held))
    for kk in (4, 6):
        u, d = up[:kk // 2], dn[:kk // 2]; pn = f"{kk} genes: up {','.join(u)}; down {','.join(d)}"
        for comp, k in HELD[held] + SPEC:
            addD(f"{held} held out", pn, "rank", comp, score(Rc[k], u, d), *lab[k])
            addD(f"{held} held out", pn, "expression difference (qPCR-like)", comp, expr(k, u, d), *lab[k])
finals = {}
for kk in (4, 6):
    u, d = upF[:kk // 2], dnF[:kk // 2]; finals[kk] = (u, d); pn = f"{kk} genes: up {','.join(u)}; down {','.join(d)}"
    say(f"  final {kk}-gene panel: up {u}, down {d}")
    for comp, k in SPEC:
        addD("final (all VL cohorts)", pn, "rank", comp, score(Rc[k], u, d), *lab[k])
        addD("final (all VL cohorts)", pn, "expression difference (qPCR-like)", comp, expr(k, u, d), *lab[k])
    addD("final (all VL cohorts)", pn, "rank", "Macedonia leishmaniasis vs brucellosis", *mac_lb(score(R["Mac"], u, d)))
    for comp, gg in (("Nepal enteric fever vs healthy", "EF"), ("Nepal culture-negative fever vs healthy", "sEF")):
        if all(g in RN.index for g in u + d):
            addD("final (all VL cohorts)", pn, "rank", comp, score(RN, u, d), grpN == gg, grpN == "CTRL")
            addD("final (all VL cohorts)", pn, "expression difference (qPCR-like)", comp, (GN.loc[u].mean() - GN.loc[d].mean()).values, grpN == gg, grpN == "CTRL")
    if all(g in R8.index for g in u + d):
        addD("final (all VL cohorts)", pn, "rank", "E-MTAB-8818 VL vs healthy", score(R8, u, d), V8, H8)
        addD("final (all VL cohorts)", pn, "expression difference (qPCR-like)", "E-MTAB-8818 VL vs healthy", (L8.loc[u].mean() - L8.loc[d].mean()).values, V8, H8)
    if all(g in RS.index for g in u + d):
        sS = score(RS, u, d); dS = sS[preS] - sS[postS]
        rowsD.append(dict(fold="final (all VL cohorts)", panel=pn, form="rank", comparison="Sudan paired pre vs post (9)",
                          paired=f"{(dS > 0).sum()}/9 dropped; median drop {np.median(dS):.3f}; Wilcoxon p {stats.wilcoxon(sS[preS], sS[postS]).pvalue:.2f}"))
D = pd.DataFrame(rowsD); D.to_csv(os.path.join(OUT, "D_small_panels.csv"), index=False)
say(D[D.comparison.isin([c for v in HELD.values() for c, _ in v])][["fold", "panel", "form", "comparison", "AUC", "CI_95"]].to_string(index=False))

# ================================================================ F. Suo weighted model (Illumina only) + G. paired DeLong
say("\n=== F/G. Suo weighted (Illumina) and paired DeLong comparisons ===")
W = {"IFNG": 0.7503904, "GBP5": 2.2059416, "MX2": -1.1916386}
def suo_w(g): return sum(w * g.loc[k].values for k, w in W.items())
ILL = {"India1", "India2", "Brazil", "Mal1", "Mal2", "TB", "PN"}
rowsG = []
def compare(fold, comp, sig, p, n, k=None, rk=None, gk=None):
    rk = rk if rk is not None else Rc[k]
    cand = {"Suo 3-gene (mean rank)": suo(rk), "low-neutrophil score": neut(rk)}
    if gk is not None: cand["Suo 3-gene (published weights)"] = suo_w(gk)
    a0, c0 = ci(sig, p, n)
    for nm_, s in cand.items():
        a1, c1 = ci(s, p, n); _, _, pv = delong(sig, s, p, n)
        rowsG.append(dict(fold=fold, comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()), signature_AUC=a0, signature_CI=c0,
                          comparator=nm_, comparator_AUC=a1, comparator_CI=c1, delong_p=round(pv, 4)))
for held in ["India", "Brazil", "Macedonia"]:
    up, dn = build(train_of(held))
    for comp, k in HELD[held]:
        compare(f"{held} held out", comp, score(Rc[k], up, dn), *lab[k], k=k, gk=GG[k] if k in ILL else None)
# Uganda, TB, pneumonia: final signature (none of these was used to build it). Benin is the exclusion cohort,
# so its row is a sanity check, not a test. Macedonia comparisons use the Macedonia-held-out fold (frozen convention).
for comp, k in SPEC:
    if k in ("MacB",): continue
    lbl = "final (all VL cohorts)" + (" - Benin was the exclusion cohort, NOT a test" if k == "Mal1" else "")
    compare(lbl, comp, score(Rc[k], upF, dnF), *lab[k], k=k, gk=GG[k] if k in ILL else None)
compare("Macedonia held out", "Macedonia brucellosis vs healthy", score(Rc["MacB"], upM, dnM), *lab["MacB"], k="MacB")
compare("Macedonia held out", "Macedonia leishmaniasis vs brucellosis", score(R["Mac"], upM, dnM), lab["MacL"][0], lab["MacB"][0], rk=R["Mac"])
uN, dN = [g for g in upF if g in RN.index], [g for g in dnF if g in RN.index]
for comp, gg in (("Nepal enteric fever vs healthy", "EF"), ("Nepal culture-negative fever vs healthy", "sEF")):
    compare("final (all VL cohorts)", comp, score(RN, uN, dN), grpN == gg, grpN == "CTRL", rk=RN, gk=GN)
u8, d8 = [g for g in upF if g in R8.index], [g for g in dnF if g in R8.index]
compare("final (all VL cohorts)", "E-MTAB-8818 VL vs healthy", score(R8, u8, d8), V8, H8, rk=R8)
compare("final (all VL cohorts)", "E-MTAB-8818 VL vs asymptomatic", score(R8, u8, d8), V8, A8, rk=R8)
Gt = pd.DataFrame(rowsG); Gt.to_csv(os.path.join(OUT, "FG_suo_weighted_and_paired_delong.csv"), index=False)
say(Gt.to_string(index=False))
open(os.path.join(OUT, "run_log_10_upgrade.txt"), "w").write("\n".join(LOG) + "\n")
