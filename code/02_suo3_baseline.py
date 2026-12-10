"""Suo et al. 2026 3-gene baseline (IFNG, GBP5, MX2) vs frozen VL signature.
Run from the repository root: python code/02_suo3_baseline.py. Writes results/suo3_baseline_comparison.csv."""
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vlcore_wrapper import vl, ROOT, DATA
G, lab, common, X, R, Rc = vl["G"], vl["lab"], vl["common"], vl["X"], vl["R"], vl["Rc"]
build, score, train_of, auc, auc_ci = vl["build"], vl["score"], vl["train_of"], vl["auc"], vl["auc_ci"]
TAB = os.path.join(ROOT, "results")
SUO = ["IFNG", "GBP5", "MX2"]
NEUT = ["FCGR3B", "CSF3R", "FPR1", "FPR2", "MNDA", "CMTM2", "PROK2"]
log = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

# ---- 0. reproduction check (no bootstrap draws used, so the auc_ci RNG stream is untouched) ----
upI, dnI = build(train_of("India")); upM, dnM = build(train_of("Macedonia"))
r_i1 = auc(score(R["India1"], upI, dnI), *lab["India1"]); r_ml = auc(score(Rc["MacL"], upM, dnM), *lab["MacL"])
say(f"REPRO India exp1 LOCO AUC = {r_i1:.3f} (frozen 0.900); Macedonia leish LOCO AUC = {r_ml:.3f} (frozen 0.879)")
if round(r_i1, 3) != 0.900 or round(r_ml, 3) != 0.879:
    say("REPRODUCTION FAILED - stopping"); open(os.path.join(TAB, "suo3_run_log.txt"), "w").write("\n".join(log)); sys.exit(1)
fin = pd.read_csv(os.path.join(TAB, "final_vl_specific_signature.csv"))
upF, dnF = fin.loc[fin.direction == "up", "gene"].tolist(), fin.loc[fin.direction == "down", "gene"].tolist()
upB, dnB = build(["India1", "India2", "Brazil", "MacL"])
say("final signature rebuilt from all VL cohorts matches frozen gene list:", set(upB) == set(upF) and set(dnB) == set(dnF))
neut_i1 = auc(-R["India1"].loc[NEUT].mean().values, *lab["India1"])
say(f"low-neutrophil score India exp1 = {neut_i1:.3f} (frozen 0.867)")
say("Suo genes in 8,895 universe:", {g: g in set(common) for g in SUO})

def suo(r): return r.loc[SUO].mean().values
rows = []
def add(comp, s, p, n, frozen, fsrc):
    a, lo, hi = auc_ci(s, p, n)
    rows.append(dict(comparison=comp, n_pos=int(p.sum()), n_neg=int(n.sum()), suo3_AUC=round(a, 3),
                     suo3_CI=f"{lo:.2f}-{hi:.2f}", frozen_signature_value=frozen, frozen_source=fsrc))
LOCO = "loco_results.csv (VL-specific, held-out fold)"
SPEC = "specificity_all_comparison_diseases.csv (VL signature)"
add("India exp1 VL vs healthy", suo(R["India1"]), *lab["India1"], "0.900 (0.67-1.00)", LOCO)
add("India exp2 VL vs healthy", suo(R["India2"]), *lab["India2"], "0.955 (0.84-1.00)", LOCO)
add("Brazil VL vs DTH-negative healthy", suo(R["Brazil"]), *lab["Brazil"], "1.000 (1.00-1.00)", LOCO)
add("Macedonia leishmaniasis vs healthy", suo(Rc["MacL"]), *lab["MacL"], "0.879 (0.74-0.99)", LOCO)
add("Uganda malaria vs healthy", suo(Rc["Mal2"]), *lab["Mal2"], "0.635 (0.41-0.83); LOCO folds 0.554-0.576", SPEC)
add("UK TB vs healthy", suo(Rc["TB"]), *lab["TB"], "0.335 (0.24-0.44); LOCO folds 0.217-0.462", SPEC)
add("UK pneumonia vs healthy", suo(Rc["PN"]), *lab["PN"], "0.328 (0.18-0.49); LOCO folds 0.289-0.395", SPEC)
add("Macedonia brucellosis vs healthy", suo(Rc["MacB"]), *lab["MacB"], "0.796 (0.70-0.88)", SPEC + " / Macedonia-held-out fold")
s_mac = suo(Rc["Mac"]); add("Macedonia leishmaniasis vs brucellosis", s_mac, lab["MacL"][0], lab["MacB"][0], "0.698 (0.53-0.85)", LOCO)
# treated / asymptomatic vs healthy: India pooled over exp1+exp2 (as in treated_asymptomatic_scores.csv), Brazil
TA = "treated_asymptomatic_scores.csv (held-out-fold signature; no CI)"
sI = np.r_[suo(R["India1"]), suo(R["India2"])]
mI = {g: np.r_[X["India1"][g], X["India2"][g]] for g in X["India1"]}
fz = {"treated (day 30)": "0.75", "Quantiferon+ asymptomatic": "0.445", "DAT-high asymptomatic": "0.438",
      "post-treatment (2-5 mo)": "1.0", "DTH+ asymptomatic": "0.548"}
for g in ["treated (day 30)", "Quantiferon+ asymptomatic", "DAT-high asymptomatic"]:
    add(f"India (exp1+2 pooled) {g} vs healthy", sI, mI[g], mI["healthy"], fz[g], TA)
sB = suo(R["Brazil"])
for g in ["post-treatment (2-5 mo)", "DTH+ asymptomatic"]:
    add(f"Brazil {g} vs healthy", sB, X["Brazil"][g], X["Brazil"]["healthy"], fz[g], TA)

# ---- Nepal and Sudan (new_cohorts.pkl) ----
nc = pickle.load(open(os.path.join(DATA, "new_cohorts.pkl"), "rb"))
GN, grp = nc["GN"], np.asarray(nc["grpN"])
genesN = [g for g in common if g in GN.index]
say(f"Nepal: {len(genesN)} of {len(common)} universe genes present; groups", dict(zip(*np.unique(grp, return_counts=True))))
RN = GN.loc[genesN].rank(axis=0, pct=True)
fN = score(RN, upF, dnF); ctl = grp == "CTRL"
say(f"Nepal final-signature check: enteric {auc(fN, grp == 'EF', ctl):.3f} (frozen 0.914), culture-neg {auc(fN, grp == 'sEF', ctl):.3f} (frozen 0.768)")
NEP = "nepal_enteric_fever_specificity.csv (final signature)"
add("Nepal enteric fever (culture+) vs healthy", suo(RN), grp == "EF", ctl, "0.914 (0.83-0.98)", NEP)
add("Nepal culture-negative fever vs healthy", suo(RN), grp == "sEF", ctl, "0.768 (0.69-0.85)", NEP)
GS, tit = nc["GS"], list(nc["titS"])
genesS = [g for g in common if g in GS.index]
RS = GS.loc[genesS].rank(axis=0, pct=True)
say(f"Sudan: {len(genesS)} universe genes present; Suo genes present:", {g: g in RS.index for g in SUO})
ids = sorted({t.split("_")[-1] for t in tit})
pre = [tit.index(f"VL_pre_{i}") for i in ids]; post = [tit.index(f"VL_post_{i}") for i in ids]
def sudan(s):
    d = s[pre] - s[post]; return int((d > 0).sum()), float(np.median(d)), float(stats.wilcoxon(s[pre], s[post]).pvalue)
fS = sudan(score(RS, [g for g in upF if g in RS.index], [g for g in dnF if g in RS.index]))
say(f"Sudan final-signature check: {fS[0]}/9 drop, median drop {fS[1]:.3f}, p {fS[2]:.2f} (frozen 6/9, 0.009, 0.57)")
k, md, p = sudan(suo(RS))
rows.append(dict(comparison="Sudan paired pre vs post treatment (9 patients)", n_pos=9, n_neg=9, suo3_AUC="",
                 suo3_CI="", suo3_paired=f"{k}/9 dropped; median drop {md:.3f}; Wilcoxon p {p:.2f}",
                 frozen_signature_value="6/9 dropped; median drop 0.009; Wilcoxon p 0.57",
                 frozen_source="sudan_treatment_response.csv (final signature)"))
out = pd.DataFrame(rows)[["comparison", "n_pos", "n_neg", "suo3_AUC", "suo3_CI", "suo3_paired", "frozen_signature_value", "frozen_source"]]
out.to_csv(os.path.join(TAB, "suo3_baseline_comparison.csv"), index=False)
open(os.path.join(TAB, "suo3_run_log.txt"), "w").write("\n".join(log) + "\n")
print(out.to_string())
