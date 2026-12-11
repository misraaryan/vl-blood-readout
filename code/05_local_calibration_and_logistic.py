"""Local-calibration simulation and logistic regression of the signature against the neutrophil score.

These two blocks are copied unchanged from the frozen analysis notebook (cells 69 and 90), which wrote
results/local_calibration_simulation.csv, results/incremental_value_vs_neutrophil.csv and
results/incremental_value_lrt_and_normal_neutrophil_cases.csv.

They are not a stand-alone script: they need the notebook state built earlier from vlcore.py
(R, X, lab, VLsets, common, build, score, train_of, auc, roc_auc_score, np, pd). To rerun them, load
vlcore.py first (for example `from vlcore_wrapper import vl; globals().update(vl)`), then run each block.
In block 2 the neutrophil list includes CXCR2, but `if g in common` drops it, so 7 genes are used
(6 in Sudan, where FCGR3B is also missing).
"""

# ---------------------------------------------------------------------------
# Block 1 (notebook cell 69): local calibration with n healthy controls per site
# Seed 42, 1,000 draws, z >= 2 called positive, n in 5, 10, 15, 20.
# ---------------------------------------------------------------------------
exec(open(os.environ["CS_WORKDIR"] + "/.cache/vlcore.py").read())
fu, fd = build(["India1","India2","Brazil","MacL"])
sigI, sigB, sigM = build(train_of("India")), build(train_of("Brazil")), build(train_of("Macedonia"))
# per site: healthy pool, and groups to evaluate (name -> scores). Signature never trained on that site.
sI = np.concatenate([score(R[k], *sigI) for k in ["India1","India2"]])
cat = lambda key: np.concatenate([X[k][key] for k in ["India1","India2"]])
sB = score(R["Brazil"], *sigB); sM = score(R["Mac"], *sigM)
sU = score(R["Mal2"], fu, fd); sT = score(R["TB"], fu, fd)
sites = {
 "India (Illumina)": (sI[cat("healthy")], {"VL": sI[cat("active VL")], "DAT-high asymptomatic": sI[cat("DAT-high asymptomatic")], "Quantiferon+ asymptomatic": sI[cat("Quantiferon+ asymptomatic")], "treated day 30": sI[cat("treated (day 30)")]}),
 "Brazil (Illumina)": (sB[X["Brazil"]["healthy"]], {"VL": sB[X["Brazil"]["active VL"]], "DTH+ asymptomatic": sB[X["Brazil"]["DTH+ asymptomatic"]], "post-treatment": sB[X["Brazil"]["post-treatment (2-5 mo)"]]}),
 "Macedonia (RNA-seq)": (sM[lab["MacL"][1]], {"VL": sM[lab["MacL"][0]], "brucellosis": sM[lab["MacB"][0]]}),
 "Uganda (Illumina, children)": (sU[lab["Mal2"][1]], {"malaria": sU[lab["Mal2"][0]]}),
 "UK (Illumina, centred)": (sT[lab["TB"][1]], {"TB": sT[lab["TB"][0]], "pneumonia": sT[lab["PN"][0]]}),
}
rng = np.random.default_rng(42); B = 1000; Z = 2.0
rows = []
for site, (hp, grp) in sites.items():
    for n in [5, 10, 15, 20]:
        if n >= len(hp): continue
        res = {k: [] for k in grp}; spec = []
        for _ in range(B):
            idx = rng.choice(len(hp), n, replace=False); ref = hp[idx]; mu, sd = ref.mean(), ref.std(ddof=1)
            rest = np.delete(hp, idx); spec.append(np.mean((rest - mu)/sd < Z))
            for k, v in grp.items(): res[k].append(np.mean((v - mu)/sd >= Z))
        row = {"site": site, "n local controls": n, "healthy not drawn": len(hp)-n, "specificity (undrawn healthy)": f"{np.median(spec):.2f} [{np.percentile(spec,25):.2f}-{np.percentile(spec,75):.2f}]"}
        for k, v in res.items(): row[f"% flagged: {k}"] = f"{100*np.median(v):.0f} [{100*np.percentile(v,25):.0f}-{100*np.percentile(v,75):.0f}]"
        rows.append(row)
cal = pd.DataFrame(rows); pd.set_option("display.width", 300); pd.set_option("display.max_columns", 20)
for site in sites: print(cal[cal.site == site].dropna(axis=1, how="all").to_string(index=False)); print()
cal.to_csv("local_calibration_simulation.csv", index=False)

# ---------------------------------------------------------------------------
# Block 2 (notebook cell 90): logistic regression, neutrophil score vs signature
# Features z-scored against each cohort's own healthy controls; 2,000 bootstrap
# resamples for the AUC difference; likelihood-ratio test within held-out cohorts.
# AUCs and logistic models use scikit-learn.
# ---------------------------------------------------------------------------
from sklearn.linear_model import LogisticRegression
from scipy.stats import chi2
NEU = [g for g in ["FCGR3B","CXCR2","CSF3R","FPR1","FPR2","MNDA","CMTM2","PROK2"] if g in common]
base = {"MacL": "Mac", "MacB": "Mac", "PN": "TB"}
def zf(k, sig):
    """Features z-scored against the cohort's own healthy controls: [neutrophil, signature]."""
    b = base.get(k, k); r = R[b]
    hc = {"Mac": lab["MacL"][1], "TB": lab["TB"][1]}.get(b, lab[b][1] if b in lab else None)
    f = np.c_[r.loc[NEU].mean().values, score(r, *sig)]
    return (f - f[hc].mean(0)) / f[hc].std(0, ddof=1)
rows, extra = [], []
rng = np.random.default_rng(0)
for held, hk in VLsets.items():
    tr = train_of(held); sig = build(tr)
    Xs, ys = [], []
    for k in tr:
        p, n = lab[k]; m = p | n; Xs.append(zf(k, sig)[m]); ys.append(p[m].astype(int))
    p, n = lab["Mal1"]; Xs.append(zf("Mal1", sig)[p]); ys.append(np.zeros(p.sum(), int))
    Xt, yt = np.vstack(Xs), np.concatenate(ys)
    mods = {"neutrophil only": [0], "signature only": [1], "neutrophil + signature": [0, 1]}
    fits = {nm: LogisticRegression(C=1e6, max_iter=1000).fit(Xt[:, c], yt) for nm, c in mods.items()}
    tests = [(f"held-out VL ({k})", k, lab[k]) for k in hk] + [("Uganda malaria", "Mal2", lab["Mal2"]), ("UK TB", "TB", lab["TB"]), ("UK pneumonia", "PN", lab["PN"])]
    if held == "Macedonia": tests.append(("leish vs brucellosis", "Mac", (lab["MacL"][0], lab["MacB"][0])))
    for name, k, (pp, nn) in tests:
        F = zf(k if k != "Mac" else "MacL", sig)
        s = {nm: fits[nm].decision_function(F[:, mods[nm]]) for nm in mods}
        a = {nm: auc(s[nm], pp, nn) for nm in mods}
        ip, ineg = np.where(pp)[0], np.where(nn)[0]; d = []
        for _ in range(2000):
            i1 = rng.choice(ip, len(ip)); i0 = rng.choice(ineg, len(ineg)); y = np.r_[np.ones(len(i1)), np.zeros(len(i0))]
            d.append(roc_auc_score(y, np.r_[s["neutrophil + signature"][i1], s["neutrophil + signature"][i0]]) - roc_auc_score(y, np.r_[s["neutrophil only"][i1], s["neutrophil only"][i0]]))
        rows.append((held, name, round(a["neutrophil only"], 3), round(a["signature only"], 3), round(a["neutrophil + signature"], 3),
                     f"{a['neutrophil + signature']-a['neutrophil only']:+.3f} ({np.percentile(d,2.5):+.2f} to {np.percentile(d,97.5):+.2f})",
                     f"{fits['neutrophil + signature'].coef_[0][0]:+.2f} / {fits['neutrophil + signature'].coef_[0][1]:+.2f}"))
    # secondary: likelihood-ratio test inside each held-out VL cohort (in-sample)
    for k in hk:
        pp, nn = lab[k]; m = pp | nn; F = zf(k, sig)[m]; y = pp[m].astype(int)
        def ll(cols):
            mm = LogisticRegression(C=1e6, max_iter=1000).fit(F[:, cols], y); pr = np.clip(mm.predict_proba(F[:, cols])[:, 1], 1e-9, 1-1e-9)
            return np.sum(y*np.log(pr) + (1-y)*np.log(1-pr))
        lr = 2*(ll([0, 1]) - ll([0])); extra.append((k, round(lr, 2), f"{chi2.sf(lr, 1):.2g}"))
        # VL cases with neutrophil score inside the healthy range (z > -2): how many does the signature flag (z >= 2)?
        Fk = zf(k, sig); nl = pp & (Fk[:, 0] > -2)
        extra.append((k + " VL with normal-range neutrophil score", int(nl.sum()), f"signature z>=2 flags {int((Fk[nl,1] >= 2).sum())}"))
inc = pd.DataFrame(rows, columns=["held-out fold", "test", "AUC neutrophil only", "AUC signature only", "AUC both", "delta AUC both - neutrophil (95% CI)", "coef neutrophil / signature"])
pd.set_option("display.width", 300); print(inc.to_string(index=False))
print("\nLikelihood-ratio test (signature added to neutrophil, within held-out cohort, in-sample) and normal-neutrophil VL cases:")
for e in extra: print("  ", e)
inc.to_csv("incremental_value_vs_neutrophil.csv", index=False)
pd.DataFrame(extra, columns=["cohort / subgroup", "LR statistic or n", "p-value or flagged"]).to_csv("incremental_value_lrt_and_normal_neutrophil_cases.csv", index=False)
