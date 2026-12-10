
import pandas as pd, numpy as np, os, pickle, gzip, io, warnings; warnings.filterwarnings("ignore")
from scipy import stats
from sklearn.metrics import roc_auc_score
W = os.environ["CS_WORKDIR"]; D = W + "/.cache/geo-files"
_d = pickle.load(open(W + "/.cache/cohorts.pkl", "rb")); G, lab, common = _d["G"], _d["lab"], _d["common"]
def _states(acc, key):
    with gzip.open(f"{D}/{acc}_series_matrix.txt.gz", "rt", errors="replace") as fh:
        rows = [l.rstrip("\n").split("\t")[1:] for l in fh if l.startswith("!Sample_characteristics_ch1")]
    for r in rows:
        v = [x.strip('"') for x in r]
        if v[0].lower().startswith(key): return np.array([x.split(": ", 1)[1] for x in v])
s1, s2, sb = _states("GSE125991", "disease state"), _states("GSE125992", "disease state"), _states("GSE77528", "disease state")
X = {}
for k, s in (("India1", s1), ("India2", s2)):
    X[k] = {"healthy": np.array([x.startswith("Endemic Healthy Control") for x in s]),
            "active VL": s == "Active Visceral Leishmaniasis Case",
            "treated (day 30)": np.array(["treated" in x for x in s]),
            "Quantiferon+ asymptomatic": s == "Quantiferon positive asymptomatic",
            "DAT-high asymptomatic": np.array(["direct agglutination" in x for x in s])}
X["Brazil"] = {"healthy": sb == "healthy, Montenegro negative",
               "active VL": np.array(["before treatment" in x for x in sb]),
               "post-treatment (2-5 mo)": np.array(["after treatment" in x for x in sb]),
               "DTH+ asymptomatic": sb == "healthy, Montenegro positive"}
lab["Brazil"] = (X["Brazil"]["active VL"], X["Brazil"]["healthy"])   # corrected: DTH-negative healthy only
R = {k: G[k].loc[common].rank(axis=0, pct=True) for k in ["India1","India2","Brazil","Mal1","Mal2","Mac","TB"]}
Rc = {**R, "MacL": R["Mac"], "MacB": R["Mac"], "PN": R["TB"]}
def tstat(mat, a, b): return pd.Series(stats.ttest_ind(mat.loc[:, a], mat.loc[:, b], axis=1, equal_var=False).statistic, index=mat.index)
T = pd.DataFrame({k: tstat(Rc[k], p, n) for k, (p, n) in lab.items()})
def build(vl, oth=("Mal1",), k=20, thr=2.5):
    vt, ot = T[list(vl)], T[list(oth)]
    upc = (vt.min(axis=1) - ot.clip(lower=0).max(axis=1))[(vt.min(axis=1) > thr) & (ot.max(axis=1) < 1)]
    dnc = ((-vt).min(axis=1) - (-ot).clip(lower=0).max(axis=1))[((-vt).min(axis=1) > thr) & ((-ot).max(axis=1) < 1)]
    return upc.sort_values(ascending=False).index[:k].tolist(), dnc.sort_values(ascending=False).index[:k].tolist()
def generic(vl, k=20):
    vt = T[list(vl)]; s = vt.abs().min(axis=1) * np.sign(vt.iloc[:, 0]); s = s[np.sign(vt).nunique(axis=1) == 1]
    return s.sort_values(ascending=False).index[:k].tolist(), s.sort_values().index[:k].tolist()
def score(r, up, dn): return (r.loc[up].mean() - r.loc[dn].mean()).values
VLsets = {"India": ["India1","India2"], "Brazil": ["Brazil"], "Macedonia": ["MacL"]}
def train_of(held): return [k for h, ks in VLsets.items() if h != held for k in ks]
def auc(s, p, n): return roc_auc_score(np.r_[np.ones(p.sum()), np.zeros(n.sum())], np.r_[s[p], s[n]])
_rng = np.random.default_rng(0)
def auc_ci(s, p, n, B=1000):
    y = np.r_[np.ones(p.sum()), np.zeros(n.sum())]; x = np.r_[s[p], s[n]]; a = roc_auc_score(y, x); bs = []
    for _ in range(B):
        i = _rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], x[i]))
    return a, np.percentile(bs, 2.5), np.percentile(bs, 97.5)
