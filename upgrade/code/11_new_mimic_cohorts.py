"""Plan section E: score new fever-mimic and TB cohorts with the frozen 40-gene signature and comparators.
Standalone (needs only the files in results/ and upgrade/results/ plus the downloaded GEO files).
    python upgrade/code/11_new_mimic_cohorts.py --geo <folder with GSE*/ and platforms/> [--inspect]
--inspect prints the sample characteristics of each series so the group rules below can be checked.
Writes upgrade/results/E_new_mimic_cohorts.csv and run_log_11_mimics.txt.

Fixed rules (set before scoring):
- Whole-blood samples only. One sample per person: the first/acute time point (sepsis day 1; TB baseline).
- Disease group vs that series' own healthy controls. Series without healthy controls are not scored.
- Probes -> gene symbols from the GEO platform annotation; several probes per symbol: the probe with the highest mean
  (single-channel arrays) or the mean of probes (two-colour log-ratio array GSE206829). Values above 50 at the
  99th percentile are treated as linear and log2-transformed (floor 1).
- Within-sample percentile ranks over the 8,895-gene universe genes present in the series.
- Scores: frozen 40-gene signature; low-neutrophil score; Suo 3-gene mean rank; Suo published weights (Illumina only);
  final 4- and 6-gene panels (rank form); composition-residual signature (slopes from upgrade/results).
- Deviation (added after GSE206829, whose deposited log-ratios are ~53% "null"): a sample whose score cannot be
  computed (all genes of that score missing) is dropped for that score only, and the drop is logged. Ranks skip missing values.
- AUC with percentile bootstrap 95% CI (1,000 resamples, seed 0); paired DeLong test signature vs each comparator."""
import os, sys, re, gzip, glob, argparse, io, numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "upgrade", "results")
ap = argparse.ArgumentParser(); ap.add_argument("--geo", required=True); ap.add_argument("--inspect", action="store_true")
args = ap.parse_args(); GEO = args.geo
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

common = [l.strip() for l in open(os.path.join(OUT, "universe_genes.txt")) if l.strip()]
fin = pd.read_csv(os.path.join(ROOT, "results", "final_signature_genes.csv"))
upF = fin.loc[fin.direction == "up", "gene"].tolist(); dnF = fin.loc[fin.direction == "down", "gene"].tolist()
resg = pd.read_csv(os.path.join(OUT, "A_residual_signature_genes.csv"))
upA = resg.loc[resg.direction == "up", "gene"].tolist(); dnA = resg.loc[resg.direction == "down", "gene"].tolist()
bet = pd.read_csv(os.path.join(OUT, "A_residual_slopes_final.csv"), index_col=0)
MARK = {"neutrophil": ["FCGR3B", "CSF3R", "FPR1", "FPR2", "MNDA", "CMTM2", "PROK2"],
        "monocyte": ["CD14", "LYZ", "CSF1R", "FCN1", "VCAN", "S100A12"],
        "T cell": ["CD3E", "CD3D", "CD3G", "CD2", "CD5", "CD6", "LCK", "CD28"],
        "B cell": ["MS4A1", "CD79A", "CD79B", "CD19", "CD22", "BANK1"],
        "NK cell": ["GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "GZMB"],
        "plasma cell": ["TNFRSF17", "TXNDC5", "POU2AF1"],
        "erythroid": ["ALAS2", "CA1", "AHSP", "HBD", "EPB42", "SNCA"],
        "platelet": ["PPBP", "ITGA2B", "GP9", "TUBB1"]}
SUO_W = {"IFNG": 0.7503904, "GBP5": 2.2059416, "MX2": -1.1916386}
P4 = (upF[:2], dnF[:2]); P6 = (upF[:3], dnF[:3])

# ------------------------------------------------------------------ readers
def find(pattern):
    hits = sorted(glob.glob(os.path.join(GEO, "**", pattern), recursive=True))
    if not hits: sys.exit(f"missing file: {pattern}")
    return hits
def read_matrix(path):
    meta, rows, inside = {}, [], False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"): inside = True; continue
            if line.startswith("!series_matrix_table_end"): break
            if inside: rows.append(line.rstrip("\n")); continue
            if line.startswith("!Sample_"):
                p = line.rstrip("\n").split("\t"); key = p[0]
                vals = [x.strip('"') for x in p[1:]]
                meta.setdefault(key, []).append(vals)
    M = pd.read_csv(io.StringIO("\n".join(rows)), sep="\t", index_col=0, low_memory=False) if rows else None
    if M is not None: M.columns = [c.strip('"') for c in M.columns]; M.index = [str(i).strip('"') for i in M.index]
    ann = pd.DataFrame({"gsm": meta["!Sample_geo_accession"][0]})
    for key, lists in meta.items():
        for j, v in enumerate(lists):
            if key == "!Sample_characteristics_ch1" or key == "!Sample_characteristics_ch2":
                lab = v[0].split(": ", 1)[0] if ": " in v[0] else f"{key}_{j}"
                ann[f"{key[8:]}|{lab}"] = [x.split(": ", 1)[1] if ": " in x else x for x in v]
            elif key in ("!Sample_title", "!Sample_source_name_ch1", "!Sample_source_name_ch2"):
                ann[key[8:]] = v
    return M, ann.set_index("gsm")
def annot_map(gpl):
    f = glob.glob(os.path.join(GEO, "**", f"{gpl}.annot.gz"), recursive=True)
    if f:
        with gzip.open(f[0], "rt", errors="replace") as fh:
            lines = [l for l in fh if not l.startswith(("!", "#", "^"))]
        A = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, low_memory=False)
        return A.set_index("ID")["IDENTIFIER" if "IDENTIFIER" in A.columns else "Gene symbol"].dropna()
    f = find(f"{gpl}_family.soft.gz")[0]; rows, inside = [], False
    with gzip.open(f, "rt", errors="replace") as fh:
        for l in fh:
            if l.startswith("!platform_table_begin"): inside = True; continue
            if l.startswith("!platform_table_end"): break
            if inside: rows.append(l)
    A = pd.read_csv(io.StringIO("".join(rows)), sep="\t", dtype=str, low_memory=False)
    col = "ORF" if "ORF" in A.columns else [c for c in A.columns if "symbol" in c.lower()][0]
    return A.set_index("ID")[col].dropna()
def to_symbols(M, mp, how):
    mp = mp.reindex(M.index).dropna(); mp = mp[~mp.str.contains("///")]
    X = M.loc[mp.index].apply(pd.to_numeric, errors="coerce"); X["sym"] = mp.values
    if how == "mean": return X.groupby("sym").mean()
    X["m"] = X.drop(columns="sym").mean(axis=1)
    return X.sort_values("m", ascending=False).drop_duplicates("sym").set_index("sym").drop(columns="m")
def logify(L):
    return np.log2(L.clip(lower=1)) if np.nanpercentile(L.values, 99) > 50 else L

# ------------------------------------------------------------------ scoring
def ci(s, p, n, B=1000):
    y = np.r_[np.ones(p.sum()), np.zeros(n.sum())]; x = np.r_[s[p], s[n]]; a = roc_auc_score(y, x); bs = []
    r = np.random.default_rng(0)
    for _ in range(B):
        i = r.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: bs.append(roc_auc_score(y[i], x[i]))
    return round(a, 3), f"{np.percentile(bs, 2.5):.2f}-{np.percentile(bs, 97.5):.2f}"
def delong(s1, s2, p, n):
    def comp(s):
        X1, Y0 = s[p], s[n]; psi = (X1[:, None] > Y0[None, :]) + 0.5 * (X1[:, None] == Y0[None, :])
        return psi.mean(axis=1), psi.mean(axis=0)
    a10, a01 = comp(s1); b10, b01 = comp(s2)
    S10 = np.cov(np.vstack([a10, b10])); S01 = np.cov(np.vstack([a01, b01]))
    v = (S10[0, 0] + S10[1, 1] - 2 * S10[0, 1]) / p.sum() + (S01[0, 0] + S01[1, 1] - 2 * S01[0, 1]) / n.sum()
    return 1.0 if v <= 0 else 2 * stats.norm.sf(abs((a10.mean() - b10.mean()) / np.sqrt(v)))
def scores(L, illumina):
    R = L.loc[[g for g in common if g in L.index]].rank(axis=0, pct=True)
    def sc(u, d):
        u = [g for g in u if g in R.index]; d = [g for g in d if g in R.index]
        return (R.loc[u].mean() - R.loc[d].mean()).values, len(u) + len(d)
    out = {}
    out["frozen 40-gene signature"] = sc(upF, dnF)
    nm = [g for g in MARK["neutrophil"] if g in R.index]; out["low-neutrophil score"] = (-R.loc[nm].mean().values, len(nm))
    sg = [g for g in SUO_W if g in R.index]; out["Suo 3-gene (mean rank)"] = (R.loc[sg].mean().values, len(sg))
    if illumina and all(g in L.index for g in SUO_W):
        out["Suo 3-gene (published weights)"] = (sum(w * L.loc[g].values for g, w in SUO_W.items()), 3)
    out["4-gene panel"] = sc(*P4); out["6-gene panel"] = sc(*P6)
    cs = pd.DataFrame({c: R.loc[[g for g in m if g in R.index]].mean() for c, m in MARK.items()}).T
    g = [x for x in bet.index if x in R.index]; Rr = R.loc[g] - bet.loc[g].values @ cs.loc[list(MARK)].values
    u = [x for x in upA if x in Rr.index]; d = [x for x in dnA if x in Rr.index]
    out["composition-residual signature"] = ((Rr.loc[u].mean() - Rr.loc[d].mean()).values, len(u) + len(d))
    return out, R.shape[0]

# ------------------------------------------------------------------ cohorts: (label, loader) with fixed group rules
def col(ann, *keys):
    """Return the first annotation column whose name contains any key (case-insensitive)."""
    for k in keys:
        c = [x for x in ann.columns if k.lower() in x.lower()]
        if c: return ann[c[0]].astype(str)
    sys.exit(f"no annotation column matching {keys}: {list(ann.columns)}")

COHORTS = {}
def gse51808():
    M, ann = read_matrix(find("GSE51808_series_matrix.txt.gz")[0]); s = col(ann, "status").str.lower()
    grp = pd.Series("", index=ann.index); grp[s.str.contains("control|healthy")] = "healthy"
    grp[s.str.fullmatch(r"\s*df\s*|dengue fever")] = "dengue fever"; grp[s.str.contains("dhf|haemorrhagic|hemorrhagic")] = "dengue haemorrhagic fever"
    return M, ann, grp, "GPL13158", "max", False
COHORTS["GSE51808 dengue (Affymetrix)"] = gse51808
def gse54514():
    M, ann = read_matrix(find("GSE54514_series_matrix.txt.gz")[0])
    s = col(ann, "disease status", "group", "status").str.lower(); t = col(ann, "time", "day").str.lower()
    d1 = t.str.contains(r"(?:\b|_)(?:d1|day 1|day1)\b")
    grp = pd.Series("", index=ann.index); grp[d1 & s.str.contains("healthy|control")] = "healthy"
    grp[d1 & s.str.contains("sepsis") & ~s.str.contains("non")] = "sepsis (survivors), day 1"
    grp[d1 & s.str.contains("sepsis") & s.str.contains("non")] = "sepsis (non-survivors), day 1"
    return M, ann, grp, "GPL6947", "max", True
COHORTS["GSE54514 sepsis (Illumina)"] = gse54514
def gse69528():
    M, ann = read_matrix(find("GSE69528_series_matrix.txt.gz")[0]); s = col(ann, "study group", "group").str.lower()
    grp = pd.Series("", index=ann.index); grp[s.str.contains("healthy") & s.str.contains("uninfected")] = "healthy"
    grp[s.str.contains("melioid")] = "melioidosis sepsis"; grp[s.str.contains("other sepsis")] = "other sepsis"
    return M, ann, grp, "GPL10558", "max", True
COHORTS["GSE69528 sepsis/melioidosis (Illumina)"] = gse69528
def gse19491():
    Ms = [read_matrix(f) for f in find("GSE19491*series_matrix.txt.gz")]
    M = pd.concat([m for m, _ in Ms], axis=1); ann = pd.concat([a for _, a in Ms])
    M = M.loc[:, ~M.columns.duplicated()]; ann = ann[~ann.index.duplicated()]
    src = col(ann, "source_name_ch1").str.lower(); ill = col(ann, "illness", "disease").str.lower()
    wb = src.str.contains("whole blood")
    tp = ann[[c for c in ann.columns if re.search("time|treatment", c, re.I)]].astype(str).agg(" ".join, axis=1).str.lower() \
        if any(re.search("time|treatment", c, re.I) for c in ann.columns) else pd.Series("", index=ann.index)
    base = ~tp.str.contains(r"\b(?:2|12)[\s_]*month|week|post") | tp.str.contains(r"\b0[\s_]*month|pre|baseline")
    grp = pd.Series("", index=ann.index); grp[wb & ill.str.contains("control")] = "healthy"
    grp[wb & base & ill.str.contains(r"\bptb\b|active|pulmonary tb")] = "active TB"
    return M, ann, grp, "GPL6947", "max", True
COHORTS["GSE19491 TB, Berry 2010 (Illumina)"] = gse19491
def edger_xlsx(gse, label_rules):
    f = [x for x in find(f"{gse}*") if re.search("edger|normali", x, re.I) and x.endswith((".xlsx", ".xlsx.gz"))][0]
    X = pd.read_excel(f, index_col=None)
    say(f"  {gse} expression file {os.path.basename(f)}: columns {list(X.columns[:4])} ...")
    symcol = [c for c in X.columns if re.search("gene.?name|symbol", str(c), re.I)]
    idcol = X.columns[0]
    X = X.set_index(symcol[0] if symcol else idcol)
    X = X[[c for c in X.columns if not re.search("gene|symbol|biotype|ensembl|id$", str(c), re.I)]]
    X = X.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    X = X[~X.index.duplicated()]
    M, ann = read_matrix(find(f"{gse}*series_matrix.txt.gz")[0])
    title = col(ann, "title"); ann = ann.assign(title=title)
    keymap = {t: g for g, t in title.items()}
    X = X[[c for c in X.columns if c in keymap or c in ann.index]]
    X.columns = [keymap.get(c, c) for c in X.columns]
    grp = label_rules(ann)
    return X.astype(float), ann, grp, None, "none", False
def leic(ann):
    g = col(ann, "group").str.lower(); t = col(ann, "timepoint", "time").str.lower() if any("time" in c.lower() for c in ann.columns) else pd.Series("baseline", index=ann.index)
    base = t.str.contains("baseline|^0|month_0") | (t == "nan")
    grp = pd.Series("", index=ann.index); grp[base & g.str.contains("control")] = "healthy"
    grp[base & g.str.contains("active")] = "active TB"; return grp
COHORTS["GSE107994 TB, Leicester (RNA-seq)"] = lambda: edger_xlsx("GSE107994", leic)
COHORTS["GSE107991 TB, London (RNA-seq)"] = lambda: edger_xlsx("GSE107991", leic)
def gse206829():
    M, ann = read_matrix(find("GSE206829_series_matrix.txt.gz")[0])
    cols2 = [c for c in ann.columns if c.startswith("characteristics_ch2")]
    s = ann[cols2 + ["source_name_ch2"]].astype(str).agg(" | ".join, axis=1).str.lower() if "source_name_ch2" in ann.columns else ann[cols2].astype(str).agg(" | ".join, axis=1).str.lower()
    grp = pd.Series("", index=ann.index); grp[s.str.contains("healthy")] = "healthy"
    for k, v in (("dengue", "dengue"), ("orientia|tsutsugamushi|scrub", "scrub typhus (O. tsutsugamushi)"),
                 ("rickettsia typhi|murine", "murine typhus (R. typhi)"), ("typhi[^m]|salmonella|s\\. typhi", "enteric fever (S. Typhi)"),
                 ("e\\. coli|escherichia", "E. coli infection")):
        grp[s.str.contains(k) & (grp == "")] = v
    return M, ann, grp, "GPL20858", "mean", False
COHORTS["GSE206829 acute febrile illness, Sri Lanka (two-colour array)"] = gse206829

rows = []
for name, loader in COHORTS.items():
    say(f"\n=== {name}")
    M, ann, grp, gpl, how, illumina = loader()
    if args.inspect:
        for c in ann.columns:
            vc = ann[c].astype(str).value_counts()
            if len(vc) <= 40: say(f"  [{c}] " + "; ".join(f"{k} ({v})" for k, v in vc.items())[:600])
        say("  groups assigned:", grp.value_counts().to_dict()); continue
    L = to_symbols(M, annot_map(gpl), how) if gpl else M
    L = logify(L)
    L = L[[c for c in L.columns if c in grp.index and grp[c] != ""]]; g = grp[L.columns].values
    say("  groups:", pd.Series(g).value_counts().to_dict(), "| symbols:", L.shape[0])
    sc, nuni = scores(L, illumina); say(f"  universe genes present: {nuni} of {len(common)}")
    H = g == "healthy"
    for dis in [x for x in pd.unique(g) if x != "healthy"]:
        P = g == dis
        if P.sum() < 5 or H.sum() < 5: say(f"  skip {dis}: too few"); continue
        base = sc["frozen 40-gene signature"][0]
        for sname, (s, ng) in sc.items():
            ok = ~np.isnan(s) & ~np.isnan(base); dropped = int(((P | H) & ~ok).sum())
            if dropped: say(f"  {sname}, {dis}: {dropped} sample(s) with missing score dropped")
            Pk, Hk = P & ok, H & ok
            a, c = ci(s, Pk, Hk)
            rows.append(dict(cohort=name, comparison=f"{dis} vs healthy", n_pos=int(Pk.sum()), n_neg=int(Hk.sum()), score=sname,
                             genes_present=ng, AUC=a, CI_95=c,
                             delong_p_vs_signature="" if sname == "frozen 40-gene signature" else round(delong(base, s, Pk, Hk), 4)))
        say("  " + dis + ": " + "; ".join(f"{r['score']} {r['AUC']}" for r in rows if r["cohort"] == name and r["comparison"] == f"{dis} vs healthy"))
if not args.inspect:
    E = pd.DataFrame(rows); E.to_csv(os.path.join(OUT, "E_new_mimic_cohorts.csv"), index=False)
    print("\nCSV_BEGIN"); print(E.to_csv(index=False)); print("CSV_END")
open(os.path.join(OUT, "run_log_11_mimics" + ("_inspect" if args.inspect else "") + ".txt"), "w").write("\n".join(LOG) + "\n")
