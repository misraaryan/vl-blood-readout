"""Held-out sensitivity/specificity at a cutoff fixed on training cohorts only, and the summary figure
(score distributions + ROC) for every validation comparison. Added 12 Dec 2026 after reviewer feedback.

Rule (written before this script was first run):
- Fold H: signature genes come from the training VL comparisons (+ Benin malaria), exactly as in the LOCO.
- The cutoff is set ONLY from the training comparisons' own active-VL and healthy scores, pooled:
  the cutoff maximising Youden's J (sens + spec - 1); when several cutoffs tie, the midpoint of the tied range.
  Pooling is allowed because the score is built from within-sample percentile ranks (same 0-1 scale everywhere).
- The held-out cohort is then classified at that cutoff (score >= cutoff = VL-like); it never touches the cutoff.
- Sensitivity check: cutoff = 95th percentile of pooled training healthy-control scores (targets ~95% specificity).
- Sergipe (E-MTAB-8818, external): final all-cohort signature; cutoff from all four training comparisons.
- 95% CIs: Wilson score intervals for proportions; AUC CIs reuse vlcore.auc_ci (1,000 bootstraps).
Writes results/heldout_sens_spec.csv and results/paper_figures/fig1_heldout_summary.png/.pdf."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from vlcore_wrapper import vl, ROOT, DATA
build, train_of, score, auc_ci, R, lab, common = vl["build"], vl["train_of"], vl["score"], vl["auc_ci"], vl["R"], vl["lab"], vl["common"]
SRC = lambda k: "Mac" if k == "MacL" else k
NAME = {"India1": "India exp. 1", "India2": "India exp. 2", "Brazil": "Brazil (Teresina)", "MacL": "N. Macedonia", "Sergipe": "Brazil (Sergipe)*"}

def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)

def youden_mid(cases, ctrls):
    v = np.unique(np.r_[cases, ctrls]); cand = np.r_[v[0] - 1e-9, (v[:-1] + v[1:]) / 2, v[-1] + 1e-9]
    J = np.array([(cases >= c).mean() + (ctrls < c).mean() - 1 for c in cand])
    best = cand[np.isclose(J, J.max())]
    return (best.min() + best.max()) / 2, J.max()

def train_scores(keys, up, dn):
    cs, hs = [], []
    for k in keys:
        s = score(R[SRC(k)], up, dn); p, n = lab[k]; cs.append(s[p]); hs.append(s[n])
    return np.concatenate(cs), np.concatenate(hs)

# --- Sergipe (external RNA-seq), processed exactly as code/03_emtab8818_external.py ---
D8 = os.path.join(DATA, "E-MTAB-8818")
sd = pd.read_csv(os.path.join(D8, "E-MTAB-8818.sdrf.txt"), sep="\t", dtype=str)
ann = sd[["Comment[ENA_RUN]", "Characteristics[disease]"]].drop_duplicates().set_index("Comment[ENA_RUN]")
grp = ann.iloc[:, 0].map({"normal": "healthy", "positive serology to Leishmania": "asymptomatic", "visceral Leishmaniasis": "active VL"})
C = pd.read_csv(os.path.join(D8, "expression_atlas", "E-MTAB-8818-raw-counts.tsv"), sep="\t")
nm = C["Gene Name"].astype("string"); ok = nm.notna() & (nm.str.strip() != "") & (nm != C["Gene ID"])
S = C.loc[ok].drop(columns="Gene ID").groupby("Gene Name").sum()[list(grp.index)]
cpm = S / S.sum(axis=0) * 1e6; L = np.log2(cpm[(cpm > 1).mean(axis=1) > 0.5] + 1)
R8 = L.loc[[g for g in common if g in L.index]].rank(axis=0, pct=True)
g8 = grp.values

rows, plot = [], []
ALL = ["India1", "India2", "Brazil", "MacL"]
for held, keys in vl["VLsets"].items():
    up, dn = build(train_of(held)); tc, th = train_scores(train_of(held), up, dn)
    cut, J = youden_mid(tc, th); cut95 = np.percentile(th, 95)
    for k in keys:
        s = score(R[SRC(k)], up, dn); p, n = lab[k]; plot.append((k, s[p], s[n], cut))
        a, lo, hi = auc_ci(s, p, n)
        for rule, c in (("Youden midpoint (primary)", cut), ("95th pct of training controls", cut95)):
            tp, fn_, tn = int((s[p] >= c).sum()), int(p.sum()), int((s[n] < c).sum())
            rows.append(dict(fold=f"{held} held out", comparison=NAME[k], rule=rule, cutoff=round(c, 4), train_J=round(J, 3),
                             n_VL=fn_, n_healthy=int(n.sum()), AUC=round(a, 3), AUC_CI=f"{lo:.2f}-{hi:.2f}",
                             sens=f"{tp}/{fn_}", sens_pct=round(100 * tp / fn_, 1), sens_CI=f"{100*wilson(tp,fn_)[0]:.0f}-{100*wilson(tp,fn_)[1]:.0f}",
                             spec=f"{tn}/{int(n.sum())}", spec_pct=round(100 * tn / n.sum(), 1), spec_CI=f"{100*wilson(tn,n.sum())[0]:.0f}-{100*wilson(tn,n.sum())[1]:.0f}"))

up, dn = build(ALL); tc, th = train_scores(ALL, up, dn); cut, J = youden_mid(tc, th); cut95 = np.percentile(th, 95)
fin = pd.read_csv(os.path.join(ROOT, "results", "final_signature_genes.csv")); assert set(up + dn) == set(fin.gene)
u8, d8 = [g for g in up if g in R8.index], [g for g in dn if g in R8.index]
s8 = score(R8, u8, d8); V, H, A = g8 == "active VL", g8 == "healthy", g8 == "asymptomatic"
plot.append(("Sergipe", s8[V], s8[H], cut))
a, lo, hi = auc_ci(s8, V, H)
for rule, c in (("Youden midpoint (primary)", cut), ("95th pct of training controls", cut95)):
    tp, tn, fa = int((s8[V] >= c).sum()), int((s8[H] < c).sum()), int((s8[A] >= c).sum())
    rows.append(dict(fold="final (all VL cohorts); external", comparison=NAME["Sergipe"], rule=rule, cutoff=round(c, 4), train_J=round(J, 3),
                     n_VL=int(V.sum()), n_healthy=int(H.sum()), AUC=round(a, 3), AUC_CI=f"{lo:.2f}-{hi:.2f}",
                     sens=f"{tp}/{V.sum()}", sens_pct=round(100 * tp / V.sum(), 1), sens_CI=f"{100*wilson(tp,V.sum())[0]:.0f}-{100*wilson(tp,V.sum())[1]:.0f}",
                     spec=f"{tn}/{H.sum()}", spec_pct=round(100 * tn / H.sum(), 1), spec_CI=f"{100*wilson(tn,H.sum())[0]:.0f}-{100*wilson(tn,H.sum())[1]:.0f}",
                     note=f"asymptomatic called VL-like: {fa}/{A.sum()}; genes present {len(u8)}+{len(d8)}"))
T = pd.DataFrame(rows); os.makedirs(os.path.join(ROOT, "results", "paper_figures"), exist_ok=True)
T.to_csv(os.path.join(ROOT, "results", "heldout_sens_spec.csv"), index=False)
pd.set_option("display.width", 250); print(T.drop(columns=["fold"]).to_string(index=False))

# --- Figure: (a) score distributions with the training-set cutoff; (b) ROC curves ---
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"], "font.size": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6})
BLUE, GREY, INK = "#1f5aa6", "#8c8c8c", "#333333"
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.16, 2.0), gridspec_kw=dict(width_ratios=[1.62, 1]))
rng = np.random.default_rng(1)
for i, (k, cs, hs, c) in enumerate(plot):
    for off, v, col in ((-0.18, hs, GREY), (0.18, cs, BLUE)):
        ax.scatter(i + off + rng.uniform(-0.07, 0.07, len(v)), v, s=9, color=col, edgecolor="white", linewidth=0.3, zorder=3)
        ax.plot([i + off - 0.13, i + off + 0.13], [np.median(v)] * 2, color=INK, lw=1.2, zorder=4)
    ax.plot([i - 0.38, i + 0.38], [c, c], color=INK, ls=(0, (3, 2)), lw=0.8, zorder=2)
ax.set_xticks(range(len(plot))); ax.set_xticklabels([NAME[k].replace(" (", "\n(").replace("exp. ", "\nexp. ").replace("N. Mac", "North\nMac") for k, *_ in plot], linespacing=0.95)
ax.set_ylabel("Signature score (higher = more VL-like)"); ax.axhline(0, color="0.85", lw=0.5, zorder=1)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="none", color=GREY, ms=4, label="Healthy"), Line2D([], [], marker="o", ls="none", color=BLUE, ms=4, label="Active VL"),
                   Line2D([], [], color=INK, ls=(0, (3, 2)), lw=0.8, label="Cut-off from training groups")],
          frameon=False, loc="upper left", fontsize=7, ncol=3, bbox_to_anchor=(0, 1.13))
ax.set_title("(a)", loc="left", fontsize=8, x=-0.09, y=1.02)
styles = [("-", "o", "#0072B2"), ("--", "s", "#E69F00"), ("-.", "^", "#009E73"), (":", "D", "#CC79A7"), ("-", "v", "#333333")]
for (k, cs, hs, c), (ls, mk, col) in zip(plot, styles):
    y = np.r_[np.ones(len(cs)), np.zeros(len(hs))]; x = np.r_[cs, hs]; f, t, _ = roc_curve(y, x)
    a = T[(T.comparison == NAME[k]) & (T.rule.str.startswith("Youden"))].AUC.iloc[0]
    bx.plot(f, t, ls=ls, lw=1.3, color=col, label=f"{NAME[k]} ({a:.3f})")
    se = (cs >= c).mean(); sp = (hs < c).mean(); bx.plot(1 - sp, se, marker=mk, ms=4, color=col, mec="white", mew=0.4, ls="none", zorder=5)
bx.plot([0, 1], [0, 1], color="0.6", ls="--", lw=0.6)
bx.set_xlabel("1 - specificity"); bx.set_ylabel("Sensitivity"); bx.set_xlim(-0.02, 1.02); bx.set_ylim(-0.02, 1.03); bx.set_aspect("equal"); bx.set_anchor("W")
bx.legend(frameon=False, fontsize=6.5, loc="center left", bbox_to_anchor=(1.0, 0.5), title="AUC (markers: training cut-off)", title_fontsize=6.5, handlelength=2.2, alignment="left")
bx.set_title("(b)", loc="left", fontsize=8, x=-0.3, y=1.02)
fig.tight_layout(w_pad=0.8)
for ext in ("png", "pdf"): fig.savefig(os.path.join(ROOT, "results", "paper_figures", f"fig1_heldout_summary.{ext}"), dpi=600)
print("cutoffs per fold:", {k: round(c, 4) for k, _, _, c in plot})
