"""Paper Fig. 3: the final signature in 13 non-VL conditions (directional AUC with 95% CI; values at right),
with the low-neutrophil and unweighted Suo 3-gene scores as markers. Brucellosis uses the Macedonia-held-out signature.
Reads results/specificity_all_comparison_diseases.csv, results/suo3_baseline_comparison.csv and
upgrade/results/E_new_mimic_cohorts.csv. Writes results/paper_figures/fig3_specificity_all_conditions.png."""
import os, csv, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results"); U = os.path.join(ROOT, "upgrade", "results")
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"],
                     "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False})
BLUE, GREY, ORANGE = "#1f5aa6", "#8c8c8c", "#c2700a"
def rng(s): a, b = s.split("-"); return float(a), float(b)
rows = []  # (group, label, {score: (auc, lo, hi)})
sp = list(csv.DictReader(open(os.path.join(R, "specificity_all_comparison_diseases.csv"))))
suo = {r["comparison"]: r for r in csv.DictReader(open(os.path.join(R, "suo3_baseline_comparison.csv")))}
frozen = [("Malaria, Uganda (34)", "Malaria, Uganda (34)", "Uganda malaria vs healthy", "malaria"),
          ("Tuberculosis, UK (40)", "TB, UK (40)", "UK TB vs healthy", "bact"),
          ("Pneumonia, UK (16)", "Pneumonia, UK (16)", "UK pneumonia vs healthy", "bact"),
          ("Brucellosis, Macedonia (74)", "Brucellosis, Macedonia (74)", "Macedonia brucellosis vs healthy", "fever"),
          ("Enteric fever, Nepal (31)", "Enteric fever, Nepal (31)", "Nepal enteric fever (culture+) vs healthy", "fever"),
          ("Culture-negative fever, Nepal (71)", "Culture-neg. fever, Nepal (71)", "Nepal culture-negative fever vs healthy", "fever")]
for key, lab, sk, grp in frozen:
    v = {r["score"]: (float(r["directional AUC"]), float(r["CI low"]), float(r["CI high"])) for r in sp if r["comparison disease vs its healthy controls"] == key}
    s = suo[sk]; lo, hi = rng(s["suo3_CI"])
    rows.append((grp, lab, {"sig": v["VL signature"], "neu": v["Low-neutrophil score"], "suo": (float(s["suo3_AUC"]), lo, hi)}))
E = list(csv.DictReader(open(os.path.join(U, "E_new_mimic_cohorts.csv"))))
new = [("GSE51808", "dengue fever vs healthy", "Dengue fever, Thailand (18)", "fever"),
       ("GSE51808", "dengue haemorrhagic fever vs healthy", "Dengue haem. fever, Thailand (10)", "fever"),
       ("GSE206829", "dengue vs healthy", "Dengue, Sri Lanka (13)", "fever"),
       ("GSE206829", "scrub typhus (O. tsutsugamushi) vs healthy", "Scrub typhus, Sri Lanka (12)", "fever"),
       ("GSE206829", "murine typhus (R. typhi) vs healthy", "Murine typhus, Sri Lanka (11)", "fever"),
       ("GSE206829", "enteric fever (S. Typhi) vs healthy", "Enteric fever, Sri Lanka (7)", "fever"),
       ("GSE206829", "E. coli infection vs healthy", "E. coli infection, Sri Lanka (6)", "bact"),
       ("GSE54514", "sepsis (survivors), day 1 vs healthy", "Sepsis survivors (26)", "bact"),
       ("GSE54514", "sepsis (non-survivors), day 1 vs healthy", "Sepsis non-survivors (9)", "bact"),
       ("GSE69528", "melioidosis sepsis vs healthy", "Melioidosis (29)", "bact"),
       ("GSE69528", "other sepsis vs healthy", "Other sepsis (54)", "bact"),
       ("GSE19491", "active TB vs healthy", "TB, GSE19491 (61)", "bact"),
       ("GSE107994", "active TB vs healthy", "TB, GSE107994 (53)", "bact"),
       ("GSE107991", "active TB vs healthy", "TB, GSE107991 (21)", "bact")]
nm = {"frozen 40-gene signature": "sig", "low-neutrophil score": "neu", "Suo 3-gene (mean rank)": "suo"}
for g, comp, lab, grp in new:
    v = {}
    for r in E:
        if r["cohort"].startswith(g) and r["comparison"] == comp and r["score"] in nm:
            lo, hi = rng(r["CI_95"]); v[nm[r["score"]]] = (float(r["AUC"]), lo, hi)
    assert len(v) == 3, (g, comp); rows.append((grp, lab, v))

LF={'Brucellosis, Macedonia (74)': 'Brucellosis, Macedonia‡ (74)', 'Dengue, Sri Lanka (13)': 'Dengue, Sri Lanka† (13)', 'Scrub typhus, Sri Lanka (12)': 'Scrub typhus, Sri Lanka† (12)', 'Murine typhus, Sri Lanka (11)': 'Murine typhus, Sri Lanka† (11)', 'Enteric fever, Sri Lanka (7)': 'Enteric fever, Sri Lanka† (7)', 'E. coli infection, Sri Lanka (6)': 'E. coli infection, Sri Lanka† (6)'}
rows=[(g,LF.get(l,l),v) for g,l,v in rows]
order = {"fever": 0, "malaria": 1, "bact": 2}
rows.sort(key=lambda x: order[x[0]])
titles = {"fever": "Febrile illness", "malaria": "Malaria", "bact": "Bacterial infection and TB"}
fig = plt.figure(figsize=(3.45, 3.05)); ax = fig.add_axes([0.47, 0.165, 0.43, 0.83])
y = 0; yt, yl, heads = [], [], []; prev = None
for grp, lab, v in rows:
    if grp != prev:
        y -= 0.35 if prev else 0; heads.append((y, titles[grp])); y -= 0.85; prev = grp
    a, lo, hi = v["sig"]; ax.plot([lo, hi], [y, y], color=BLUE, lw=1.0, zorder=2); ax.plot(a, y, "o", color=BLUE, ms=3.8, mec="white", mew=0.4, zorder=3)
    ax.plot(v["neu"][0], y, "s", color=GREY, ms=3.0, mec="none", zorder=2)
    ax.plot(v["suo"][0], y, "^", color=ORANGE, ms=3.2, mec="none", zorder=2)
    ax.text(1.03, y, f"{a:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7, color=BLUE)
    yt.append(y); yl.append(lab); y -= 1
for yy, t_ in heads: ax.text(-0.02, yy, t_, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.5, fontweight="bold")
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=7); ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=7)
ax.axvline(0.5, color="0.4", ls="--", lw=0.6); ax.set_xlim(0, 1.02); ax.set_ylim(y + 0.4, 0.4)
ax.set_xlabel("AUC vs own healthy controls", fontsize=7.5, labelpad=2)
h = [Line2D([], [], color=BLUE, marker="o", ms=3.8, lw=1, label="Score (95% CI)"), Line2D([], [], color=GREY, marker="s", ms=3, lw=0, label="Neutrophil"), Line2D([], [], color=ORANGE, marker="^", ms=3.2, lw=0, label="Suo")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False, fontsize=7, handlelength=1.2, columnspacing=0.8)
fig.savefig(os.path.join(ROOT, "results", "paper_figures", "fig3_specificity_all_conditions.png"), dpi=600)
fig.savefig(os.path.join(ROOT, "results", "paper_figures", "fig3_specificity_all_conditions.pdf"))
