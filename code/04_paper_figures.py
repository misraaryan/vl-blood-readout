"""Paper Figs. 1 (LOCO AUCs) and 2 (treated and asymptomatic groups), drawn from the result tables in results/.
In loco_results.csv, "Generic" is the VL-only comparator and "VL-specific" is the malaria-excluded signature (historical labels)."""
import csv, os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "results") + os.sep
OUT=os.path.join(ROOT, "results", "paper_figures") + os.sep
plt.rcParams.update({"font.family":"serif","font.serif":["Liberation Serif","Times New Roman","DejaVu Serif"],"font.size":8,"axes.spines.top":False,"axes.spines.right":False})
BLUE="#1f5aa6"; GREY="#8c8c8c"; ORANGE="#c2700a"
def ci(s): a,b=s.split("-"); return float(a),float(b)
# ---------- Fig. 1: LOCO AUCs ----------
rows=list(csv.DictReader(open(T+"loco_results.csv")))
tests=[("Held-out VL",lambda t: ("vs controls" in t and any(k in t for k in ["India (exp","Brazil VL","Macedonia leishmaniasis vs controls"]))),
       ("Uganda malaria",lambda t:t.startswith("Uganda")),("UK TB",lambda t:t.startswith("UK TB")),
       ("UK pneumonia",lambda t:t.startswith("UK pneumonia")),("Macedonia brucellosis",lambda t:t=="Macedonia brucellosis vs controls"),
       ("Leishm. vs brucellosis",lambda t:t=="Macedonia leishmaniasis vs brucellosis")]
marker={"India":"o","Brazil":"s","Macedonia":"^"}
fig,ax=plt.subplots(figsize=(3.5,2.1))
labels=[]
for i,(name,f) in enumerate(tests):
    y0=len(tests)-1-i
    sel=[r for r in rows if f(r["test"])]
    for sig,col,off in (("Generic",GREY,0.2),("VL-specific",BLUE,-0.2)):
        ss=[r for r in sel if r["signature"]==sig]
        n=len(ss)
        for j,r in enumerate(ss):
            y=y0+off+(j-(n-1)/2)*0.11
            lo,hi=ci(r["95% CI"]); a=float(r["AUC"])
            ax.plot([lo,hi],[y,y],color=col,lw=0.8)
            ax.plot(a,y,marker=marker[r["held-out VL cohort"]],color=col,ms=3.8,mec="white",mew=0.4,ls="none")
    labels.append((y0,name))
ax.set_yticks([y for y,_ in labels]); ax.set_yticklabels([n for _,n in labels])
ax.axvline(0.5,color="0.4",ls="--",lw=0.7); ax.set_xlim(0,1.02)
ax.set_xlabel("Directional AUC vs own healthy controls"); ax.set_ylim(-0.6, len(tests)-0.4); ax.tick_params(axis="y", length=0)
from matplotlib.lines import Line2D
h=[Line2D([],[],color=GREY,lw=1.2,label="VL-only comparator"),Line2D([],[],color=BLUE,lw=1.2,label="Malaria-excluded"),
   Line2D([],[],marker="o",color="k",ls="none",ms=3.2,label="India"),Line2D([],[],marker="s",color="k",ls="none",ms=3.2,label="Brazil"),
   Line2D([],[],marker="^",color="k",ls="none",ms=3.2,label="Macedonia")]
fig.legend(handles=h,loc="lower center",bbox_to_anchor=(0.5,-0.02),ncol=5,frameon=False,fontsize=7.5,handlelength=1.6,columnspacing=0.8,handletextpad=0.4)
fig.tight_layout(rect=(0,0.07,1,1)); fig.savefig(OUT+"fig1_loco_auc.png",dpi=600,bbox_inches="tight",pad_inches=0.03); plt.close(fig)

# Fig. 3 (all comparison conditions) is drawn by upgrade/code/12_fig3_specificity_all.py.

# ---------- Fig. 2: treated and asymptomatic groups (per-sample scores) ----------
import numpy as np, pandas as pd
L = pd.read_csv(T + "treated_asymptomatic_sample_scores.csv")
col = {"healthy": "#9a9a9a", "active VL": "#1f5fa8", "treated (day 30)": "#7fa7d6", "post-treatment (2-5 mo)": "#7fa7d6",
       "Quantiferon+ asymptomatic": "#c9a227", "DAT-high asymptomatic": "#d08a1e", "DTH+ asymptomatic": "#d08a1e"}
lbl = {"healthy": "Healthy", "active VL": "Active\nVL", "treated (day 30)": "Treated\nd 30", "post-treatment (2-5 mo)": "Treated\n2-5 mo",
       "Quantiferon+ asymptomatic": "QFT+", "DAT-high asymptomatic": "DAT\nhigh", "DTH+ asymptomatic": "DTH+"}
orders = {"India": ["healthy", "Quantiferon+ asymptomatic", "DAT-high asymptomatic", "active VL", "treated (day 30)"],
          "Brazil": ["healthy", "DTH+ asymptomatic", "active VL", "post-treatment (2-5 mo)"]}
fig, axes = plt.subplots(1, 2, figsize=(3.5, 2.0), sharey=True, gridspec_kw={"width_ratios": [5, 4], "wspace": 0.08})
rng = np.random.default_rng(3)
for ax, (coh, order), letter in zip(axes, orders.items(), "ab"):
    for i, g in enumerate(order):
        v = L[(L.cohort == coh) & (L.group == g)].score.values
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=7, color=col[g], alpha=0.85, lw=0, zorder=2)
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="black", lw=1.2, zorder=3)
        ax.text(i, 1.0, f"{len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=7)
    ax.set_xticks(range(len(order))); ax.set_xticklabels([lbl[g] for g in order], fontsize=6.5)
    ax.set_title(f"({letter}) {coh}, held out", fontsize=8, pad=11); ax.set_xlim(-0.6, len(order) - 0.4)
    ax.tick_params(axis="y", labelsize=7)
axes[1].tick_params(axis="y", left=False)
axes[0].set_ylabel("Signature score", fontsize=8)
fig.savefig(OUT + "fig2_treated_asymptomatic.png", dpi=600, bbox_inches="tight", pad_inches=0.03); plt.close(fig)
