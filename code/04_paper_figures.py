"""Paper Fig. 1 (LOCO AUCs), drawn from the result tables in results/.
In loco_results.csv, "Generic" is the VL-only comparator and "VL-specific" is the malaria-excluded signature (historical labels)."""
import csv, os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "results") + os.sep
OUT=os.path.join(ROOT, "results", "paper_figures") + os.sep
plt.rcParams.update({"font.family":"serif","font.serif":["Liberation Serif","Times New Roman","DejaVu Serif"],"font.size":7.5,"axes.spines.top":False,"axes.spines.right":False})
BLUE="#1f5aa6"; GREY="#8c8c8c"; ORANGE="#c2700a"
def ci(s): a,b=s.split("-"); return float(a),float(b)
# ---------- Fig. 1: LOCO AUCs ----------
rows=list(csv.DictReader(open(T+"loco_results.csv")))
tests=[("held-out VL",lambda t: ("vs controls" in t and any(k in t for k in ["India (exp","Brazil VL","Macedonia leishmaniasis vs controls"]))),
       ("Uganda malaria",lambda t:t.startswith("Uganda")),("UK TB",lambda t:t.startswith("UK TB")),
       ("UK pneumonia",lambda t:t.startswith("UK pneumonia")),("Macedonia brucellosis",lambda t:t=="Macedonia brucellosis vs controls"),
       ("Leish. vs brucellosis",lambda t:t=="Macedonia leishmaniasis vs brucellosis")]
marker={"India":"o","Brazil":"s","Macedonia":"^"}
fig,ax=plt.subplots(figsize=(3.5,3.0))
labels=[]
for i,(name,f) in enumerate(tests):
    y0=len(tests)-1-i
    sel=[r for r in rows if f(r["test"])]
    for sig,col,off in (("Generic",GREY,0.17),("VL-specific",BLUE,-0.17)):
        ss=[r for r in sel if r["signature"]==sig]
        n=len(ss)
        for j,r in enumerate(ss):
            y=y0+off+(j-(n-1)/2)*0.07
            lo,hi=ci(r["95% CI"]); a=float(r["AUC"])
            ax.plot([lo,hi],[y,y],color=col,lw=0.8)
            ax.plot(a,y,marker=marker[r["held-out VL cohort"]],color=col,ms=3.2,mec="white",mew=0.4,ls="none")
    labels.append((y0,name))
ax.set_yticks([y for y,_ in labels]); ax.set_yticklabels([n for _,n in labels])
ax.axvline(0.5,color="0.4",ls="--",lw=0.7); ax.set_xlim(0,1.02)
ax.set_xlabel("Directional AUC vs own healthy controls\n(last row: leishmaniasis vs brucellosis)")
from matplotlib.lines import Line2D
h=[Line2D([],[],color=GREY,lw=1.2,label="VL-only comparator"),Line2D([],[],color=BLUE,lw=1.2,label="Malaria-excluded"),
   Line2D([],[],marker="o",color="k",ls="none",ms=3.2,label="India held out"),Line2D([],[],marker="s",color="k",ls="none",ms=3.2,label="Brazil held out"),
   Line2D([],[],marker="^",color="k",ls="none",ms=3.2,label="Macedonia held out")]
ax.legend(handles=h,loc="upper center",bbox_to_anchor=(0.4,-0.30),ncol=2,frameon=False,fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT+"fig1_loco_auc.png",dpi=600,bbox_inches="tight",pad_inches=0.03); plt.close(fig)
# Fig. 2 (treated and asymptomatic groups) is results/paper_figures/fig2_treated_asymptomatic.png.
# Fig. 3 (all comparison conditions) is drawn by upgrade/code/12_fig3_specificity_all.py.
