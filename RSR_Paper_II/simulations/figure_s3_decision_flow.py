"""Figure S3: decision flow from cohort evidence to the model level."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
OUT="out"
def box(ax,x,y,w,h,t,fc,ec,fs=7.5):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.01,rounding_size=0.015",fc=fc,ec=ec,lw=1))
    ax.text(x+w/2,y+h/2,t,ha="center",va="center",fontsize=fs,wrap=True)
def arrow(ax,x1,y1,x2,y2,c="#555"):
    ax.annotate("",xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle="->",color=c,lw=1))
# decision flow
fig,ax=plt.subplots(figsize=(7.2,3.9)); ax.axis("off"); ax.set_xlim(0,1); ax.set_ylim(0,1)
box(ax,0.30,0.86,0.40,0.11,"Cohort observed on both sides of onset?","#eef3f9","#2b5d8f")
box(ax,0.02,0.62,0.26,0.13,"No: norm class only,\nplus level channels\n(model level 0)","#f3f3f3","#777")
box(ax,0.36,0.62,0.30,0.13,"Yes: stack estimated alterations,\ncompare singular values with\nthe noise level","#eef3f9","#2b5d8f")
arrow(ax,0.45,0.86,0.15,0.75); arrow(ax,0.52,0.86,0.51,0.75)
box(ax,0.01,0.30,0.30,0.15,"No gap, flat spectrum:\nrival R0, no constitutional\nstructure (level 0)","#f3f3f3","#777",6.8)
box(ax,0.345,0.30,0.30,0.15,"Graded decay, small values\nabove noise: tolerance\nprofile (level 1)","#fdf1e3","#c9722a",6.8)
box(ax,0.68,0.30,0.31,0.15,"Clear gap: k values below noise.\nSubspace stable across\npersons?","#eef3f9","#2b5d8f",6.8)
for x in (0.16,0.495,0.835): arrow(ax,0.51,0.62,x,0.45)
box(ax,0.40,0.03,0.28,0.15,"Yes: exact preserved\nspace with tolerance\nfloor (level 2)","#eaf4e4","#4c9a2a",6.8)
box(ax,0.71,0.03,0.28,0.15,"No: rival R1, person-\nspecific structure. Person-\nlevel channels only","#f1ecf7","#6a4c93",6.8)
arrow(ax,0.76,0.30,0.55,0.18); arrow(ax,0.86,0.30,0.86,0.18)
fig.savefig(f"{OUT}/fig_c_decision.png",dpi=220,bbox_inches="tight"); plt.close(fig)
