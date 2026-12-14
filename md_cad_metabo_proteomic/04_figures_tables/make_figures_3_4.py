"""Figures 3 (single mediators of MD -> CAD) and 4 (LPL module members).
Usage: python make_figures_3_4.py <results_all/> <out_dir/>"""
import csv,gzip,sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = sys.argv[1] if len(sys.argv) > 1 else "results_all/"     # MR results folder (results_all from run_mr.sh)
O = sys.argv[2] if len(sys.argv) > 2 else "paper_figures/"   # output folder
BLUE="#257de0"; GREY="#6b6b6b"; INK="#1f1f1f"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.edgecolor":"#9c9c9c","axes.linewidth":0.6,
  "xtick.color":INK,"ytick.color":INK,"axes.labelcolor":INK})
NAMES={"T2D":"Type 2 diabetes","BMI":"BMI","L_LDL_TG":"TG in large LDL","GlycA":"GlycA","L_HDL_CE":"CE in large HDL",
 "XS_VLDL_PL_pct":"PL % in very small VLDL","XL_VLDL_TG_pct":"TG % in very large VLDL","Total_FA":"Total fatty acids","XXL_VLDL_FC_pct":"FC % in largest VLDL"}
rows=[r for r in csv.DictReader(open(R+"mediation/mvmr_MD_to_CAD.tsv"),delimiter="\t") if r["indirect_fdr"] and float(r["indirect_fdr"])<0.05]
rows.sort(key=lambda r:-float(r["prop_mediated"]))
def panel(ax,ys,b,se,title,xlabel,pct=False):
    for y,bb,ss in zip(ys,b,se):
        ax.plot([bb-1.96*ss,bb+1.96*ss],[y,y],color=BLUE,lw=2,solid_capstyle="round")
        ax.plot(bb,y,"o",ms=6,color=BLUE,mec="white",mew=1.2)
    ax.axvline(0,color=GREY,lw=0.8,ls=(0,(3,3)))
    ax.set_title(title,loc="left",fontsize=10,fontweight="bold",color=INK)
    ax.set_xlabel(xlabel); ax.spines[["top","right"]].set_visible(False); ax.tick_params(length=3)
ys=list(range(len(rows)))[::-1]
fig,axs=plt.subplots(1,3,figsize=(9.5,3.6),sharey=True,gridspec_kw={"wspace":0.12})
f=lambda k:[float(r[k]) for r in rows]
panel(axs[0],ys,f("a_X_to_M"),f("a_se"),"a  MD → mediator","β (per unit log-odds of MD liability)")
panel(axs[1],ys,f("b_M_to_Y_adj"),f("b_se"),"b  Mediator → CAD, adjusted for MD","log odds ratio per unit mediator")
tot=float(rows[0]["total_X"])
panel(axs[2],ys,[100*float(r["indirect"])/tot for r in rows],[100*float(r["indirect_se"])/tot for r in rows],"c  Share of MD → CAD effect","% of total effect (product method)")
axs[0].set_yticks(ys); axs[0].set_yticklabels([NAMES.get(r["mediator"],r["mediator"]) for r in rows])
fig.savefig(O+"Figure3_single_mediators.png",dpi=300,bbox_inches="tight"); fig.savefig(O+"Figure3_single_mediators.pdf",bbox_inches="tight")
# Figure 4 LPL module members
mem=["LPL","GPIHBP1","ANGPTL3","ANGPTL4","APOA4","FGF21","FURIN"]
res={}
with gzip.open(R+"mr/mr_all.tsv.gz","rt") as fh:
    for r in csv.DictReader(fh,delimiter="\t"):
        if r["exposure"]=="MD" and r["outcome"] in mem: res[("MD",r["outcome"])]=r
        if r["exposure"] in mem and r["outcome"] in("CAD","L_LDL_TG"): res[(r["exposure"],r["outcome"])]=r
scr=[r for r in csv.DictReader(open(R+"summary/protein_module_screen.tsv"),delimiter="\t") if r["M"].startswith("R_8963889") and r["exposure"]=="MD" and r["outcome"]=="CAD"]
print("module rows",len(scr), scr[0]["b"] if scr else None, scr[0]["pB"] if scr else None)
fig,axs=plt.subplots(1,3,figsize=(9.5,3.0),sharey=True,gridspec_kw={"wspace":0.12})
ys=list(range(len(mem)))[::-1]
def g(k,o): r=res.get(k); return (float(r["b"]),float(r["se"])) if r else (float("nan"),0)
A=[g(("MD",m),0) for m in mem]; B=[g((m,"L_LDL_TG"),0) for m in mem]; C=[g((m,"CAD"),0) for m in mem]
panel(axs[0],ys,[a for a,_ in A],[s for _,s in A],"a  MD → member protein","β (SD per unit log-odds of liability)")
panel(axs[1],ys,[a for a,_ in B],[s for _,s in B],"b  Member → TG in large LDL","β (SD per SD protein, cis-MR)")
panel(axs[2],ys,[a for a,_ in C],[s for _,s in C],"c  Member → CAD","log odds ratio per SD protein (cis-MR)")
axs[0].set_yticks(ys); axs[0].set_yticklabels(mem)
fig.savefig(O+"Figure4_LPL_module.png",dpi=300,bbox_inches="tight"); fig.savefig(O+"Figure4_LPL_module.pdf",bbox_inches="tight")
for m in mem: print(m,[ (round(res[k]["b"] and float(res[k]["b"]),3), res[k]["p"][:7]) if k in res else None for k in [("MD",m),(m,"L_LDL_TG"),(m,"CAD")]])
for r in rows: print(r["mediator"],round(100*float(r["indirect"])/tot,1),r["indirect_fdr"][:6])
