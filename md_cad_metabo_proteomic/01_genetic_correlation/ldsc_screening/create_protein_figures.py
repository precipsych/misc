from pathlib import Path
import os,json
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/mpl-adhd')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import pandas as pd
import numpy as np
import seaborn as sns
from scipy.cluster.hierarchy import linkage,leaves_list
from scipy.stats import spearmanr
OUT=Path(__file__).resolve().parent
SOURCE=OUT if (OUT/'protein_trait_rg_fdr.csv').exists() else Path('./ldsc_screening')
traits=['PhysAct','Sedentary','MD','CAD','T2D','BMI']
d=pd.read_csv(SOURCE/'protein_trait_rg_fdr.csv')
m=d.pivot(index='protein',columns='trait',values='rg')[traits]
flag=d.assign(flag=d.review_flags.notna()).groupby('protein').flag.any().reindex(m.index)
valid=m.notna().all(axis=1)&m.abs().le(1).all(axis=1)&m.std(axis=1).gt(0)
audit=pd.DataFrame({'complete_bounded_profile':valid,'any_review_flag':flag,'used_main':valid,'used_strict':valid&~flag})
audit.to_csv(OUT/'protein_heatmap_inclusion.csv')
sns.set_theme(style='white',font_scale=1.4)
summary={}
for suffix,mask in [('',valid),('_no_review_flags',valid&~flag)]:
 a=m.loc[mask]
 rz=linkage(a,method='average',metric='correlation',optimal_ordering=True)
 cz=linkage(a.T,method='average',metric='correlation',optimal_ordering=True)
 cols=a.columns[leaves_list(cz)].tolist()
 # Rotate the full tree only, so PhysAct appears at the left when it is an end leaf.
 if cols[-1]=='PhysAct':cols=cols[::-1]
 ordered=a.iloc[leaves_list(rz)][cols]
 ordered.to_csv(OUT/f'protein_heatmap_values{suffix}.csv')
 fig=plt.figure(figsize=(14,13))
 show_profile=suffix!='_no_review_flags'
 grid=fig.add_gridspec(1,3 if show_profile else 2,width_ratios=[7,.16,2.5] if show_profile else [7,2.5],wspace=.035,left=.025,right=.98,bottom=.13,top=.94)
 ax=fig.add_subplot(grid[0,0]);im=ax.imshow(ordered,aspect='auto',interpolation='nearest',cmap='coolwarm',vmin=-1,vmax=1)
 ax.set_xticks(range(6),cols,rotation=45,ha='right',fontsize=22);ax.set_yticks([])
 ax.set_title(f'Protein genetic correlations (n = {len(a):,})',fontsize=23,pad=18)
 for s in ax.spines.values():s.set_visible(False)
 if show_profile:
  qa=fig.add_subplot(grid[0,1]);qa.imshow(flag.reindex(ordered.index).astype(int).to_numpy()[:,None],aspect='auto',interpolation='nearest',cmap=ListedColormap(['#45968a','#d99438']),vmin=0,vmax=1);qa.set_axis_off()
 side=fig.add_subplot(grid[0,2 if show_profile else 1]);side.set_axis_off()
 if show_profile:
  side.legend(handles=[Patch(color='#45968a',label='No review flags'),Patch(color='#d99438',label='One or more\nreview flags')],title='Protein profile',loc='upper left',frameon=False,fontsize=16,title_fontsize=19)
 cax=side.inset_axes([.12,.18,.09,.45]);cb=fig.colorbar(im,cax=cax,ticks=np.arange(-1,1.01,.25));cb.set_label('Genetic correlation ($r_g$)',fontsize=20,labelpad=16);cb.ax.tick_params(labelsize=17)
 fig.savefig(OUT/f'protein_genetic_correlation_heatmap{suffix}.png',dpi=300,bbox_inches='tight');plt.close(fig)
 corr=a[cols].corr(method='spearman');np.testing.assert_allclose(corr,spearmanr(a[cols]).statistic,atol=1e-12)
 corr.to_csv(OUT/f'protein_profile_spearman_correlations{suffix}.csv')
 fig,ax=plt.subplots(figsize=(12,10.5))
 sns.heatmap(corr,ax=ax,cmap='RdBu_r',vmin=-1,vmax=1,annot=True,fmt='.2f',square=True,linewidths=1,linecolor='white',annot_kws={'size':22},cbar_kws={'shrink':.85,'label':r'Spearman correlation ($r_s$)'})
 ax.set_title(f'Trait similarity across {len(a):,} protein profiles',fontsize=23,pad=24)
 ax.set_xlabel('');ax.set_ylabel('');plt.setp(ax.get_xticklabels(),rotation=45,ha='right',fontsize=20);plt.setp(ax.get_yticklabels(),rotation=0,fontsize=20)
 fig.tight_layout();fig.savefig(OUT/f'protein_profile_spearman_matrix{suffix}.png',dpi=300,bbox_inches='tight');plt.close(fig)
 summary[suffix or 'main']={'proteins':len(a),'column_order':cols}
summary['excluded_main']=m.index[~valid].tolist()
(OUT/'protein_figures_methods.txt').write_text('Both axes: average-linkage hierarchical clustering with correlation distance and optimal leaf ordering; dendrograms hidden. Main set: complete profiles with all six rg estimates in [-1,1]; review flags shown in the side strip. Strict sensitivity set: no numerical review flags in any of the six traits. All estimates retained regardless of significance. Spearman coefficients compare traits across the same proteins used in each heatmap; they are profile similarities, not direct trait-trait rg. No ordinary Spearman p-values are reported because proteins and their estimates are dependent. No protein functional categories were supplied.\n'+json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print(m.loc[valid].corr(method='spearman').round(3).to_string())
