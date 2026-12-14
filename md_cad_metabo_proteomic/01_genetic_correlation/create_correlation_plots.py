from pathlib import Path
import os
os.environ.setdefault('MPLCONFIGDIR', '/private/tmp/mpl-adhd')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import spearmanr, false_discovery_control

OUT = Path(__file__).resolve().parent
SOURCE = OUT if (OUT/'rg_matrix_physact_metabo.csv').exists() else Path('./rg')
order = ['PhysAct', 'Sedentary', 'MD', 'CAD', 'T2D', 'BMI']
data = pd.read_csv(SOURCE/'rg_matrix_physact_metabo.csv', index_col=0)[order]
assert data.index.is_unique and np.isfinite(data.to_numpy()).all()
spearman = data.corr(method='spearman')
np.testing.assert_allclose(spearman, spearmanr(data, axis=0).statistic, atol=1e-12)
genetic = pd.read_csv(SOURCE/'rg_matrix_physact_cvd.csv', index_col=0).loc[order,order]
assert np.isfinite(genetic.to_numpy()).all()
np.testing.assert_allclose(genetic, genetic.T)
np.testing.assert_allclose(np.diag(genetic), 1)
long = pd.read_csv(SOURCE/'rg_physact_cvd_.csv')
assert len(long) == len(order)*(len(order)-1)//2
for r in long.itertuples():
    np.testing.assert_allclose(genetic.loc[r.trait1,r.trait2], r.rg)
combined = spearman.copy()
upper = np.triu_indices(len(order), k=1)
combined.values[upper] = genetic.to_numpy()[upper]
np.testing.assert_allclose(combined.to_numpy()[np.tril_indices(len(order),-1)], spearman.to_numpy()[np.tril_indices(len(order),-1)])
np.testing.assert_allclose(combined.to_numpy()[upper], genetic.to_numpy()[upper])
pvalues = pd.read_csv(SOURCE/'p_matrix_physact_cvd.csv', index_col=0).loc[order, order]
assert np.isfinite(pvalues.to_numpy()).all()
assert ((pvalues >= 0) & (pvalues <= 1)).all().all()
np.testing.assert_allclose(pvalues, pvalues.T)
for r in pd.read_csv(SOURCE/'pvalue_physact_cvd.csv').itertuples():
    np.testing.assert_allclose(pvalues.loc[r.trait1, r.trait2], r.p)
# Correct the 15 unique off-diagonal genetic-correlation tests as one family.
adjusted = false_discovery_control(pvalues.to_numpy()[upper], method='bh')
fdr = pd.DataFrame(np.nan, index=order, columns=order)
fdr.values[upper] = adjusted
fdr.values[(upper[1], upper[0])] = adjusted
fdr.to_csv(OUT/'genetic_correlation_fdr_adjusted_pvalues.csv')
pd.DataFrame({
    'trait1': [order[i] for i in upper[0]],
    'trait2': [order[j] for j in upper[1]],
    'rg': genetic.to_numpy()[upper],
    'p': pvalues.to_numpy()[upper],
    'p_fdr_bh': adjusted,
    'significant_fdr_0.05': adjusted < 0.05,
}).to_csv(OUT/'genetic_correlation_fdr_results.csv', index=False)
annotations = combined.map(lambda value: f'{value:.2f}').to_numpy()
star_count = 0
for i, j in zip(*upper):
    if fdr.iloc[i, j] < 0.05:
        annotations[i, j] += '*'
        star_count += 1
assert star_count == int((adjusted < 0.05).sum())
print(f'Marked {star_count} genetic correlations at Benjamini–Hochberg FDR-adjusted p < 0.05.')
sns.set_theme(style='white', font_scale=1.5)
def plot(matrix, filename, title, label, annotations=None):
    fig, ax = plt.subplots(figsize=(13,11))
    sns.heatmap(matrix,ax=ax,cmap='RdBu_r',vmin=-1,vmax=1,center=0,annot=True if annotations is None else annotations,fmt='.2f' if annotations is None else '',square=True,linewidths=1,linecolor='white',annot_kws={'size':21},cbar_kws={'shrink':.85,'label':label})
    ax.set_title(title,fontsize=22,pad=25)
    ax.set_xlabel(''); ax.set_ylabel('')
    plt.setp(ax.get_xticklabels(),rotation=45,ha='right',fontsize=20)
    plt.setp(ax.get_yticklabels(),rotation=0,fontsize=20)
    ax.collections[0].colorbar.ax.tick_params(labelsize=17)
    ax.collections[0].colorbar.set_label(label,fontsize=20)
    if annotations is not None:
        fig.text(.5, .015, '* BH FDR-adjusted p < 0.05 (15 genetic-correlation tests; upper triangle)',
                 ha='center', fontsize=15)
    fig.tight_layout(rect=(0, .05 if annotations is not None else 0, 1, 1))
    fig.savefig(OUT/filename,dpi=300,bbox_inches='tight')
    plt.close(fig)
spearman.to_csv(OUT/'spearman_correlations.csv')
genetic.to_csv(OUT/'genetic_correlations_cvd_display_order.csv')
combined.to_csv(OUT/'combined_genetic_upper_spearman_lower_matrix.csv')
plot(spearman,'spearman_correlation_matrix.png',r'Spearman correlation ($r_s$) of metabolite genetic-correlation profiles',r'Spearman correlation ($r_s$)')
plot(genetic,'genetic_correlation_cvd_matrix.png',r'Genetic correlation ($r_g$) between traits',r'Genetic correlation ($r_g$)')
plot(combined,'combined_genetic_upper_spearman_lower_matrix.png',r'Genetic correlation ($r_g$) upper / Spearman correlation ($r_s$) lower',r'$r_s$ (lower) / $r_g$ (upper)', annotations=annotations)
print(f'Validated Spearman correlations across {len(data)} metabolites and all {len(long)} genetic-correlation pairs.')
print(spearman.round(3).to_string())
