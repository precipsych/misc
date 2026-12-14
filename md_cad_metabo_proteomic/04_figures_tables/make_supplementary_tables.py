"""Supplementary Tables S1-S9 as one Excel workbook.
Usage: python make_supplementary_tables.py <project_dir/>"""
import pandas as pd, glob
import sys
B = sys.argv[1] if len(sys.argv) > 1 else "./"   # folder holding results_all/ and rg_mvpa_lst_nextflow/
R=B+"results_all/"; G=B+"rg_mvpa_lst_nextflow/"
sheets=[
 ("S1_trait_rg","Genetic correlations (LDSC) among the eight traits",pd.read_csv(G+"trait_trait_results.csv")),
 ("S2_metabolite_rg","Genetic correlations between 249 NMR metabolic measures and the eight traits",pd.read_csv(G+"metabolite_trait_results.csv")),
 ("S3_protein_rg","Genetic correlations between plasma proteins and the eight traits",pd.read_csv(G+"protein_trait_results.csv")),
 ("S4_MR_FDR","Two-sample MR results passing FDR < 0.05 (all-assay run), with colocalisation",pd.read_csv(R+"summary/mr_fdr05_with_coloc.tsv",sep="\t",low_memory=False)),
 ("S5_coloc","Colocalisation (coloc.abf) results",pd.read_csv(R+"summary/coloc_all.tsv",sep="\t",low_memory=False)),
 ("S6_module_screen","Protein module screen",pd.read_csv(R+"summary/protein_module_screen.tsv",sep="\t")),
 ("S7_single_MVMR","Single-mediator MVMR for every exposure-outcome pair",pd.concat([pd.read_csv(f,sep="\t") for f in sorted(glob.glob(R+"mediation/mvmr_[A-Z]*_to_*.tsv"))],ignore_index=True)),
 ("S8_joint_MVMR","Joint MVMR models",pd.read_csv(R+"summary/mvmr_joint_all_pairs.tsv",sep="\t")),
 ("S9_sequential_MR","Sequential (multi-step) mediation paths",pd.read_csv(R+"summary/serial_chains.tsv",sep="\t")),
]
for i,(n,t,d) in enumerate(sheets):
    for c in ["snps","log","warnings"]:
        if c in d.columns: d.drop(columns=c,inplace=True)
with pd.ExcelWriter(B+"paper_figures/Supplementary_Tables_MD_CAD.xlsx",engine="openpyxl") as w:
    pd.DataFrame({"Sheet":[s[0] for s in sheets],"Content":[s[1] for s in sheets],"Rows":[len(s[2]) for s in sheets]}).to_excel(w,"Contents",index=False)
    for n,t,d in sheets: d.to_excel(w,n,index=False); print(n,d.shape)
