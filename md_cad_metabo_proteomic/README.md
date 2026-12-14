# Depression, coronary artery disease, metabolites and proteins

Code for the study *Metabolic and proteomic pathways linking genetic liability to depression with coronary artery disease: a multi-omic Mendelian randomisation study*.

The study asks which cardiometabolic traits, circulating NMR metabolic measures and plasma proteins lie between major depression (MD) and coronary artery disease (CAD). It combines four steps:

1. **Genetic correlation** (LDSC) of MD, CAD, T2D, BMI and activity traits with each other, with 249 NMR metabolic measures and with plasma proteins.
2. **Genomic SEM** path models of MD, CAD, T2D, BMI and activity traits.
3. **Two-sample Mendelian randomisation** between MD, CAD, T2D, BMI and the metabolic measures and proteins (cis-pQTL instruments), with Steiger filtering, sensitivity estimators and colocalisation.
4. **Mediation**: single and joint multivariable MR, protein modules, and sequential (multi-step) mediation.

No data are included. The analyses ran on the TSD secure computing service, where the summary statistics are stored; paths in the `config` files point there and must be changed for another system.

## Folders

| Folder | Step | Main entry point |
| --- | --- | --- |
| `01_genetic_correlation/` | LDSC heritability screen of proteins, selection of the 901 proteins, genetic correlations of traits with metabolic measures and proteins, MVPA/LST extension, correlation heatmaps | `ldsc_screening/protein_ldsc_rg.py`, `select_proteins.py`, `ldsc_screening/metabolite_protein_rg.py`, `nextflow_mvpa_lst/run.sh`, `create_correlation_plots.py` |
| `02_genomic_sem/` | Multivariable LDSC and Genomic SEM trait and entity models | `run_all.sh` (see `README.txt`) |
| `03_mr_mediation/` | Instruments, two-sample MR, colocalisation, protein modules, MVMR mediation, sequential mediation and the summary report | `run_mr.sh` (see `README.txt`) |
| `04_figures_tables/` | Figures 3 and 4 and the supplementary tables workbook | `make_figures_3_4.py`, `make_supplementary_tables.py` |
| `container/` | Definition of the container used for steps 2 and 3 | `Dockerfile` |

## Running the MR pipeline

`03_mr_mediation/run_mr.sh` submits the steps as SLURM jobs inside the container:

```bash
bash run_mr.sh --sif ../physact_metabo.sif                                    # 901-protein set
bash run_mr.sh --sif ../physact_metabo.sif --protein-list all --out-dir results_all   # all 2,931 assays
bash run_mr.sh --sif ../physact_metabo.sif --from 7                           # rerun from mediation onwards
```

Steps: `01_prepare.R` (input checks) → `02_instruments.R` / `03_collect_instruments.R` (clumping, cis windows) → `04_extract.R` → `05_mr.R` (IVW, Egger, weighted median, Steiger, robustness flags) → `06_coloc.R` (coloc.abf) → `07_mediation.R` (single and joint MVMR, protein modules) → `07b_serial.R` (sequential mediation) → `08_report.R` (summary tables and support rules). Settings, thresholds and the list of exposure–outcome pairs are in `config.R`; each setting can be overridden with an environment variable, as documented in `README.txt`.

## Software

R 4.4.2 (rocker/r-ver base image) with GenomicSEM (commit da95d43), TwoSampleMR, MendelianRandomization, coloc, MVMR 0.4.9 and data.table; PLINK 1.9 with the 1000 Genomes European reference; Python LDSC 1.0.1 for genetic correlations; Nextflow ≥ 24.10 for the LDSC workflows. Exact package versions are written to `/opt/VERSIONS.txt` inside the container.

The container image itself is not distributed here, because it bundles MAGMA, whose licence does not allow redistribution. Build it from `container/Dockerfile`.

## Sample overlap

MD (PGC MDD3 excluding 23andMe, UK Biobank and Estonian Biobank), CAD (Tcheandjieu et al. 2022, excluding UK Biobank) and BMI (GIANT, Locke et al. 2015) come from GWAS without UK Biobank participants. T2D (Suzuki et al. 2024, T2DGGI European ancestry) includes UK Biobank because no version without it is available; with strong instruments (mean F 94) the resulting MR bias is about 1%. Activity traits, NMR metabolic measures and UKB-PPP proteins all include UK Biobank. Activity traits are therefore used only in genetic correlation and Genomic SEM. Protein → metabolic measure MR is used only as a step inside mediation, with colocalisation required for single proteins and the overlap covariance passed to MVMR.

## Contact

Zillur Rahman, Centre for Precision Psychiatry, University of Oslo.
