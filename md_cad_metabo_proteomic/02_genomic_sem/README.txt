GENOMIC SEM PACKAGE FOR p33 (8 traits + 901 proteins + 249 metabolites)
=======================================================================
Place this folder in  /cluster/projects/p33/ukbio_users/mohammadzr/physact_metabo_proteomics/scripts/
(config.R expects ../sumstats relative to that scripts dir; edit config.R if any path differs).

1) CONTAINER (recommended; nothing to install)
   Import physact_metabo.sif (2.8 GB, x86_64, Apptainer/Singularity) next to this folder, then check:
     sha256sum -c physact_metabo.sif.sha256
     module load apptainer        # or singularity; name differs per site (module avail)
   Contents (all offline): R 4.4.2 + GenomicSEM, TwoSampleMR, MendelianRandomization, MVMR, MR-PRESSO, MRlap,
   RadialMR, mr.raps, CAUSE, coloc, susieR, hyprcoloc, LAVA, fgsea, clusterProfiler, msigdbr, WGCNA, NMF, ...;
   LDSC (ldsc.py / munge_sumstats.py), PLINK 1.9 + 2, GCTA, MAGMA v1.10 (+ NCBI37/38 gene locations), SMR 1.4.3,
   bcftools/tabix; python3 with pandas/statsmodels/scikit-learn/gseapy; 1000G EUR plink reference
   (/opt/ref/g1000_eur), LCV (/opt/LCV), MR-BMA (/opt/MR-BMA), Enrichr gene-set GMTs (/opt/genesets).
   Exact versions: apptainer exec physact_metabo.sif cat /opt/VERSIONS.txt
   Recipe: Dockerfile.physact_metabo.  MAGMA's licence forbids redistribution: keep the SIF within the group.
   Interactive use:  apptainer exec -B /cluster physact_metabo.sif R     (or bash, python, magma, smr, plink2 ...)
   Fallback without container: module load R; bash 00_install.sh; then use --rmodule instead of --sif below.

2) CHECK INPUTS, THEN SUBMIT
     bash run_all.sh --account p33 --sif ../physact_metabo.sif --check-only     # lists OK / MISSING per input
     bash run_all.sh --account p33 --sif ../physact_metabo.sif                  # checks again, asks, submits
   Paths default to config.R; override any of them on the command line, e.g. new protein location/naming:
     bash run_all.sh --account p33 --sif ../physact_metabo.sif           --protein-dir /cluster/projects/p33/<new>/proteins --protein-pattern '%s.sumstats.gz'
   Options: --protein-dir --protein-pattern --protein-list --metabolite-dir --metabolite-pattern
            --metabolite-list --sumstats-dir (traits; MVPA/LST in <dir>/mvpa) --ld-dir --out-dir --batch-size
            --partition --check-only.   '%s' in a pattern is replaced by the name from the list; if that file does
            not exist, a unique file starting with '<name>_' or '<name>.' and ending in sumstats.gz is used
            (e.g. UKB-PPP style A1BG_P04217_OID30771_v1...). Entities without a file are skipped and logged.
   Jobs:
     gsem_traits   1 job    multivariable LDSC of 8 traits + trait models (02_trait_models.R), run twice:
                            with MVPA/LST and with PhysAct/Sedentary as the activity pair
     gsem_prot     76 tasks 12 proteins each: LDSC with 6 core traits (BMI CAD MD T2D MVPA LST) + models
     gsem_met      21 tasks 12 metabolites each
     gsem_collect  after all: <out>/{protein,metabolite}_gsem_wide.csv (+ _long, + recomputed rg)
   Expected per array task: roughly 5-15 min LDSC + <1 min models; 24 GB requested.
   Re-running is safe: finished LDSC per batch is cached as <out>/<family>/<batch>_ldsc.rds.

3) MODELS (all standardised genetic estimates, DWLS, observed scale; standardised results are scale-invariant)
   Trait level (results/trait_models_*):
     M1  one common factor over all traits (fit test of the "single axis" idea)
     M3  MD -> CAD path model with T2D, activity and sedentary traits as parallel mediators (indirect + proportion)
     M4a/b  MD -> CAD adjusted for BMI+T2D, then also for activity traits (attenuation)
   Entity level (each protein / metabolite E):
     M_MD   E ~ a*MD + BMI + T2D ;  CAD ~ c*MD + b*E + BMI + T2D ; ind = a*b
            a = MD-specific association (independent of BMI/T2D genetics; GWAS-by-subtraction analogue)
            b = E -> CAD association given MD/BMI/T2D ; ind = genetic mediation of MD -> CAD via E
     M_ACT  E ~ MD + MVPA + LST + BMI + T2D ; CAD ~ ... + b*E ; ind_act, ind_sed
            activity/sedentary associations with E independent of MD and cardiometabolic liability
   These are genetic covariance decompositions (no direction). Use MR / cis-pQTL MR for direction.

4) EXPORT from TSD only the summary CSVs:
     results/*_gsem_wide.csv  results/*_gsem_long.csv  results/*_rg_8trait_recomputed.csv
     results/trait_models_*/  results/trait_models_*.txt  results/ldsc_8traits_ldsc.log
   Enrichment can run on p33 inside the SIF (gene sets are bundled):
     apptainer exec -B /cluster ../physact_metabo.sif python 05_enrichment.py          --gsem results/protein_gsem_wide.csv --gmt-dir /opt/genesets --out results/enrichment

5) SAMPLE OVERLAP
   PhysAct, Sedentary, MVPA, LST, proteins (UKB-PPP) and metabolites (UKB NMR) share UK Biobank participants;
   MD, CAD, T2D and BMI do not overlap with any of them. Everything in this package is overlap-robust:
   LDSC estimates the overlap as the cross-trait intercept, and Genomic SEM carries it in the sampling
   covariance matrix V. Check the intercepts in results/*_ldsc.log (local 6-trait test: PhysAct-Sedentary
   -0.48; all MD/CAD/T2D/BMI pairs |0.01-0.05|). Do NOT reuse these protein/metabolite x activity estimates in
   overlap-sensitive two-sample methods (IVW MR, MVMR, standard coloc priors) without correction.
