# ---- MR / colocalisation package: paths and settings -------------------------------------------
# Every value can be overridden at run time through the environment (run_mr.sh sets these from its flags).
env <- function(k, default) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else default }
P33 <- "/cluster/projects/p33"

# Full (non-munged) summary statistics, all GRCh37
TRAIT_DIR      <- env("MR_TRAIT_DIR", file.path(P33, "ukbio_users/mohammadzr/physact_metabo_proteomics/sumstats"))
TRAIT_PATTERN  <- env("MR_TRAIT_PATTERN", "%s.STD")              # SNP CHR BP PVAL A1 A2 N Z BETA SE FRQ
METAB_DIR      <- env("MR_METAB_DIR", file.path(P33, "ukbio_users/dennisva/metabo_gwas/sumstats/full_meta"))
METAB_PATTERN  <- env("MR_METAB_PATTERN", "%s.full.sumstats.gz") # CHR POS RSID EffectAllele OtherAllele B SE Z P N Direction
PROTEIN_DIR    <- env("MR_PROTEIN_DIR", file.path(P33, "groups/biostat/MolTraitData/PROCESSED/pQTLs/UKB_pQTL_BLOOD_2023/grch37_nomhc"))
PROTEIN_GLOB   <- env("MR_PROTEIN_GLOB", "\\.tar\\.GRCh37\\.nomhc\\.gz$")   # <GENE>_<UniProt>_<OID>_v1_<Panel>.tar.GRCh37.nomhc.gz

PKG     <- Sys.getenv("MR_PKG", ".")
OUT_DIR <- env("MR_OUT_DIR", file.path(PKG, "results"))
PROTEIN_LIST <- env("MR_PROTEIN_LIST", file.path(PKG, "proteins_901.txt"))     # gene names to analyse
if (PROTEIN_LIST %in% c("all", "ALL")) PROTEIN_LIST <- ""                         # every assay file in PROTEIN_DIR (~2,922 UKB-PPP proteins)
METAB_LIST   <- env("MR_METAB_LIST", file.path(PKG, "metabolites_249.txt"))

# Reference data inside the container
REF_BFILE <- env("MR_REF_BFILE", "/opt/ref/g1000_eur")               # 1000G EUR, GRCh37 (LD clumping, allele freq)
GENE_LOC  <- env("MR_GENE_LOC", "/opt/magma/NCBI37.3.gene.loc")       # Entrez, chr, start, end, strand, symbol
PLINK     <- env("MR_PLINK", "plink")
# plink 1.9 reserves half of the node's RAM by default and is then OOM-killed by the SLURM cgroup:
# cap it at ~60% of this job's allocation (SLURM_MEM_PER_CPU x cpus, MB), or MR_PLINK_MEM
PLINK_MEM <- env("MR_PLINK_MEM", {
  mpc <- suppressWarnings(as.numeric(Sys.getenv("SLURM_MEM_PER_CPU"))); nc <- suppressWarnings(as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  mn <- suppressWarnings(as.numeric(Sys.getenv("SLURM_MEM_PER_NODE")))
  tot <- if (!is.na(mpc)) mpc * ifelse(is.na(nc), 1, nc) else mn
  as.character(if (is.na(tot)) 4000 else max(2000, floor(0.6 * tot)))
})

# Traits. Overlap with UK Biobank (proteins/metabolites): only NON-overlapping traits are paired with omics in MR.
TRAITS        <- c("BMI", "CAD", "MD", "T2D", "PhysAct", "Sedentary", "MVPA", "LST")
INDEP_TRAITS  <- c("BMI", "CAD", "MD", "T2D")                          # no UKB overlap -> two-sample MR with omics
BINARY_TRAITS <- c("CAD", "MD", "T2D")                                 # BETA = log(OR)
# coloc trait type ("cc" binary, "quant" continuous); PhysAct/Sedentary/MVPA/LST not used with omics
TRAIT_TYPE <- c(BMI = "quant", CAD = "cc", MD = "cc", T2D = "cc", PhysAct = "quant", Sedentary = "quant", MVPA = "quant", LST = "quant")

# Instrument selection
P_INST        <- as.numeric(env("MR_P_INST", "5e-8"))
CLUMP_R2      <- as.numeric(env("MR_CLUMP_R2", "0.001"))   # genome-wide instruments (traits, metabolites)
CLUMP_KB      <- as.numeric(env("MR_CLUMP_KB", "10000"))
CIS_WINDOW    <- as.numeric(env("MR_CIS_WINDOW", "500000"))  # +/- bp around the protein-coding gene
CIS_P         <- as.numeric(env("MR_CIS_P", "5e-8"))
CIS_R2        <- as.numeric(env("MR_CIS_R2", "0.01"))
CIS_KB        <- as.numeric(env("MR_CIS_KB", "1000"))
MIN_F         <- 10

# Batching
PROTEIN_BATCH <- as.integer(env("MR_PROTEIN_BATCH", "20"))
METAB_BATCH   <- as.integer(env("MR_METAB_BATCH", "10"))

# coloc / follow-up thresholds
COLOC_MR_P     <- as.numeric(env("MR_COLOC_MR_P", "0.05"))     # cis-MR pairs with p below this get coloc
COLOC_MIN_P    <- as.numeric(env("MR_COLOC_MIN_P", "1e-4"))    # ... and outcome min p in the region below this
H4_THRESHOLD   <- 0.8

# MVMR mediation X -> M -> Y: exposure:outcome pairs among the non-UKB traits (step 7, triangulation in step 8)
MED_PAIRS <- env("MR_MED_PAIRS", "MD:CAD,BMI:CAD,T2D:CAD,MD:T2D,BMI:T2D,BMI:MD,MD:BMI")

# LD proxies for instrument SNPs missing from an outcome file (e.g. BMI GIANT 2015 has ~2.1M HapMap SNPs)
USE_PROXIES <- as.logical(env("MR_USE_PROXIES", "TRUE"))
# metabolite clusters (|genetic z-score correlation| over instrument SNPs, average linkage): one mediator per cluster
METAB_CLUSTER_R <- as.numeric(env("MR_METAB_CLUSTER_R", "0.7"))
JOINT_MAX       <- as.integer(env("MR_JOINT_MAX", "8"))     # max mediators per set in the joint MVMR
JOINT_MIN_F     <- as.numeric(env("MR_JOINT_MIN_F", "10"))  # a mediator enters the joint MVMR only if every mediator keeps conditional F >= this
PROT_MODULE_R   <- as.numeric(env("MR_PROT_MODULE_R", "0.4"))  # proteins with |z-score correlation| >= this form a module (step 5)
PROT_MODULE_MAX <- as.integer(env("MR_PROT_MODULE_MAX", "30"))  # modules larger than this are not used as mediators (too diffuse)
PROT_MODULE_FILE <- env("MR_PROTEIN_MODULES", "auto")  # knowledge-based modules next to the data-driven ones: "auto" = build from
                                                        # resources/ (Reactome, STRING) for the proteins of this run; a tsv
                                                        # (protein, module[, sign, source]); or "none"
PROT_GMT        <- env("MR_PROTEIN_GMT", file.path(PKG, "resources", "ReactomePathways.gmt.gz"))
PROT_STRING     <- env("MR_PROTEIN_STRING", file.path(PKG, "resources", "string_v12.0_human_score700.tsv.gz"))
STEIGER_SNP_P   <- as.numeric(env("MR_STEIGER_SNP_P", "0.05"))  # per-SNP Steiger filter drops a SNP if outcome r2 > exposure r2 at one-sided p < this
GWS_P           <- 5e-8                                      # sensitivity: drop instrument SNPs with outcome p below this
PROXY_R2    <- as.numeric(env("MR_PROXY_R2", "0.8"))
PROXY_KB    <- as.numeric(env("MR_PROXY_KB", "500"))
