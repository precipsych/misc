# ---- Paths. Defaults are the known p33 locations; every one can be overridden at run time,
#      e.g.  bash run_all.sh --protein-dir /new/path --protein-pattern '%s.sumstats.gz'   (sets the env vars below)
env <- function(k, default) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else default }
P33       <- "/cluster/projects/p33"
SUMSTATS  <- env("GSEM_SUMSTATS_DIR", file.path(P33, "ukbio_users/mohammadzr/physact_metabo_proteomics/sumstats"))
TRAIT_FILES <- c(
  BMI = file.path(SUMSTATS, "BMI_munged.sumstats.gz"),  CAD = file.path(SUMSTATS, "CAD_munged.sumstats.gz"),
  MD  = file.path(SUMSTATS, "MD_munged.sumstats.gz"),   T2D = file.path(SUMSTATS, "T2D_munged.sumstats.gz"),
  PhysAct   = file.path(SUMSTATS, "PhysAct_munged.sumstats.gz"),
  Sedentary = file.path(SUMSTATS, "Sedentary_munged.sumstats.gz"),
  MVPA = file.path(SUMSTATS, "mvpa/MVPA.sumstats.gz"),  LST = file.path(SUMSTATS, "mvpa/LST.sumstats.gz"))
ACT <- env("GSEM_ACT", "MVPA"); SED <- env("GSEM_SED", "LST")   # activity / sedentary pair in entity models
PROTEIN_DIR        <- env("GSEM_PROTEIN_DIR", file.path(P33, "groups/biostat/SUMSTAT_Proteomics/ukb_ppp_olink/munged"))
PROTEIN_PATTERN    <- env("GSEM_PROTEIN_PATTERN", "%s_munged.sumstats.gz")        # %s = protein name from the list
METABOLITE_DIR     <- env("GSEM_METABOLITE_DIR", file.path(P33, "ukbio_users/dennisva/metabo_gwas/sumstats/full_meta/formatted"))
METABOLITE_PATTERN <- env("GSEM_METABOLITE_PATTERN", "%s.full.LDSR.sumstats.gz")
LD_DIR <- env("GSEM_LD_DIR", file.path(P33, "users/mohammadzr/ldsc/eur_w_ld_chr/"))
if (!grepl("/$", LD_DIR)) LD_DIR <- paste0(LD_DIR, "/")
PKG <- Sys.getenv("GSEM_PKG", ".")
PROTEIN_LIST    <- env("GSEM_PROTEIN_LIST", file.path(PKG, "proteins_901.txt"))
METABOLITE_LIST <- env("GSEM_METABOLITE_LIST", file.path(PKG, "metabolites_249.txt"))
OUT_DIR    <- env("GSEM_OUT_DIR", file.path(PKG, "results"))
BATCH_SIZE <- as.integer(env("GSEM_BATCH_SIZE", "12"))   # entities per LDSC run

# File for an entity: exact pattern first; otherwise a unique file in the directory that starts with
# "<name>_" or "<name>." and ends in sumstats.gz (handles e.g. UKB-PPP names like A1BG_P04217_OID30771_v1...)
.dir_cache <- new.env()
entity_file <- function(dir, pattern, name) {
  f <- file.path(dir, sprintf(pattern, name))
  if (file.exists(f)) return(f)
  fs <- .dir_cache[[dir]]
  if (is.null(fs)) fs <- .dir_cache[[dir]] <- list.files(dir, "sumstats\\.gz$")
  hits <- fs[startsWith(fs, paste0(name, "_")) | startsWith(fs, paste0(name, "."))]
  if (length(hits) == 1) file.path(dir, hits) else NA_character_
}
