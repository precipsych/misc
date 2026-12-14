# Multivariable LDSC (Genomic SEM) -> genetic covariance S and sampling covariance V
# Usage: Rscript 01_multivariable_ldsc.R <config.R> <out_rds> [traits comma-sep; default all in TRAIT_FILES]
suppressMessages(library(GenomicSEM))
a <- commandArgs(TRUE); source(a[1]); out <- a[2]; ld <- LD_DIR
traits <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else names(TRAIT_FILES)
files <- TRAIT_FILES[traits]
if (any(!file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
# Observed scale (prevalences NA). Standardised estimates (rg, standardised paths) are scale-invariant.
# For liability-scale h2, fill sample.prev/population.prev for CAD, MD, T2D.
ldsc_out <- ldsc(traits = files, sample.prev = rep(NA, length(traits)), population.prev = rep(NA, length(traits)),
                 ld = ld, wld = ld, trait.names = traits, ldsc.log = sub("\\.rds$", "", out))
saveRDS(ldsc_out, out)
