# Verify every input path in config.R before submitting.  Usage: Rscript check_paths.R config.R
a <- commandArgs(TRUE); source(if (length(a)) a[1] else "config.R")
ok <- function(lbl, f) { e <- file.exists(f); cat(sprintf("%-8s %-10s %s\n", if (all(e)) "OK" else "MISSING", lbl, if (length(f) == 1) f else sprintf("%d/%d files", sum(e), length(e)))); if (!all(e) && length(f) > 1) cat("   e.g. missing:", head(f[!e], 3), sep = "\n   "); all(e) }
r <- c(mapply(ok, names(TRAIT_FILES), TRAIT_FILES),
  LD = ok("LD", file.path(LD_DIR, paste0(1:22, ".l2.ldscore.gz"))),
  prot = ok("proteins", { e <- readLines(PROTEIN_LIST); f <- vapply(e, function(x) entity_file(PROTEIN_DIR, PROTEIN_PATTERN, x), ""); ifelse(is.na(f), file.path(PROTEIN_DIR, sprintf(PROTEIN_PATTERN, e)), f) }),
  met = ok("metabolites", { e <- readLines(METABOLITE_LIST); f <- vapply(e, function(x) entity_file(METABOLITE_DIR, METABOLITE_PATTERN, x), ""); ifelse(is.na(f), file.path(METABOLITE_DIR, sprintf(METABOLITE_PATTERN, e)), f) }))
cat("\nprotein dir:", PROTEIN_DIR, " pattern:", PROTEIN_PATTERN, "\nmetabolite dir:", METABOLITE_DIR, " pattern:", METABOLITE_PATTERN, "\n")
cat(if (all(r)) "\nAll inputs found.\n" else "\nFix the MISSING paths in config.R first.\n")
