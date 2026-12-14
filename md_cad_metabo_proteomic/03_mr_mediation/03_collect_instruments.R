# Step 3: union of all instrument SNPs (+ reference allele frequencies for them).
# Usage: Rscript 03_collect_instruments.R config.R
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R"))
id <- file.path(OUT_DIR, "instruments")
inst <- rbindlist(lapply(c("trait", "metabolite", "protein"), function(fam) {
  fs <- list.files(file.path(id, fam), "\\.rds$", full.names = TRUE)
  rbindlist(lapply(fs, function(f) { d <- readRDS(f); if (nrow(d)) d[, `:=`(family = fam, name = sub("\\.rds$", "", basename(f)))]; d }), fill = TRUE)
}), fill = TRUE)
logs <- rbindlist(lapply(c("trait", "metabolite", "protein"), function(fam)
  rbindlist(lapply(list.files(file.path(id, fam), "^_log.*tsv$", full.names = TRUE), fread), fill = TRUE)[, family := fam]), fill = TRUE)
fwrite(logs, file.path(id, "instrument_summary.tsv"), sep = "\t")
saveRDS(inst, file.path(id, "all_instruments.rds"))
U <- unique(inst$SNP); writeLines(U, file.path(id, "union_snps.txt"))
saveRDS(ref_freq(U), file.path(id, "union_ref_freq.rds"))
if (USE_PROXIES) {
  t0 <- Sys.time(); px <- ld_proxies(U)
  saveRDS(px, file.path(id, "union_proxies.rds"))
  cat(sprintf("LD proxies (r2 >= %.2f, %g kb): %d pairs for %d of %d instrument SNPs (%.0f min)\n", PROXY_R2, PROXY_KB, nrow(px),
              uniqueN(px$SNP), length(U), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat(sprintf("instrument SNPs: %d unique (%s)\n", length(U), paste(inst[, .N, by = family][, paste(family, N)], collapse = ", ")))
print(logs[, .(entities = .N, with_instruments = sum(n_inst > 0, na.rm = TRUE), median_n_inst = as.numeric(median(n_inst, na.rm = TRUE)),
               median_F = round(as.numeric(median(mean_F, na.rm = TRUE)), 1)), by = family])
