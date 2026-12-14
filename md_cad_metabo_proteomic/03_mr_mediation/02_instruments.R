# Step 2 (array): instruments.
#   trait / metabolite : genome-wide, P < P_INST, LD-clumped (r2 CLUMP_R2, CLUMP_KB kb) on 1000G EUR
#   protein            : cis window (+/- CIS_WINDOW around the gene), P < CIS_P, clumped (CIS_R2, CIS_KB);
#                        the whole cis region is also saved for colocalisation.
# Usage: Rscript 02_instruments.R config.R <trait|metabolite|protein> <batch (1-based)>
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R"))
fam <- a[2]; b <- as.integer(a[3])
md <- file.path(OUT_DIR, "manifest")
man <- switch(fam, trait = fread(file.path(md, "traits.tsv"))[exists == TRUE],
              metabolite = fread(file.path(md, "metabolites.tsv")), protein = fread(file.path(md, "proteins.tsv")))
bs <- switch(fam, trait = 1L, metabolite = METAB_BATCH, protein = PROTEIN_BATCH)
idx <- split(seq_len(nrow(man)), ceiling(seq_len(nrow(man)) / bs))
if (b > length(idx)) { cat("batch", b, "> number of batches", length(idx), "- nothing to do\n"); quit(save = "no") }
man <- man[idx[[b]]]
od <- file.path(OUT_DIR, "instruments", fam); dir.create(od, recursive = TRUE, showWarnings = FALSE)
rd <- file.path(OUT_DIR, "region", fam); if (fam == "protein") dir.create(rd, recursive = TRUE, showWarnings = FALSE)
log <- list()
for (i in seq_len(nrow(man))) {
  nm <- man$name[i]; f <- man$file[i]
  out <- file.path(od, paste0(nm, ".rds"))
  if (file.exists(out)) {
    # redo a protein that had no gene location before but is mapped now (empty saved region)
    rf <- file.path(rd, paste0(nm, ".rds"))
    redo <- fam == "protein" && isTRUE(man$mapped[i]) && file.exists(rf) && nrow(readRDS(rf)) == 0
    redo <- redo || !is.numeric(readRDS(out)$P)          # made by an older version that read P as text
    if (!redo) { cat("skip (done):", nm, "\n"); next }
    cat("redo:", nm, "\n")
  }
  t0 <- Sys.time()
  d <- tryCatch(read_any(fam, nm, f), error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
  if (is.null(d)) { log[[length(log) + 1]] <- data.table(name = nm, status = "read_error"); next }
  if (fam == "protein") {
    if (!isTRUE(man$mapped[i])) { inst <- d[0]; reg <- d[0]; st <- "no_gene_location" } else {
      reg <- d[CHR == man$cis_chr[i] & POS >= man$cis_from[i] & POS <= man$cis_to[i]]
      inst <- clump(reg, CIS_P, CIS_R2, CIS_KB); st <- if (nrow(inst)) "ok" else "no_cis_instrument"
    }
    saveRDS(reg, file.path(rd, paste0(nm, ".rds")))
  } else {
    inst <- clump(d, P_INST, CLUMP_R2, CLUMP_KB); reg <- NULL; st <- if (nrow(inst)) "ok" else "no_instrument"
  }
  inst[, F := (BETA / SE)^2]
  saveRDS(inst, out)
  log[[length(log) + 1]] <- data.table(name = nm, status = st, n_snps_file = nrow(d), n_region = if (is.null(reg)) NA_integer_ else nrow(reg),
                                       n_inst = nrow(inst), mean_F = if (nrow(inst)) mean(inst$F) else NA_real_,
                                       secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat(sprintf("%s: %s, %d instruments (%.0fs)\n", nm, st, nrow(inst), log[[length(log)]]$secs))
  rm(d); gc(verbose = FALSE)
}
if (length(log)) {                       # merge with the log of an earlier run of this batch (keeps skipped entities)
  lf <- file.path(od, sprintf("_log_batch%03d.tsv", b)); new <- rbindlist(log, fill = TRUE)
  if (file.exists(lf)) { old <- fread(lf); new <- rbind(old[!name %in% new$name], new, fill = TRUE) }
  fwrite(new, lf, sep = "\t")
}
cat("done", fam, "batch", b, "\n")
