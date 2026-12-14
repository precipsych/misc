# Combine batch outputs -> one wide table per family with BH-FDR for each key term.
# Usage: Rscript 04_collect.R <results_dir>
suppressMessages(library(data.table))
rd <- commandArgs(TRUE)[1]
for (fam in c("protein", "metabolite")) {
  d <- file.path(rd, fam); if (!dir.exists(d)) next
  est <- rbindlist(lapply(list.files(d, "_estimates.csv$", full.names = TRUE), fread), fill = TRUE)
  fit <- rbindlist(lapply(list.files(d, "_fit.csv$", full.names = TRUE), fread), fill = TRUE)
  rg  <- rbindlist(lapply(list.files(d, "_rg.csv$", full.names = TRUE), fread), fill = TRUE)
  est[, term := fifelse(op == ":=", paste0(model, ":", lhs), paste0(model, ":", lhs, "~", rhs))]
  key <- c("M_MD:E~MD", "M_MD:CAD~E", "M_MD:ind", "M_MD:prop", "M_MD:CAD~MD",
           grep("^M_ACT:(E~|ind_)", unique(est$term), value = TRUE))
  k <- est[term %in% key, .(entity, term, est = STD_Genotype, se = as.numeric(STD_Genotype_SE), p = p_value)]
  k[, z := est / se]
  k[, unstable := abs(est) > 1.5 | se > 1]        # near-collinearity (e.g. protein rg ~ 1 with MD/BMI)
  k[!grepl(":prop$", term), fdr := p.adjust(p, "BH"), by = term]
  w <- dcast(k, entity ~ term, value.var = c("est", "se", "p", "fdr"))
  h2 <- unique(rg[, .(entity, h2_obs)])
  unst <- k[, .(any_unstable = any(unstable, na.rm = TRUE)), by = entity]
  conv <- fit[, .(all_converged = all(converged %in% TRUE), errors = paste(na.omit(error[error != ""]), collapse = " | ")), by = entity]
  out <- Reduce(function(x, y) merge(x, y, by = "entity", all = TRUE), list(h2, conv, unst, w))
  fwrite(k,   file.path(rd, paste0(fam, "_gsem_long.csv")))
  fwrite(out, file.path(rd, paste0(fam, "_gsem_wide.csv")))
  fwrite(dcast(rg, entity ~ trait, value.var = "rg"), file.path(rd, paste0(fam, "_rg_8trait_recomputed.csv")))
  cat(fam, ":", uniqueN(k$entity), "entities;", sum(!out$all_converged, na.rm = TRUE), "with non-converged/failed models\n")
  print(k[fdr < 0.05 & !unstable, .N, by = term])
}
