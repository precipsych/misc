# Step 6 (array): coloc.abf in the protein cis region for MR-supported pairs
#   protein -> trait (B) and protein -> metabolite (C) with MR p < COLOC_MR_P.
# Pairs are grouped by outcome so each outcome file is read once; task t handles groups t, t+N, t+2N, ...
# Usage: Rscript 06_coloc.R config.R <task> <n_tasks>
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R")); suppressMessages(library(coloc))
task <- as.integer(a[2]); ntask <- as.integer(a[3])
mr <- fread(file.path(OUT_DIR, "mr", "mr_all.tsv.gz"))
pairs <- mr[analysis %in% c("B_protein_to_trait", "C_protein_to_metabolite") & !is.na(p) & p < COLOC_MR_P,
            .(analysis, protein = exposure, outcome)]
pairs[, ofam := fifelse(analysis == "B_protein_to_trait", "trait", "metabolite")]
groups <- unique(pairs[, .(ofam, outcome)])[order(ofam, outcome)]
mine <- groups[(seq_len(.N) - 1) %% ntask + 1 == task]
od <- file.path(OUT_DIR, "coloc"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
cat(nrow(pairs), "pairs in", nrow(groups), "outcome groups; this task:", nrow(mine), "groups\n")
if (!nrow(mine)) quit(save = "no")
man <- list(trait = fread(file.path(OUT_DIR, "manifest", "traits.tsv")), metabolite = fread(file.path(OUT_DIR, "manifest", "metabolites.tsv")))
pman <- fread(file.path(OUT_DIR, "manifest", "proteins.tsv"))
res <- list()
for (g in seq_len(nrow(mine))) {
  of <- mine$ofam[g]; on <- mine$outcome[g]
  out_file <- file.path(od, sprintf("%s__%s.tsv", of, on))
  todo <- pairs[ofam == of & outcome == on, protein]; prev <- NULL
  if (file.exists(out_file)) {                          # keep earlier results; only add pairs not done yet
    prev <- fread(out_file); todo <- setdiff(todo, prev$protein)
    if (!length(todo)) next
  }
  y <- tryCatch(read_any(of, on, man[[of]][name == on, file]), error = function(e) NULL)
  if (is.null(y)) { message("cannot read ", on); next }
  ytype <- if (of == "trait") TRAIT_TYPE[[on]] else "quant"
  rows <- list()
  for (pn in todo) {
    reg <- readRDS(file.path(OUT_DIR, "region", "protein", paste0(pn, ".rds")))
    pm <- pman[name == pn]
    yr <- y[CHR == pm$cis_chr & POS >= pm$cis_from & POS <= pm$cis_to]
    if (anyNA(yr$EAF)) {   # metabolites carry no EAF: borrow the protein EAF (both UKB, same strand), aligned by allele
      m <- reg[yr, on = "SNP", .(x.EA, x.OA, x.EAF)]
      yr[, EAF := fifelse(EA == m$x.EA & OA == m$x.OA, m$x.EAF, fifelse(EA == m$x.OA & OA == m$x.EA, 1 - m$x.EAF, NA_real_))]
    }
    h <- harmonise(reg, yr)
    h <- h[!is.na(fx) & fx > 0 & fx < 1]
    if (nrow(h) < 50 || min(h$py) > COLOC_MIN_P) {
      rows[[length(rows) + 1]] <- data.table(protein = pn, outcome = on, nsnps = nrow(h), min_p_outcome = if (nrow(h)) min(h$py) else NA,
                                            note = "skipped: <50 SNPs or no outcome signal in region"); next
    }
    maf <- pmin(h$fx, 1 - h$fx)
    d1 <- list(beta = h$bx, varbeta = h$sx^2, snp = h$SNP, type = "quant", N = median(h$nx), MAF = maf, position = h$POS)
    d2 <- if (ytype == "cc") list(beta = h$by, varbeta = h$sy^2, snp = h$SNP, type = "cc", position = h$POS) else
      list(beta = h$by, varbeta = h$sy^2, snp = h$SNP, type = "quant", N = median(h$ny), MAF = maf, position = h$POS)
    cr <- tryCatch(suppressMessages(coloc.abf(d1, d2)), error = function(e) NULL)
    if (is.null(cr)) { rows[[length(rows) + 1]] <- data.table(protein = pn, outcome = on, nsnps = nrow(h), note = "coloc error"); next }
    s <- cr$summary; top <- cr$results[which.max(cr$results$SNP.PP.H4), "snp"]
    rows[[length(rows) + 1]] <- data.table(protein = pn, outcome = on, nsnps = s[["nsnps"]], min_p_outcome = min(h$py),
                                          PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]], PP.H2 = s[["PP.H2.abf"]],
                                          PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]], top_snp_H4 = top, note = "")
  }
  r <- rbindlist(rows, fill = TRUE); r[, ofam := of]
  if (!is.null(prev)) r <- rbind(prev, r, fill = TRUE)
  fwrite(r, out_file, sep = "\t"); cat(of, on, nrow(r), "pairs\n")
  rm(y); gc(verbose = FALSE)
}
cat("done task", task, "\n")
