# Step 5: all two-sample MR analyses from the instrument sets and the per-file extracts.
#   A  trait -> omics      exposures INDEP_TRAITS (no UKB overlap) -> every protein and metabolite
#   B  omics -> trait      protein (cis-pQTL) / metabolite (genome-wide) -> INDEP_TRAITS
#   C  protein -> metabolite  cis-MR (both UKB: strong cis instruments; overlap bias bound = 1/F reported)
#   D  metabolite -> protein  reverse check (same overlap caveat; low power)
# Activity traits (PhysAct, Sedentary, MVPA, LST) overlap with UKB omics and are not paired with omics here.
# Usage: Rscript 05_mr.R config.R [cores]
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R")); library(parallel)
cores <- if (length(a) >= 2) as.integer(a[2]) else as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
set.seed(1)
id <- file.path(OUT_DIR, "instruments"); xd <- file.path(OUT_DIR, "extract")
od <- file.path(OUT_DIR, "mr"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
rf <- readRDS(file.path(id, "union_ref_freq.rds"))

num <- function(d) { for (cc in intersect(c("BETA", "SE", "P", "N", "EAF"), names(d))) if (!is.numeric(d[[cc]])) set(d, j = cc, value = suppressWarnings(as.numeric(d[[cc]]))); d }
load_set <- function(dir) {
  fs <- list.files(dir, "\\.rds$", full.names = TRUE)
  setNames(lapply(fs, function(f) fill_eaf(num(readRDS(f)), rf)), sub("\\.rds$", "", basename(fs)))
}
# refuse to run on extracts from an earlier instrument set (e.g. step 3 or 4 failed and SLURM still released this job)
uf <- file.path(id, "union_snps.txt"); pf <- file.path(id, "union_proxies.rds")
if (USE_PROXIES && !file.exists(pf)) stop("union_proxies.rds is missing: step 3 did not finish; re-run with --from 3")
U_md5 <- paste(unname(tools::md5sum(uf)), if (USE_PROXIES) unname(tools::md5sum(pf)) else "noproxy")
xf <- list.files(xd, "\\.rds$", full.names = TRUE, recursive = TRUE)
stale <- xf[!vapply(xf, function(f) { k <- attr(readRDS(f), "union_md5"); !is.null(k) && startsWith(k, U_md5) }, TRUE)]
if (length(stale)) stop(length(stale), " of ", length(xf), " extracts were made for another instrument/proxy set (e.g. ",
                        basename(stale[1]), "): step 4 did not finish; re-run with --from 4")
I <- list(trait = load_set(file.path(id, "trait")), metabolite = load_set(file.path(id, "metabolite")),
          protein = load_set(file.path(id, "protein")))
X <- list(trait = load_set(file.path(xd, "trait")), metabolite = load_set(file.path(xd, "metabolite")),
          protein = load_set(file.path(xd, "protein")))
nz <- function(l) l[vapply(l, nrow, 1L) > 0]
cat(sprintf("instrumented: traits %d, metabolites %d, proteins %d | outcome extracts: traits %d, metabolites %d, proteins %d\n",
            length(nz(I$trait)), length(nz(I$metabolite)), length(nz(I$protein)), length(X$trait), length(X$metabolite), length(X$protein)))

grid <- function(analysis, efam, enames, ofam, onames)
  CJ(analysis = analysis, efam = efam, exposure = enames, ofam = ofam, outcome = onames, sorted = FALSE)
it <- intersect(INDEP_TRAITS, names(nz(I$trait))); ot <- intersect(INDEP_TRAITS, names(X$trait))
jobs <- rbind(
  grid("A_trait_to_protein", "trait", it, "protein", names(X$protein)),
  grid("A_trait_to_metabolite", "trait", it, "metabolite", names(X$metabolite)),
  grid("B_protein_to_trait", "protein", names(nz(I$protein)), "trait", ot),
  grid("B_metabolite_to_trait", "metabolite", names(nz(I$metabolite)), "trait", ot),
  grid("C_protein_to_metabolite", "protein", names(nz(I$protein)), "metabolite", names(X$metabolite)),
  grid("D_metabolite_to_protein", "metabolite", names(nz(I$metabolite)), "protein", names(X$protein)))
if (!nrow(jobs)) stop("no exposure-outcome pairs: are the step-4 extracts in ", xd, "? (re-run with --from 4)")
cat(nrow(jobs), "exposure-outcome pairs\n"); print(jobs[, .N, by = analysis])

chunks <- split(seq_len(nrow(jobs)), cut(seq_len(nrow(jobs)), max(1, cores * 4), labels = FALSE))
res <- mclapply(chunks, function(ix) {
  rbindlist(lapply(ix, function(k) {
    j <- jobs[k]
    x <- I[[j$efam]][[j$exposure]]; y <- X[[j$ofam]][[j$outcome]]
    y <- y[SNP %in% x$SNP]
    as.data.table(run_pair(x, y, j$exposure, j$outcome, j$analysis))
  }), fill = TRUE)
}, mc.cores = cores)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop(sum(bad), " of ", length(res), " chunks failed; first error: ", as.character(res[[which(bad)[1]]]))
res <- rbindlist(res, fill = TRUE)

res[, overlap_bias_bound := fifelse(analysis %in% c("C_protein_to_metabolite", "D_metabolite_to_protein"), 1 / F_mean, NA_real_)]
res[, `:=`(fdr = p.adjust(p, "BH"), fdr_steiger = p.adjust(p_steiger, "BH"), fdr_nogws = p.adjust(p_nogws, "BH")), by = analysis]
res[, flag := trimws(paste(fifelse(!is.na(F_mean) & F_mean < MIN_F, "weak_instr", ""),
                           fifelse(steiger_dir %in% FALSE, "steiger_reverse", ""),
                           fifelse(!is.na(egger_int_p) & egger_int_p < 0.05, "egger_pleio", ""),
                           fifelse(!is.na(Q_p) & Q_p < 0.05, "heterogeneity", "")))]
# robust = FDR < 0.05 and survives the pleiotropy checks:
#   per-SNP Steiger-filtered estimate FDR < 0.05, same sign;
#   with >= 3 SNPs also: weighted median p < 0.05 same sign; Egger intercept p >= 0.05 or Egger slope p < 0.05 same sign;
#                        estimate without outcome-GWS SNPs p < 0.05 same sign (if >= 3 SNPs remain)
ss <- function(a, b) !is.na(a) & !is.na(b) & sign(a) == sign(b)
res[, robust := !is.na(fdr) & fdr < 0.05 & !is.na(fdr_steiger) & fdr_steiger < 0.05 & ss(b, b_steiger) &
      (nsnp < 3 | ((wm_p < 0.05 & ss(b, wm_b)) & (egger_int_p >= 0.05 | (egger_p < 0.05 & ss(b, egger_b))) &
                   (is.na(n_nogws) | n_nogws < 3 | (p_nogws < 0.05 & ss(b, b_nogws)))))]
res[is.na(robust), robust := FALSE]
# C (protein -> metabolite) with the reverse D estimate alongside: direction check under UKB sample overlap
rv <- res[analysis == "D_metabolite_to_protein", .(exposure = outcome, outcome = exposure, reverse_b = b, reverse_p = p, reverse_fdr = fdr)]
res <- merge(res, cbind(rv, analysis = "C_protein_to_metabolite"), by = c("analysis", "exposure", "outcome"), all.x = TRUE)
fwrite(res, file.path(od, "mr_all.tsv.gz"), sep = "\t")
cat("\nFDR < 0.05 by analysis (robust = survives per-SNP Steiger, weighted median, Egger, outcome-GWS exclusion):\n")
print(res[nsnp > 0, .(pairs = .N, tested = sum(!is.na(p)), nominal = sum(p < 0.05, na.rm = TRUE), fdr05 = sum(fdr < 0.05, na.rm = TRUE),
                      fdr05_steiger = sum(fdr_steiger < 0.05, na.rm = TRUE), robust = sum(robust)), by = analysis])

# metabolite clusters (used by step 7 for one mediator per cluster, and by step 8)
cl <- metab_clusters(X$metabolite)
fwrite(cl, file.path(od, "metabolite_clusters.tsv"), sep = "\t")
cat(sprintf("\nmetabolite clusters (|r| >= %.2f, z-scores over %d SNPs): %d clusters; largest:\n", METAB_CLUSTER_R, attr(cl, "n_snps"), uniqueN(cl$cluster)))
print(head(cl[, .(n = .N, members = paste(head(setdiff(metabolite, rep[1]), 6), collapse = " ")), by = cluster][order(-n)], 12))

# protein modules (step 7 tests each module score as one mediator): data-driven clusters of the z-score correlation
# (P..), plus knowledge-based modules from PROT_MODULE_FILE (Reactome R_.., STRING S_..; tsv: protein, module[, sign,
# source]); a protein can sit in several knowledge-based modules. Signs come from the data when the file has none.
pm <- entity_clusters(X$protein, PROT_MODULE_R, "P"); setnames(pm, "metabolite", "protein")
pm <- pm[n_members >= 2][, source := sprintf("data_|r|>=%.2f", PROT_MODULE_R)]
mf <- NULL
if (PROT_MODULE_FILE == "auto") {
  mf <- knowledge_modules(names(X$protein), PROT_GMT, PROT_STRING)
  fwrite(mf, file.path(od, "protein_modules_knowledge.tsv"), sep = "\t")
} else if (PROT_MODULE_FILE != "none" && file.exists(PROT_MODULE_FILE)) {
  mf <- fread(PROT_MODULE_FILE)
} else if (PROT_MODULE_FILE != "none") cat("protein module file not found:", PROT_MODULE_FILE, "(data-driven modules only)\n")
if (!is.null(mf) && nrow(mf)) {
  setnames(mf, tolower(names(mf)))
  stopifnot(all(c("protein", "module") %in% names(mf)))
  if (!"source" %in% names(mf)) mf[, source := basename(PROT_MODULE_FILE)]
  fm <- rbindlist(lapply(split(mf, mf$module), function(d) {
    mem <- intersect(unique(d$protein), names(X$protein)); if (length(mem) < 2) return(NULL)
    e <- entity_clusters(X$protein[mem], 0, "P")                     # r_cut 0: one cluster -> representative and signs
    if (uniqueN(e$cluster) > 1) e[, `:=`(rep = rep[1], sign = 1)]
    if ("sign" %in% names(d)) e[, sign := d$sign[match(metabolite, d$protein)]]
    setnames(e, "metabolite", "protein")
    e[, `:=`(cluster = d$module[1], n_members = .N, source = d$source[1])]
  }), fill = TRUE)
  pm <- rbind(pm, fm, fill = TRUE)
}
fwrite(pm, file.path(od, "protein_modules.tsv"), sep = "\t")
cat(sprintf("\nprotein modules: %d (%d proteins); used as mediators if <= %d members. By source:\n", uniqueN(pm$cluster), uniqueN(pm$protein), PROT_MODULE_MAX))
print(pm[, .(n = .N), by = .(source, cluster)][, .(modules = .N, median_size = as.numeric(median(n)), max_size = max(n)), by = source])
cat("largest data-driven modules:\n")
print(head(pm[source %like% "^data", .(n = .N, members = paste(head(setdiff(protein, rep[1]), 8), collapse = " ")), by = cluster][order(-n)], 12))
