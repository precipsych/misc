# Step 8: summary tables (+ triangulation with the Genomic SEM results if MR_GSEM_DIR is set).
# Usage: Rscript 08_report.R config.R
a <- commandArgs(TRUE); source(a[1]); suppressMessages(library(data.table))
sd <- file.path(OUT_DIR, "summary"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
mr <- fread(file.path(OUT_DIR, "mr", "mr_all.tsv.gz"))
cf <- list.files(file.path(OUT_DIR, "coloc"), "\\.tsv$", full.names = TRUE)
co <- if (length(cf)) rbindlist(lapply(cf, fread), fill = TRUE) else data.table(protein = character(), outcome = character(), PP.H4 = numeric())
mf <- list.files(file.path(OUT_DIR, "mediation"), "^mvmr_.*tsv$", full.names = TRUE)
med <- if (length(mf)) rbindlist(lapply(mf[!grepl("^mvmr_joint_", basename(mf))], fread), fill = TRUE) else data.table()
jf <- list.files(file.path(OUT_DIR, "mediation"), "^mvmr_joint_.*tsv$", full.names = TRUE)
jm <- if (length(jf)) rbindlist(lapply(jf, fread), fill = TRUE) else data.table()
clf <- file.path(OUT_DIR, "mr", "metabolite_clusters.tsv")
cl <- if (file.exists(clf)) fread(clf) else data.table(metabolite = character(), cluster = character(), rep = character(), n_members = integer())
if (!"robust" %in% names(mr)) mr[, robust := NA]
ins <- fread(file.path(OUT_DIR, "instruments", "instrument_summary.tsv"))

keep <- c("analysis", "exposure", "outcome", "nsnp", "method", "b", "se", "p", "fdr", "F_mean", "egger_int_p", "wm_b", "wm_p",
          "Q_p", "steiger_dir", "steiger_p", "b_steiger", "p_steiger", "n_nogws", "b_nogws", "p_nogws", "robust",
          "reverse_b", "reverse_p", "overlap_bias_bound", "flag")
keep <- intersect(keep, names(mr))
sig <- mr[!is.na(fdr) & fdr < 0.05, ..keep]
if (nrow(co)) sig <- merge(sig, co[, .(exposure = protein, outcome, PP.H3, PP.H4, top_snp_H4)], by = c("exposure", "outcome"), all.x = TRUE)
setorder(sig, analysis, p)
fwrite(sig, file.path(sd, "mr_fdr05_with_coloc.tsv"), sep = "\t")
if (nrow(co)) fwrite(co[order(-PP.H4)], file.path(sd, "coloc_all.tsv"), sep = "\t")

# Triangulation X -> M -> Y for every mediation pair (M = protein, metabolite or trait)
MED_P <- as.numeric(Sys.getenv("MR_MED_P", "0.05"))
PAIRS <- strsplit(strsplit(MED_PAIRS, ",")[[1]], ":")
gd <- Sys.getenv("MR_GSEM_DIR", ""); g <- NULL
if (nzchar(gd)) {
  gf <- file.path(gd, paste0(c("protein", "metabolite"), "_gsem_wide.csv")); gf <- gf[file.exists(gf)]
  if (length(gf)) g <- rbindlist(lapply(gf, function(f) fread(f)[, .(gene = entity, GSEM_MD_to_E = `est_M_MD:E~MD`, GSEM_MD_to_E_fdr = `fdr_M_MD:E~MD`,
                                                     GSEM_E_to_CAD = `est_M_MD:CAD~E`, GSEM_E_to_CAD_fdr = `fdr_M_MD:CAD~E`,
                                                     GSEM_ind = `est_M_MD:ind`, GSEM_ind_fdr = `fdr_M_MD:ind`)]))
}
z <- function(x) fifelse(is.na(x), 0, as.numeric(x))
fam_map <- list(metabolite = unique(c(mr[analysis == "B_metabolite_to_trait", exposure], mr[analysis == "A_trait_to_metabolite", outcome])))
TRI <- list()
for (pr in PAIRS) {
  X <- pr[1]; Y <- pr[2]
  tri <- merge(mr[exposure == X & analysis %like% "^A_", .(M = outcome, MR_X_to_M_b = b, MR_X_to_M_p = p, MR_X_to_M_fdr = fdr,
                                                          MR_X_to_M_p_steiger = p_steiger, MR_X_to_M_robust = robust)],
               mr[outcome == Y & analysis %like% "^B_", .(M = exposure, MR_M_to_Y_b = b, MR_M_to_Y_p = p, MR_M_to_Y_fdr = fdr,
                                                          MR_M_to_Y_p_steiger = p_steiger, MR_M_to_Y_robust = robust,
                                                          M_to_Y_nsnp = nsnp, M_to_Y_flag = flag)], by = "M", all = TRUE)
  if (nrow(co)) tri <- merge(tri, co[outcome == Y, .(M = protein, coloc_Y_H4 = PP.H4)], by = "M", all.x = TRUE)
  if (nrow(med) && "exposure" %in% names(med)) {
    mm <- med[exposure == X & outcome == Y]
    if (nrow(mm) && "indirect" %in% names(mm))
      tri <- merge(tri, mm[, .(M = mediator, MVMR_indirect = indirect, MVMR_indirect_p = indirect_p, MVMR_indirect_fdr = indirect_fdr,
                               MVMR_prop = prop_mediated, condF_M, MVMR_note = note)], by = "M", all = TRUE)
  }
  for (cc in c("coloc_Y_H4", "MVMR_indirect_p")) if (!cc %in% names(tri)) tri[, (cc) := NA_real_]
  if (!is.null(g) && X == "MD" && Y == "CAD") {           # Genomic SEM mediation model was fitted for MD -> CAD only
    tri[, gene := sub("__.*", "", M)]; tri <- merge(tri, g[!duplicated(gene)], by = "gene", all.x = TRUE); tri[, gene := NULL]
  }
  tri[, family := fifelse(M %in% TRAITS, "trait", fifelse(M %in% fam_map$metabolite, "metabolite", "protein"))]
  tri[, support := z(MR_X_to_M_p < 0.05) + z(MR_M_to_Y_p < 0.05) + z(coloc_Y_H4 > H4_THRESHOLD) + z(MVMR_indirect_p < 0.05)]
  # same score, but an MR leg counts only if the per-SNP Steiger-filtered estimate is also p < 0.05
  sg <- function(p, ps) z(p < 0.05) * z(ps < 0.05)
  tri[, support_steiger := sg(MR_X_to_M_p, MR_X_to_M_p_steiger) + sg(MR_M_to_Y_p, MR_M_to_Y_p_steiger) +
        z(coloc_Y_H4 > H4_THRESHOLD) + z(MVMR_indirect_p < 0.05)]
  tri <- merge(tri, cl[, .(M = metabolite, cluster)], by = "M", all.x = TRUE)
  tri[, `:=`(exposure = X, outcome = Y)]
  setcolorder(tri, c("exposure", "outcome", "M", "family", "cluster", "support", "support_steiger"))
  setorder(tri, -support, MR_M_to_Y_p)
  fwrite(tri, file.path(sd, sprintf("triangulation_%s_M_%s.tsv", X, Y)), sep = "\t")
  TRI[[paste(X, Y)]] <- tri
}
TRI <- rbindlist(TRI, fill = TRUE)
fwrite(TRI, file.path(sd, "triangulation_all_pairs.tsv"), sep = "\t")
# mediators supported by >= 3 lines, across pairs (shared vs pair-specific mechanisms)
top <- TRI[support >= 3 & family != "trait"]
shared <- top[, .(n_pairs = .N, pairs = paste(paste0(exposure, "->", outcome), collapse = ";")), by = .(M, family)][order(-n_pairs)]
fwrite(shared, file.path(sd, "mediators_support3_across_pairs.tsv"), sep = "\t")
# metabolites collapsed to clusters: per pair, the best-supported member of each cluster and how many members agree
bycl <- TRI[family == "metabolite" & !is.na(cluster)][order(-support, -support_steiger, MR_M_to_Y_p)]
bycl <- bycl[, .(members = .N, members_support3 = sum(support >= 3), best = M[1], support = support[1], support_steiger = support_steiger[1],
                 MR_X_to_M_b = MR_X_to_M_b[1], MR_X_to_M_p = MR_X_to_M_p[1], MR_M_to_Y_b = MR_M_to_Y_b[1], MR_M_to_Y_p = MR_M_to_Y_p[1],
                 MVMR_indirect_p = MVMR_indirect_p[1]), by = .(exposure, outcome, cluster)][order(exposure, outcome, -support, MR_M_to_Y_p)]
fwrite(bycl, file.path(sd, "triangulation_metabolite_clusters.tsv"), sep = "\t")
shared_cl <- bycl[support >= 3, .(n_pairs = .N, pairs = paste(paste0(exposure, "->", outcome), collapse = ";")), by = cluster][order(-n_pairs)]
if (nrow(jm)) fwrite(jm, file.path(sd, "mvmr_joint_all_pairs.tsv"), sep = "\t")

sink(file.path(sd, "REPORT.txt"))
cat("== Instruments ==\n"); print(ins[, .(entities = .N, with_instr = sum(n_inst > 0, na.rm = TRUE), median_n = as.numeric(median(n_inst, na.rm = TRUE)),
                                        median_F = round(as.numeric(median(mean_F, na.rm = TRUE)), 1)), by = family])
cat("\n== MR: FDR < 0.05 per analysis (robust: also per-SNP Steiger, weighted median, Egger, outcome-GWS exclusion) ==\n")
print(mr[, .(tested = sum(!is.na(p)), fdr05 = sum(fdr < 0.05, na.rm = TRUE), robust = sum(robust, na.rm = TRUE)), by = analysis])
cat("D (metabolite -> protein) is a direction check only (UKB overlap, trans/pleiotropic instruments); see reverse_* columns of C.\n")
if ("reverse_p" %in% names(mr)) print(mr[analysis == "C_protein_to_metabolite" & robust %in% TRUE,
  .(C_robust = .N, reverse_also_fdr05 = sum(reverse_fdr < 0.05, na.rm = TRUE))])
if (nrow(co)) { cat("\n== coloc ==\n"); print(co[!is.na(PP.H4), .(tested = .N, H4_gt_0.8 = sum(PP.H4 > H4_THRESHOLD), H3_gt_0.8 = sum(PP.H3 > 0.8)), by = ofam]) }
if (nrow(med) && "indirect_p" %in% names(med)) { cat("\n== MVMR mediation: indirect FDR < 0.05 per pair ==\n")
  print(med[, .(mediators = .N, indirect_fdr05 = sum(indirect_fdr < 0.05, na.rm = TRUE)), by = .(exposure, outcome)]) }
cat("\n== Triangulation: mediators with support >= 3 per pair ==\n"); print(TRI[, .(tested = .N, support3 = sum(support >= 3), support4 = sum(support == 4)), by = .(exposure, outcome)])
cat("\n== Top mediators per pair ==\n")
for (pp in unique(TRI[, paste(exposure, outcome)])) { cat("--", pp, "\n"); print(head(TRI[paste(exposure, outcome) == pp & family != "trait",
  .(M, family, support, MR_X_to_M_b, MR_X_to_M_p, MR_M_to_Y_b, MR_M_to_Y_p, coloc_Y_H4, MVMR_indirect_p)], 8)) }
cat("\n== Metabolite clusters (", uniqueN(cl$cluster), "clusters; one mediator per cluster in MVMR ) ==\n")
print(head(cl[, .(n = .N), by = cluster][order(-n)], 15))
cat("\n== Metabolite clusters with support >= 3, per pair ==\n"); print(bycl[support >= 3, .(clusters = .N, top = paste(head(cluster, 6), collapse = " ")), by = .(exposure, outcome)])
cat("\n== Clusters with support >= 3 in several pairs ==\n"); print(head(shared_cl, 20))
pmf <- file.path(OUT_DIR, "mr", "protein_modules.tsv")
if (nrow(med) && "family" %in% names(med) && any(med$family == "protein_module", na.rm = TRUE)) {
  pm <- if (file.exists(pmf)) { pmd <- fread(pmf); if (!"source" %in% names(pmd)) pmd[, source := "data"]; pmd[, .(members = paste(protein, collapse = " "), n_members = .N, source = source[1]), by = cluster] } else data.table(cluster = character())
  mm <- merge(med[family == "protein_module" & !is.na(indirect_p)], pm, by.x = "mediator", by.y = "cluster", all.x = TRUE)[order(indirect_p)]
  fwrite(mm, file.path(sd, "protein_module_mediators.tsv"), sep = "\t")
  cat("\n== Protein modules as mediators (module score = mean of members; instruments = members' cis-pQTLs together) ==\n")
  print(mm[, .(exposure, outcome, module = substr(mediator, 1, 34), n_members, nsnp_mvmr, a_X_to_M, b_M_to_Y_adj, indirect_p, prop_mediated, condF_M,
               members = substr(members, 1, 60))][order(indirect_p)][1:min(.N, 25)])
}
pmsf <- list.files(file.path(OUT_DIR, "mediation"), "^protein_modules_.*_to_.*\\.tsv$", full.names = TRUE)
if (length(pmsf)) {
  scr <- rbindlist(lapply(pmsf, function(f) { u <- fread(f); pr <- regmatches(basename(f), regexec("protein_modules_(.*)_to_(.*)\\.tsv", basename(f)))[[1]]
    u[, `:=`(exposure = pr[2], outcome = pr[3])] }), fill = TRUE)
  if ("module_ok" %in% names(scr)) {
    both <- scr[pA < MED_P & pB < MED_P][order(exposure, outcome, pA * pB)]
    fwrite(both, file.path(sd, "protein_module_screen.tsv"), sep = "\t")
    cat("\n== Protein module screen (module-level = >= 2 members instrumenting, >= 3 loci, module -> Y survives Steiger,",
        "outcome-GWS removal and leaving out each member; distinct instruments) ==\n")
    print(scr[, .(tested = .N, pA_pB = sum(pA < MED_P & pB < MED_P, na.rm = TRUE),
                  module_level = sum(module_ok & pA < MED_P & pB < MED_P, na.rm = TRUE)), by = .(exposure, outcome)])
    cat("-- passing both legs at p <", MED_P, "(first 6 per pair); note says why a module is NOT module-level --\n")
    print(both[, head(.SD, 6), by = .(exposure, outcome)][, .(exposure, outcome, module = substr(cluster, 1, 32), pA = signif(pA, 2), pB = signif(pB, 2),
          pB_nogws = signif(pB_nogws, 2), pB_l1o = signif(pB_leave1member_max, 2), n_inst, mem = members_instrumenting, module_ok, note = substr(note, 1, 40))])
  }
}
srf <- list.files(file.path(OUT_DIR, "mediation"), "^serial_.*_to_.*\\.tsv$", full.names = TRUE)
srs <- rbindlist(lapply(srf, function(f) if (file.size(f) > 1) fread(f) else NULL), fill = TRUE)
if (nrow(srs) && "serial_p" %in% names(srs)) {
  # protein -> metabolite links share UKB samples: add coloc H4 of the protein cis region with the metabolite (step 6)
  h4 <- if (nrow(co)) co[, .(key = paste(protein, outcome, sep = ">"), H4 = PP.H4)] else data.table(key = character(), H4 = numeric())
  srs[, pm_coloc_H4 := vapply(strsplit(fifelse(is.na(pm_links), "", pm_links), ";"), function(k) {
    k <- k[nzchar(k)]; if (!length(k)) return(NA_real_); v <- h4$H4[match(k, h4$key)]; if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE) }, 1)]
  # single protein -> trait links (cis-pQTL MR, incl. the last link into Y) need coloc too: min H4 over them (NA = no such link)
  srs[, pt_coloc_H4 := mapply(function(ch, fa) {
    nd <- strsplit(ch, " > ", fixed = TRUE)[[1]]; fm <- c(strsplit(fa, ">", fixed = TRUE)[[1]], "trait")
    if (length(fm) != length(nd)) return(NA_real_)
    i <- which(head(fm, -1) == "protein" & tail(fm, -1) == "trait"); if (!length(i)) return(NA_real_)
    v <- h4$H4[match(paste(nd[i], nd[i + 1], sep = ">"), h4$key)]; if (any(is.na(v))) 0 else min(v) }, chain, families)]
  srs[, supported := !is.na(serial_fdr) & serial_fdr < 0.05 & order_ok & links_robust & is.finite(condF_mediators) & condF_mediators >= MIN_F &
                     (n_overlap_links == 0 | (!is.na(pm_coloc_H4) & pm_coloc_H4 > 0.8) | grepl("protein_module>metabolite", families)) &
                     (is.na(pt_coloc_H4) | pt_coloc_H4 > 0.8)]
  fwrite(srs[order(exposure, outcome, serial_p)], file.path(sd, "serial_chains.tsv"), sep = "\t")
  cat("\n== Serial (chain) mediation: X -> M1 -> M2 (-> M3) -> Y and upstream omics -> X -> Y ==\n",
      "serial = product of link MR effects x last node's effect on Y conditional on all chain nodes (MVMR); Monte Carlo SE.\n",
      "supported = FDR < 0.05, order_ok (reverse MR not as strong), links robust (Steiger, outcome-GWS), conditional F >= ", MIN_F,
      ", UKB protein -> metabolite links colocalised (H4 > 0.8; module -> metabolite links have no coloc),\n", "and every single protein -> trait link colocalised (H4 > 0.8)\n", sep = "")
  print(srs[, .(fitted = sum(!is.na(serial_p)), fdr05 = sum(serial_fdr < 0.05, na.rm = TRUE), supported = sum(supported, na.rm = TRUE)),
            by = .(exposure, outcome, direction)])
  print(srs[!is.na(serial_p)][order(-supported, serial_p)][, head(.SD, 6), by = .(exposure, outcome)][,
        .(exposure, outcome, chain = substr(chain, 1, 60), serial = signif(serial, 2), p = signif(serial_p, 2), fdr = signif(serial_fdr, 2),
          prop = round(prop_of_total, 3), condF_med = round(condF_mediators, 1), order_ok, links_robust, H4 = round(pm_coloc_H4, 2), supported)])
}
cat("\n== Protein mediators with support >= 3 ==\n"); print(top[family == "protein", .(exposure, outcome, M, support, support_steiger, coloc_Y_H4, MVMR_indirect_p)])
if (nrow(jm) && "prop_mediated_joint" %in% names(jm)) {
  cat("\n== Joint MVMR (greedy: every mediator conditional F >= ", JOINT_MIN_F, "). prop_diff = 1 - direct/total; prop_product = sum(a*b)/total ==\n", sep = "")
  nmed <- jm[role == "mediator", .(n_med = .N, mediators = paste(term, collapse = " ")), by = .(exposure, outcome, model)]
  pc <- intersect(c("prop_mediated_product", "indirect_product_p"), names(jm))
  print(merge(jm[role == "direct"], nmed, by = c("exposure", "outcome", "model"), all.x = TRUE)[, c(list(exposure = exposure, outcome = outcome, model = model,
        n_med = n_med, nsnp = nsnp_mvmr, direct = round(b, 3), direct_p = signif(p, 2), condF_X = round(condF, 1), total = round(total_X, 3),
        prop_diff = round(prop_mediated_joint, 2), diff_p = signif(mediated_p, 2)),
        if (length(pc) == 2) list(prop_product = round(prop_mediated_product, 2), product_p = signif(indirect_product_p, 2)),
        list(mediators = mediators))])
}
sink()
cat(readLines(file.path(sd, "REPORT.txt")), sep = "\n")
